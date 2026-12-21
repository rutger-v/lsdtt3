// lsdtt_http_fetch.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html

#include "lsdtt_http_fetch.hpp"

#include <cpl_conv.h>
#include <cpl_error.h>
#include <cpl_http.h>
#include <cpl_multiproc.h>   // CPLSleep (the 5xx retry)
#include <cpl_string.h>

#include "lsdtt_gdal_init.hpp"
#include "lsdtt_secret.hpp"

#include <chrono>
#include <sstream>
#include <algorithm>
#include <cctype>
#include <cstdlib>
#include <cstring>
#include <exception>

namespace lsdtt
{

bool http_fetch_available()
{
    gdal_init();
    return CPLHTTPEnabled() != 0;
}

bool http_request_body(const std::string& url, const std::string& post_body,
                       const lsdtt_http_request_options& o, std::string& body,
                       std::string& error)
{
    gdal_init();
    char** opts = nullptr;
    opts = CSLAddString(opts, ("TIMEOUT=" + std::to_string(o.timeout_seconds)).c_str());
    opts = CSLAddString(opts, ("MAX_RETRY=" + std::to_string(o.max_retry)).c_str());
    opts = CSLAddString(opts, "RETRY_DELAY=2");
    if (o.connect_timeout_seconds > 0)
        opts = CSLAddString(opts,
                            ("CONNECTTIMEOUT=" + std::to_string(o.connect_timeout_seconds)).c_str());
    if (!o.user_agent.empty())
        opts = CSLAddString(opts, ("USERAGENT=" + o.user_agent).c_str());
    if (!post_body.empty())
    {
        opts = CSLAddString(opts, ("POSTFIELDS=" + post_body).c_str());
        opts = CSLAddString(opts, "HEADERS=Content-Type: application/json");
    }

    CPLPushErrorHandler(CPLQuietErrorHandler);
    CPLHTTPResult* response = CPLHTTPFetch(url.c_str(), opts);
    CPLPopErrorHandler();
    CSLDestroy(opts);

    if (response == nullptr)
    {
        error = "no response from " + mask_url_query(url);
        return false;
    }
    if (response->nStatus != 0)
    {
        error = "request to " + mask_url_query(url) + " failed: " +
                (response->pszErrBuf ? response->pszErrBuf : "transport error");
        CPLHTTPDestroyResult(response);
        return false;
    }
    if (response->nDataLen <= 0 || response->pabyData == nullptr)
    {
        error = "empty response from " + mask_url_query(url);
        CPLHTTPDestroyResult(response);
        return false;
    }
    body.assign(reinterpret_cast<const char*>(response->pabyData),
                static_cast<std::size_t>(response->nDataLen));
    CPLHTTPDestroyResult(response);
    return true;
}

int http_status_from_gdal_result(int curl_status, const char* err_buf, bool has_content_range)
{
    if (err_buf != nullptr)
    {
        const char* marker = std::strstr(err_buf, "HTTP error code");
        if (marker != nullptr)
        {
            const char* p = marker + std::strlen("HTTP error code");
            while (*p == ' ' || *p == ':') ++p;
            const int code = std::atoi(p);
            if (code > 0) return code;
        }
    }
    if (curl_status != 0) return 0;
    return has_content_range ? 206 : 200;
}

namespace
{

struct probe_sink
{
    std::string data;
    std::size_t max_bytes = 0;
    bool        truncated = false;
};

// curl write callback: keep up to max_bytes, then stop the transfer (curl
// treats a short count as a write error, which ends the download).
size_t probe_write(void* buffer, size_t size, size_t count, void* arg)
{
    probe_sink* sink = static_cast<probe_sink*>(arg);
    const std::size_t n = size * count;
    const std::size_t room = sink->max_bytes > sink->data.size()
                           ? sink->max_bytes - sink->data.size() : 0;
    if (n > room)
    {
        sink->data.append(static_cast<const char*>(buffer), room);
        sink->truncated = true;
        return 0;
    }
    sink->data.append(static_cast<const char*>(buffer), n);
    return count;
}

} // namespace

lsdtt_http_probe_result http_probe(const std::string&                url,
                                   const lsdtt_http_request_options& o,
                                   std::int64_t                      range_bytes,
                                   std::size_t                       max_body_bytes)
{
    gdal_init();
    lsdtt_http_probe_result result;
    if (CPLHTTPEnabled() == 0)
    {
        result.transport_error = "this GDAL build cannot make HTTP requests";
        return result;
    }
    char** opts = nullptr;
    opts = CSLAddString(opts, ("TIMEOUT=" + std::to_string(o.timeout_seconds)).c_str());
    opts = CSLAddString(opts, ("MAX_RETRY=" + std::to_string(o.max_retry)).c_str());
    opts = CSLAddString(opts, "RETRY_DELAY=2");
    if (o.connect_timeout_seconds > 0)
        opts = CSLAddString(opts,
                            ("CONNECTTIMEOUT=" + std::to_string(o.connect_timeout_seconds)).c_str());
    if (!o.user_agent.empty())
        opts = CSLAddString(opts, ("USERAGENT=" + o.user_agent).c_str());
    if (range_bytes > 0)
        opts = CSLAddString(opts, ("HEADERS=Range: bytes=0-" +
                                   std::to_string(range_bytes - 1)).c_str());

    probe_sink sink;
    sink.max_bytes = std::max<std::size_t>(max_body_bytes, 1);
    CPLPushErrorHandler(CPLQuietErrorHandler);
    CPLHTTPResult* response = CPLHTTPFetchEx(url.c_str(), opts, nullptr, nullptr,
                                             probe_write, &sink);
    CPLPopErrorHandler();
    CSLDestroy(opts);

    result.body_head = sink.data;
    result.truncated = sink.truncated;
    if (response == nullptr)
    {
        result.transport_error = "no response from " + mask_url_query(url);
        return result;
    }
    bool has_content_range = false;
    for (char** h = response->papszHeaders; h != nullptr && *h != nullptr; ++h)
    {
        std::string header = *h;
        std::transform(header.begin(), header.end(), header.begin(),
                       [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
        if (header.rfind("content-range", 0) == 0) has_content_range = true;
    }
    if (response->pszContentType != nullptr) result.content_type = response->pszContentType;

    // Stopping the transfer at max_body_bytes is our doing, not a transport
    // failure: a reply was coming in.
    const int curl_status = sink.truncated ? 0 : response->nStatus;
    result.http_status = http_status_from_gdal_result(curl_status, response->pszErrBuf,
                                                      has_content_range);
    result.transport_ok = result.http_status != 0;
    if (!result.transport_ok)
    {
        result.transport_error = "request to " + mask_url_query(url) + " failed: " +
            (response->pszErrBuf ? response->pszErrBuf : "transport error");
    }
    CPLHTTPDestroyResult(response);
    return result;
}

// =============================================================================
// Link health
// =============================================================================

namespace
{

std::string lower_copy(std::string s)
{
    std::transform(s.begin(), s.end(), s.begin(),
                   [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
    return s;
}

bool is_space(char c)
{
    return c == ' ' || c == '\t' || c == '\r' || c == '\n';
}

// Index of the first character after a UTF-8 byte-order mark and whitespace.
std::size_t first_content(const std::string& s)
{
    std::size_t i = 0;
    if (s.compare(0, 3, "\xEF\xBB\xBF") == 0) i = 3;
    while (i < s.size() && is_space(s[i])) ++i;
    return i;
}

// An HTML page (captive portals, error pages, landing pages) rather than data.
bool looks_like_html(const std::string& body)
{
    const std::string head = lower_copy(body.substr(first_content(body), 1024));
    if (head.rfind("<!doctype html", 0) == 0 || head.rfind("<html", 0) == 0 ||
        head.rfind("<head", 0) == 0 || head.rfind("<body", 0) == 0)
        return true;
    // XHTML behind an XML declaration.
    return head.rfind("<?xml", 0) == 0 && head.find("<html") != std::string::npos;
}

// The <Code> of an object-store error document (S3 and GCS NoSuchKey,
// AccessDenied; Azure BlobNotFound); empty if the body is not one.
std::string storage_error_code(const std::string& body)
{
    const std::size_t start = first_content(body);
    if (start >= body.size() || body[start] != '<') return "";
    const std::string head = body.substr(start, 4096);
    const std::size_t err = head.find("<Error>");
    if (err == std::string::npos) return "";
    const std::size_t code = head.find("<Code>", err);
    if (code == std::string::npos) return "error";
    const std::size_t from = code + 6;
    const std::size_t to = head.find('<', from);
    return to == std::string::npos ? "error" : head.substr(from, to - from);
}

// Reads the JSON string starting at s[i] == '"'; leaves i after the closing
// quote. Simple escapes are unescaped; \uXXXX is kept as written.
std::string read_json_string(const std::string& s, std::size_t& i)
{
    std::string out;
    ++i;
    while (i < s.size() && s[i] != '"')
    {
        if (s[i] == '\\' && i + 1 < s.size())
        {
            const char e = s[i + 1];
            if (e == 'u') out += "\\u";
            else out += (e == 'n' ? '\n' : e == 't' ? '\t' : e);
            i += 2;
            continue;
        }
        out += s[i++];
    }
    if (i < s.size()) ++i;
    return out;
}

// The top-level "id" of a JSON object, read without a full parser so that a
// body cut off at max_body_bytes still works when the id comes first (STAC
// puts it near the top). Nested "id"s are ignored. False if there is none.
bool json_top_level_id(const std::string& s, std::string& id)
{
    std::size_t i = first_content(s);
    int  depth = 0;
    char last = 0;   // last structural character outside strings
    while (i < s.size())
    {
        const char c = s[i];
        if (c == '"')
        {
            const bool is_key = depth == 1 && (last == '{' || last == ',');
            const std::string key = read_json_string(s, i);
            last = '"';
            if (!is_key || key != "id") continue;
            while (i < s.size() && is_space(s[i])) ++i;
            if (i >= s.size() || s[i] != ':') continue;
            ++i;
            while (i < s.size() && is_space(s[i])) ++i;
            if (i >= s.size() || s[i] != '"') return false;   // non-string id
            id = read_json_string(s, i);
            return true;
        }
        if (c == '{' || c == '[') ++depth;
        else if (c == '}' || c == ']') --depth;
        if (!is_space(c)) last = c;
        if (depth <= 0 && (c == '}' || c == ']')) return false;
        ++i;
    }
    return false;
}

// True if `value` appears as a whole element value: ">value<", allowing
// whitespace inside the tags.
bool xml_has_element_value(const std::string& body, const std::string& value)
{
    if (value.empty()) return false;
    for (std::size_t at = body.find(value); at != std::string::npos;
         at = body.find(value, at + 1))
    {
        std::size_t before = at;
        while (before > 0 && is_space(body[before - 1])) --before;
        std::size_t after = at + value.size();
        while (after < body.size() && is_space(body[after])) ++after;
        if (before > 0 && body[before - 1] == '>' && after < body.size() && body[after] == '<')
            return true;
    }
    return false;
}

// Empty if the body starts with the magic number named by `magic` ("tiff" or
// "png"); else why not.
std::string magic_problem(const std::string& body, const std::string& magic)
{
    if (magic == "tiff")
    {
        const bool ok = body.compare(0, 4, std::string("II*\0", 4)) == 0 ||
                        body.compare(0, 4, std::string("MM\0*", 4)) == 0 ||
                        body.compare(0, 4, std::string("II+\0", 4)) == 0 ||
                        body.compare(0, 4, std::string("MM\0+", 4)) == 0;
        return ok ? "" : "not a TIFF";
    }
    if (magic == "png")
        return body.compare(0, 8, "\x89PNG\r\n\x1A\n") == 0 ? "" : "not a PNG";
    return "unknown magic '" + magic + "' in the probe";
}

bool is_not_judged_status(int status)
{
    return status == 401 || status == 403 || status == 407 || status == 429;
}

} // namespace

std::string link_probe_kind_name(lsdtt_link_probe_kind kind)
{
    switch (kind)
    {
        case lsdtt_link_probe_kind::json_id:          return "json_id";
        case lsdtt_link_probe_kind::xml_capabilities: return "xml_capabilities";
        case lsdtt_link_probe_kind::range_bytes:      return "range_bytes";
        case lsdtt_link_probe_kind::sentinel_object:  return "sentinel_object";
    }
    return "unknown";
}

std::string link_outcome_name(lsdtt_link_outcome outcome)
{
    switch (outcome)
    {
        case lsdtt_link_outcome::fine:       return "fine";
        case lsdtt_link_outcome::stale:      return "stale";
        case lsdtt_link_outcome::offline:    return "offline";
        case lsdtt_link_outcome::not_judged: return "not_judged";
    }
    return "unknown";
}

std::string link_probe_body_problem(const lsdtt_link_probe_spec&   spec,
                                    const lsdtt_http_probe_result& reply)
{
    if (!reply.transport_ok) return "no reply";
    if (reply.http_status != 200 && reply.http_status != 206)
        return "HTTP " + std::to_string(reply.http_status);
    const std::string& body = reply.body_head;
    if (body.empty()) return "empty body";
    if (looks_like_html(body)) return "HTML body";
    const std::string store = storage_error_code(body);
    if (!store.empty()) return "storage error " + store;

    switch (spec.kind)
    {
        case lsdtt_link_probe_kind::json_id:
        {
            const std::size_t start = first_content(body);
            if (start >= body.size() || body[start] != '{') return "body is not a JSON object";
            std::string id;
            if (!json_top_level_id(body, id))
                return reply.truncated ? "no JSON id in the first " +
                                         std::to_string(body.size()) + " bytes"
                                       : "JSON has no id";
            if (id != spec.expected) return "JSON id is '" + id + "', expected '" + spec.expected + "'";
            return "";
        }
        case lsdtt_link_probe_kind::xml_capabilities:
        {
            if (body.find("ExceptionReport") != std::string::npos) return "OGC exception report";
            if (body.find("Capabilities") == std::string::npos) return "not a capabilities document";
            if (!xml_has_element_value(body, spec.expected))
                return "capabilities lack coverage '" + spec.expected + "'" +
                       (reply.truncated ? " in the first " + std::to_string(body.size()) + " bytes"
                                        : std::string());
            return "";
        }
        case lsdtt_link_probe_kind::range_bytes:
            return magic_problem(body, spec.expected);
        case lsdtt_link_probe_kind::sentinel_object:
            if (spec.expected.empty()) return "";
            if (spec.expected == "tiff" || spec.expected == "png")
                return magic_problem(body, spec.expected);
            return body.find(spec.expected) == std::string::npos
                 ? "body lacks '" + spec.expected + "'" : "";
    }
    return "unknown probe kind";
}

bool link_probe_body_valid(const lsdtt_link_probe_spec&   spec,
                           const lsdtt_http_probe_result& reply)
{
    return link_probe_body_problem(spec, reply).empty();
}

std::string link_url_host(const std::string& url)
{
    std::size_t start = url.find("://");
    start = start == std::string::npos ? 0 : start + 3;
    std::size_t end = url.find_first_of("/?#", start);
    if (end == std::string::npos) end = url.size();
    std::string authority = url.substr(start, end - start);
    const std::size_t at = authority.rfind('@');
    if (at != std::string::npos) authority = authority.substr(at + 1);
    const std::size_t colon = authority.find(':');
    if (colon != std::string::npos) authority = authority.substr(0, colon);
    return lower_copy(authority);
}

lsdtt_link_diagnosis classify_link_probe(const lsdtt_link_probe_spec&                   provider,
                                         const lsdtt_http_probe_result&                 reply,
                                         const lsdtt_http_probe_result*                 retry,
                                         const std::vector<lsdtt_link_reference_reply>& references)
{
    lsdtt_link_diagnosis d;
    d.tested_url = provider.url;

    // A 5xx is retried once; the retry decides.
    const bool first_5xx = reply.transport_ok && reply.http_status >= 500 && reply.http_status < 600;
    const lsdtt_http_probe_result& last = (first_5xx && retry != nullptr) ? *retry : reply;

    d.http_status = last.transport_ok ? last.http_status : 0;
    if (!last.transport_ok) d.transport_error = last.transport_error;

    const std::string problem = link_probe_body_problem(provider, last);
    if (problem.empty())
    {
        d.outcome = lsdtt_link_outcome::fine;
        d.reason = "HTTP " + std::to_string(last.http_status);
        return d;
    }
    if (last.transport_ok && is_not_judged_status(last.http_status))
    {
        d.outcome = lsdtt_link_outcome::not_judged;
        d.reason = "HTTP " + std::to_string(last.http_status);
        return d;
    }

    if (!last.transport_ok)
        d.reason = "no reply" + (last.transport_error.empty() ? std::string()
                                                             : ": " + last.transport_error);
    else if (last.http_status == 200 || last.http_status == 206)
        d.reason = "HTTP " + std::to_string(last.http_status) + " but " + problem;
    else
        d.reason = problem;   // "HTTP <n>"
    d.provider_maybe_down = last.transport_ok && last.http_status >= 500 && last.http_status < 600;

    const std::string provider_host = link_url_host(provider.url);
    for (const lsdtt_link_reference_reply& ref : references)
    {
        const std::string host = link_url_host(ref.spec.url);
        if (host == provider_host) continue;
        if (link_probe_body_valid(ref.spec, ref.reply))
        {
            d.reference_host_answered = host;
            break;
        }
    }
    d.outcome = d.reference_host_answered.empty() ? lsdtt_link_outcome::offline
                                                  : lsdtt_link_outcome::stale;
    return d;
}

std::vector<lsdtt_link_probe_spec> link_reference_hosts()
{
    std::vector<lsdtt_link_probe_spec> refs(3);
    refs[0].url = "https://storage.googleapis.com/climate-and-sustainability/"
                  "gem-15_v1.1.0/stac/catalog.json";
    refs[0].kind = lsdtt_link_probe_kind::json_id;
    refs[0].expected = "gem-15-catalog";

    refs[1].url = "https://copernicus-dem-30m.s3.amazonaws.com/"
                  "Copernicus_DSM_COG_10_N46_00_E010_00_DEM/"
                  "Copernicus_DSM_COG_10_N46_00_E010_00_DEM.tif";
    refs[1].kind = lsdtt_link_probe_kind::range_bytes;
    refs[1].expected = "tiff";
    refs[1].range_bytes = 4096;

    refs[2].url = "https://planetarycomputer.microsoft.com/api/stac/v1/";
    refs[2].kind = lsdtt_link_probe_kind::json_id;
    refs[2].expected = "microsoft-pc";
    return refs;
}

lsdtt_http_request_options link_probe_request_options()
{
    lsdtt_http_request_options o;
    o.connect_timeout_seconds = 5;
    o.timeout_seconds = 15;
    o.max_retry = 0;
    return o;   // user_agent empty: GDAL's default
}

lsdtt_link_diagnosis diagnose_link(const lsdtt_link_probe_spec&              provider,
                                   const std::vector<lsdtt_link_probe_spec>& references,
                                   const lsdtt_link_prober&                  prober)
{
    const bool real = !prober;
    const lsdtt_link_prober probe = real
        ? lsdtt_link_prober([](const std::string& url, const lsdtt_http_request_options& opts,
                               std::int64_t range, std::size_t max_body) {
              return http_probe(url, opts, range, max_body);
          })
        : prober;
    const lsdtt_http_request_options opts = link_probe_request_options();

    try
    {
        const lsdtt_http_probe_result first =
            probe(provider.url, opts, provider.range_bytes, provider.max_body_bytes);
        lsdtt_http_probe_result second;
        const lsdtt_http_probe_result* retry = nullptr;
        if (first.transport_ok && first.http_status >= 500 && first.http_status < 600)
        {
            if (real) CPLSleep(2.0);
            second = probe(provider.url, opts, provider.range_bytes, provider.max_body_bytes);
            retry = &second;
        }

        // Classify without references first: fine and not_judged need none.
        lsdtt_link_diagnosis d = classify_link_probe(provider, first, retry, {});
        if (d.outcome == lsdtt_link_outcome::fine || d.outcome == lsdtt_link_outcome::not_judged)
            return d;

        const std::string provider_host = link_url_host(provider.url);
        std::vector<lsdtt_link_reference_reply> replies;
        for (const lsdtt_link_probe_spec& ref : references)
        {
            if (link_url_host(ref.url) == provider_host) continue;
            replies.push_back({ref, probe(ref.url, opts, ref.range_bytes, ref.max_body_bytes)});
            if (link_probe_body_valid(ref, replies.back().reply)) break;
        }
        return classify_link_probe(provider, first, retry, replies);
    }
    catch (const std::exception& e)
    {
        lsdtt_link_diagnosis d;
        d.tested_url = provider.url;
        d.reason = std::string("probe failed: ") + e.what();
        return d;   // offline: nothing could be judged
    }
}

lsdtt_link_diagnosis diagnose_link(const lsdtt_link_probe_spec& provider,
                                   const lsdtt_link_prober&     prober)
{
    return diagnose_link(provider, link_reference_hosts(), prober);
}

// -----------------------------------------------------------------------------
// Shared wording and checks
// -----------------------------------------------------------------------------
std::string link_failure_text(const lsdtt_link_product&       product,
                              const lsdtt_link_diagnosis&     diagnosis,
                              const std::vector<std::string>& extra_lines)
{
    std::ostringstream m;
    if (diagnosis.outcome == lsdtt_link_outcome::stale)
    {
        std::string response = diagnosis.reason;
        if (response.empty())
        {
            if (diagnosis.http_status > 0)
                response = "HTTP " + std::to_string(diagnosis.http_status);
            else if (!diagnosis.transport_error.empty())
                response = "no reply: " + diagnosis.transport_error;
        }
        if (diagnosis.provider_maybe_down ||
            (diagnosis.http_status >= 500 && diagnosis.http_status < 600))
            response += " (the provider may be temporarily down)";
        m << "the download link for this data product does not appear to be working, "
             "please check with the provider.\n"
          << "  You were trying to download: " << product.title
          << (product.name.empty() ? "" : " (" + product.name + ")") << ",\n"
          << "    " << (product.detail.empty() ? "" : product.detail + ", ")
          << "from " << product.provider << "\n"
          << "  Link tested: " << mask_url_query(diagnosis.tested_url);
        if (!response.empty()) m << "\n  Response: " << response;
        if (!diagnosis.reference_host_answered.empty())
            m << "\n  Other hosts answered, so your connection works; a firewall or proxy "
                 "blocking " << link_url_host(diagnosis.tested_url) << " would look the same.";
    }
    else if (diagnosis.outcome == lsdtt_link_outcome::offline)
    {
        m << "could not reach " << link_url_host(diagnosis.tested_url) << " for "
          << product.title << ": no network connection, or a firewall or proxy is "
             "blocking it (no other host answered either)";
    }
    else
        return "";
    for (const std::string& line : extra_lines) m << "\n  " << line;
    return m.str();
}

int print_link_check(const std::vector<lsdtt_link_check_entry>& entries, std::ostream& out,
                     const lsdtt_link_prober& prober)
{
    out << "--- Source link check ---\n"
        << "source | probe URL | outcome | HTTP status | ms\n";
    int n_not_fine = 0;
    for (const lsdtt_link_check_entry& e : entries)
    {
        const auto start = std::chrono::steady_clock::now();
        const lsdtt_link_diagnosis d = diagnose_link(e.spec, prober);
        const auto ms = std::chrono::duration_cast<std::chrono::milliseconds>(
                            std::chrono::steady_clock::now() - start).count();
        const bool fine = d.outcome == lsdtt_link_outcome::fine;
        if (!fine) ++n_not_fine;
        out << e.name << " | " << mask_url_query(e.spec.url) << " | "
            << link_outcome_name(d.outcome) << " | " << d.http_status << " | " << ms << "\n";
        if (!fine)
            out << "    " << e.name << ": " << d.reason
                << (d.reference_host_answered.empty()
                        ? std::string()
                        : "; " + d.reference_host_answered + " answered") << "\n";
    }
    out << "\n" << entries.size() - n_not_fine << " of " << entries.size()
        << " source link(s) fine\n";
    return n_not_fine;
}

} // namespace lsdtt
