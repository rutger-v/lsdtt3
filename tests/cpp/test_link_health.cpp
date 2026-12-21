// test_link_health.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
//
// -----------------------------------------------------------------------------
// Tests for the link-health classifier in lsdtt_http_fetch: is a download link
// stale, or is the user offline?
//
// Everything runs offline:
//   - the body checks and the outcome truth table use canned probe replies,
//     fed through diagnose_link's injectable prober, which also counts calls
//     (not_judged must consult no reference, references stop at the first
//     valid body, a reference on the provider's host is never probed);
//   - a small HTTP server on 127.0.0.1 (a forked child; not on Windows) gives
//     real GDAL replies, pinning http_request_body's behaviour that its
//     callers depend on (a 404 WITH a body is returned as success) and
//     http_probe's status decoding.
//
// Usage: lsdtt-test-link-health
// Prints one PASS/FAIL line per check and a final "RESULT: PASS|FAIL".
// -----------------------------------------------------------------------------

#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <vector>

#ifndef _WIN32
#  include <arpa/inet.h>
#  include <csignal>
#  include <netinet/in.h>
#  include <sys/socket.h>
#  include <sys/wait.h>
#  include <unistd.h>
#endif

#include "lsdtt_http_fetch.hpp"
#include "lsdtt_macrostrat_fetch.hpp"
#include "lsdtt_octopus_fetch.hpp"
#include "lsdtt_river_line_fetch.hpp"

#include <filesystem>
#include <gdal_priv.h>

namespace
{

int g_n_checks = 0;
int g_n_failed = 0;

void check(const std::string& name, bool ok, const std::string& detail = "")
{
    ++g_n_checks;
    if (!ok) ++g_n_failed;
    std::cout << (ok ? "PASS" : "FAIL") << "  " << name;
    if (!ok && !detail.empty()) std::cout << "   [" << detail << "]";
    std::cout << "\n";
}

using lsdtt::lsdtt_http_probe_result;
using lsdtt::lsdtt_link_outcome;
using lsdtt::lsdtt_link_probe_kind;
using lsdtt::lsdtt_link_probe_spec;

lsdtt_http_probe_result reply(int status, const std::string& body)
{
    lsdtt_http_probe_result r;
    r.transport_ok = true;
    r.http_status = status;
    r.body_head = body;
    return r;
}

lsdtt_http_probe_result no_reply(const std::string& error)
{
    lsdtt_http_probe_result r;
    r.transport_error = error;
    return r;
}

lsdtt_link_probe_spec spec(const std::string& url, lsdtt_link_probe_kind kind,
                           const std::string& expected, std::int64_t range = 0)
{
    lsdtt_link_probe_spec s;
    s.url = url;
    s.kind = kind;
    s.expected = expected;
    s.range_bytes = range;
    return s;
}

// Canned bodies, shaped like the live replies (2026-12-05).
const std::string k_stac_json =
    "{\"id\":\"cop-dem-glo-30\",\"type\":\"Collection\",\"links\":[{\"rel\":\"items\","
    "\"href\":\"https://example.org/x\"}],\"extent\":{}}";
const std::string k_html =
    "<!DOCTYPE html>\n<html><head><title>Sign in to the network</title></head>"
    "<body>Wi-Fi</body></html>";
const std::string k_nosuchkey =
    "<?xml version='1.0' encoding='UTF-8'?><Error><Code>NoSuchKey</Code>"
    "<Message>The specified key does not exist.</Message></Error>";
const std::string k_caps_wcs2 =
    "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n<wcs:Capabilities xmlns:wcs=\"x\">"
    "<wcs:Contents><wcs:CoverageSummary>\n  <wcs:CoverageId>dtm_05m</wcs:CoverageId>\n"
    "</wcs:CoverageSummary></wcs:Contents></wcs:Capabilities>";
const std::string k_caps_wcs1 =
    "<?xml version=\"1.0\"?><WCS_Capabilities><ContentMetadata><CoverageOfferingBrief>"
    "<name>nhm_dtm_topo_25833</name></CoverageOfferingBrief></ContentMetadata></WCS_Capabilities>";
const std::string k_ows_exception =
    "<?xml version=\"1.0\"?><ows:ExceptionReport><ows:Exception exceptionCode=\"x\">"
    "<ows:ExceptionText>Capabilities unavailable</ows:ExceptionText></ows:Exception>"
    "</ows:ExceptionReport>";
const std::string k_tiff_head = std::string("II*\0\x08\0\0\0", 8) + std::string(100, 'x');
const std::string k_png_head = std::string("\x89PNG\r\n\x1A\n", 8) + std::string(100, 'x');


// =============================================================================
// Body checks (link_probe_body_valid / link_probe_body_problem)
// =============================================================================
void test_body_checks()
{
    using K = lsdtt_link_probe_kind;
    namespace L = lsdtt;
    const auto json = spec("https://h/c", K::json_id, "cop-dem-glo-30");
    check("body: STAC JSON with the expected id", L::link_probe_body_valid(json, reply(200, k_stac_json)));
    check("body: leading BOM and whitespace accepted",
          L::link_probe_body_valid(json, reply(200, "\xEF\xBB\xBF \n" + k_stac_json)));
    check("body: JSON with another id rejected",
          L::link_probe_body_problem(spec("https://h/c", K::json_id, "3dep-seamless"),
                                     reply(200, k_stac_json)) ==
          "JSON id is 'cop-dem-glo-30', expected '3dep-seamless'");
    check("body: a nested id does not count",
          !L::link_probe_body_valid(spec("https://h/c", K::json_id, "inner"),
                                    reply(200, "{\"links\":[{\"id\":\"inner\"}],\"x\":{\"id\":\"inner\"}}")));
    check("body: a nested id before the top-level one is skipped",
          L::link_probe_body_valid(spec("https://h/c", K::json_id, "outer"),
                                   reply(200, "{\"a\":{\"id\":\"inner\"},\"id\":\"outer\"}")));
    check("body: a string VALUE \"id\" is not a key",
          !L::link_probe_body_valid(spec("https://h/c", K::json_id, "x"),
                                    reply(200, "{\"rel\":\"id\",\"k\":\"x\"}")));
    check("body: JSON array is not an object",
          L::link_probe_body_problem(json, reply(200, "[1,2]")) == "body is not a JSON object");
    check("body: JSON without an id",
          L::link_probe_body_problem(json, reply(200, "{\"type\":\"Collection\"}")) == "JSON has no id");
    check("body: HTML rejected for JSON",
          L::link_probe_body_problem(json, reply(200, k_html)) == "HTML body");
    check("body: lower-case <html> rejected",
          L::link_probe_body_problem(json, reply(200, "  <html><body>x</body></html>")) == "HTML body");
    check("body: S3/GCS NoSuchKey rejected",
          L::link_probe_body_problem(json, reply(200, k_nosuchkey)) == "storage error NoSuchKey");
    check("body: empty 200 rejected", L::link_probe_body_problem(json, reply(200, "")) == "empty body");
    check("body: 404 with a valid-looking body rejected",
          L::link_probe_body_problem(json, reply(404, k_stac_json)) == "HTTP 404");
    check("body: no reply rejected", L::link_probe_body_problem(json, no_reply("x")) == "no reply");

    const auto caps = spec("https://h/wcs?SERVICE=WCS&REQUEST=GetCapabilities", K::xml_capabilities, "dtm_05m");
    check("body: WCS 2.0 capabilities listing the coverage",
          L::link_probe_body_valid(caps, reply(200, k_caps_wcs2)));
    check("body: WCS 1.0 capabilities listing the coverage as <name>",
          L::link_probe_body_valid(spec("https://h/w", K::xml_capabilities, "nhm_dtm_topo_25833"),
                                   reply(200, k_caps_wcs1)));
    check("body: capabilities lacking the coverage rejected",
          L::link_probe_body_problem(spec("https://h/w", K::xml_capabilities, "dsm_05m"),
                                     reply(200, k_caps_wcs2)) == "capabilities lack coverage 'dsm_05m'");
    check("body: a coverage id that is only a prefix does not match",
          !L::link_probe_body_valid(spec("https://h/w", K::xml_capabilities, "dtm_05"),
                                    reply(200, k_caps_wcs2)));
    check("body: OGC exception report rejected",
          L::link_probe_body_problem(caps, reply(200, k_ows_exception)) == "OGC exception report");
    check("body: XML that is not capabilities rejected",
          L::link_probe_body_problem(caps, reply(200, "<?xml version=\"1.0\"?><a>dtm_05m</a>")) ==
          "not a capabilities document");
    check("body: HTML capabilities rejected",
          L::link_probe_body_problem(caps, reply(200, k_html)) == "HTML body");

    const auto tif = spec("https://h/t.tif", K::range_bytes, "tiff", 16384);
    check("body: 206 TIFF head", L::link_probe_body_valid(tif, reply(206, k_tiff_head)));
    check("body: 200 TIFF head (server ignored Range)", L::link_probe_body_valid(tif, reply(200, k_tiff_head)));
    check("body: big-endian and BigTIFF magic",
          L::link_probe_body_valid(tif, reply(206, std::string("MM\0*", 4))) &&
          L::link_probe_body_valid(tif, reply(206, std::string("II+\0", 4))));
    check("body: 206 with the wrong magic rejected",
          L::link_probe_body_problem(tif, reply(206, k_png_head)) == "not a TIFF");
    check("body: PNG magic",
          L::link_probe_body_valid(spec("https://h/1.png", K::range_bytes, "png"), reply(200, k_png_head)));
    check("body: PNG probe given a TIFF rejected",
          L::link_probe_body_problem(spec("https://h/1.png", K::range_bytes, "png"), reply(200, k_tiff_head)) ==
          "not a PNG");

    const auto sentinel = spec("https://h/s.json", K::sentinel_object, "");
    check("body: sentinel, any non-HTML body",
          L::link_probe_body_valid(sentinel, reply(206, "{\"type\": \"Collection\"")));
    check("body: sentinel, HTML rejected", !L::link_probe_body_valid(sentinel, reply(200, k_html)));
    check("body: sentinel, NoSuchKey rejected", !L::link_probe_body_valid(sentinel, reply(200, k_nosuchkey)));
    check("body: sentinel with a literal",
          L::link_probe_body_valid(spec("https://h/api.json", K::sentinel_object, "\"/globaldem\""),
                                   reply(200, "{ \"paths\" : { \"/globaldem\" : {} } }")) &&
          !L::link_probe_body_valid(spec("https://h/api.json", K::sentinel_object, "\"/globaldem\""),
                                    reply(200, "{ \"paths\" : { \"/other\" : {} } }")));
    check("body: sentinel with tiff magic",
          L::link_probe_body_valid(spec("https://h/s.tif", K::sentinel_object, "tiff"), reply(206, k_tiff_head)) &&
          !L::link_probe_body_valid(spec("https://h/s.tif", K::sentinel_object, "tiff"), reply(206, "abcd")));
}


// =============================================================================
// Outcome truth table through diagnose_link, with a counting prober
// =============================================================================

// Replies by URL; each URL's replies are used in turn (the last repeats).
// Unlisted URLs get a transport failure.
struct canned_prober
{
    std::map<std::string, std::vector<lsdtt_http_probe_result>> replies;
    std::map<std::string, int> calls;
    std::vector<std::int64_t> ranges;

    lsdtt::lsdtt_link_prober fn()
    {
        return [this](const std::string& url, const lsdtt::lsdtt_http_request_options&,
                      std::int64_t range, std::size_t) {
            const int n = calls[url]++;
            ranges.push_back(range);
            const auto it = replies.find(url);
            if (it == replies.end() || it->second.empty())
                return no_reply("Could not resolve host");
            const auto& v = it->second;
            return v[std::min<std::size_t>(static_cast<std::size_t>(n), v.size() - 1)];
        };
    }
    int total() const
    {
        int t = 0;
        for (const auto& c : calls) t += c.second;
        return t;
    }
    int count(const std::string& url) const
    {
        const auto it = calls.find(url);
        return it == calls.end() ? 0 : it->second;
    }
};

const std::string k_provider = "https://provider.example.org/stac/collections/cop-dem-glo-30";
const std::string k_ref_a = "https://ref-a.example.com/catalog.json";
const std::string k_ref_b = "https://ref-b.example.net/tile.tif";
const std::string k_ref_c = "https://ref-c.example.edu/";

std::vector<lsdtt_link_probe_spec> test_refs()
{
    return {spec(k_ref_a, lsdtt_link_probe_kind::json_id, "ref-a-catalog"),
            spec(k_ref_b, lsdtt_link_probe_kind::range_bytes, "tiff", 4096),
            spec(k_ref_c, lsdtt_link_probe_kind::json_id, "ref-c-root")};
}

void refs_valid(canned_prober& p)
{
    p.replies[k_ref_a] = {reply(200, "{\"id\":\"ref-a-catalog\"}")};
    p.replies[k_ref_b] = {reply(206, k_tiff_head)};
    p.replies[k_ref_c] = {reply(200, "{\"id\":\"ref-c-root\"}")};
}

void refs_failing(canned_prober& p)
{
    p.replies.erase(k_ref_a);
    p.replies.erase(k_ref_b);
    p.replies.erase(k_ref_c);   // transport failures
}

lsdtt::lsdtt_link_diagnosis run(canned_prober& p, const std::string& body_expected = "cop-dem-glo-30",
                                lsdtt_link_probe_kind kind = lsdtt_link_probe_kind::json_id)
{
    return lsdtt::diagnose_link(spec(k_provider, kind, body_expected), test_refs(), p.fn());
}

std::string describe(const lsdtt::lsdtt_link_diagnosis& d)
{
    return lsdtt::link_outcome_name(d.outcome) + " status=" + std::to_string(d.http_status) +
           " reason='" + d.reason + "' ref='" + d.reference_host_answered + "'";
}

void test_truth_table()
{
    using O = lsdtt_link_outcome;

    {
        canned_prober p;
        p.replies[k_provider] = {reply(200, k_stac_json)};
        refs_valid(p);
        const auto d = run(p);
        check("truth: valid body is fine, one request in all",
              d.outcome == O::fine && d.http_status == 200 && p.total() == 1, describe(d));
    }
    for (int status : {404, 410, 400})
    {
        canned_prober p;
        p.replies[k_provider] = {reply(status, "{\"message\":\"gone\"}")};
        refs_valid(p);
        const auto d = run(p);
        check("truth: HTTP " + std::to_string(status) + " with a valid reference is stale, not retried",
              d.outcome == O::stale && d.http_status == status &&
              d.reason == "HTTP " + std::to_string(status) && !d.provider_maybe_down &&
              p.count(k_provider) == 1 && d.reference_host_answered == "ref-a.example.com" &&
              d.tested_url == k_provider,
              describe(d));
    }
    {
        canned_prober p;
        p.replies[k_provider] = {reply(500, "oops"), reply(500, "oops")};
        refs_valid(p);
        const auto d = run(p);
        check("truth: 500 then 500 is stale, provider_maybe_down, provider probed twice",
              d.outcome == O::stale && d.http_status == 500 && d.provider_maybe_down &&
              p.count(k_provider) == 2,
              describe(d) + " provider calls " + std::to_string(p.count(k_provider)));
    }
    {
        canned_prober p;
        p.replies[k_provider] = {reply(503, ""), reply(200, k_stac_json)};
        refs_valid(p);
        const auto d = run(p);
        check("truth: 503 then a valid 200 is fine, no reference probed",
              d.outcome == O::fine && d.http_status == 200 && !d.provider_maybe_down &&
              p.count(k_provider) == 2 && p.total() == 2,
              describe(d));
    }
    {
        canned_prober p;
        p.replies[k_provider] = {reply(502, ""), reply(502, "")};
        refs_failing(p);
        const auto d = run(p);
        check("truth: a persisting 5xx with no valid reference is offline, provider_maybe_down",
              d.outcome == O::offline && d.provider_maybe_down && d.reference_host_answered.empty(),
              describe(d));
    }
    for (int status : {401, 403, 407, 429})
    {
        canned_prober p;
        p.replies[k_provider] = {reply(status, "denied")};
        refs_valid(p);
        const auto d = run(p);
        check("truth: HTTP " + std::to_string(status) + " is not_judged, ZERO reference probes",
              d.outcome == O::not_judged && d.http_status == status && p.total() == 1 &&
              p.count(k_ref_a) + p.count(k_ref_b) + p.count(k_ref_c) == 0,
              describe(d) + " calls " + std::to_string(p.total()));
    }
    struct bad_body { const char* name; int status; std::string body; std::string expected;
                      lsdtt_link_probe_kind kind; const char* reason; };
    const bad_body bad[] = {
        {"200 HTML", 200, k_html, "cop-dem-glo-30", lsdtt_link_probe_kind::json_id,
         "HTTP 200 but HTML body"},
        {"200 NoSuchKey XML", 200, k_nosuchkey, "cop-dem-glo-30", lsdtt_link_probe_kind::json_id,
         "HTTP 200 but storage error NoSuchKey"},
        {"200 JSON with the wrong id", 200, k_stac_json, "renamed-collection",
         lsdtt_link_probe_kind::json_id,
         "HTTP 200 but JSON id is 'cop-dem-glo-30', expected 'renamed-collection'"},
        {"200 capabilities lacking the coverage", 200, k_caps_wcs2, "dtm_5m_v2",
         lsdtt_link_probe_kind::xml_capabilities, "HTTP 200 but capabilities lack coverage 'dtm_5m_v2'"},
        {"206 with the wrong magic", 206, k_png_head, "tiff", lsdtt_link_probe_kind::range_bytes,
         "HTTP 206 but not a TIFF"},
    };
    for (const bad_body& b : bad)
    {
        canned_prober p;
        p.replies[k_provider] = {reply(b.status, b.body)};
        refs_valid(p);
        const auto d = run(p, b.expected, b.kind);
        check(std::string("truth: ") + b.name + " with a valid reference is stale",
              d.outcome == O::stale && d.http_status == b.status && d.reason == b.reason &&
              p.count(k_provider) == 1,
              describe(d));
    }
    {
        canned_prober p;   // provider unlisted: transport failure
        refs_valid(p);
        const auto d = run(p);
        check("truth: DNS failure on the provider only is stale",
              d.outcome == O::stale && d.http_status == 0 && !d.transport_error.empty() &&
              d.reason.rfind("no reply", 0) == 0,
              describe(d));
    }
    {
        canned_prober p;
        refs_failing(p);
        const auto d = run(p);
        check("truth: DNS failure everywhere is offline, every reference tried",
              d.outcome == O::offline && d.http_status == 0 && p.total() == 4, describe(d));
    }
    {
        canned_prober p;   // a captive portal: every host answers 200 HTML
        for (const std::string& u : {k_provider, k_ref_a, k_ref_b, k_ref_c})
            p.replies[u] = {reply(200, k_html)};
        const auto d = run(p);
        check("truth: captive portal (all 200 HTML) is offline, not stale",
              d.outcome == O::offline && d.reason == "HTTP 200 but HTML body" &&
              d.reference_host_answered.empty() && p.total() == 4,
              describe(d));
    }
    {
        canned_prober p;
        p.replies[k_provider] = {reply(404, "")};
        refs_valid(p);
        const auto d = run(p);
        check("truth: reference probing stops at the first valid body",
              d.outcome == O::stale && p.count(k_ref_a) == 1 && p.count(k_ref_b) == 0 &&
              p.count(k_ref_c) == 0,
              describe(d));
    }
    {
        canned_prober p;
        p.replies[k_provider] = {reply(404, "")};
        refs_valid(p);
        p.replies[k_ref_a] = {reply(200, k_html)};   // first reference behind a portal
        const auto d = run(p);
        check("truth: an invalid reference is passed over for the next valid one",
              d.outcome == O::stale && d.reference_host_answered == "ref-b.example.net" &&
              p.count(k_ref_a) == 1 && p.count(k_ref_b) == 1 && p.count(k_ref_c) == 0 &&
              p.ranges.size() == 3 && p.ranges[2] == 4096,
              describe(d));
    }
    {
        // The provider shares ref-a's host: that reference is never probed.
        canned_prober p;
        const std::string provider = "https://REF-A.example.com:443/other/collection.json";
        p.replies[provider] = {reply(404, "")};
        refs_valid(p);
        const auto d = lsdtt::diagnose_link(spec(provider, lsdtt_link_probe_kind::json_id, "x"),
                                            test_refs(), p.fn());
        check("truth: a reference on the provider's own host is skipped",
              d.outcome == O::stale && p.count(k_ref_a) == 0 && p.count(k_ref_b) == 1 &&
              d.reference_host_answered == "ref-b.example.net",
              describe(d));
    }
    {
        // The pure classifier also skips a same-host reference handed to it.
        const auto prov = spec(k_provider, lsdtt_link_probe_kind::json_id, "cop-dem-glo-30");
        const std::vector<lsdtt::lsdtt_link_reference_reply> same_host = {
            {spec("https://provider.example.org/root", lsdtt_link_probe_kind::json_id, "root"),
             reply(200, "{\"id\":\"root\"}")}};
        const auto d = lsdtt::classify_link_probe(prov, reply(404, ""), nullptr, same_host);
        check("classify: a same-host reference does not make the link stale",
              d.outcome == O::offline, describe(d));
        const auto r = reply(200, k_stac_json);
        const auto d2 = lsdtt::classify_link_probe(prov, reply(404, ""), &r, {});
        check("classify: a retry is ignored after a non-5xx reply",
              d2.outcome == O::offline && d2.http_status == 404, describe(d2));
    }
}


// =============================================================================
// Probe options, reference hosts, host parsing
// =============================================================================
void test_options_and_references()
{
    const auto o = lsdtt::link_probe_request_options();
    check("options: 5 s connect, 15 s total, no retry, GDAL's user agent",
          o.connect_timeout_seconds == 5 && o.timeout_seconds == 15 && o.max_retry == 0 &&
          o.user_agent.empty());

    const auto refs = lsdtt::link_reference_hosts();
    std::set<std::string> hosts;
    bool keyless = true, checked = true;
    for (const auto& r : refs)
    {
        hosts.insert(lsdtt::link_url_host(r.url));
        if (r.url.find('?') != std::string::npos || r.url.rfind("https://", 0) != 0) keyless = false;
        if (r.expected.empty()) checked = false;
    }
    check("references: three, on three different hosts", refs.size() == 3 && hosts.size() == 3);
    check("references: https, no query string", keyless);
    check("references: each has a body check", checked);
    check("references: binary reference uses a small range",
          refs.size() == 3 && refs[1].kind == lsdtt_link_probe_kind::range_bytes &&
          refs[1].range_bytes > 0 && refs[1].range_bytes <= 16384);

    check("host: plain", lsdtt::link_url_host("https://Example.ORG/a/b?c=d") == "example.org");
    check("host: user and port stripped",
          lsdtt::link_url_host("https://user:pw@host.example:8443/x") == "host.example");
    check("host: no path", lsdtt::link_url_host("http://127.0.0.1:8080") == "127.0.0.1");

    check("names: kinds and outcomes",
          lsdtt::link_probe_kind_name(lsdtt_link_probe_kind::xml_capabilities) == "xml_capabilities" &&
          lsdtt::link_outcome_name(lsdtt_link_outcome::not_judged) == "not_judged");
}


#ifndef _WIN32
// =============================================================================
// Real GDAL replies from a loopback HTTP server
// =============================================================================

// Serves canned replies until killed. Runs in a forked child, so it uses only
// plain system calls.
[[noreturn]] void serve(int listen_fd)
{
    std::signal(SIGPIPE, SIG_IGN);   // a client hanging up must not kill the server
    const std::string tiff = std::string("II*\0\x08\0\0\0", 8) + std::string(8184, 't');
    for (;;)
    {
        const int c = accept(listen_fd, nullptr, nullptr);
        if (c < 0) continue;
        std::string req;
        char buf[2048];
        while (req.find("\r\n\r\n") == std::string::npos)
        {
            const ssize_t n = recv(c, buf, sizeof(buf), 0);
            if (n <= 0) break;
            req.append(buf, static_cast<std::size_t>(n));
        }
        const std::size_t sp1 = req.find(' ');
        const std::size_t sp2 = req.find(' ', sp1 + 1);
        const std::string path = sp1 == std::string::npos ? "" : req.substr(sp1 + 1, sp2 - sp1 - 1);
        const bool ranged = req.find("\nRange: bytes=0-") != std::string::npos ||
                            req.find("\nrange: bytes=0-") != std::string::npos;

        std::string status = "200 OK", type = "application/json", body, extra;
        if (path == "/catalog.json") body = "{\"id\":\"loopback-catalog\"}";
        else if (path == "/missing-with-body") { status = "404 Not Found"; type = "text/plain"; body = "not here"; }
        else if (path == "/missing-empty") { status = "404 Not Found"; type = "text/plain"; }
        else if (path == "/portal") { type = "text/html"; body = "<!DOCTYPE html><html><body>portal</body></html>"; }
        else if (path == "/busy") { status = "503 Service Unavailable"; type = "text/plain"; body = "busy"; }
        else if (path == "/forbidden") { status = "403 Forbidden"; type = "text/plain"; body = "no"; }
        else if (path == "/tile.tif")
        {
            type = "image/tiff";
            if (ranged)
            {
                const std::size_t at = req.find("bytes=0-") + 8;
                const std::size_t last = static_cast<std::size_t>(std::atol(req.c_str() + at));
                body = tiff.substr(0, last + 1);
                status = "206 Partial Content";
                extra = "Content-Range: bytes 0-" + std::to_string(body.size() - 1) + "/" +
                        std::to_string(tiff.size()) + "\r\n";
            }
            else body = tiff;
        }
        else if (path == "/os_listing_big")
        {
            // An OS Downloads listing whose GeoPackage is bigger than any
            // test limit; its url is never fetched.
            type = "application/json";
            body = "[{\"format\":\"GeoPackage\",\"url\":\"http://127.0.0.1:1/never.zip\","
                   "\"fileName\":\"oprvrs_gpkg_gb.zip\",\"size\":5000000000,"
                   "\"md5\":\"00000000000000000000000000000000\"}]";
        }
        else { status = "404 Not Found"; type = "text/plain"; body = "no route"; }

        const std::string out = "HTTP/1.1 " + status + "\r\nContent-Type: " + type +
                                "\r\nContent-Length: " + std::to_string(body.size()) + "\r\n" +
                                extra + "Connection: close\r\n\r\n" + body;
        std::size_t sent = 0;
        while (sent < out.size())
        {
            const ssize_t n = send(c, out.data() + sent, out.size() - sent, 0);
            if (n <= 0) break;
            sent += static_cast<std::size_t>(n);
        }
        close(c);
    }
}

// Starts the server; returns its port (0 on failure) and the child's pid.
int start_server(pid_t& pid)
{
    const int fd = socket(AF_INET, SOCK_STREAM, 0);
    if (fd < 0) return 0;
    const int one = 1;
    setsockopt(fd, SOL_SOCKET, SO_REUSEADDR, &one, sizeof(one));
    sockaddr_in addr{};
    addr.sin_family = AF_INET;
    addr.sin_addr.s_addr = htonl(INADDR_LOOPBACK);
    addr.sin_port = 0;
    socklen_t len = sizeof(addr);
    if (bind(fd, reinterpret_cast<sockaddr*>(&addr), sizeof(addr)) != 0 || listen(fd, 16) != 0 ||
        getsockname(fd, reinterpret_cast<sockaddr*>(&addr), &len) != 0)
    {
        close(fd);
        return 0;
    }
    pid = fork();
    if (pid < 0) { close(fd); return 0; }
    if (pid == 0) serve(fd);
    close(fd);
    return ntohs(addr.sin_port);
}

// A port nothing listens on (bound, then closed).
int closed_port()
{
    const int fd = socket(AF_INET, SOCK_STREAM, 0);
    sockaddr_in addr{};
    addr.sin_family = AF_INET;
    addr.sin_addr.s_addr = htonl(INADDR_LOOPBACK);
    socklen_t len = sizeof(addr);
    bind(fd, reinterpret_cast<sockaddr*>(&addr), sizeof(addr));
    getsockname(fd, reinterpret_cast<sockaddr*>(&addr), &len);
    close(fd);
    return ntohs(addr.sin_port);
}

void test_loopback(int port)
{
    if (!lsdtt::http_fetch_available())
    {
        std::cout << "SKIP  loopback: this GDAL build cannot make HTTP requests\n";
        return;
    }
    const std::string base = "http://127.0.0.1:" + std::to_string(port);
    lsdtt::lsdtt_http_request_options o;
    o.timeout_seconds = 10;
    o.connect_timeout_seconds = 5;
    o.max_retry = 0;

    // http_request_body: its callers (Macrostrat, OCTOPUS, river lines, PC
    // signing) rely on a 404 WITH a body coming back as success.
    {
        std::string body, error;
        const bool ok = lsdtt::http_request_body(base + "/catalog.json", "", o, body, error);
        check("request_body: 200 returns true with the body",
              ok && body == "{\"id\":\"loopback-catalog\"}", error);
    }
    {
        std::string body, error;
        const bool ok = lsdtt::http_request_body(base + "/missing-with-body", "", o, body, error);
        check("request_body: 404 WITH a body returns true with that body (unchanged behaviour)",
              ok && body == "not here", error);
    }
    {
        std::string body, error;
        const bool ok = lsdtt::http_request_body(base + "/missing-empty", "", o, body, error);
        check("request_body: 404 with an empty body returns false, 'empty response'",
              !ok && error.find("empty response") != std::string::npos, error);
    }
    {
        std::string body, error;
        const bool ok = lsdtt::http_request_body(
            "http://127.0.0.1:" + std::to_string(closed_port()) + "/x", "", o, body, error);
        check("request_body: connection refused returns false", !ok && !error.empty(), error);
    }

    // http_probe on real GDAL replies.
    {
        const auto r = lsdtt::http_probe(base + "/missing-with-body", o);
        check("probe: 404 is a reply with status 404",
              r.transport_ok && r.http_status == 404 && r.body_head == "not here",
              std::to_string(r.http_status) + " " + r.transport_error);
    }
    {
        const auto r = lsdtt::http_probe(base + "/tile.tif", o, 4096);
        check("probe: Range gives 206 and exactly 4096 bytes",
              r.transport_ok && r.http_status == 206 && r.body_head.size() == 4096,
              std::to_string(r.http_status) + " " + std::to_string(r.body_head.size()));
    }
    {
        const auto r = lsdtt::http_probe("http://127.0.0.1:" + std::to_string(closed_port()) + "/x", o);
        check("probe: connection refused is a transport failure",
              !r.transport_ok && r.http_status == 0 && !r.transport_error.empty());
    }

    // diagnose_link end to end on real replies. The provider is 127.0.0.1;
    // the "reference" is the same server under another host name.
    const std::string ref_base = "http://localhost:" + std::to_string(port);
    const std::vector<lsdtt_link_probe_spec> refs = {
        spec(ref_base + "/catalog.json", lsdtt_link_probe_kind::json_id, "loopback-catalog")};
    int calls = 0;
    const lsdtt::lsdtt_link_prober real = [&calls](const std::string& url,
                                                   const lsdtt::lsdtt_http_request_options& opts,
                                                   std::int64_t range, std::size_t max_body) {
        ++calls;
        return lsdtt::http_probe(url, opts, range, max_body);
    };
    struct live_case { const char* path; lsdtt_link_probe_kind kind; const char* expected;
                       std::int64_t range; lsdtt_link_outcome outcome; int status; int n_calls; };
    const live_case cases[] = {
        {"/catalog.json", lsdtt_link_probe_kind::json_id, "loopback-catalog", 0, lsdtt_link_outcome::fine, 200, 1},
        {"/tile.tif", lsdtt_link_probe_kind::range_bytes, "tiff", 16384, lsdtt_link_outcome::fine, 206, 1},
        {"/missing-with-body", lsdtt_link_probe_kind::json_id, "loopback-catalog", 0, lsdtt_link_outcome::stale, 404, 2},
        {"/portal", lsdtt_link_probe_kind::json_id, "loopback-catalog", 0, lsdtt_link_outcome::stale, 200, 2},
        {"/busy", lsdtt_link_probe_kind::json_id, "loopback-catalog", 0, lsdtt_link_outcome::stale, 503, 3},
        {"/forbidden", lsdtt_link_probe_kind::json_id, "loopback-catalog", 0, lsdtt_link_outcome::not_judged, 403, 1},
    };
    for (const live_case& c : cases)
    {
        calls = 0;
        const auto d = lsdtt::diagnose_link(spec(base + c.path, c.kind, c.expected, c.range), refs, real);
        check(std::string("loopback diagnose: ") + c.path + " -> " +
              lsdtt::link_outcome_name(c.outcome) + ", " + std::to_string(c.n_calls) + " request(s)",
              d.outcome == c.outcome && d.http_status == c.status && calls == c.n_calls,
              describe(d) + " calls " + std::to_string(calls));
    }
}
#endif

// =============================================================================
// B3: the other fetch modules (Macrostrat, OCTOPUS, OS Open Rivers)
// =============================================================================

// Valid replies for the real reference hosts, so a canned diagnosis can reach
// "stale" (provider fails, others answer).
void real_refs_valid(canned_prober& p)
{
    for (const auto& r : lsdtt::link_reference_hosts())
    {
        if (r.kind == lsdtt_link_probe_kind::range_bytes)
            p.replies[r.url] = {reply(206, k_tiff_head)};
        else
            p.replies[r.url] = {reply(200, "{\"id\":\"" + r.expected + "\"}")};
    }
}

bool has(const std::string& text, const std::string& part)
{
    return text.find(part) != std::string::npos;
}

void test_b3_probes()
{
    using O = lsdtt_link_outcome;
    struct row
    {
        std::string name;
        lsdtt_link_probe_spec spec;
        std::string good;   // a body the live service sends (abridged)
    };
    const std::string mvt = std::string("\x1a\x8b\x03\x0a\x05units\x12", 10) + std::string(200, 'x');
    const std::vector<row> rows = {
        {"macrostrat_tiles", lsdtt::macrostrat_tile_link_probe(), mvt},
        {"macrostrat_api", lsdtt::macrostrat_api_link_probe(),
         "{\"success\":{\"v\":2,\"license\":\"CC-BY 4.0\",\"data\":[{\"lith_id\":1}]}}"},
        {"octopus", lsdtt::octopus_link_probe(),
         "<xsd:schema><xsd:complexType name=\"crn_int_basinsType\"></xsd:complexType></xsd:schema>"},
        {"gb_os_open_rivers", lsdtt::os_open_rivers_api_link_probe(),
         "{\"id\":\"OpenRivers\",\"name\":\"OS Open Rivers\",\"version\":\"2026-10\"}"},
    };
    for (const row& r : rows)
    {
        check("b3 " + r.name + ": probe URL is keyless (no 'key=')", !has(r.spec.url, "key="),
              r.spec.url);
        {
            canned_prober p;
            p.replies[r.spec.url] = {reply(r.spec.range_bytes > 0 ? 206 : 200, r.good)};
            real_refs_valid(p);
            const auto d = lsdtt::diagnose_link(r.spec, p.fn());
            check("b3 " + r.name + ": the live body is fine, one request",
                  d.outcome == O::fine && p.total() == 1, describe(d));
        }
        {
            canned_prober p;
            p.replies[r.spec.url] = {reply(404, "{\"error\":\"not found\"}")};
            real_refs_valid(p);
            const auto d = lsdtt::diagnose_link(r.spec, p.fn());
            check("b3 " + r.name + ": 404 while the references answer is stale",
                  d.outcome == O::stale, describe(d));
        }
        {
            canned_prober p;
            p.replies[r.spec.url] = {reply(200, "<!DOCTYPE html><html>moved</html>")};
            real_refs_valid(p);
            const auto d = lsdtt::diagnose_link(r.spec, p.fn());
            check("b3 " + r.name + ": an HTML page in place of the data is stale",
                  d.outcome == O::stale, describe(d));
        }
        {
            canned_prober p;   // nothing answers
            const auto d = lsdtt::diagnose_link(r.spec, p.fn());
            check("b3 " + r.name + ": nothing answering is offline", d.outcome == O::offline,
                  describe(d));
        }
    }
    check("b3 macrostrat tile probe asks for 4096 bytes",
          lsdtt::macrostrat_tile_link_probe().range_bytes == 4096);
    check("b3 OS file probe wants a zip (PK) in 4096 bytes",
          lsdtt::os_open_rivers_file_link_probe("https://x/y.zip").expected == "PK" &&
              lsdtt::os_open_rivers_file_link_probe("https://x/y.zip").range_bytes == 4096);

    // The wording.
    {
        lsdtt::lsdtt_link_diagnosis d;
        d.outcome = O::stale;
        d.http_status = 404;
        d.tested_url = "https://macrostrat.org/api/v2/defs/lithologies?lith_id=1";
        d.reference_host_answered = "storage.googleapis.com";
        const std::string t = lsdtt::link_failure_text(lsdtt::macrostrat_api_product(), d,
                                                       {"Original error: boom"});
        check("b3 text: stale names the product, the provider and the masked link",
              has(t, "does not appear to be working, please check with the provider") &&
                  has(t, "Macrostrat lithology lookups") && has(t, "Wisconsin") &&
                  has(t, "lithologies?***") && !has(t, "lith_id=1") &&
                  has(t, "Response: HTTP 404") && has(t, "Other hosts answered") &&
                  has(t, "Original error: boom"),
              t);
    }
    {
        lsdtt::lsdtt_link_diagnosis d;
        d.outcome = O::offline;
        d.tested_url = "http://geoserver.octopusdata.org/geoserver/wfs?service=WFS";
        const std::string t = lsdtt::link_failure_text(lsdtt::octopus_product("st", "be10"), d);
        check("b3 text: offline names the host and says nothing else answered",
              has(t, "could not reach geoserver.octopusdata.org") && has(t, "OCTOPUS") &&
                  has(t, "no other host answered") && !has(t, "does not appear to be working"),
              t);
    }
    for (O o : {O::fine, O::not_judged})
    {
        lsdtt::lsdtt_link_diagnosis d;
        d.outcome = o;
        check("b3 text: " + lsdtt::link_outcome_name(o) + " gives no message",
              lsdtt::link_failure_text(lsdtt::os_open_rivers_product(), d).empty());
    }

    // The shared table.
    {
        canned_prober p;
        const auto a = lsdtt::macrostrat_tile_link_probe();
        const auto b = lsdtt::macrostrat_api_link_probe();
        p.replies[a.url] = {reply(206, mvt)};
        p.replies[b.url] = {reply(410, "gone")};
        real_refs_valid(p);
        std::ostringstream out;
        const int n = lsdtt::print_link_check({{"macrostrat_tiles", a}, {"macrostrat_api", b}}, out,
                                              p.fn());
        const std::string t = out.str();
        check("b3 table: one of two not fine, rows and summary",
              n == 1 && has(t, "macrostrat_tiles | https://tiles.macrostrat.org") &&
                  has(t, "| fine | 206 |") && has(t, "macrostrat_api | ") && has(t, "| stale | 410 |") &&
                  has(t, "1 of 2 source link(s) fine") && !has(t, "lith_id=1"),
              t);
    }
}

#ifndef _WIN32
void test_b3_fetch_paths(int port)
{
    if (!lsdtt::http_fetch_available())
    {
        std::cout << "SKIP  b3 fetch paths: this GDAL build cannot make HTTP requests\n";
        return;
    }
    namespace fs = std::filesystem;
    const std::string dead = "http://127.0.0.1:" + std::to_string(closed_port());

    // Macrostrat: every tile fails -> the tile link is diagnosed.
    {
        auto opts = [&]() {
            lsdtt::lsdtt_macrostrat_fetch_options o;
            o.west = -112.0; o.east = -111.99; o.south = 36.0; o.north = 36.01;
            o.zoom = 10;
            o.lookup_map_units = false;
            o.request_delay_milliseconds = 0;
            o.http.max_retry = 0;
            o.http.connect_timeout_seconds = 5;
            o.http.timeout_seconds = 10;
            o.tile_url_template = dead + "/{z}/{x}/{y}.mvt";
            return o;
        };
        auto run_it = [](const lsdtt::lsdtt_macrostrat_fetch_options& o) {
            try { lsdtt::fetch_macrostrat_units(o); }
            catch (const std::exception& e) { return std::string(e.what()); }
            return std::string("(no throw)");
        };
        {
            auto o = opts();   // diagnosis off: the original error, unchanged
            const std::string t = run_it(o);
            check("b3 macrostrat: diagnosis off keeps the original error",
                  has(t, "no Macrostrat tile could be read") && !has(t, "does not appear"), t);
        }
        if (GetGDALDriverManager()->GetDriverByName("MVT"))
        {
            canned_prober p;
            auto o = opts();
            o.diagnose_link_failures = true;
            p.replies[lsdtt::macrostrat_tile_link_probe(o.tile_url_template).url] = {
                reply(404, "no such tile set")};
            real_refs_valid(p);
            o.link_prober = p.fn();
            const std::string t = run_it(o);
            check("b3 macrostrat: tiles failing while others answer -> stale message",
                  has(t, "does not appear to be working") && has(t, "Macrostrat geological map units") &&
                      has(t, "zoom 10 tiles") && has(t, "Original error: no Macrostrat tile could be read"),
                  t);
            canned_prober q;   // nothing answers
            o.link_prober = q.fn();
            const std::string t2 = run_it(o);
            check("b3 macrostrat: nothing answering -> offline message",
                  has(t2, "could not reach 127.0.0.1") && has(t2, "Original error"), t2);
        }
        else
            std::cout << "SKIP  b3 macrostrat diagnosis: no MVT driver\n";
    }

    // OS Open Rivers: the API fails -> diagnosed; a listing bigger than the
    // limit -> refused before downloading.
    const fs::path cache = fs::temp_directory_path() /
                           ("lsdtt_b3_os_cache_" + std::to_string(::getpid()));
    fs::remove_all(cache);
    auto os_opts = [&]() {
        lsdtt::lsdtt_river_line_fetch_options o;
        o.source = "gb_os_open_rivers";
        o.west = -3.20; o.east = -3.18; o.south = 55.94; o.north = 55.95;
        o.cache_dir = cache.string();
        o.http.max_retry = 0;
        o.http.connect_timeout_seconds = 5;
        o.http.timeout_seconds = 10;
        return o;
    };
    auto read_it = [](const lsdtt::lsdtt_river_line_fetch_options& o) {
        try { lsdtt::read_river_lines(o); }
        catch (const std::exception& e) { return std::string(e.what()); }
        return std::string("(no throw)");
    };
    {
        canned_prober p;
        auto o = os_opts();
        o.os_downloads_api_url = dead + "/downloads";
        o.diagnose_link_failures = true;
        p.replies[lsdtt::os_open_rivers_api_link_probe().url] = {reply(404, "{\"error\":\"gone\"}")};
        real_refs_valid(p);
        o.link_prober = p.fn();
        const std::string t = read_it(o);
        check("b3 OS: API failing while others answer -> stale message naming Open Rivers",
              has(t, "does not appear to be working") && has(t, "OS Open Rivers") &&
                  has(t, "Original error: OS Downloads API:"),
              t);
        o.diagnose_link_failures = false;
        const std::string t2 = read_it(o);
        check("b3 OS: diagnosis off keeps the original error",
              has(t2, "OS Downloads API:") && !has(t2, "does not appear"), t2);
    }
    {
        auto o = os_opts();
        o.os_downloads_api_url = "http://127.0.0.1:" + std::to_string(port) + "/os_listing_big";
        o.max_download_megabytes = 2048.0;
        const std::string t = read_it(o);
        bool cache_empty = !fs::exists(cache) || fs::is_empty(cache) ||
                           !fs::exists(cache / "gb_os_open_rivers") ||
                           fs::is_empty(cache / "gb_os_open_rivers");
        check("b3 OS: a 5000 MB listing over max_download_megabytes 2048 is refused, nothing written",
              has(t, "5000 MB") && has(t, "max_download_megabytes = 2048") &&
                  has(t, "nothing was downloaded") && cache_empty,
              t);
        o.max_download_megabytes = 0.0;   // check disabled: goes on to download (dead url)
        const std::string t2 = read_it(o);
        check("b3 OS: max_download_megabytes 0 disables the check (the download is attempted)",
              !has(t2, "max_download_megabytes") && has(t2, "OS Open Rivers download"), t2);
    }
    fs::remove_all(cache);
}
#endif

} // namespace

int main()
{
#ifndef _WIN32
    // Start the loopback server before anything else (it is forked), and keep
    // any proxy away from loopback requests.
    setenv("NO_PROXY", "127.0.0.1,localhost", 1);
    setenv("no_proxy", "127.0.0.1,localhost", 1);
    pid_t server = -1;
    const int port = start_server(server);
#endif

    test_body_checks();
    test_truth_table();
    test_options_and_references();
    test_b3_probes();

#ifndef _WIN32
    if (port > 0) { test_loopback(port); test_b3_fetch_paths(port); }
    else check("loopback: server started", false, "could not bind 127.0.0.1");
    if (server > 0)
    {
        kill(server, SIGTERM);
        waitpid(server, nullptr, 0);
    }
#else
    std::cout << "SKIP  loopback HTTP checks (not built on Windows)\n";
#endif

    std::cout << "\n" << (g_n_checks - g_n_failed) << "/" << g_n_checks << " checks passed\n";
    std::cout << "RESULT: " << (g_n_failed == 0 ? "PASS" : "FAIL") << "\n";
    return g_n_failed == 0 ? 0 : 1;
}
