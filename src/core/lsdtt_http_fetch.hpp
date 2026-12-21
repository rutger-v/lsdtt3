// lsdtt_http_fetch.hpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html
//
// -----------------------------------------------------------------------------
// Small HTTP requests through GDAL's CPLHTTPFetch (the only HTTP client lsdtt3
// uses), shared by the raster and lithology fetchers. Errors report the URL with
// its query masked, because some services put credentials there.
// GDAL-free header.
// -----------------------------------------------------------------------------

#pragma once

#include <cstddef>
#include <cstdint>
#include <functional>
#include <ostream>
#include <string>
#include <vector>

namespace lsdtt
{

struct lsdtt_http_request_options
{
    int timeout_seconds = 60;          // whole request
    int connect_timeout_seconds = 0;   // 0 = GDAL's default
    int max_retry = 3;                 // transient failures, 2 s apart
    std::string user_agent;            // empty = GDAL's default
};

// True if GDAL was built with curl, so HTTP requests can be made at all.
bool http_fetch_available();

// GET (post_body empty) or POST (JSON body) `url`; the response body goes to
// `body`. Returns false with `error` set on a transport failure or an empty
// response. Never throws.
bool http_request_body(const std::string& url, const std::string& post_body,
                       const lsdtt_http_request_options& opts, std::string& body,
                       std::string& error);

// -----------------------------------------------------------------------------
// http_probe
//
// One small GET that keeps what http_request_body throws away: the HTTP status
// and whether the failure was in transport (DNS, connect, TLS, timeout) or an
// HTTP error reply. Used to decide whether a download link still works (a
// stale link is an HTTP error or a wrong body from a reachable host; being
// offline is a transport failure everywhere).
//
// range_bytes > 0 sends "Range: bytes=0-(range_bytes-1)", so a probe of a large
// file fetches only its head. At most max_body_bytes of the body are kept; a
// longer body is cut off there (truncated = true) and the transfer stopped, so
// a probe never downloads a whole file even from a server that ignores Range.
//
// GDAL's CPLHTTPResult reports curl's error code in nStatus (0 for any HTTP
// reply, including 404) and an HTTP error only as the text
// "HTTP error code : <n>" in pszErrBuf; http_status_from_gdal_result decodes
// that. Never throws.
// -----------------------------------------------------------------------------
struct lsdtt_http_probe_result
{
    bool        transport_ok = false;   // a reply came back (any HTTP status)
    int         http_status  = 0;       // 200, 206, 404, 503, ...; 0 without a reply
    std::string transport_error;        // curl's message when !transport_ok
    std::string content_type;
    std::string body_head;              // the first max_body_bytes of the body
    bool        truncated = false;      // body cut at max_body_bytes
};

lsdtt_http_probe_result http_probe(const std::string&                url,
                                   const lsdtt_http_request_options& opts,
                                   std::int64_t                      range_bytes = 0,
                                   std::size_t                       max_body_bytes = 65536);

// The HTTP status of a GDAL HTTP result: the code in "HTTP error code : <n>"
// when err_buf carries one, else 206 if the reply had a Content-Range header
// and 200 otherwise. 0 when curl_status != 0 and err_buf has no HTTP code (a
// transport failure). Pure; exposed for the offline tests.
int http_status_from_gdal_result(int curl_status, const char* err_buf, bool has_content_range);

// =============================================================================
// Link health: is a download link stale, or is the user offline?
//
// A fetch that fails may mean the provider moved or removed the data (a stale
// link: the catalogue must change) or that the network is down (offline:
// nothing to fix). One small keyless probe of the provider, plus probes of
// reference hosts run by other providers, tell the two apart:
//
//   fine        the provider probe returned the body the endpoint serves
//   not_judged  the provider answered 401, 403, 407 or 429 (keys, proxies,
//               throttling); no reference is consulted
//   stale       the provider probe failed (404, 410, any other 4xx, a 5xx that
//               persists after one retry, a transport failure, or a 200/206
//               whose body is wrong: HTML, a storage <Error>, a JSON with
//               another id, capabilities without the coverage, a wrong magic
//               number) WHILE a reference host returned a valid body
//   offline     the same failures with no reference giving a valid body
//
// References count only on a valid body, not on a 200, so a captive portal
// (every host answers 200 HTML) reads as offline, not stale.
//
// Shared by every fetch module (raster, lithology, erosion rates, river
// lines). Probes never carry a key, a query identifying the user or a custom
// user agent.
// =============================================================================

// How a probe reply is judged (link_probe_body_valid).
//   json_id          a JSON object whose top-level "id" equals `expected`
//                    (a STAC collection or catalogue)
//   xml_capabilities an OGC capabilities document (not an exception report)
//                    listing `expected` as an element value, e.g.
//                    <wcs:CoverageId>dtm_05m</wcs:CoverageId> or <name>..</name>
//   range_bytes      the head of a binary file, whose magic number matches
//                    `expected`: "tiff" (classic or BigTIFF) or "png"
//   sentinel_object  a fixed object whose existence is the test (e.g. a grid
//                    bucket's grid_sentinel_key or a published API document):
//                    any non-empty body that is not HTML and not a storage
//                    <Error>; `expected` "" checks nothing more, "tiff" or
//                    "png" checks the magic number, anything else is a literal
//                    that must appear in the body read
enum class lsdtt_link_probe_kind { json_id, xml_capabilities, range_bytes, sentinel_object };

struct lsdtt_link_probe_spec
{
    std::string           url;              // keyless, no secrets, ever
    lsdtt_link_probe_kind kind = lsdtt_link_probe_kind::json_id;
    std::string           expected;         // see lsdtt_link_probe_kind
    std::int64_t          range_bytes = 0;  // > 0: "Range: bytes=0-(range_bytes-1)"
    std::size_t           max_body_bytes = 65536;  // most of the body kept and judged
};

// "json_id", "xml_capabilities", "range_bytes", "sentinel_object".
std::string link_probe_kind_name(lsdtt_link_probe_kind kind);

// Why `reply` is not the body `spec`'s endpoint serves, as short factual text
// ("HTML body", "storage error NoSuchKey", "JSON id is 'a', expected 'b'",
// "not a TIFF", ...); empty when the reply is a 200 or 206 with a valid body.
// For a non-2xx or no reply: "HTTP <n>" or "no reply". Pure.
std::string link_probe_body_problem(const lsdtt_link_probe_spec&   spec,
                                    const lsdtt_http_probe_result& reply);

// link_probe_body_problem(spec, reply).empty(). Pure.
bool link_probe_body_valid(const lsdtt_link_probe_spec&   spec,
                           const lsdtt_http_probe_result& reply);

enum class lsdtt_link_outcome { fine, stale, offline, not_judged };

// "fine", "stale", "offline", "not_judged".
std::string link_outcome_name(lsdtt_link_outcome outcome);

struct lsdtt_link_diagnosis
{
    lsdtt_link_outcome outcome = lsdtt_link_outcome::offline;
    int                http_status = 0;        // the provider's final reply; 0 without one
    std::string        transport_error;        // the provider's, when it had no reply
    bool               provider_maybe_down = false;  // the final reply was a 5xx
                                                     // (after the retry, when one was made)
    std::string        reason;                 // "HTTP 404", "HTTP 200 but HTML body", ...
    std::string        tested_url;             // raw; callers mask it before logging
    std::string        reference_host_answered;  // host of the first reference with a
                                                 // valid body; empty if none
};

// A reference host's probe and the reply it got.
struct lsdtt_link_reference_reply
{
    lsdtt_link_probe_spec   spec;
    lsdtt_http_probe_result reply;
};

// The pure classifier (the rules above). `reply` is the provider's first
// probe; `retry`, if not null, the second probe made because the first was a
// 5xx (it then decides the outcome; it is ignored after any other first
// reply). `references` are consulted in order; one on the provider's own host
// is skipped, and the first valid body decides. References are ignored when
// the outcome is fine or not_judged.
lsdtt_link_diagnosis classify_link_probe(const lsdtt_link_probe_spec&                   provider,
                                         const lsdtt_http_probe_result&                 reply,
                                         const lsdtt_http_probe_result*                 retry,
                                         const std::vector<lsdtt_link_reference_reply>& references);

// The reference hosts, in the order they are consulted: the GEM-15 STAC
// catalogue on storage.googleapis.com (json_id), a Copernicus GLO-30 tile head
// on the AWS bucket (range_bytes, 4096 bytes), and the Planetary Computer STAC
// root (json_id). Each from a different provider and a different host.
std::vector<lsdtt_link_probe_spec> link_reference_hosts();

// Probe request options: 5 s connect, 15 s total, no retry (the classifier's
// one 5xx retry is the only one), GDAL's default user agent.
lsdtt_http_request_options link_probe_request_options();

// The lower-cased host of a URL ("https://User@Host:8080/x" -> "host"); empty
// if there is none. Pure.
std::string link_url_host(const std::string& url);

// Makes one probe. The default is http_probe; tests inject canned replies and
// count calls.
using lsdtt_link_prober = std::function<lsdtt_http_probe_result(
    const std::string& url, const lsdtt_http_request_options& opts,
    std::int64_t range_bytes, std::size_t max_body_bytes)>;

// Probes the provider; probes it once more only after a 5xx (2 s later with
// the real prober); if the result is neither fine nor not_judged, probes the
// reference hosts in order (skipping any on the provider's host), stopping at
// the first valid body; then classifies. With every host reachable this is
// one request when the link is fine. Never throws.
lsdtt_link_diagnosis diagnose_link(const lsdtt_link_probe_spec& provider,
                                   const lsdtt_link_prober&     prober = {});

// As diagnose_link, with the reference hosts given (tests).
lsdtt_link_diagnosis diagnose_link(const lsdtt_link_probe_spec&              provider,
                                   const std::vector<lsdtt_link_probe_spec>& references,
                                   const lsdtt_link_prober&                  prober);

// =============================================================================
// Shared wording and checks for every fetch module (B3)
// =============================================================================

// What the user was trying to download, for the messages.
struct lsdtt_link_product
{
    std::string title;      // "Macrostrat geological map units"
    std::string name;       // short id, e.g. "macrostrat_tiles"
    std::string provider;   // "Macrostrat (University of Wisconsin-Madison)"
    std::string detail;     // optional, e.g. "zoom 10 tiles over the bounding box"
};

// The message for a diagnosed failure, or "" when the diagnosis gives nothing
// to add (fine, not_judged):
//   stale   "the download link for this data product does not appear to be
//            working, please check with the provider." + what was being
//            downloaded, the link tested (query masked), the response, and
//            whether other hosts answered;
//   offline "could not reach <host> for <title>: no network connection, or a
//            firewall or proxy is blocking it (no other host answered either)".
// extra_lines are appended, indented (e.g. the original error).
std::string link_failure_text(const lsdtt_link_product&       product,
                              const lsdtt_link_diagnosis&     diagnosis,
                              const std::vector<std::string>& extra_lines = {});

// One row of a link check: a name and its probe.
struct lsdtt_link_check_entry
{
    std::string           name;
    lsdtt_link_probe_spec spec;
};

// run_source_link_check, shared by the fetch CLIs: probes each entry
// (diagnose_link), prints "--- Source link check ---", a table "source | probe
// URL | outcome | HTTP status | ms" (query masked) with the reason under each
// row that is not fine, and "<n> of <m> source link(s) fine". Returns the
// number not fine.
int print_link_check(const std::vector<lsdtt_link_check_entry>& entries, std::ostream& out,
                     const lsdtt_link_prober& prober = {});

} // namespace lsdtt
