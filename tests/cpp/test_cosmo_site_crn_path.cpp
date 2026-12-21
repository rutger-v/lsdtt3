// test_cosmo_site_crn_path.cpp
//
// How build_cosmo_site resolves crn_nc_fname (CosmoSiteConfig::crn_nc_file):
//   1. a relative name is resolved against read_path and loads ERA40;
//   2. an absolute path is used as given (it is not prefixed with read_path);
//   3. a named file that does not exist throws, rather than falling back to
//      the standard atmosphere (which would change every production rate).
//
// Usage: lsdtt-test-cosmo-site-crn-path <path/to/crn_parameters.nc>
//
// SPDX-License-Identifier: AGPL-3.0-or-later

#include <filesystem>
#include <iostream>
#include <stdexcept>
#include <string>

#include "../../src/cpu/lsdtt_cosmo_site_cpu.hpp"
#include "../../src/cpu/lsdtt_raster_cpu.hpp"
#include "../../src/cpu/lsdtt_raster_synthetic_surfaces_cpu.hpp"

namespace
{
int g_fail = 0;

void check(const std::string& name, bool ok, const std::string& detail = "")
{
    std::cout << (ok ? "PASS  " : "FAIL  ") << name;
    if (!ok && !detail.empty()) std::cout << "  (" << detail << ")";
    std::cout << "\n";
    if (!ok) ++g_fail;
}

lsdtt::CosmoSiteConfig base_config()
{
    lsdtt::CosmoSiteConfig cfg;
    cfg.atmosphere = "ERA40";
    return cfg;
}
}  // namespace

int main(int argc, char** argv)
{
    if (argc < 2)
    {
        std::cerr << "usage: lsdtt-test-cosmo-site-crn-path <crn_parameters.nc>\n";
        return 2;
    }
    namespace fs = std::filesystem;
    const fs::path nc = fs::absolute(argv[1]);
    if (!fs::is_regular_file(nc))
    {
        std::cerr << "not a file: " << nc << "\n";
        return 2;
    }

    const lsdtt::lsdtt_raster_cpu dem =
        lsdtt::generate_diamond_square_surface(33, 33, 30.0, 11, 0.55, 1.0, 0.0, 20.0);
    const auto caps = lsdtt::CosmoSiteCaps::Production;

    // 1. Relative to read_path.
    {
        auto cfg = base_config();
        cfg.read_path = nc.parent_path().string() + "/";
        cfg.crn_nc_file = nc.filename().string();
        std::string atm, err;
        try { atm = lsdtt::build_cosmo_site(dem, cfg, caps).atmosphere_report(); }
        catch (const std::exception& e) { err = e.what(); }
        check("relative crn_nc_fname under read_path loads ERA40",
              err.empty() && atm == "ERA40", err.empty() ? "atmosphere " + atm : err);
    }

    // 2. Absolute path, with a read_path that would break it if prefixed.
    {
        auto cfg = base_config();
        cfg.read_path = "/nonexistent_read_path/";
        cfg.crn_nc_file = nc.string();
        std::string atm, err;
        try { atm = lsdtt::build_cosmo_site(dem, cfg, caps).atmosphere_report(); }
        catch (const std::exception& e) { err = e.what(); }
        check("absolute crn_nc_fname is used as given and loads ERA40",
              err.empty() && atm == "ERA40", err.empty() ? "atmosphere " + atm : err);
    }

    // 3. A named file that does not exist stops the run.
    for (const std::string& missing : {std::string("no_such_crn_parameters.nc"),
                                      (nc.parent_path() / "no_such.nc").string()})
    {
        auto cfg = base_config();
        cfg.read_path = nc.parent_path().string() + "/";
        cfg.crn_nc_file = missing;
        bool threw = false;
        std::string msg;
        try { (void)lsdtt::build_cosmo_site(dem, cfg, caps); }
        catch (const std::runtime_error& e) { threw = true; msg = e.what(); }
        check("missing crn_nc_fname '" + missing + "' throws",
              threw && msg.find("does not exist") != std::string::npos,
              threw ? msg : "no exception (silent fallback)");
    }

    std::cout << (g_fail == 0 ? "ALL PASSED\n" : "FAILURES: " + std::to_string(g_fail) + "\n");
    return g_fail == 0 ? 0 : 1;
}
