// lsdtt_cosmo_storage_detectability_cpu.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html
//
// Stage 0 detectability analysis. See the header for the physics and the
// relation to the locked cosmogenic code.

#include "lsdtt_cosmo_storage_detectability_cpu.hpp"

#include <cmath>
#include <fstream>
#include <iomanip>
#include <limits>
#include <sstream>
#include <stdexcept>

#include "lsdtt_crn_units.hpp"

namespace lsdtt
{
namespace cosmo_storage
{

namespace
{
constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();

const Nuclide kNuclides[3] = {Nuclide::Be10, Nuclide::Al26, Nuclide::C14};

double mm_kyr_to_eff(double mm_kyr, double rho)
{
    return m_yr_to_eff_erate(mm_kyr_to_m_yr(mm_kyr), rho);
}
double eff_to_mm_kyr(double eff, double rho)
{
    return m_yr_to_mm_kyr(eff_erate_to_m_yr(eff, rho));
}

// Pathway production from a non-emulator parameter set, after the scaling and
// shielding have been folded into F by scale_F_values() -- exactly the state
// the particle and the raster kernels compute from.
PathwayProduction from_params(const lsdtt_crn_parameters& p, Nuclide n)
{
    PathwayProduction out;
    double P0 = 0.0;
    switch (n)
    {
    case Nuclide::Be10: P0 = p.get_P0_10Be(); out.lambda = p.get_lambda_10Be(); break;
    case Nuclide::Al26: P0 = p.get_P0_26Al(); out.lambda = p.get_lambda_26Al(); break;
    case Nuclide::C14:  P0 = p.get_P0_14C();  out.lambda = p.get_lambda_14C();  break;
    }
    for (int i = 0; i < 4; ++i)
    {
        const double F = n == Nuclide::Be10 ? p.get_F_10Be(i)
                       : n == Nuclide::Al26 ? p.get_F_26Al(i)
                                            : p.get_F_14C(i);
        out.P[i]     = P0 * F;
        out.Gamma[i] = p.get_Gamma(i);
    }
    return out;
}

std::string fmt(double v)
{
    if (!std::isfinite(v)) return "nan";
    std::ostringstream os;
    os << std::setprecision(10) << v;
    return os.str();
}

std::string flag(bool defined, bool value)
{
    return defined ? (value ? "1" : "0") : "nan";
}

double rel(double v, double ref) { return ref != 0.0 ? v / ref - 1.0 : kNaN; }

}  // namespace


const char* nuclide_name(Nuclide n)
{
    switch (n)
    {
    case Nuclide::Be10: return "Be10";
    case Nuclide::Al26: return "Al26";
    case Nuclide::C14:  return "C14";
    }
    return "?";
}

bool is_emulator_muon_scheme(const std::string& m)
{
    return m == "cronusEmulatorSt" || m == "cronusEmulatorLSDn";
}

void validate_production_choice(const ProductionChoice& c, const CrnNcData& nc)
{
    if (c.scaling_scheme != "stone" && c.scaling_scheme != "lsdn")
        throw std::invalid_argument("scaling_scheme must be stone or lsdn (got \"" +
                                    c.scaling_scheme + "\")");
    if (!lsdtt_crn_parameters::is_valid_muon_scheme(c.muon_scheme))
        throw std::invalid_argument("muon_scheme \"" + c.muon_scheme +
                                    "\" is not one of: " +
                                    lsdtt_crn_parameters::allowed_muon_schemes_csv());
    if (c.atmosphere != "ERA40" && c.atmosphere != "NCEP" && c.atmosphere != "standard")
        throw std::invalid_argument("atmosphere must be ERA40, NCEP or standard (got \"" +
                                    c.atmosphere + "\")");
    if (c.muon_scheme == "cronusEmulatorSt" && c.scaling_scheme != "stone")
        throw std::invalid_argument("cronusEmulatorSt uses Stone spallation scaling: "
                                    "pair it with scaling_scheme stone");
    if (c.muon_scheme == "cronusEmulatorLSDn" && c.scaling_scheme != "lsdn")
        throw std::invalid_argument("cronusEmulatorLSDn uses LSDn spallation scaling: "
                                    "pair it with scaling_scheme lsdn");
    if (c.scaling_scheme == "lsdn" && !nc.lsdn_loaded)
        throw std::invalid_argument("scaling_scheme lsdn needs the LSDn grids in "
                                    "crn_parameters.nc, and none were loaded");
}

SiteProduction build_site_production(const SiteSpec& site,
                                     const ProductionChoice& choice,
                                     const CrnNcData& nc)
{
    validate_production_choice(choice, nc);

    SiteProduction out;
    out.site = site;

    // Pressure: the same selection the raster path makes (ERA40/NCEP fall back
    // to the standard atmosphere when their grids are absent).
    if (choice.atmosphere == "NCEP" && nc.ncep_loaded)
    {
        out.pressure_hpa = lsdtt_crn_parameters::atmospheric_pressure_ncep(
            site.latitude_deg, site.longitude_deg, site.elevation_m, nc);
        out.atmosphere_used = "NCEP";
    }
    else if (choice.atmosphere == "ERA40" && nc.loaded)
    {
        out.pressure_hpa = lsdtt_crn_parameters::atmospheric_pressure_era40(
            site.latitude_deg, site.longitude_deg, site.elevation_m, nc);
        out.atmosphere_used = "ERA40";
    }
    else
    {
        out.pressure_hpa =
            lsdtt_crn_parameters::atmospheric_pressure_standard(site.elevation_m);
        out.atmosphere_used = "standard";
    }

    const bool lsdn     = choice.scaling_scheme == "lsdn";
    const bool emulator = is_emulator_muon_scheme(choice.muon_scheme);

    lsdtt_crn_parameters ref;   // only for the member scaling functions
    for (Nuclide n : kNuclides)
    {
        const int k = static_cast<int>(n);
        const std::string name = nuclide_name(n);
        const double S = lsdn
            ? ref.lsdn_scaling(name, site.latitude_deg, site.longitude_deg,
                               out.pressure_hpa, 0.0, nc)
            : ref.stone2000sp(site.latitude_deg, out.pressure_hpa, 1.0);
        out.scaling[k] = S;
        const double total = S * site.topo_shielding;

        if (emulator)
        {
            const double lsdn_ref = lsdn
                ? lsdtt_crn_parameters::cronus_emulator_lsdn_slhl_reference(nc, name)
                : 0.0;
            const CronusEmulatorTerms e = lsdtt_crn_parameters::cronus_emulator_terms(
                name, out.pressure_hpa, lsdn, lsdn_ref);
            PathwayProduction pp;
            pp.lambda   = e.lambda;
            pp.P[0]     = e.p0_spallation * total;
            pp.Gamma[0] = e.gamma_sp;
            for (int m = 0; m < 3; ++m)
            {
                pp.P[m + 1]     = e.p_mu[m];
                pp.Gamma[m + 1] = e.gamma_mu[m];
            }
            out.nuclide[k] = pp;
        }
        else
        {
            lsdtt_crn_parameters p;
            p.reset_scaling(choice.muon_scheme);
            p.scale_F_values(total, name);
            out.nuclide[k] = from_params(p, n);
        }
    }
    return out;
}

// ---- closed forms ----------------------------------------------------------

double steady_state_conc(const PathwayProduction& p, double eps, double d)
{
    double c = 0.0;
    for (int i = 0; i < 4; ++i)
        c += p.P[i] * p.Gamma[i] * std::exp(-d / p.Gamma[i])
           / (eps + p.Gamma[i] * p.lambda);
    return c;
}

double steady_state_conc_depth_average(const PathwayProduction& p, double eps,
                                       double d_top, double d_bot)
{
    if (d_bot <= d_top) return steady_state_conc(p, eps, d_top);
    double c = 0.0;
    for (int i = 0; i < 4; ++i)
    {
        const double G = p.Gamma[i];
        c += p.P[i] * G * G * (std::exp(-d_top / G) - std::exp(-d_bot / G))
           / ((eps + G * p.lambda) * (d_bot - d_top));
    }
    return c;
}

double buried_conc(const PathwayProduction& p, double c0, double d, double t)
{
    const double decay = std::exp(-p.lambda * t);
    double prod = 0.0;
    for (int i = 0; i < 4; ++i)
        prod += p.P[i] * std::exp(-d / p.Gamma[i]);
    return c0 * decay + prod * (1.0 - decay) / p.lambda;
}

double step_change_conc(const PathwayProduction& p, double eps_old,
                        double eps_new, double t)
{
    // The material at the surface now sat at depth eps_new * t at the change,
    // in the old steady profile, then rose at eps_new.
    const double d0 = eps_new * t;
    const double c0 = steady_state_conc(p, eps_old, d0);
    const double decay = std::exp(-p.lambda * t);
    double sum = 0.0;
    for (int i = 0; i < 4; ++i)
    {
        const double G = p.Gamma[i];
        const double denom = eps_new / G + p.lambda;
        const double term = std::exp(-(d0 - eps_new * t) / G)
                          - std::exp(-d0 / G) * decay;
        sum += p.P[i] * term / denom;
    }
    return c0 * decay + sum;
}

double exposure_conc(const PathwayProduction& p, double t)
{
    return buried_conc(p, 0.0, 0.0, t);
}

double tau_eff(const PathwayProduction& p, double eps)
{
    return steady_state_conc(p, eps, 0.0) / p.total();
}

double muon_share_of_inherited(const PathwayProduction& p, double eps)
{
    const double total = steady_state_conc(p, eps, 0.0);
    const double sp = p.P[0] * p.Gamma[0] / (eps + p.Gamma[0] * p.lambda);
    return total > 0.0 ? 1.0 - sp / total : kNaN;
}

double apparent_eff_erate(const PathwayProduction& p, double conc,
                          double lo, double hi)
{
    if (!(conc > 0.0) || !std::isfinite(conc)) return kNaN;
    const double c_lo = steady_state_conc(p, lo, 0.0);   // highest conc
    const double c_hi = steady_state_conc(p, hi, 0.0);   // lowest conc
    if (conc > c_lo || conc < c_hi) return kNaN;
    double a = std::log(lo), b = std::log(hi);
    for (int it = 0; it < 200; ++it)
    {
        const double m = 0.5 * (a + b);
        if (steady_state_conc(p, std::exp(m), 0.0) > conc) a = m; else b = m;
        if (b - a < 1e-13) break;
    }
    return std::exp(0.5 * (a + b));
}

double tau_crossover_eff_erate(const PathwayProduction& a,
                               const PathwayProduction& b,
                               double lo, double hi)
{
    auto f = [&](double le) { const double e = std::exp(le);
                              return tau_eff(a, e) - tau_eff(b, e); };
    const int n = 400;
    double x0 = std::log(lo), f0 = f(x0);
    for (int i = 1; i <= n; ++i)
    {
        const double x1 = std::log(lo) + (std::log(hi) - std::log(lo)) * i / n;
        const double f1 = f(x1);
        if ((f0 < 0.0) != (f1 < 0.0))
        {
            double l = x0, r = x1, fl = f0;
            for (int it = 0; it < 200; ++it)
            {
                const double m = 0.5 * (l + r), fm = f(m);
                if ((fm < 0.0) == (fl < 0.0)) { l = m; fl = fm; } else r = m;
                if (r - l < 1e-13) break;
            }
            return std::exp(0.5 * (l + r));
        }
        x0 = x1; f0 = f1;
    }
    return kNaN;
}

// ---- the sweep -------------------------------------------------------------

namespace
{

struct Triple { double v[3]; };   // Be10, Al26, C14

std::string choice_cols(const ProductionChoice& c, const SiteProduction& s,
                        const std::string& site_name)
{
    return c.scaling_scheme + "," + c.muon_scheme + "," + s.atmosphere_used + "," +
           site_name + "," + fmt(s.site.latitude_deg) + "," +
           fmt(s.site.longitude_deg) + "," + fmt(s.site.elevation_m) + "," +
           fmt(s.pressure_hpa);
}
const char* kChoiceHeader =
    "scaling_scheme,muon_scheme,atmosphere_used,site,latitude_deg,longitude_deg,"
    "elevation_m,pressure_hpa";

// Shared output for one mixed sample against its reference.
struct SampleOut
{
    std::string text;
    bool inversion_failed = false;
};

SampleOut sample_columns(const SiteProduction& src, const Triple& n,
                         const Triple& ref, double rho,
                         const DetectabilitySettings& s)
{
    SampleOut o;
    std::ostringstream os;
    double eapp[3];
    for (int k = 0; k < 3; ++k)
    {
        eapp[k] = eff_to_mm_kyr(apparent_eff_erate(src.nuclide[k], n.v[k]), rho);
        if (!std::isfinite(eapp[k])) o.inversion_failed = true;
    }
    const double d10 = rel(n.v[0], ref.v[0]);
    const double d26 = rel(n.v[1], ref.v[1]);
    const double d14 = rel(n.v[2], ref.v[2]);
    const double r14 = n.v[2] / n.v[0], r14_ref = ref.v[2] / ref.v[0];
    const double r26 = n.v[1] / n.v[0], r26_ref = ref.v[1] / ref.v[0];
    const double dr14 = rel(r14, r14_ref), dr26 = rel(r26, r26_ref);
    const double P10 = src.nuclide[0].total(), P26 = src.nuclide[1].total(),
                 P14 = src.nuclide[2].total();

    const double s10 = s.be10_relative_uncertainty, s14 = s.c14_relative_uncertainty,
                 s26 = s.al26_relative_uncertainty, buf = s.detection_buffer;
    const bool has10 = s10 >= 0.0, has14 = s14 >= 0.0, has26 = s26 >= 0.0;
    const double lim14 = std::sqrt((has10 ? s10 * s10 : 0.0) + (has14 ? s14 * s14 : 0.0)) + buf;
    const double lim26 = std::sqrt((has10 ? s10 * s10 : 0.0) + (has26 ? s26 * s26 : 0.0)) + buf;

    os << fmt(n.v[0]) << "," << fmt(n.v[1]) << "," << fmt(n.v[2]) << ","
       << fmt(d10) << "," << fmt(d26) << "," << fmt(d14) << ","
       << fmt(r14) << "," << fmt(dr14) << "," << fmt(r26) << "," << fmt(dr26) << ","
       << fmt(eapp[0]) << "," << fmt(eapp[1]) << "," << fmt(eapp[2]) << ","
       << fmt(eapp[2] / eapp[0]) << "," << fmt(eapp[1] / eapp[0]) << ","
       << fmt(n.v[0] / P10) << "," << fmt((n.v[2] / P14) / (n.v[0] / P10)) << ","
       << fmt((n.v[1] / P26) / (n.v[0] / P10)) << ","
       << flag(has10, std::fabs(d10) > s10 + buf) << ","
       << flag(has10 && has14, std::fabs(dr14) > lim14) << ","
       << flag(has10 && has26, std::fabs(dr26) > lim26);
    o.text = os.str();
    return o;
}
const char* kSampleHeader =
    "N_Be10,N_Al26,N_C14,d_Be10,d_Al26,d_C14,"
    "ratio_C14_Be10,d_ratio_C14_Be10,ratio_Al26_Be10,d_ratio_Al26_Be10,"
    "eps_app_Be10_mm_kyr,eps_app_Al26_mm_kyr,eps_app_C14_mm_kyr,"
    "eps_app_ratio_C14_Be10,eps_app_ratio_Al26_Be10,"
    "norm_Be10,norm_ratio_C14_Be10,norm_ratio_Al26_Be10,"
    "detectable_Be10,detectable_ratio_C14_Be10,detectable_ratio_Al26_Be10";

void open_csv(std::ofstream& f, const std::string& path, bool append,
              const std::string& header)
{
    f.open(path, append ? std::ios::app : std::ios::trunc);
    if (!f) throw std::runtime_error("cannot open " + path + " for writing");
    if (!append) f << header << "\n";
}

}  // namespace

DetectabilityCounts run_detectability_sweep(const std::vector<NamedSite>& sites,
                                            const ProductionChoice& choice,
                                            const CrnNcData& nc,
                                            const DetectabilitySettings& s,
                                            const DetectabilityFiles& files,
                                            bool append)
{
    validate_production_choice(choice, nc);
    const double rho = s.rock_density_kg_m3;
    DetectabilityCounts counts;

    std::ofstream f_sum, f_sto, f_stp, f_ls, f_isl;
    open_csv(f_sum, files.summary_csv, append, std::string(kChoiceHeader) +
        ",S_Be10,S_Al26,S_C14,"
        "P_Be10_sp,P_Be10_mu1,P_Be10_mu2,P_Be10_mu3,"
        "P_C14_sp,P_C14_mu1,P_C14_mu2,P_C14_mu3,"
        "Gamma_Be10_mu1,Gamma_Be10_mu2,Gamma_Be10_mu3,"
        "Gamma_C14_mu1,Gamma_C14_mu2,Gamma_C14_mu3,"
        "crossover_C14_Be10_mm_kyr,erosion_rate_mm_kyr,"
        "tau_eff_Be10_yr,tau_eff_Al26_yr,tau_eff_C14_yr,"
        "muon_share_Be10,muon_share_Al26,muon_share_C14");
    open_csv(f_sto, files.storage_csv, append, std::string(kChoiceHeader) +
        ",erosion_rate_mm_kyr,store_elevation_drop_m,store_topo_shielding,"
        "P_store_over_P_source_Be10,P_store_over_P_source_C14,"
        "storage_depth_m,storage_time_yr,stored_fraction," + kSampleHeader);
    open_csv(f_stp, files.step_change_csv, append, std::string(kChoiceHeader) +
        ",erosion_rate_mm_kyr,step_factor,erosion_rate_new_mm_kyr,time_since_change_yr," +
        kSampleHeader);
    open_csv(f_ls, files.landslide_csv, append, std::string(kChoiceHeader) +
        ",erosion_rate_mm_kyr,landslide_depth_m,landslide_fraction," + kSampleHeader);
    open_csv(f_isl, files.island_csv, append, std::string(kChoiceHeader) +
        ",line,erosion_rate_mm_kyr,exposure_time_yr,N_Be10,N_Al26,N_C14,"
        "norm_Be10,norm_ratio_C14_Be10,norm_ratio_Al26_Be10");

    for (const NamedSite& ns : sites)
    {
        const SiteProduction src = build_site_production(ns.spec, choice, nc);
        const std::string cc = choice_cols(choice, src, ns.name);
        const double xover = eff_to_mm_kyr(
            tau_crossover_eff_erate(src.of(Nuclide::C14), src.of(Nuclide::Be10)), rho);

        // ---- summary ----
        for (double e_mm : s.erosion_rates_mm_kyr)
        {
            const double e = mm_kyr_to_eff(e_mm, rho);
            const PathwayProduction& b = src.of(Nuclide::Be10);
            const PathwayProduction& c = src.of(Nuclide::C14);
            f_sum << cc << "," << fmt(src.scaling[0]) << "," << fmt(src.scaling[1]) << ","
                  << fmt(src.scaling[2]);
            for (int i = 0; i < 4; ++i) f_sum << "," << fmt(b.P[i]);
            for (int i = 0; i < 4; ++i) f_sum << "," << fmt(c.P[i]);
            for (int i = 1; i < 4; ++i) f_sum << "," << fmt(b.Gamma[i]);
            for (int i = 1; i < 4; ++i) f_sum << "," << fmt(c.Gamma[i]);
            f_sum << "," << fmt(xover) << "," << fmt(e_mm);
            for (int k = 0; k < 3; ++k) f_sum << "," << fmt(tau_eff(src.nuclide[k], e));
            for (int k = 0; k < 3; ++k)
                f_sum << "," << fmt(muon_share_of_inherited(src.nuclide[k], e));
            f_sum << "\n";
        }

        // ---- island: steady-erosion and constant-exposure lines ----
        {
            const double P10 = src.nuclide[0].total(), P26 = src.nuclide[1].total(),
                         P14 = src.nuclide[2].total();
            auto row = [&](const char* line, double e_mm, double t, const Triple& n)
            {
                f_isl << cc << "," << line << "," << fmt(e_mm) << "," << fmt(t) << ","
                      << fmt(n.v[0]) << "," << fmt(n.v[1]) << "," << fmt(n.v[2]) << ","
                      << fmt(n.v[0] / P10) << ","
                      << fmt((n.v[2] / P14) / (n.v[0] / P10)) << ","
                      << fmt((n.v[1] / P26) / (n.v[0] / P10)) << "\n";
                ++counts.n_island;
            };
            for (int i = 0; i <= 80; ++i)
            {
                const double e_mm = std::pow(10.0, -2.0 + 7.0 * i / 80.0);  // 0.01..1e5
                const double e = mm_kyr_to_eff(e_mm, rho);
                Triple n{};
                for (int k = 0; k < 3; ++k) n.v[k] = steady_state_conc(src.nuclide[k], e);
                row("steady_erosion", e_mm, kNaN, n);
            }
            for (int i = 0; i <= 80; ++i)
            {
                const double t = std::pow(10.0, 1.0 + 6.5 * i / 80.0);     // 10 yr..30 Myr
                Triple n{};
                for (int k = 0; k < 3; ++k) n.v[k] = exposure_conc(src.nuclide[k], t);
                row("constant_exposure", kNaN, t, n);
            }
        }

        // ---- storage ----
        for (double drop : s.store_elevation_drops_m)
            for (double topo : s.store_topo_shielding)
            {
                // A store below sea level is not a valley floor; skip it.
                if (drop > 0.0 && ns.spec.elevation_m - drop < 0.0)
                {
                    ++counts.n_skipped_store_below_sea_level;
                    continue;
                }
                SiteSpec store_spec = ns.spec;
                store_spec.elevation_m    = ns.spec.elevation_m - drop;
                store_spec.topo_shielding = topo;
                const SiteProduction store = build_site_production(store_spec, choice, nc);
                const double ratio10 = store.nuclide[0].total() / src.nuclide[0].total();
                const double ratio14 = store.nuclide[2].total() / src.nuclide[2].total();

                for (double e_mm : s.erosion_rates_mm_kyr)
                {
                    const double e = mm_kyr_to_eff(e_mm, rho);
                    Triple ref{};
                    for (int k = 0; k < 3; ++k) ref.v[k] = steady_state_conc(src.nuclide[k], e);

                    for (double z_m : s.storage_depths_m)
                        for (double t : s.storage_times_yr)
                        {
                            const double d = metres_to_g_cm2(z_m, s.fill_density_kg_m3);
                            Triple stored{};
                            for (int k = 0; k < 3; ++k)
                                stored.v[k] = buried_conc(store.nuclide[k], ref.v[k], d, t);
                            for (double f : s.stored_fractions)
                            {
                                Triple mix{};
                                for (int k = 0; k < 3; ++k)
                                    mix.v[k] = f * stored.v[k] + (1.0 - f) * ref.v[k];
                                const SampleOut so = sample_columns(src, mix, ref, rho, s);
                                if (so.inversion_failed) ++counts.n_inversion_failures;
                                f_sto << cc << "," << fmt(e_mm) << "," << fmt(drop) << ","
                                      << fmt(topo) << "," << fmt(ratio10) << ","
                                      << fmt(ratio14) << "," << fmt(z_m) << "," << fmt(t)
                                      << "," << fmt(f) << "," << so.text << "\n";
                                ++counts.n_storage;
                            }
                        }
                }
            }

        // ---- step change ----
        for (double e_mm : s.erosion_rates_mm_kyr)
        {
            const double e = mm_kyr_to_eff(e_mm, rho);
            Triple ref{};
            for (int k = 0; k < 3; ++k) ref.v[k] = steady_state_conc(src.nuclide[k], e);
            for (double fac : s.step_change_factors)
                for (double t : s.step_change_times_yr)
                {
                    Triple n{};
                    for (int k = 0; k < 3; ++k)
                        n.v[k] = step_change_conc(src.nuclide[k], e, e * fac, t);
                    const SampleOut so = sample_columns(src, n, ref, rho, s);
                    if (so.inversion_failed) ++counts.n_inversion_failures;
                    f_stp << cc << "," << fmt(e_mm) << "," << fmt(fac) << ","
                          << fmt(e_mm * fac) << "," << fmt(t) << "," << so.text << "\n";
                    ++counts.n_step;
                }
        }

        // ---- landslide supply ----
        for (double e_mm : s.erosion_rates_mm_kyr)
        {
            const double e = mm_kyr_to_eff(e_mm, rho);
            Triple ref{};
            for (int k = 0; k < 3; ++k) ref.v[k] = steady_state_conc(src.nuclide[k], e);
            for (double D : s.landslide_depths_m)
            {
                const double d_bot = metres_to_g_cm2(D, rho);
                Triple slide{};
                for (int k = 0; k < 3; ++k)
                    slide.v[k] = steady_state_conc_depth_average(src.nuclide[k], e, 0.0, d_bot);
                for (double f : s.landslide_fractions)
                {
                    Triple mix{};
                    for (int k = 0; k < 3; ++k)
                        mix.v[k] = f * slide.v[k] + (1.0 - f) * ref.v[k];
                    const SampleOut so = sample_columns(src, mix, ref, rho, s);
                    if (so.inversion_failed) ++counts.n_inversion_failures;
                    f_ls << cc << "," << fmt(e_mm) << "," << fmt(D) << "," << fmt(f) << ","
                         << so.text << "\n";
                    ++counts.n_landslide;
                }
            }
        }
    }
    return counts;
}

}  // namespace cosmo_storage
}  // namespace lsdtt
