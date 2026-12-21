// test_spectral_slope_band.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
//
// -----------------------------------------------------------------------------
// Tests for the spectral slope -> Hurst exponent / fractal dimension helpers
// and the wavelength-band spectral-slope fit (lsdtt_raster_spectral_cpu.hpp),
// plan WP A5.
//
// Convention under test: beta = -(slope of log10 PSD against log10 f) of the
// radially averaged 2D power spectrum. For a self-affine surface the 2D PSD
// falls as |f|^-(2H + 2), so H = (beta - 2)/2 and D_f = 3 - H.
//
// Modes (argv[1]):
//   formulas      spectral_hurst_from_beta / spectral_fractal_dimension_from_beta
//                 bitwise equal to (beta - 2)/2 and 3 - that, for several beta
//                 (inside and outside 2 < beta < 4: nothing is clamped), NaN
//                 propagates.
//   exact         binned vectors with PSD = C f^-beta exactly: the band fit
//                 returns beta within 1e-12, r^2 within 1e-12 of 1, standard
//                 error within its rounding bound (~1e-7, see
//                 check_fit_values), n_bins = the bins inside the band (both
//                 edges inclusive, on dyadic wavelengths exact in double),
//                 the frequency / wavelength range of those bins, and H and
//                 D_f bitwise from beta. Bins with psd <= 0 are skipped. Fewer
//                 than 3 bins: NaN fit, n_bins reported. Mismatched vector
//                 lengths are refused.
//   validation    every invalid band refused with its message: min >= max,
//                 non-positive, non-finite.
//   fbm           fractional Brownian surfaces (generate_power_law_fractal_surface_fft,
//                 beta = 2H + 2, the generator of the A3 Holder fbm test),
//                 256^2 at 1 m, H = 0.3, 0.5, 0.7, 20 seeds each, through
//                 full_spectral_analysis; band fit over 4-64 m. Mean fitted beta
//                 within 4 measured standard errors of the measured mean, and
//                 increasing with H. Exit 77 without FFTW.
//   threads       on one fBm surface, the band fit (and the binned rows it
//                 reads) bitwise identical at 1 and 4 threads, and with 1 vs 3
//                 background iterations and another background seed: the fit
//                 reads only the observed binned PSD. Exit 77 without FFTW.
//
// Usage: lsdtt-test-spectral-slope-band <mode>
// Prints one line per failed check and a final "RESULT: PASS|FAIL".
// -----------------------------------------------------------------------------

#include <algorithm>
#include <cmath>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "../../src/cpu/lsdtt_raster_cpu.hpp"
#include "../../src/cpu/lsdtt_raster_spectral_cpu.hpp"
#include "../../src/cpu/lsdtt_raster_synthetic_surfaces_cpu.hpp"

using namespace lsdtt;

namespace
{

int g_failures = 0;
int g_checks   = 0;

void check(bool ok, const std::string& what)
{
    ++g_checks;
    if (!ok)
    {
        ++g_failures;
        std::cout << "FAIL: " << what << "\n";
    }
}

std::string fmt(double v, int prec = 9)
{
    std::ostringstream s;
    s << std::setprecision(prec) << v;
    return s.str();
}

// Bitwise equality of two doubles (NaN equal to the same NaN).
bool same_bits(double a, double b)
{
    return std::memcmp(&a, &b, sizeof(double)) == 0;
}

bool same_bits(const std::vector<double>& a, const std::vector<double>& b)
{
    return a.size() == b.size() &&
           (a.empty() || std::memcmp(a.data(), b.data(), a.size() * sizeof(double)) == 0);
}

bool same_fit(const lsdtt_spectral_band_fit_result& a, const lsdtt_spectral_band_fit_result& b)
{
    return a.n_bins == b.n_bins &&
           same_bits(a.min_wavelength_metres, b.min_wavelength_metres) &&
           same_bits(a.max_wavelength_metres, b.max_wavelength_metres) &&
           same_bits(a.min_frequency_used, b.min_frequency_used) &&
           same_bits(a.max_frequency_used, b.max_frequency_used) &&
           same_bits(a.min_wavelength_used, b.min_wavelength_used) &&
           same_bits(a.max_wavelength_used, b.max_wavelength_used) &&
           same_bits(a.beta, b.beta) &&
           same_bits(a.beta_standard_error, b.beta_standard_error) &&
           same_bits(a.r_squared, b.r_squared) &&
           same_bits(a.hurst_exponent, b.hurst_exponent) &&
           same_bits(a.fractal_dimension, b.fractal_dimension);
}

// Binned spectrum with PSD = C f^-beta at the given frequencies; wavelength
// stored as 1/f, as full_spectral_analysis stores it.
lsdtt_spectral_binned_result power_law_bins(const std::vector<double>& f, double C, double beta)
{
    lsdtt_spectral_binned_result b;
    b.frequency = f;
    for (double fi : f)
    {
        b.wavelength.push_back(1.0 / fi);
        b.psd.push_back(C * std::pow(fi, -beta));
    }
    return b;
}

// =============================================================================
// formulas
// =============================================================================
void run_formulas()
{
    const double nan = std::numeric_limits<double>::quiet_NaN();
    for (double beta : {2.0, 2.6, 3.0, 3.4, 4.0, 2.123456789, 3.987654321, 1.5, 4.5, 0.0, -1.0})
    {
        const double H  = spectral_hurst_from_beta(beta);
        const double Df = spectral_fractal_dimension_from_beta(beta);
        const double H_ref  = (beta - 2.0) / 2.0;
        const double Df_ref = 3.0 - H_ref;
        check(same_bits(H, H_ref), "H(" + fmt(beta) + ") bitwise (beta - 2)/2: got " + fmt(H, 17));
        check(same_bits(Df, Df_ref), "D_f(" + fmt(beta) + ") bitwise 3 - H: got " + fmt(Df, 17));
        std::cout << "  beta " << fmt(beta) << ": H " << fmt(H, 17) << " D_f " << fmt(Df, 17) << "\n";
    }
    // Dyadic cases, exact in double: beta = 2.5 -> H 0.25, D_f 2.75.
    check(spectral_hurst_from_beta(2.5) == 0.25, "H(2.5) == 0.25");
    check(spectral_fractal_dimension_from_beta(2.5) == 2.75, "D_f(2.5) == 2.75");
    check(spectral_hurst_from_beta(4.0) == 1.0, "H(4) == 1");
    check(spectral_fractal_dimension_from_beta(2.0) == 3.0, "D_f(2) == 3");
    // Not clamped outside 2 < beta < 4.
    check(spectral_hurst_from_beta(1.0) == -0.5, "H(1) == -0.5 (not clamped)");
    check(spectral_fractal_dimension_from_beta(5.0) == 1.5, "D_f(5) == 1.5 (not clamped)");
    check(std::isnan(spectral_hurst_from_beta(nan)), "H(NaN) is NaN");
    check(std::isnan(spectral_fractal_dimension_from_beta(nan)), "D_f(NaN) is NaN");
}

// =============================================================================
// exact
// =============================================================================
void check_fit_values(const lsdtt_spectral_band_fit_result& r, double beta,
                      const std::string& label)
{
    check(std::fabs(r.beta - beta) <= 1e-12,
          label + ": beta " + fmt(r.beta, 17) + " within 1e-12 of " + fmt(beta));
    check(std::fabs(r.r_squared - 1.0) <= 1e-12,
          label + ": r^2 " + fmt(r.r_squared, 17) + " within 1e-12 of 1");
    // compute_linear_regression forms sse = syy - slope sxy, which on exact
    // data cancels to a few double roundings of syy (unit roundoff 2^-53),
    // and SE = sqrt(sse / ((n - 2) sxx)). With syy = beta^2 sxx on an exact
    // power law, SE <= beta sqrt(k u / (n - 2)); k = 64 is the bound used
    // (the largest measured here is k ~ 2: 2.6e-8 at beta 3, n = 5).
    const double se_bound =
        std::fabs(beta) * std::sqrt(64.0 * std::ldexp(1.0, -53) / static_cast<double>(r.n_bins - 2));
    check(r.beta_standard_error >= 0.0 && r.beta_standard_error <= se_bound,
          label + ": standard error " + fmt(r.beta_standard_error, 6) + " <= rounding bound " + fmt(se_bound, 6));
    check(same_bits(r.hurst_exponent, spectral_hurst_from_beta(r.beta)),
          label + ": H bitwise from beta");
    check(same_bits(r.fractal_dimension, spectral_fractal_dimension_from_beta(r.beta)),
          label + ": D_f bitwise from beta");
}

void run_exact()
{
    // Dyadic grid: wavelengths 256, 128, ..., 2 m, exact in double, so the band
    // edges can be hit exactly and inclusion tested.
    std::vector<double> dyadic_f;
    for (int k = 8; k >= 1; --k) dyadic_f.push_back(std::ldexp(1.0, -k));   // 1/256 .. 1/2

    for (double beta : {2.6, 3.0, 3.4})
        for (double C : {1.0, 3.7e-4, 52.0})
        {
            const lsdtt_spectral_binned_result b = power_law_bins(dyadic_f, C, beta);
            const std::string label = "dyadic beta " + fmt(beta) + " C " + fmt(C);

            // [4, 64] inclusive: 64, 32, 16, 8, 4 -> 5 bins.
            const lsdtt_spectral_band_fit_result r = fit_spectral_slope_in_wavelength_band(b, 4.0, 64.0);
            check(r.n_bins == 5, label + " [4,64]: n_bins " + std::to_string(r.n_bins) + " == 5 (edges inclusive)");
            check(r.min_wavelength_used == 4.0 && r.max_wavelength_used == 64.0,
                  label + " [4,64]: wavelengths used [4, 64]");
            check(r.min_frequency_used == 0.015625 && r.max_frequency_used == 0.25,
                  label + " [4,64]: frequencies used [1/64, 1/4]");
            check(r.min_wavelength_metres == 4.0 && r.max_wavelength_metres == 64.0,
                  label + " [4,64]: band requested recorded");
            check_fit_values(r, beta, label + " [4,64]");

            // Just inside both edges: 32, 16, 8 -> 3 bins.
            const lsdtt_spectral_band_fit_result r3 =
                fit_spectral_slope_in_wavelength_band(b, std::nextafter(4.0, 5.0), std::nextafter(64.0, 0.0));
            check(r3.n_bins == 3, label + " (4,64): n_bins " + std::to_string(r3.n_bins) + " == 3 (edges excluded)");
            check(r3.min_wavelength_used == 8.0 && r3.max_wavelength_used == 32.0,
                  label + " (4,64): wavelengths used [8, 32]");
            check_fit_values(r3, beta, label + " (4,64)");

            // Whole grid.
            const lsdtt_spectral_binned_result& bb = b;
            const lsdtt_spectral_band_fit_result rall = fit_spectral_slope_in_wavelength_band(bb, 2.0, 256.0);
            check(rall.n_bins == 8, label + " [2,256]: n_bins == 8");
            check_fit_values(rall, beta, label + " [2,256]");
        }

    // Non-dyadic log-spaced grid, 21 bins, f = 10^(-2 + 0.1 i).
    {
        std::vector<double> f;
        for (int i = 0; i <= 20; ++i) f.push_back(std::pow(10.0, -2.0 + 0.1 * i));
        const double beta = 2.85;
        const lsdtt_spectral_binned_result b = power_law_bins(f, 0.01, beta);
        const double lo = 3.0, hi = 70.0;
        std::size_t expected = 0;
        for (double w : b.wavelength) if (w >= lo && w <= hi) ++expected;
        const lsdtt_spectral_band_fit_result r = fit_spectral_slope_in_wavelength_band(b, lo, hi);
        check(r.n_bins == expected, "log grid [3,70]: n_bins " + std::to_string(r.n_bins) +
              " == brute-force count " + std::to_string(expected));
        check_fit_values(r, beta, "log grid [3,70]");
        std::cout << "  log grid beta 2.85: fitted " << fmt(r.beta, 17) << " r^2 " << fmt(r.r_squared, 17)
                  << " se " << fmt(r.beta_standard_error, 6) << " n_bins " << r.n_bins << "\n";
    }

    // A bin with psd 0 or NaN inside the band is skipped, not fitted.
    {
        std::vector<double> f(dyadic_f);
        lsdtt_spectral_binned_result b = power_law_bins(f, 1.0, 3.0);
        b.psd[3] = 0.0;                                        // wavelength 32
        b.psd[4] = std::numeric_limits<double>::quiet_NaN();   // wavelength 16
        const lsdtt_spectral_band_fit_result r = fit_spectral_slope_in_wavelength_band(b, 4.0, 64.0);
        check(r.n_bins == 3, "psd 0 / NaN bins skipped: n_bins " + std::to_string(r.n_bins) + " == 3");
        check_fit_values(r, 3.0, "psd 0 / NaN bins skipped");
    }

    // Fewer than 3 bins: NaN fit, n_bins and range still reported.
    {
        const lsdtt_spectral_binned_result b = power_law_bins(dyadic_f, 1.0, 3.0);
        const lsdtt_spectral_band_fit_result r2 = fit_spectral_slope_in_wavelength_band(b, 4.0, 8.0);
        check(r2.n_bins == 2, "[4,8]: n_bins == 2");
        check(r2.min_wavelength_used == 4.0 && r2.max_wavelength_used == 8.0, "[4,8]: wavelengths used [4, 8]");
        check(std::isnan(r2.beta) && std::isnan(r2.beta_standard_error) && std::isnan(r2.r_squared) &&
              std::isnan(r2.hurst_exponent) && std::isnan(r2.fractal_dimension),
              "[4,8]: 2 bins -> beta, se, r^2, H, D_f all NaN");

        const lsdtt_spectral_band_fit_result r1 = fit_spectral_slope_in_wavelength_band(b, 5.0, 12.0);
        check(r1.n_bins == 1, "[5,12]: n_bins == 1");
        check(std::isnan(r1.beta), "[5,12]: 1 bin -> beta NaN");

        const lsdtt_spectral_band_fit_result r0 = fit_spectral_slope_in_wavelength_band(b, 5.0, 7.0);
        check(r0.n_bins == 0, "[5,7]: n_bins == 0");
        check(std::isnan(r0.beta) && std::isnan(r0.min_wavelength_used) && std::isnan(r0.max_frequency_used),
              "[5,7]: 0 bins -> beta and ranges NaN");
        check(r0.min_wavelength_metres == 5.0 && r0.max_wavelength_metres == 7.0,
              "[5,7]: band requested recorded");
    }

    // Mismatched lengths refused.
    {
        lsdtt_spectral_binned_result b = power_law_bins(dyadic_f, 1.0, 3.0);
        b.wavelength.pop_back();
        bool threw = false;
        try { (void)fit_spectral_slope_in_wavelength_band(b, 4.0, 64.0); }
        catch (const std::invalid_argument&) { threw = true; }
        check(threw, "mismatched wavelength length refused");
    }
}

// =============================================================================
// validation
// =============================================================================
void expect_refused(double lo, double hi, const std::string& message)
{
    std::string got;
    try { validate_spectral_slope_band(lo, hi); }
    catch (const std::invalid_argument& e) { got = e.what(); }
    check(got == message, "validate(" + fmt(lo) + ", " + fmt(hi) + "): expected \"" + message +
          "\", got \"" + got + "\"");

    // The fit refuses the same band with the same message.
    const lsdtt_spectral_binned_result b = power_law_bins({0.25, 0.125, 0.0625}, 1.0, 3.0);
    std::string got_fit;
    try { (void)fit_spectral_slope_in_wavelength_band(b, lo, hi); }
    catch (const std::invalid_argument& e) { got_fit = e.what(); }
    check(got_fit == message, "fit(" + fmt(lo) + ", " + fmt(hi) + ") refused with the same message");
}

void run_validation()
{
    const double inf = std::numeric_limits<double>::infinity();
    const double nan = std::numeric_limits<double>::quiet_NaN();
    expect_refused(64.0, 4.0,
        "spectral_slope_min_wavelength_metres (64) must be less than spectral_slope_max_wavelength_metres (4)");
    expect_refused(8.0, 8.0,
        "spectral_slope_min_wavelength_metres (8) must be less than spectral_slope_max_wavelength_metres (8)");
    expect_refused(0.0, 64.0, "spectral_slope_min_wavelength_metres must be finite and > 0 (got 0)");
    expect_refused(-2.0, 64.0, "spectral_slope_min_wavelength_metres must be finite and > 0 (got -2)");
    expect_refused(4.0, 0.0, "spectral_slope_max_wavelength_metres must be finite and > 0 (got 0)");
    expect_refused(4.0, -64.0, "spectral_slope_max_wavelength_metres must be finite and > 0 (got -64)");
    expect_refused(nan, 64.0, "spectral_slope_min_wavelength_metres must be finite and > 0 (got nan)");
    expect_refused(4.0, inf, "spectral_slope_max_wavelength_metres must be finite and > 0 (got inf)");
    expect_refused(-inf, 64.0, "spectral_slope_min_wavelength_metres must be finite and > 0 (got -inf)");

    bool ok = true;
    try { validate_spectral_slope_band(4.0, 64.0); validate_spectral_slope_band(0.5, 0.5000001); }
    catch (const std::exception&) { ok = false; }
    check(ok, "valid bands accepted");
}

// =============================================================================
// fbm
// =============================================================================
#ifdef LSDTT_HAS_FFTW
lsdtt_spectral_analysis_result analyse(const lsdtt_raster_cpu& dem, int n_threads,
                                       int n_background_iterations = 1, int background_seed = -1)
{
    lsdtt_spectral_analysis_options o;
    o.log_bin_width           = 0.05;   // the lsdtt-spectral-analysis default
    o.n_background_iterations = n_background_iterations;
    o.background_seed         = background_seed;
    o.n_threads               = n_threads;
    return full_spectral_analysis(dem, o);
}
#endif

// The band: 4-64 m on a 256^2 grid at 1 m. The Holder default radii are
// 1-16 pixels; a radius delta spans wavelengths of about 4 delta (a full
// cycle across the (2 delta + 1) window), so 4-64 m is that range. It also
// stays clear of the highest-frequency bins (wavelength 2-4 m, where the
// window, the detrend and the Nyquist cut bend the periodogram) and of the
// longest wavelengths (> 64 m = a quarter of the tile), which hold few
// periodogram cells and the most window leakage.
constexpr double k_band_min = 4.0;
constexpr double k_band_max = 64.0;

int run_fbm()
{
#ifndef LSDTT_HAS_FFTW
    std::cout << "fbm: built without FFTW; skipping\n";
    return 77;
#else
    const int n = 256, n_seeds = 20;
    // MEASURED on 2026-12-04 (Release, this driver, seeds 1..20, 256^2 at 1 m,
    // log_bin_width 0.05, n_background_iterations 1, band 4-64 m): the mean
    // over seeds of the band-fit beta, its seed-to-seed sd and standard error
    // (sd / sqrt 20).
    //
    //   H    2H+2  mean beta  sd      SE       bias vs 2H+2  H from beta (SE)   bias vs H
    //   0.3  2.6   2.579030   0.1078  0.02410  -0.02097      0.289515 (0.0121)  -0.010485
    //   0.5  3.0   2.987413   0.1063  0.02377  -0.012587     0.493706 (0.0119)  -0.006294
    //   0.7  3.4   3.396799   0.1052  0.02353  -0.003201     0.698400 (0.0118)  -0.001600
    //
    // Every seed has 25 bins in the band; mean r^2 0.984 / 0.988 / 0.991; mean
    // per-fit standard error 0.065. The biases against 2H + 2 are each within
    // one SE of zero. (Report only, same runs: mean rollover beta 2.692 /
    // 3.096 / 3.499; mean sub-rollover beta 2.307 / 2.626 / 2.855, with the
    // sub-rollover fit unusable and the fallback taken in 2 / 1 / 1 of 20 seeds.)
    //
    // The band is centred on the MEASURED mean, half-width 4 measured standard
    // errors, |mean beta - measured mean| <= 4 SE; the bias against 2H + 2 is
    // recorded, not asserted. The ordering of the three means is also asserted.
    struct fbm_band { double H, measured_mean, measured_se; };
    const std::vector<fbm_band> bands = {
        {0.3, 2.579030, 0.02410},
        {0.5, 2.987413, 0.02377},
        {0.7, 3.396799, 0.02353},
    };
    double previous_mean = -1.0;
    for (const fbm_band& b : bands)
    {
        const double beta_true = 2.0 * b.H + 2.0;
        std::vector<double> betas;
        std::size_t n_bins_first = 0;
        double rsq_sum = 0.0, se_sum = 0.0, roll_sum = 0.0, sub_sum = 0.0;
        int n_sub_fallback = 0;
        for (int seed = 1; seed <= n_seeds; ++seed)
        {
            const lsdtt_raster_cpu dem =
                generate_power_law_fractal_surface_fft(n, n, 1.0, seed, beta_true, 0.0, 1.0, 0);
            const lsdtt_spectral_analysis_result res = analyse(dem, 0);
            const lsdtt_spectral_band_fit_result fit =
                fit_spectral_slope_in_wavelength_band(res.binned, k_band_min, k_band_max);
            if (seed == 1) n_bins_first = fit.n_bins;
            check(fit.n_bins == n_bins_first && fit.n_bins >= k_spectral_band_fit_min_bins,
                  "fbm H=" + fmt(b.H) + " seed " + std::to_string(seed) + ": n_bins " +
                  std::to_string(fit.n_bins) + " (same for every seed, >= 3)");
            check(std::isfinite(fit.beta), "fbm H=" + fmt(b.H) + " seed " + std::to_string(seed) + ": finite beta");
            betas.push_back(fit.beta);
            rsq_sum += fit.r_squared;
            se_sum  += fit.beta_standard_error;
            roll_sum += res.rollover_beta;
            sub_sum  += res.sub_rollover_beta;
            if (res.sub_rollover_beta_source != spectral_sub_rollover_beta_source::sub_rollover_fit)
                ++n_sub_fallback;
        }
        double mean = 0.0;
        for (double v : betas) mean += v;
        mean /= n_seeds;
        double var = 0.0;
        for (double v : betas) var += (v - mean) * (v - mean);
        const double sd = std::sqrt(var / (n_seeds - 1));
        const double se = sd / std::sqrt(static_cast<double>(n_seeds));
        const double mn = *std::min_element(betas.begin(), betas.end());
        const double mx = *std::max_element(betas.begin(), betas.end());
        const double mean_H = spectral_hurst_from_beta(mean);   // linear, so = mean of per-seed H
        const double tol = 4.0 * b.measured_se;
        std::cout << "  fbm H=" << b.H << " (2H+2 = " << beta_true << "): n_bins " << n_bins_first
                  << " mean beta " << fmt(mean, 7) << " sd " << fmt(sd, 4) << " se " << fmt(se, 4)
                  << " range [" << fmt(mn, 5) << ", " << fmt(mx, 5) << "] bias " << fmt(mean - beta_true, 5)
                  << "; H from beta " << fmt(mean_H, 6) << " sd " << fmt(sd / 2.0, 4) << " se "
                  << fmt(se / 2.0, 4) << " bias " << fmt(mean_H - b.H, 5)
                  << "; mean r^2 " << fmt(rsq_sum / n_seeds, 5) << " mean fit se " << fmt(se_sum / n_seeds, 4)
                  << "; band " << fmt(b.measured_mean, 7) << " +- " << fmt(tol, 4)
                  << "; report: mean rollover beta " << fmt(roll_sum / n_seeds, 5)
                  << ", mean sub-rollover beta " << fmt(sub_sum / n_seeds, 5)
                  << " (" << n_sub_fallback << " fallbacks)\n";
        check(std::fabs(mean - b.measured_mean) <= tol,
              "fbm H=" + fmt(b.H) + ": mean band-fit beta within 4 measured standard errors of the measured mean");
        check(mean > previous_mean, "fbm H=" + fmt(b.H) + ": mean band-fit beta increases with H");
        previous_mean = mean;
    }
    return 0;
#endif
}

// =============================================================================
// threads
// =============================================================================
int run_threads()
{
#ifndef LSDTT_HAS_FFTW
    std::cout << "threads: built without FFTW; skipping\n";
    return 77;
#else
    for (double H : {0.3, 0.7})
    {
        const lsdtt_raster_cpu dem =
            generate_power_law_fractal_surface_fft(256, 256, 1.0, 7, 2.0 * H + 2.0, 0.0, 1.0, 0);
        const lsdtt_spectral_analysis_result r1 = analyse(dem, 1);
        const lsdtt_spectral_analysis_result r4 = analyse(dem, 4);
        const lsdtt_spectral_analysis_result rb = analyse(dem, 4, 3, 12345);
        const std::string label = "H=" + fmt(H);
        for (const auto* other : {&r4, &rb})
        {
            const std::string what = label + (other == &r4 ? " 1 vs 4 threads" : " 1 vs 3 background iterations, seed 12345");
            check(same_bits(r1.binned.frequency, other->binned.frequency) &&
                  same_bits(r1.binned.wavelength, other->binned.wavelength) &&
                  same_bits(r1.binned.psd, other->binned.psd),
                  what + ": binned frequency / wavelength / psd bitwise identical");
            const std::vector<std::pair<double, double>> test_bands = {{4.0, 64.0}, {2.0, 16.0}, {10.0, 100.0}};
            for (const auto& band : test_bands)
            {
                const lsdtt_spectral_band_fit_result a =
                    fit_spectral_slope_in_wavelength_band(r1.binned, band.first, band.second);
                const lsdtt_spectral_band_fit_result c =
                    fit_spectral_slope_in_wavelength_band(other->binned, band.first, band.second);
                check(same_fit(a, c), what + " band [" + fmt(band.first) + "," + fmt(band.second) +
                      "]: fit bitwise identical (beta " + fmt(a.beta, 17) + ")");
            }
        }
        check(same_bits(r1.rollover_beta, r4.rollover_beta) &&
              same_bits(r1.sub_rollover_beta, r4.sub_rollover_beta),
              label + " 1 vs 4 threads: rollover and sub-rollover beta bitwise identical");
    }
    return 0;
#endif
}

} // namespace

int main(int argc, char* argv[])
{
    const std::string mode = (argc > 1) ? argv[1] : "";
    try
    {
        if (mode == "formulas")        run_formulas();
        else if (mode == "exact")      run_exact();
        else if (mode == "validation") run_validation();
        else if (mode == "fbm")
        {
            if (run_fbm() == 77) return 77;
        }
        else if (mode == "threads")
        {
            if (run_threads() == 77) return 77;
        }
        else
        {
            std::cerr << "Usage: lsdtt-test-spectral-slope-band "
                         "<formulas|exact|validation|fbm|threads>\n";
            return 2;
        }
    }
    catch (const std::exception& e)
    {
        std::cout << "FAIL: unexpected exception: " << e.what() << "\n";
        ++g_failures;
    }

    std::cout << mode << ": " << (g_checks - g_failures) << " / " << g_checks
              << " checks passed\n";
    std::cout << "RESULT: " << (g_failures == 0 ? "PASS" : "FAIL") << "\n";
    return g_failures == 0 ? 0 : 1;
}
