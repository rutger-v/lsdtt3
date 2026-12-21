// lsdtt_cosmo_storage_well_mixed_cpu.hpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html
//
// -----------------------------------------------------------------------------
// well_mixed storage model of the cosmogenic sand-storage tracer: the
// analytical benchmark and null model. Stores are well mixed; there is no
// stratigraphy. Two published forms:
//
// YANITES BUCKET (Yanites, Tucker & Anderson 2009, JGR 114, F01007, eqs. 4-12
// and 29). One store per link holding the valley sediment: width
//   w = valley_to_channel_width_ratio * width_coefficient * A^width_exponent
// and thickness h = storage_depth_coefficient * A^storage_depth_exponent (A in
// m^2) at every pixel of the link, mass V = sum w h (flow length) rho_fill.
// It releases V / tau a year with tau = V / (mean bulk load leaving the link),
// so it holds V at steady state. Production is averaged over h (their
// P = P0 (z*/h)(1 - e^{-h/z*}), per pathway here).
//
// LAUER & WILLENBRING (2010, JGR 115, F04018, eqs. 4-20). A floodplain at
// every channel pixel exchanges sand with the channel. Per pixel of valley
// length l, with channel length l * sinuosity:
//   exchange  e = c H f_s rho_b (l * sinuosity)   (lateral reworking, g/yr)
//   aggradation a = sigma B_f f_s rho_b l           (net loss to the valley fill)
//   floodplain mass M_f = B_f H f_s rho_b l
// with c the migration rate, H the bank height (= the storage depth law),
// B_f the floodplain width (= the width law), sigma the aggradation rate,
// f_s the floodplain fraction in the tracked class. Each year the channel
// gives up e + a of its flux, at its concentration, to the floodplain; the
// floodplain (a linear reservoir of mass M_f, residence M_f / (e + a),
// production averaged over H, decay) returns e / (e + a) of its outflow to the
// channel and loses a / (e + a) to the valley fill. The channel itself has no
// decay (their assumption). This gives t_exchange = B_f / (c sinuosity) and
// t_aggradation = H / sigma, their Table 3 timescales, and in the continuum
// limit their eqs. 17 and 20. With sigma = 0 and no lateral supply it is also
// the mass-transfer model of Pizzuto & Huffman (2025, WRR 61, e2024WR039273,
// eqs. 36-38): L_s = load / (c H f_s rho_b sinuosity), T_R = t_exchange.
//
// Material returned from a store counts as stored (Flux::stored).
// -----------------------------------------------------------------------------

#ifndef LSDTT_COSMO_STORAGE_WELL_MIXED_CPU_HPP
#define LSDTT_COSMO_STORAGE_WELL_MIXED_CPU_HPP

#include <array>
#include <cstdint>
#include <vector>

#include "lsdtt_cosmo_storage_detectability_cpu.hpp"
#include "lsdtt_cosmo_storage_network_cpu.hpp"

namespace lsdtt
{
namespace cosmo_storage
{

enum class WellMixedForm { yanites_bucket, lauer_willenbring };

struct WellMixedParams
{
    WellMixedForm form = WellMixedForm::lauer_willenbring;
    // Store width (Yanites w, Lauer & Willenbring B_f), the reach_capacity
    // width law times the valley/channel ratio.
    double width_coefficient = 1.1265e-3;          // A in m^2
    double width_exponent = 0.4466;
    double valley_to_channel_width_ratio = 10.0;
    // Store thickness (Yanites h, Lauer & Willenbring H), A in m^2.
    double storage_depth_coefficient = 2.0;
    double storage_depth_exponent = 0.0;
    double fill_density_kg_m3 = 1800.0;
    // Lauer & Willenbring only.
    double migration_rate_m_yr = 0.24;             // c (Neuse, their Table 2)
    double sinuosity = 1.8;
    double aggradation_rate_m_yr = 0.0;            // sigma
    double floodplain_class_fraction = 0.75;       // f_s
};

// Grams of the tracked class (Lauer & Willenbring) or bulk (Yanites bucket).
struct WellMixedTotals
{
    double to_store_g = 0.0;        // taken from the channel
    double returned_g = 0.0;        // given back to the channel
    double to_valley_fill_g = 0.0;  // lost by aggradation (Lauer & Willenbring)
    long n_depleted = 0;            // pixel-years where e + a exceeded the flux
};

class WellMixedModel : public StorageModel
{
public:
    // drainage_area_m2, flow_length_m: per pixel (valley length); link
    // production indexed by link id, or one entry used everywhere.
    WellMixedModel(const StorageNetwork& net,
                   const NetworkSources& sources,
                   const std::vector<double>& drainage_area_m2,
                   const std::vector<double>& flow_length_m,
                   const std::vector<std::array<PathwayProduction, kNuclides>>& link_production,
                   const WellMixedParams& params);

    bool acts_on_pixels() const override { return params_.form == WellMixedForm::lauer_willenbring; }
    void exchange_pixel(std::int64_t flat, std::int32_t link, Flux& f, double t) override;
    void exchange(std::int32_t link, Flux& f, double t) override;

    // Fill every store at its steady mass with the composition of the
    // instantaneous flux through it (atoms included; spin-up then brings the
    // atoms to their own steady state).
    void initialise_at_instantaneous(const StorageNetwork& net);

    // Yanites: store mass of a link (g). Lauer & Willenbring: floodplain mass,
    // exchange and aggradation rates at a pixel (g, g/yr).
    double bucket_mass_g(std::int32_t link) const { return bucket_mass_g_[link]; }
    double floodplain_mass_g(std::int64_t flat) const { return fp_mass_g_[ci(flat)]; }
    double exchange_g_yr(std::int64_t flat) const { return fp_exchange_g_[ci(flat)]; }
    double aggradation_g_yr(std::int64_t flat) const { return fp_aggradation_g_[ci(flat)]; }
    // Depth-averaged production in a store (atoms g^-1 yr^-1); key is a link
    // (Yanites) or a pixel's flat index (Lauer & Willenbring).
    double store_production(std::int64_t key, int n) const;
    const Flux& store(std::int64_t key) const
    {
        return params_.form == WellMixedForm::lauer_willenbring ? stock_[ci(key)] : bucket_[key];
    }
    const WellMixedTotals& totals() const { return totals_; }

private:
    std::int32_t ci(std::int64_t flat) const { return net_->channel_index(flat); }
    const StorageNetwork* net_;
    WellMixedParams params_;
    double weight_to_grams_;
    std::array<double, kNuclides> lambda_{};
    // Yanites, by link.
    std::vector<double> bucket_mass_g_, bucket_tau_;
    std::vector<Flux> bucket_;
    std::vector<std::array<double, kNuclides>> bucket_p_;
    // Lauer & Willenbring, by channel index.
    std::vector<double> fp_mass_g_, fp_exchange_g_, fp_aggradation_g_;
    std::vector<Flux> stock_;
    std::vector<std::array<double, kNuclides>> fp_p_;
    WellMixedTotals totals_;
};

}  // namespace cosmo_storage
}  // namespace lsdtt

#endif  // LSDTT_COSMO_STORAGE_WELL_MIXED_CPU_HPP
