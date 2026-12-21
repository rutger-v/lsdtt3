// lsdtt_cosmo_storage_scenario_cpu.hpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html
//
// -----------------------------------------------------------------------------
// Scenario layer of the cosmogenic sand-storage tracer: the three runs, the
// signals, the sample-point inversion and the network profiles.
//
// THREE RUNS share one network and one forcing stream:
//   1. instantaneous: sources routed with no transit time and no storage (the
//      lsdtt-cosmo-prediction accumulated result);
//   2. reference: only the active bed (transit, production in transit);
//   3. full: the active bed plus the chosen storage model.
// All three are stepped together, year by year, through a spin-up and a
// reporting window (the instantaneous run with no model), and every reported
// value is a flux-weighted mean over the window (atoms / quartz of the summed
// annual fluxes), so the three are formed the same way and a zero signal is
// exactly zero.
//
// SIGNALS, never against the local hillslope value:
//   transit = reference relative to instantaneous;
//   storage = full relative to reference;
// in two views: each nuclide's concentration, and the C-14/Be-10 (and
// Al-26/Be-10) ratio. Ratios are formed from the mixed atoms and quartz, so a
// ratio of a mixture is never a mixture of ratios.
//
// INVERSION only at sample points, with the existing basinwide inversion
// (calculate_eff_erate_from_conc): uniform erosion assumed over the upstream
// area, pixel production and shielding, one muon scheme. The bias reported is
// the bias a field study using standard practice would see.
//
// PROFILES along the trunk of the largest basin and at every confluence:
// drainage area, stored fraction f_s, the storage and transit signals,
// P_store / P_source (production at the store over the quartz-weighted mean
// surface production of the sources upstream), and whether the storage
// signal is below the detection limit.
// -----------------------------------------------------------------------------

#ifndef LSDTT_COSMO_STORAGE_SCENARIO_CPU_HPP
#define LSDTT_COSMO_STORAGE_SCENARIO_CPU_HPP

#include <array>
#include <cstdint>
#include <string>
#include <vector>

#include "lsdtt_cosmo_raster_cpu.hpp"
#include "lsdtt_cosmo_storage_detectability_cpu.hpp"
#include "lsdtt_cosmo_storage_hollow_cpu.hpp"
#include "lsdtt_cosmo_storage_network_cpu.hpp"

namespace lsdtt
{
namespace cosmo_storage
{

enum Run { kInstantaneous = 0, kReference = 1, kFull = 2, kRuns = 3 };

struct ThreeRunParams
{
    int spin_up_yr = 30000;   // C-14 in well-mixed stores needs ~30 kyr (1/lambda = 8.3 kyr)
    int report_yr = 5000;
    double t_start = 0.0;
    // Pixels whose flux is recorded every reported year (single-sample model).
    std::vector<std::int64_t> series_nodes;
};

struct ThreeRunResult
{
    // conc[run][nuclide][pixel], atoms g^-1 of quartz; NaN where no weight.
    std::array<std::array<std::vector<double>, kNuclides>, kRuns> conc;
    std::vector<double> stored_fraction;   // full run, share of bulk through storage
    std::vector<double> bulk_per_year;     // full run, g/yr
    int report_years = 0;
    // series[run][k][year]: flux leaving series_nodes[k] in each reported year.
    std::array<std::vector<std::vector<Flux>>, kRuns> series;
};

// Steps the three networks through spin-up and the reporting window. They
// must be built on the same flow, junctions and sources.
ThreeRunResult run_three(StorageNetwork& instantaneous_net,
                         StorageNetwork& reference_net, StorageModel& reference_model,
                         StorageNetwork& full_net, StorageModel& full_model,
                         const ThreeRunParams& params);

// Relative signals at every pixel (NaN where undefined).
struct Signals
{
    // [nuclide][pixel]: reference / instantaneous - 1, full / reference - 1.
    std::array<std::vector<double>, kNuclides> transit, storage;
    // Ratio views: (C14/Be10) and (Al26/Be10), relative change.
    std::vector<double> transit_c14_be10, storage_c14_be10;
    std::vector<double> transit_al26_be10, storage_al26_be10;
};
Signals compute_signals(const ThreeRunResult& r);

// Single-sample model (review C2, D25). A field sample taken in year y mixes
// the sand on the bed over a mixing length L upstream; at the virtual
// velocity v that bed holds the sand that passed in the last w = L / v years.
// APPROXIMATION: the flux at the sample point stands for the flux along the
// mixing length. The sample's concentration is the weight-weighted mean of
// the flux over years [y - w + 1, y]: sum(atoms) / sum(weight). One value per
// year y >= w - 1 of the series (series.size() - w + 1 values); NaN where the
// window carries no weight. Throws if w < 1 or w > series.size().
std::vector<double> single_sample_concentrations(const std::vector<Flux>& series, int window_years,
                                                 int nuclide);

// Detection limits (as in Stage 0): a nuclide's limit is its relative
// analytical uncertainty plus the buffer; a ratio's is the two uncertainties
// in quadrature plus the buffer.
struct DetectionLimits
{
    double be10_relative_uncertainty = 0.03;
    double c14_relative_uncertainty = 0.03;
    double detection_buffer = 0.0;
    double be10() const { return be10_relative_uncertainty + detection_buffer; }
    double c14_be10() const;
};

// Inputs to the basinwide inversion at sample points.
struct InversionInputs
{
    std::string muon_scheme = "BraucherBorchers";
    // Production rasters by nuclide (null: that nuclide is not inverted).
    std::array<const lsdtt_raster_cpu*, kNuclides> production{nullptr, nullptr, nullptr};
    const lsdtt_raster_cpu* topo_shield = nullptr;
    const lsdtt_raster_cpu* snow_shield = nullptr;
    const lsdtt_raster_cpu* self_shield = nullptr;
    const lsdtt_flowinfo* flow = nullptr;
    CronusEmulatorInputs emulator;
};

struct SampleInversion
{
    std::int64_t node = -1;
    // Apparent effective erosion rate (g cm^-2 yr^-1) [run][nuclide]; NaN if
    // not inverted.
    std::array<std::array<double, kNuclides>, kRuns> eff_erate;
};

std::vector<SampleInversion> invert_at_samples(const ThreeRunResult& r,
                                               const std::vector<std::int64_t>& nodes,
                                               const InversionInputs& in);

struct ProfileRow
{
    std::int64_t node = -1;
    bool on_trunk = false;
    bool confluence = false;
    double drainage_area_m2 = 0.0;
    double distance_from_outlet_m = 0.0;   // trunk rows; NaN elsewhere
    double stored_fraction = 0.0;
    double storage_be10 = 0.0, storage_c14_be10 = 0.0;
    double transit_be10 = 0.0, transit_c14_be10 = 0.0;
    double p_store_over_p_source = 0.0;    // NaN when not supplied
    bool be10_below_limit = true, ratio_below_limit = true;
};

// p_source_mean: per pixel, quartz-weighted mean surface production of the
// sources upstream (e.g. the accumulation kernel applied to a production
// raster); p_store_by_link: surface production at each link's store. Either
// may be empty (the column is then NaN).
std::vector<ProfileRow> network_profile(const StorageNetwork& net,
                                        const ThreeRunResult& r,
                                        const Signals& s,
                                        const std::vector<double>& drainage_area_m2,
                                        const std::vector<double>& flow_length_m,
                                        const std::vector<double>& p_source_mean,
                                        const std::vector<double>& p_store_by_link,
                                        const DetectionLimits& limits);

// Production in each link's stores: the site production (same functions as
// Stage 0, build_site_production) at the link's outlet pixel, with its
// latitude and longitude from the DEM's CRS, its elevation and its
// topographic shielding (topo_shield may be null: unshielded). Indexed by
// link id. If p_store_scaling is given it receives each link's Be-10 scaling
// factor times its topographic shielding: the quantity a production raster
// from lsdtt-cosmo-prediction holds, for P_store / P_source.
std::vector<std::array<PathwayProduction, kNuclides>> build_link_production(
    const StorageNetwork& net,
    const lsdtt_raster_cpu& dem,
    const lsdtt_raster_cpu* topo_shield,
    const ProductionChoice& choice,
    const CrnNcData& nc,
    std::vector<double>* p_store_scaling = nullptr);

// Production in each hollow (set.hollows order): the site production at the
// head pixel's latitude and longitude, with the mean elevation and mean
// topographic shielding of the hollow's patch (geometric) or of the head pixel
// (prescribed). topo_shield may be null (unshielded); nodata shielding pixels
// are left out of the mean.
std::vector<std::array<PathwayProduction, kNuclides>> build_hollow_production(
    const HollowSet& set,
    const lsdtt_raster_cpu& dem,
    const lsdtt_raster_cpu* topo_shield,
    const ProductionChoice& choice,
    const CrnNcData& nc);

// Production in each cell of a grid of cell_size_m cells laid over the DEM
// from its top-left corner (rows = ceil(n_rows dx / cell), likewise columns;
// row-major): the site production at the cell's centre pixel, with the mean
// elevation and mean topographic shielding of the cell's valid pixels. A cell
// with no valid pixel takes the DEM's mean elevation. For the storage
// tracer's Benda & Dunne cells.
std::vector<std::array<PathwayProduction, kNuclides>> build_grid_cell_production(
    const lsdtt_raster_cpu& dem,
    const lsdtt_raster_cpu* topo_shield,
    const ProductionChoice& choice,
    const CrnNcData& nc,
    double cell_size_m);

}  // namespace cosmo_storage
}  // namespace lsdtt

#endif  // LSDTT_COSMO_STORAGE_SCENARIO_CPU_HPP
