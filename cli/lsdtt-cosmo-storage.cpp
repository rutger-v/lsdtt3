// lsdtt-cosmo-storage.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html
//
// -----------------------------------------------------------------------------
// lsdtt-cosmo-storage
//
// Cosmogenic nuclides in river sand that has been stored in valley deposits.
// EXPERIMENTAL and held out of the wheel and the CLI reference
// (tools/experimental_clis.txt) while its algorithms are still changing.
//
// analysis_mode: detectability (Stage 0)
//   Idealised single-site histories, no landscape: storage at depth for a
//   time, then mixing with unstored grains; a step change in erosion rate; and
//   landslide supply. Every case is reported as concentrations, the
//   C-14/Be-10 and Al-26/Be-10 ratios, apparent (steady-state) erosion rates,
//   two-isotope-diagram coordinates and detectability flags.
//   Outputs (CSV, write_path + write_fname + suffix):
//     _detectability_summary.csv   site production, tau_eff, muon shares, crossover
//     _detectability_storage.csv   storage cases
//     _detectability_step_change.csv
//     _detectability_landslide.csv
//     _detectability_island.csv    steady-erosion and constant-exposure lines
//
// analysis_mode: network
//   Sand routed through a channel network with storage. Sources are read from
//   the per-pixel concentration rasters (and quartz weight raster) that
//   lsdtt-cosmo-prediction writes, and routed on the same DEM with the same
//   routing options, so the instantaneous run equals its accumulated rasters.
//   Three runs share one flood stream: instantaneous (no transit, no
//   storage), reference (active bed only) and full (hollows, if any, + active
//   bed + the chosen storage model, which may be none). Hollows sit at every
//   first-order channel head (hollow_model prescribed or geometric), fill
//   from their upslope supply and fail in storms of the flood stream. Outputs:
//     _storage_<inst|ref|full>_<Be10|Al26|C14>_conc.tif, _storage_<run>_R1410.tif
//     _storage_signal_<Be10|C14|R1410>.tif  (full / reference - 1)
//     _transit_signal_<Be10|C14|R1410>.tif  (reference / instantaneous - 1)
//     _storage_stored_fraction.tif
//     _storage_profile.csv   trunk and confluences
//     _storage_samples.csv   sample points with apparent erosion rates
//     _storage_summary.csv
//     _storage_hollows.csv, _storage_hollow_patch.tif  (with hollows)
//   storage_model event_fill (a hybrid; see lsdtt_cosmo_storage_event_fill_cpu):
//   hollow failures and prescribed events fill the valley floors. Also writes
//     _storage_event_fill_links.csv, _storage_event_fill_bands.csv (with
//     event_fill_statistics_bands), _storage_event_fill_inventory.csv (if asked)
//   storage_model hollow_network: the oregon_coast_range preset, Benda &
//   Dunne's statistical hollows, fires and debris flows (1997a) in 1 km^2
//   cells timing the erosion budget, and their segment routing (1997b) in
//   place of the active bed and storage model of the full run. Also writes
//     _storage_segments.csv, _storage_segment_depth_series.csv
//
// analysis_mode: ensemble
//   Network mode run repeatedly in this process with parameter overrides:
//   ensemble_design seeds (realisations), morris (Morris 1991 elementary
//   effects, Campolongo et al. 2007 mu*), sobol (Saltelli et al. 2010 design,
//   S1; Jansen 1999 ST) or list (one parameter set per row). Sample points are
//   required; rasters are never written. Outputs:
//     _ensemble_runs.csv            one row per run and sample point
//     _ensemble_design.csv          morris, sobol: unit coordinates and values
//     _ensemble_morris.csv, _ensemble_morris_summary.csv
//     _ensemble_sobol.csv
//
// analysis_mode: attribution
//   Reads _ensemble_runs.csv files, one per process, and maps how likely each
//   process is to have produced an observed signal at each sample point, in
//   the apparent-rate and two-isotope views (lsdtt_cosmo_storage_attribution_cpu).
//     _attribution_grid.csv, _attribution_detectable.csv,
//     _attribution_members.csv, _attribution_summary.csv
//
// Usage:
//   lsdtt-cosmo-storage <path> <parameter_file>
//   lsdtt-cosmo-storage <parameter_file>
//   lsdtt-cosmo-storage -h
// -----------------------------------------------------------------------------

#include <algorithm>
#include <array>
#include <cctype>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

#include "../src/core/lsdtt_common_parameters.hpp"
#include "../src/core/lsdtt_csv_table.hpp"
#include "../src/core/lsdtt_data_loader.hpp"
#include "../src/core/lsdtt_exe_path.hpp"
#include "../src/core/lsdtt_flow_base.hpp"
#include "../src/core/lsdtt_param_parser.hpp"
#include "../src/core/lsdtt_point_input.hpp"
#include "../src/core/lsdtt_run_record.hpp"
#include "../src/core/lsdtt_vector_utils.hpp"
#include "../src/cpu/lsdtt_cosmo_raster_cpu.hpp"
#include "../src/cpu/lsdtt_cosmo_site_cpu.hpp"
#include "../src/cpu/lsdtt_cosmo_storage_active_layer_cpu.hpp"
#include "../src/cpu/lsdtt_cosmo_storage_attribution_cpu.hpp"
#include "../src/cpu/lsdtt_cosmo_storage_benda_dunne_routing_cpu.hpp"
#include "../src/cpu/lsdtt_cosmo_storage_detectability_cpu.hpp"
#include "../src/cpu/lsdtt_cosmo_storage_event_fill_cpu.hpp"
#include "../src/cpu/lsdtt_cosmo_storage_grain_history_cpu.hpp"
#include "../src/cpu/lsdtt_cosmo_storage_hollow_cpu.hpp"
#include "../src/cpu/lsdtt_cosmo_storage_network_cpu.hpp"
#include "../src/cpu/lsdtt_cosmo_storage_reach_capacity_cpu.hpp"
#include "../src/cpu/lsdtt_cosmo_storage_scenario_cpu.hpp"
#include "../src/cpu/lsdtt_cosmo_storage_well_mixed_cpu.hpp"
#include "../src/cpu/lsdtt_crn_parameters.hpp"
#include "../src/cpu/lsdtt_flow_snapping_cpu.hpp"
#include "../src/cpu/lsdtt_outlet_resolution_cpu.hpp"
#include "../src/cpu/lsdtt_sample_basins_cpu.hpp"
#include "../src/cpu/lsdtt_junction_network_cpu.hpp"
#include "../src/cpu/lsdtt_raster_cpu.hpp"
#include "../src/cpu/lsdtt_raster_flow_preprocessing_cpu.hpp"
#include "../src/cpu/lsdtt_raster_nodata_filling_cpu.hpp"
#include "../src/cpu/lsdtt_raster_surface_metrics_cpu.hpp"
#include "../src/utils/lsdtt_random.hpp"
#include "../src/utils/lsdtt_sensitivity.hpp"
#include "../src/utils/lsdtt_statistics.hpp"

static const std::string k_status    = "experimental";
static const std::string k_citation  = lsdtt::lsdtt3_citation_url();
static const std::string k_tool_name = "lsdtt-cosmo-storage";

static void print_banner()
{
    std::cout
        << "=========================================================\n"
        << "|| Welcome to lsdtt-cosmo-storage                      ||\n"
        << "|| Cosmogenic nuclides in sand stored in valleys       ||\n"
        << "|| Part of lsdtt3 by Simon M. Mudd                     ||\n"
        << "=========================================================\n"
        << "|| lsdtt3 version : " << lsdtt::lsdtt3_package_version() << "\n"
        << "|| Status         : " << k_status
        << (k_status == "stable" ? "" : " -- not yet fully tested") << "\n"
        << "=========================================================\n"
        << "|| Citation : " << k_citation << "\n"
        << "|| -h       : help explaining the parameters\n"
        << "=========================================================\n\n";
}

// -----------------------------------------------------------------------------
// analysis_mode: network
// -----------------------------------------------------------------------------
static void declare_network_parameters(std::map<std::string, bool>& b,
                                       std::map<std::string, float>& f,
                                       std::map<std::string, int>& i,
                                       std::map<std::string, std::string>& s,
                                       lsdtt::lsdtt_help_registry& h)
{
    const std::string src = "Network: sources", rt = "Network: routing",
                      al = "Network: active layer", st = "Network: storage model",
                      rc = "Network: reach_capacity", wm = "Network: well_mixed",
                      ho = "Network: hollows", hn = "Network: hollow_network",
                      ef = "Network: event_fill",
                      run = "Network: run", out = "Network: outputs";

    // Sources (read from lsdtt-cosmo-prediction outputs)
    for (const char* n : {"be10", "al26", "c14"})
    {
        const std::string key = std::string(n) + "_concentration_raster_prefix";
        s[key] = "NULL";
        h[key] = {"string", "NULL",
            std::string("Prefix of the per-pixel ") + n + " concentration raster (atoms/g quartz).",
            "Network mode. A per-pixel source concentration written by "
            "lsdtt-cosmo-prediction (e.g. <write_fname>_" + std::string(n == std::string("be10") ? "Be10" : (n == std::string("al26") ? "Al26" : "C14")) +
            "_step_crn_conc), relative to read_path. Be-10 and C-14 are required; "
            "Al-26 may be NULL (then it is not reported).",
            src, "param", ""};
    }
    s["quartz_weight_raster_prefix"] = "NULL";
    h["quartz_weight_raster_prefix"] = {"string", "NULL",
        "Prefix of the quartz weight raster (kg quartz m^-2 yr^-1).",
        "Network mode. The <write_fname>_QUARTZ_WEIGHT raster lsdtt-cosmo-prediction "
        "writes when quartz fertility or ice is used. NULL: mix on the erosion "
        "rate, as lsdtt-cosmo-prediction does then.",
        src, "param", ""};
    s["background_erosion_rate_raster_prefix"] = "NULL";
    h["background_erosion_rate_raster_prefix"] = {"string", "NULL",
        "Prefix of the effective erosion rate raster (g/cm2/yr).",
        "Network mode. Same meaning as in lsdtt-cosmo-prediction: the bulk "
        "sediment supply, and the mixing weight when no quartz weight raster "
        "is given. NULL uses effective_erosion_rate everywhere.",
        src, "param", ""};
    f["effective_erosion_rate"] = 0.001f;
    h["effective_erosion_rate"] = {"float", "0.001",
        "Uniform effective erosion rate (g/cm2/yr) when no raster is given.",
        "Network mode. Same name and default as lsdtt-cosmo-prediction; use the "
        "value of the prediction run.",
        src, "param", ""};
    f["sieve_window_fraction"] = 1.0f;
    h["sieve_window_fraction"] = {"float", "1",
        "Fraction of each source's quartz supply in the sample's sieve window.",
        "Network mode. Multiplies the mixing weight, so samples are means over "
        "quartz in the window. A uniform value does not change concentrations; "
        "use sieve_window_fraction_raster_prefix where sources differ.",
        src, "param", ""};
    s["sieve_window_fraction_raster_prefix"] = "NULL";
    h["sieve_window_fraction_raster_prefix"] = {"string", "NULL",
        "Prefix of a raster of the sieve-window fraction per source pixel (0-1).",
        "Network mode. Overrides sieve_window_fraction. Nodata pixels are not "
        "sources.",
        src, "param", ""};

    // Routing: the same names and defaults as lsdtt-cosmo-prediction.
    lsdtt::declare_fill_before_routing_parameter(b, h);
    f["min_slope_for_fill"] = 0.0001f;
    h["min_slope_for_fill"] = {"float", "0.0001",
        "Minimum slope imposed when filling pits.",
        "Network mode. Use the value of the lsdtt-cosmo-prediction run.",
        rt, "param", ""};
    s["boundary_conditions"] = "oooo";
    h["boundary_conditions"] = {"string", "oooo",
        "Flow boundary conditions (north, east, south, west).",
        "Network mode. Use the value of the lsdtt-cosmo-prediction run.",
        rt, "param", ""};
    lsdtt::declare_channel_initiation_parameters(i, h);
    lsdtt::declare_interior_nodata_parameters(i, s, h);

    // Production
    s["topographic_shielding_raster_prefix"] = "NULL";
    h["topographic_shielding_raster_prefix"] = {"string", "NULL",
        "Prefix of a topographic shielding raster (0-1).",
        "Network mode. Shields store production (at each link's outlet pixel) "
        "and the inversion at sample points. NULL uses topo_shield_value.",
        "Production", "param", ""};
    f["topo_shield_value"] = 1.0f;
    h["topo_shield_value"] = {"float", "1",
        "Uniform topographic shielding factor when no raster is given.", "",
        "Production", "param", ""};

    // Active layer
    f["virtual_velocity_m_yr"] = 130.0f;
    h["virtual_velocity_m_yr"] = {"float", "130",
        "Virtual velocity of bed-material sand (m/yr).",
        "Network mode. Long-term mean of hop length over rest time. 130 m/yr is "
        "Benda & Dunne's value for a gravel-dominated bed; sand moves faster.",
        al, "param", ""};
    f["active_layer_thickness_metres"] = 0.5f;
    h["active_layer_thickness_metres"] = {"float", "0.5",
        "Active-layer thickness (m) over which production is averaged.", "",
        al, "param", ""};
    s["active_layer_resolution"] = "auto";
    h["active_layer_resolution"] = {"string", "auto",
        "auto, reach or pixel: one active-bed reservoir pair per reach, or one per channel pixel.",
        "reach: per link (reach between junctions), a reservoir for material from upstream "
        "(residence = reach length / v) and one for the reach's lateral inputs (their "
        "quartz-weighted mean remaining length / v). It stores the same quartz as the pixel "
        "chain, so the mean transit gain is the same; only the transit-time distribution "
        "differs, and the reach's own gain appears at its outlet pixel. Runs step reaches, "
        "not pixels, which is much faster. pixel: a chain of per-pixel reservoirs. auto: "
        "pixel for well_mixed_lauer_willenbring (which traces every pixel), reach otherwise.",
        al, "param", ""};
    f["water_depth_metres"] = 0.0f;
    h["water_depth_metres"] = {"float", "0",
        "Water depth shielding the bed (m).",
        "Network mode. 0 = bed exposed (the upper bound on production).",
        al, "param", ""};

    // Storage model
    s["storage_model"] = "reach_capacity";
    h["storage_model"] = {"string", "reach_capacity",
        "Storage model of the full run.",
        "reach_capacity = deposits in links filled and emptied by Gumbel floods "
        "with exact stratigraphy. well_mixed_yanites = one well-mixed bucket per "
        "link (Yanites et al. 2009). well_mixed_lauer_willenbring = a floodplain "
        "exchanging with the channel at every pixel (Lauer & Willenbring 2010). "
        "none = no channel storage (the full run is the active bed plus any hollows). "
        "hollow_network = Benda & Dunne (1997a, b), preset oregon_coast_range: statistical "
        "hollows, fire and debris flows in hollow_network_cell_size_metres cells set when the "
        "erosion budget reaches the network (mass is conserved against the erosion rates), and "
        "their segment routing replaces the active bed of the full run. Set "
        "threshold_contributing_pixels to about a third-order basin (their first- and "
        "second-order channels are inside the cells). "
        "event_fill = a HYBRID valley-floor store per link filled only by events: hollow "
        "failures (hollow_model) become debris flows that scour steep links and deposit below "
        "event_fill_deposition_gradient (Benda & Dunne 1997a), and prescribed debris flows or "
        "landslide fills (event_fill_events_fname); the channel then incises a slot and widens "
        "into the fill (Croissant et al. 2017), so fill beside a debris-flow path survives "
        "(Lancaster & Casebeer 2007). With no hollows and no events it stores nothing and the "
        "full run equals the reference run.",
        st, "param", ""};
    f["channel_width_coefficient"] = 1.1265e-3f;
    h["channel_width_coefficient"] = {"float", "0.0011265",
        "k in channel width W = k A^b (A in m^2, W in m).",
        "Default fitted to ~1 m at 4 km^2 and ~10 m at 694 km^2. With storage_model "
        "hollow_network, if this is not given the routing channels are 3 m wide at 3 km^2 "
        "(k = 3 / (3e6)^b, b = channel_width_exponent).",
        st, "param", ""};
    f["channel_width_exponent"] = 0.4466f;
    h["channel_width_exponent"] = {"float", "0.4466", "b in W = k A^b.", "", st, "param", ""};
    f["valley_to_channel_width_ratio"] = 10.0f;
    h["valley_to_channel_width_ratio"] = {"float", "10",
        "Valley-floor (store) width over channel width.", "", st, "param", ""};
    f["fill_density_kg_m3"] = 1800.0f;   // shared with detectability (already declared)

    // reach_capacity
    f["max_storage_thickness_metres"] = 2.0f;
    h["max_storage_thickness_metres"] = {"float", "2", "Thickness of a full store (m).", "", rc, "param", ""};
    f["flood_anchor_return_period_1_yr"] = 10.0f;
    h["flood_anchor_return_period_1_yr"] = {"float", "10",
        "Return period (yr) of the first flood-size anchor.",
        "Package size (years of the link's mean load) is linear in the Gumbel "
        "reduced variate through two anchors. An assumption to test.",
        rc, "param", ""};
    f["flood_anchor_load_years_1"] = 0.5f;
    h["flood_anchor_load_years_1"] = {"float", "0.5",
        "Package of the first anchor flood, in years of the link's mean load.", "", rc, "param", ""};
    f["flood_anchor_return_period_2_yr"] = 100.0f;
    h["flood_anchor_return_period_2_yr"] = {"float", "100",
        "Return period (yr) of the second flood-size anchor.", "", rc, "param", ""};
    f["flood_anchor_load_years_2"] = 5.0f;
    h["flood_anchor_load_years_2"] = {"float", "5",
        "Package of the second anchor flood, in years of the link's mean load.", "", rc, "param", ""};
    s["flood_extent"] = "basin";
    h["flood_extent"] = {"string", "basin",
        "basin = one flood per year for the whole network; link = each link draws its own.",
        "", rc, "param", ""};
    s["flood_response"] = "erode_or_deposit";
    h["flood_response"] = {"string", "erode_or_deposit",
        "erode_or_deposit or erode_then_deposit.",
        "erode_or_deposit: at each link a flood erodes or deposits its package; "
        "the equilibrium controller sets the share that erode. "
        "erode_then_deposit: every flood erodes then deposits.",
        rc, "param", ""};
    f["target_fill_fraction"] = 0.5f;
    h["target_fill_fraction"] = {"float", "0.5",
        "Network fill (stored mass over capacity) held after spin-up.",
        "A starting guess to test; there are no data.", rc, "param", ""};
    f["target_fill_drift_per_kyr"] = 0.0f;
    h["target_fill_drift_per_kyr"] = {"float", "0",
        "Change in the target fill per kyr after spin-up (relaxed mode).", "", rc, "param", ""};
    f["withhold_fraction"] = 0.5f;
    h["withhold_fraction"] = {"float", "0.5",
        "Share of a link's outflow withheld to repay borrowed event supply.",
        "reach_capacity and event_fill (whose prescribed events are borrowed).", rc, "param", ""};
    f["controller_window_yr"] = 200.0f;
    h["controller_window_yr"] = {"float", "200",
        "Years between adjustments of the equilibrium controller.", "", rc, "param", ""};
    i["random_seed"] = 33;
    h["random_seed"] = {"int", "33", "Seed of the flood stream and the erode-or-deposit draws.",
        "Hollows fail in the storms of the same stream (and follow flood_extent). event_fill "
        "flushes in the floods of the hollows' stream (same seed), so flushes fall in their "
        "storm years; reach_capacity mixes the seed, so its floods are a different stream.",
        rc, "param", ""};

    // Hollows
    s["hollow_model"] = "none";
    h["hollow_model"] = {"string", "none",
        "none, prescribed or geometric: hollows at the head of every first-order channel.",
        "One hollow per channel head, so the channel-initiation threshold sets how many. "
        "Each traps (1 - V/V_max) of the sediment its head receives from upslope, so it "
        "fills fast at first and slower as it fills, and keeps it as dated layers with "
        "production at depth. prescribed: every hollow holds hollow_capacity_m3. "
        "geometric: the hollow is the patch of pixels above the head steeper than "
        "hollow_critical_gradient (3x3 gradient) and connected to it along D8 flow paths; "
        "capacity = patch area x hollow_colluvium_depth_metres; a head with no steep patch "
        "has no hollow. Hollows are in the full run only.",
        ho, "param", ""};
    f["hollow_capacity_m3"] = 500.0f;
    h["hollow_capacity_m3"] = {"float", "500", "Capacity of every hollow (m^3), prescribed hollows.",
        "A placeholder to set per landscape.", ho, "param", ""};
    f["hollow_critical_gradient"] = 0.4f;
    h["hollow_critical_gradient"] = {"float", "0.4",
        "Gradient (m/m) above which a pixel above a channel head is part of its hollow (geometric).",
        "", ho, "param", ""};
    f["hollow_colluvium_depth_metres"] = 1.0f;
    h["hollow_colluvium_depth_metres"] = {"float", "1",
        "Depth (m) of a full hollow.",
        "Geometric: capacity = patch area x depth. Prescribed: hollow area = capacity / depth "
        "(production at depth needs a thickness). Benda & Dunne (1997a) report scar depths of "
        "0.4-2.0 m.", ho, "param", ""};
    i["hollow_packet_interval_yr"] = 10;
    h["hollow_packet_interval_yr"] = {"int", "10",
        "Years of trapped sediment laid as one hollow layer.",
        "Bounds the number of layers; sediment waiting in a packet does not yet produce at depth.",
        ho, "param", ""};
    f["hollow_trigger_return_period_yr"] = 20.0f;
    h["hollow_trigger_return_period_yr"] = {"float", "20",
        "Return period (yr) of the smallest storm that can make hollows fail.",
        "In a storm year each hollow fails with probability trigger / mean recurrence. A "
        "placeholder.", ho, "param", ""};
    f["hollow_mean_recurrence_yr"] = 2500.0f;
    h["hollow_mean_recurrence_yr"] = {"float", "2500",
        "Mean interval (yr) between failures of one hollow; 0 = hollows never fail.",
        "Benda & Dunne (1997a): 500-4000 yr, mean about 2500, in the Oregon Coast Range.",
        ho, "param", ""};

    // event_fill
    f["event_fill_slot_width_fraction"] = 0.3f;
    h["event_fill_slot_width_fraction"] = {"float", "0.3",
        "Share of the valley floor the channel occupies in a fresh fill (slot); PLACEHOLDER rule: "
        "every deposit resets the slot to it.",
        "Croissant et al. (2017): channels in fresh landslide fills down to about 0.3 of the "
        "valley width. PLACEHOLDER rule: every new deposit resets the slot to this fraction.",
        ef, "param", ""};
    f["event_fill_incision_rate_m_yr"] = 0.2f;
    h["event_fill_incision_rate_m_yr"] = {"float", "0.2",
        "PLACEHOLDER. Vertical incision rate (m/yr) of the slot through a fill (Croissant phase 1).",
        "Benda & Dunne (1997b, section 4.1) give a 4.0 m deposit eroded in 20 yr.", ef, "param", ""};
    f["event_fill_riser_retreat_rate_m_yr"] = 0.06f;
    h["event_fill_riser_retreat_rate_m_yr"] = {"float", "0.06",
        "PLACEHOLDER. Retreat rate (m/yr) of each bank into the fill (PLACEHOLDER rule: only once "
        "the slot is at bedrock).",
        "Croissant phase 2: the slot widens by 2 x rate / mean valley width a year. From the terrace "
        "bank erosion of Benda & Dunne (1997b, section 3.2). PLACEHOLDER rule: widening starts only "
        "when the slot reaches bedrock (Croissant et al. 2017 report the change after 50-70 % of a "
        "fill has gone).", ef, "param", ""};
    s["event_fill_riser_retreat_order"] = "nearest_first";
    h["event_fill_riser_retreat_order"] = {"string", "nearest_first",
        "PLACEHOLDER. nearest_first or proportional: which fill the widening slot takes.",
        "nearest_first cuts the fill next to the slot to bedrock; proportional takes the same share "
        "of every fill strip's width (Croissant's random lateral erosion in expectation).",
        ef, "param", ""};
    f["event_fill_stranded_fraction"] = 0.0f;
    h["event_fill_stranded_fraction"] = {"float", "0",
        "Outer share of the valley floor never eroded (stranded fill).",
        "Croissant et al. (2017): up to 0.1 in their extreme case. Must be below 1 - "
        "event_fill_slot_width_fraction.", ef, "param", ""};
    f["event_fill_flood_return_period_yr"] = 10.0f;
    h["event_fill_flood_return_period_yr"] = {"float", "10",
        "PLACEHOLDER. Return period (yr) of the smallest flood that flushes the slot.",
        "Floods are the Gumbel stream of the hollows (random_seed, flood_extent).", ef, "param", ""};
    f["event_fill_flood_scour_depth_metres"] = 0.5f;
    h["event_fill_flood_scour_depth_metres"] = {"float", "0.5",
        "PLACEHOLDER. Depth (m) a flushing flood lowers the slot; 0 = no flush.",
        "Equal to Benda & Dunne's 0.5 m active layer.", ef, "param", ""};
    f["event_fill_debris_flow_path_width_metres"] = 5.0f;
    h["event_fill_debris_flow_path_width_metres"] = {"float", "5",
        "PLACEHOLDER. Width (m) of the path a debris flow scours.",
        "Fill outside the path survives the flow (Lancaster & Casebeer 2007). A path narrower than the "
        "slot leaves fill in the slot, which the next incision or flush takes in one cut.",
        ef, "param", ""};
    f["event_fill_debris_flow_scour_depth_metres"] = 0.0f;
    h["event_fill_debris_flow_scour_depth_metres"] = {"float", "0",
        "Depth (m) a debris flow scours below the channel bed; 0 = to bedrock.",
        "Benda & Dunne (1997a): first- and second-order channels scoured to bedrock; applied here to "
        "every link.", ef, "param", ""};
    f["event_fill_deposition_gradient"] = 0.061f;
    h["event_fill_deposition_gradient"] = {"float", "0.061",
        "Link gradient (m/m) below which a debris flow stops and deposits (PLACEHOLDER rule: it "
        "does not scour the link it stops in).",
        "Benda & Dunne (1997a): debris flows deposit below 3.5 deg (tan 3.5 deg = 0.061). The link "
        "gradient is the mean channel gradient over the link on the routed DEM. Steeper links are "
        "scoured and passed. PLACEHOLDER rule: a debris flow does not scour the link it stops in.",
        ef, "param", ""};
    s["event_fill_deposit_geometry"] = "wedge";
    h["event_fill_deposit_geometry"] = {"string", "wedge",
        "sheet or wedge: how a debris flow deposits (PLACEHOLDER rule: every deposit is a sheet of "
        "uniform thickness).",
        "sheet: the whole flow moves on through steep links. wedge: a share 1 - exp(-L / "
        "event_fill_wedge_length_metres) stays in each steep link of length L. Every deposit is a "
        "sheet of uniform thickness over the link's valley floor (PLACEHOLDER rule: it does not fill "
        "the slot first).", ef, "param", ""};
    f["event_fill_wedge_length_metres"] = 1000.0f;
    h["event_fill_wedge_length_metres"] = {"float", "1000",
        "PLACEHOLDER. E-folding length (m) of wedge deposition.", "", ef, "param", ""};
    s["event_fill_events_fname"] = "NULL";
    h["event_fill_events_fname"] = {"string", "NULL",
        "CSV of prescribed events: year,latitude,longitude,volume_m3,event_type (PLACEHOLDER rule: "
        "events take the composition of their link's lateral input).",
        "event_type debris_flow or landslide; year is the model year (0 = first spin-up year). "
        "Points are snapped to the channel as samples are. A landslide is a fill sheet in its link "
        "with no scour; a debris flow starts at its link. Their mass (volume x fill_density_kg_m3) "
        "is borrowed and repaid by withholding withhold_fraction of the link's outflow. "
        "PLACEHOLDER rule: prescribed events carry the composition of the link's lateral input.",
        ef, "param", ""};
    i["event_fill_events_snap_max_search_radius_pixels"] = 3;
    h["event_fill_events_snap_max_search_radius_pixels"] = {"int", "3",
        "Maximum search radius (pixels) when snapping events to the channel.", "", ef, "param", ""};
    f["event_fill_inventory_interval_yr"] = 500.0f;
    h["event_fill_inventory_interval_yr"] = {"float", "500",
        "Years between inventory snapshots (deposit ages in the floors) in the reported window.",
        "Inventory ages are sampled by volume (Lancaster & Casebeer's bank ages), not transit times.",
        ef, "param", ""};
    s["event_fill_statistics_bands"] = "";
    h["event_fill_statistics_bands"] = {"string", "",
        "Bands for pooled residence statistics: min_km2,max_km2,min_gradient,max_gradient;...",
        "Each band pools the links with drainage area in [min, max) km^2 and gradient in [min, max) "
        "m/m. Empty: no bands file.", ef, "param", ""};
    b["write_event_fill_inventory_csv"] = false;
    h["write_event_fill_inventory_csv"] = {"bool", "false",
        "Write every deposit in every strip of every floor at the end of the run.", "",
        out, "switch", ""};

    // hollow_network (Benda & Dunne)
    s["hollow_network_preset"] = "oregon_coast_range";
    h["hollow_network_preset"] = {"string", "oregon_coast_range",
        "Parameter set of hollow_network.",
        "oregon_coast_range: Benda & Dunne's values for the North Fork Smith River (1997a, b).",
        hn, "param", ""};
    f["hollow_network_cell_size_metres"] = 1000.0f;
    h["hollow_network_cell_size_metres"] = {"float", "1000",
        "Size (m) of the cells, each with 100 hollows and 13 first- and second-order channels.",
        "Benda & Dunne's 1 km^2 cells. A cell takes part if it holds a channel pixel; its budget "
        "is the lateral input of its channel pixels.", hn, "param", ""};
    i["hollow_network_supply_spin_up_yr"] = 4000;
    h["hollow_network_supply_spin_up_yr"] = {"int", "4000",
        "Years the supply model runs before the tracer starts.",
        "Its second half gives the hollow failure rate that sets the hollows' share of the budget.",
        hn, "param", ""};
    f["transport_capacity_t_km2_yr"] = 150.0f;
    h["transport_capacity_t_km2_yr"] = {"float", "150",
        "Mean annual transport under copious supply (t/km^2/yr), times drainage area.",
        "Benda & Dunne (1997b): lognormal, 0.24 log10 units; one draw a year for the basin, or "
        "per link with flood_extent link (from random_seed).", hn, "param", ""};
    s["fan_terrace_release"] = "bank_erosion";
    h["fan_terrace_release"] = {"string", "bank_erosion",
        "How fans and terraces release debris-flow deposits: bank_erosion or residence.",
        "bank_erosion (Benda & Dunne 1997b): each link's fan or terrace store releases a constant "
        "amount a year equal to its long-term mean input (the running mean over the run), as their "
        "constant bank erosion rates (0.02 m/yr fans, 0.06 m/yr terraces) were chosen to do; the "
        "bank length these rates imply is reported. residence: each deposit drains at volume / tau "
        "with tau lognormal (fan_terrace_residence_yr; not in the papers).",
        hn, "param", ""};
    f["fan_terrace_residence_yr"] = 500.0f;
    h["fan_terrace_residence_yr"] = {"float", "500",
        "Median residence time (yr) of a fan or terrace deposit, with fan_terrace_release residence.",
        "Each deposit draws its residence time tau from a lognormal and drains at volume / tau, "
        "so its release falls as it empties. A placeholder.",
        hn, "param", ""};
    f["fan_terrace_residence_log10_sd"] = 0.3f;
    h["fan_terrace_residence_log10_sd"] = {"float", "0.3",
        "Spread (log10 units) of the lognormal fan and terrace residence time. A placeholder.",
        "", hn, "param", ""};
    f["low_order_channel_residence_yr"] = 1000.0f;
    h["low_order_channel_residence_yr"] = {"float", "1000",
        "Median residence time (yr) of a deposit in a first- or second-order channel store.",
        "As for fans: lognormal per deposit (each year's creep, each landslide or debris flow), "
        "draining at volume / tau into the network; debris flows still scour the stores "
        "completely. A placeholder.", hn, "param", ""};
    f["low_order_channel_residence_log10_sd"] = 0.3f;
    h["low_order_channel_residence_log10_sd"] = {"float", "0.3",
        "Spread (log10 units) of the lognormal low-order channel residence time. A placeholder.",
        "", hn, "param", ""};
    f["fan_terrace_thickness_metres"] = 2.0f;
    h["fan_terrace_thickness_metres"] = {"float", "2",
        "Thickness (m) over which production in fans and terraces is averaged. A placeholder.",
        "", hn, "param", ""};
    f["hollow_length_metres"] = 125.0f;
    h["hollow_length_metres"] = {"float", "125",
        "Length (m) of each Benda & Dunne hollow: it holds its eq. 2 cross-section times this.",
        "Benda & Dunne (1997a section 4.7): a 125 m scar, which with a 1.5 m failure depth gives "
        "their 1200 m^3 landslide. The hollows' fill comes off each cell's budget first.", hn, "param", ""};
    s["segment_overflow_material"] = "alluvium";
    h["segment_overflow_material"] = {"string", "alluvium",
        "What a full routing segment's overflow becomes downstream: alluvium or colluvium.",
        "alluvium: spilled colluvium joins the next segment's fluvial bed material (counted in the "
        "wave state). colluvium: spilled colluvium stays colluvium (a deposit longer than its "
        "segment), across link ends too. The cap (max_storage_thickness_metres) is not in Benda & Dunne.",
        hn, "param", ""};
    f["hollow_min_failure_depth_metres"] = 1.3f;
    h["hollow_min_failure_depth_metres"] = {"float", "1.3",
        "A Benda & Dunne hollow fails only when unstable and at least this deep (m); 0: no limit.",
        "Not in the papers: they fix every landslide at 1.5 m (1200 m^3) with a ~2500 yr mean interval. "
        "1.3 m gives about that interval on North Fork Smith (2540 yr, mean failure depth 1.42 m).",
        hn, "param", ""};
    f["low_order_channel_width_metres"] = 2.0f;
    h["low_order_channel_width_metres"] = {"float", "2",
        "Width (m) of the cells' first- and second-order channel stores. A placeholder.",
        "Sets their thickness, over which production is averaged.", hn, "param", ""};
    s["depth_series_drainage_areas_km2"] = "3,25,215";
    h["depth_series_drainage_areas_km2"] = {"string", "3,25,215",
        "Drainage areas (km^2, comma separated) of the segments whose depths are written each year.",
        "The segment with the nearest area; Benda & Dunne's Figures 4 and 5 use 3, 25 and 215.",
        hn, "param", ""};
    b["write_segment_depth_series_csv"] = true;
    h["write_segment_depth_series_csv"] = {"bool", "true",
        "Write the yearly stored depths of the depth_series_drainage_areas_km2 segments.", "",
        out, "switch", ""};

    // well_mixed
    f["storage_depth_coefficient"] = 2.0f;
    h["storage_depth_coefficient"] = {"float", "2",
        "Store thickness h = c A^d (A in m^2, h in m): c.",
        "Yanites bucket depth or Lauer & Willenbring bank height.", wm, "param", ""};
    f["storage_depth_exponent"] = 0.0f;
    h["storage_depth_exponent"] = {"float", "0", "d in h = c A^d.", "", wm, "param", ""};
    f["migration_rate_m_yr"] = 0.24f;
    h["migration_rate_m_yr"] = {"float", "0.24", "Channel migration rate (m/yr).",
        "Lauer & Willenbring. Default: the Neuse value of their Table 2.", wm, "param", ""};
    f["sinuosity"] = 1.8f;
    h["sinuosity"] = {"float", "1.8", "Channel sinuosity.", "Lauer & Willenbring.", wm, "param", ""};
    f["aggradation_rate_m_yr"] = 0.0f;
    h["aggradation_rate_m_yr"] = {"float", "0", "Valley aggradation rate (m/yr).",
        "Lauer & Willenbring: material lost to the valley fill.", wm, "param", ""};
    f["floodplain_class_fraction"] = 0.75f;
    h["floodplain_class_fraction"] = {"float", "0.75",
        "Fraction of the floodplain in the tracked size class.", "Lauer & Willenbring.",
        wm, "param", ""};

    // Run
    i["spin_up_yr"] = 30000;
    h["spin_up_yr"] = {"int", "30000", "Years run before reporting.",
        "Long enough for every store to reach its own steady state. The slowest "
        "mode of a well-mixed store is C-14 decay (1/lambda = 8.3 kyr); 20 kyr "
        "left errors of 1-4 % against the analytical solutions, 30 kyr does not.",
        run, "param", ""};
    i["report_window_yr"] = 5000;
    h["report_window_yr"] = {"int", "5000",
        "Years over which reported values are flux-weighted means.", "", run, "param", ""};

    // Samples
    s["sample_points_fname"] = "NULL";
    h["sample_points_fname"] = {"string", "NULL",
        "CSV of sample points (latitude, longitude).",
        "Network mode. Points are snapped to the channel and inverted for "
        "apparent erosion rates in every run.", run, "param", ""};
    lsdtt::declare_sample_basin_keep_incomplete_parameter(b, h);
    lsdtt::declare_sample_basin_snap_parameters(f, s, h);
    lsdtt::declare_sample_snap_pixels_parameter(i, h);
    s["single_sample_mixing_lengths_metres"] = "100,1000,10000";
    h["single_sample_mixing_lengths_metres"] = {"string", "100,1000,10000",
        "Comma-separated mixing lengths (m) for the single-sample model; NULL: off.",
        "Network mode. Output file: <stem>_storage_single_samples.csv. A field "
        "sample taken in year y mixes the bed over a mixing length L upstream, "
        "which at virtual_velocity_m_yr holds the sand of the last w = L / v "
        "years (rounded, at least 1, at most report_window_yr). Its "
        "concentration is the mean of the flux at the sample point over those "
        "years (APPROXIMATION: the flux at the point stands for the flux along "
        "L). One sample per reported year from year w on; the file gives their "
        "spread, their storage signal against the reference run's mean, and "
        "how often that signal exceeds the detection limit, at the network "
        "outlet (point_id -1) and every snapped sample point. L is a reach "
        "length with no basis yet, so it is swept (D25); the default sweep, "
        "100 m to 10 km, is about 1 to 80 yr at 130 m/yr.", out, "param", ""};

    // Outputs
    s["write_output_format"] = "cog";
    h["write_output_format"] = {"string", "cog", "Raster format: cog, gtiff or same_as_input.", "",
        out, "param", ""};
    b["write_run_concentration_rasters"] = true;
    h["write_run_concentration_rasters"] = {"bool", "true",
        "Write per-run concentration and C-14/Be-10 rasters.", "", out, "switch", ""};
    b["write_storage_signal_rasters"] = true;
    h["write_storage_signal_rasters"] = {"bool", "true",
        "Write storage and transit signal rasters.", "", out, "switch", ""};
    b["write_stored_fraction_raster"] = true;
    h["write_stored_fraction_raster"] = {"bool", "true",
        "Write the share of the flux that has been stored.", "", out, "switch", ""};
    b["write_hollow_patch_raster"] = true;
    h["write_hollow_patch_raster"] = {"bool", "true",
        "Write the hollows: hollow id on each patch pixel (geometric) or head pixel (prescribed).",
        "Ids match the hollow_id column of _storage_hollows.csv.", out, "switch", ""};
}

template <class Map>
static double num(Map& m, const char* k) { return static_cast<double>(m[k]); }

// What one network run hands back to analysis_mode ensemble: the sample-point
// results (the values of _storage_samples.csv, unrounded) and the emergent
// run-level quantities. The plain network mode asks for none of it and writes
// its files exactly as before.
struct NetworkSampleOutput
{
    int point_id = -1;
    std::int64_t row = -1, col = -1;
    double drainage_area_m2 = 0.0;
    double stored_fraction = 0.0;
    double true_mean_erate_mm_kyr = 0.0;
    // Indexed by run: instantaneous, reference, full.
    std::array<double, 3> be10{}, c14{}, r1410{}, erate_be10_mm_kyr{}, erate_c14_mm_kyr{};
    // Store production at the point's link over the quartz-weighted mean
    // source production upstream (as in _storage_profile.csv); NaN off a link.
    double p_store_over_p_source = std::numeric_limits<double>::quiet_NaN();
};

struct NetworkRunOutput
{
    std::vector<NetworkSampleOutput> samples;
    std::size_t n_sample_points = 0;
    double outlet_stored_fraction = std::numeric_limits<double>::quiet_NaN();
    // Mass held by the storage model of the full run (g): reach_capacity,
    // event_fill and hollows; 0 for storage_model none without hollows;
    // hollow_network the upland plus routing stock; NaN for the well_mixed
    // models (not exposed).
    double network_stored_mass_g = std::numeric_limits<double>::quiet_NaN();
    // Long-term annual supply to the network (g/yr): the sum of the lateral
    // inputs of every channel pixel.
    double network_supply_g_yr = std::numeric_limits<double>::quiet_NaN();
    // reach_capacity only: stored mass over capacity at the end of the run.
    double final_fill_fraction = std::numeric_limits<double>::quiet_NaN();
    // C-14 decay constant (1/yr) of the run's production set (muon scheme).
    double lambda_c14_per_yr = std::numeric_limits<double>::quiet_NaN();
};

struct NetworkRunControl
{
    // false: no files at all (the ensemble mode without ensemble_write_run_files).
    bool write_files = true;
    // Keys set by the ensemble (factors, list columns) count as given in the
    // parameter file wherever a default depends on that (hollow_network's
    // fill_density_kg_m3 and channel_width_coefficient).
    std::set<std::string> supplied;
};

static int run_network(lsdtt::lsdtt_param_parser& pp,
                       std::map<std::string, bool>& bf,
                       std::map<std::string, float>& ff,
                       std::map<std::string, int>& ifs,
                       std::map<std::string, std::string>& sf,
                       const NetworkRunControl& ctl = NetworkRunControl(),
                       NetworkRunOutput* out = nullptr)
{
    using namespace lsdtt;
    using namespace lsdtt::cosmo_storage;
    const auto t0 = std::chrono::steady_clock::now();
    const auto supplied = [&](const std::string& k) { return pp.parameter_supplied(k) || ctl.supplied.count(k) > 0; };

    if (sf["be10_concentration_raster_prefix"] == "NULL" || sf["c14_concentration_raster_prefix"] == "NULL")
        throw std::invalid_argument("network mode needs be10_concentration_raster_prefix and "
                                    "c14_concentration_raster_prefix");
    const std::string model_name = sf["storage_model"];
    if (model_name != "reach_capacity" && model_name != "well_mixed_yanites"
        && model_name != "well_mixed_lauer_willenbring" && model_name != "none" && model_name != "hollow_network"
        && model_name != "event_fill")
        throw std::invalid_argument("storage_model must be reach_capacity, well_mixed_yanites, "
                                    "well_mixed_lauer_willenbring, none, hollow_network or event_fill");
    const bool event_fill = model_name == "event_fill";
    if (event_fill)
    {
        if (sf["event_fill_riser_retreat_order"] != "nearest_first" && sf["event_fill_riser_retreat_order"] != "proportional")
            throw std::invalid_argument("event_fill_riser_retreat_order must be nearest_first or proportional");
        if (sf["event_fill_deposit_geometry"] != "sheet" && sf["event_fill_deposit_geometry"] != "wedge")
            throw std::invalid_argument("event_fill_deposit_geometry must be sheet or wedge");
    }
    // event_fill_statistics_bands: min_km2,max_km2,min_gradient,max_gradient;...
    struct EventFillBand { double min_km2, max_km2, min_g, max_g; };
    std::vector<EventFillBand> ef_bands;
    if (event_fill)
    {
        const std::string list = sf["event_fill_statistics_bands"];
        std::size_t pos = 0;
        while (pos < list.size())
        {
            const std::size_t e = list.find(';', pos);
            const std::string band = list.substr(pos, e == std::string::npos ? std::string::npos : e - pos);
            if (band.find_first_not_of(" \t") != std::string::npos)
            {
                std::vector<double> v;
                std::size_t q = 0;
                while (q <= band.size())
                {
                    const std::size_t c = band.find(',', q);
                    v.push_back(std::stod(band.substr(q, c == std::string::npos ? std::string::npos : c - q)));
                    if (c == std::string::npos) break;
                    q = c + 1;
                }
                if (v.size() != 4 || !(v[1] > v[0]) || !(v[3] > v[2]))
                    throw std::invalid_argument("event_fill_statistics_bands: each band is "
                                                "min_km2,max_km2,min_gradient,max_gradient with max > min");
                ef_bands.push_back({v[0], v[1], v[2], v[3]});
            }
            if (e == std::string::npos) break;
            pos = e + 1;
        }
    }
    const std::string hollow_name = sf["hollow_model"];
    if (hollow_name != "none" && hollow_name != "prescribed" && hollow_name != "geometric")
        throw std::invalid_argument("hollow_model must be none, prescribed or geometric");
    const bool hollow_network = model_name == "hollow_network";
    if (hollow_network && hollow_name != "none")
        throw std::invalid_argument("storage_model hollow_network has its own hollows: set hollow_model none");
    if (hollow_network && sf["hollow_network_preset"] != "oregon_coast_range")
        throw std::invalid_argument("hollow_network_preset must be oregon_coast_range");
    std::vector<double> series_areas_km2;
    if (hollow_network)
    {
        std::string list = sf["depth_series_drainage_areas_km2"];
        std::size_t pos = 0;
        while (pos <= list.size())
        {
            const std::size_t e = list.find(',', pos);
            const std::string tok = list.substr(pos, e == std::string::npos ? std::string::npos : e - pos);
            if (tok.find_first_not_of(" \t") != std::string::npos)
            {
                std::size_t used = 0;
                const double v = std::stod(tok, &used);
                if (!(v > 0.0)) throw std::invalid_argument("depth_series_drainage_areas_km2 must be positive");
                series_areas_km2.push_back(v);
            }
            if (e == std::string::npos) break;
            pos = e + 1;
        }
    }
    if (sf["flood_extent"] != "basin" && sf["flood_extent"] != "link")
        throw std::invalid_argument("flood_extent must be basin or link");
    if (sf["flood_response"] != "erode_or_deposit" && sf["flood_response"] != "erode_then_deposit")
        throw std::invalid_argument("flood_response must be erode_or_deposit or erode_then_deposit");
    raster_output_format out_fmt = raster_output_format::cog;
    if (sf["write_output_format"] == "gtiff") out_fmt = raster_output_format::gtiff;
    else if (sf["write_output_format"] == "same_as_input") out_fmt = raster_output_format::same_as_input;

    // Site config, validated before any I/O (same as lsdtt-cosmo-prediction).
    CosmoSiteConfig site_cfg;
    site_cfg.muon_scheme = sf["muon_scheme"];
    site_cfg.scaling_scheme = sf["scaling_scheme"];
    site_cfg.atmosphere = sf["atmosphere"];
    site_cfg.crn_nc_file = sf["crn_nc_fname"];
    site_cfg.topographic_shielding_raster_prefix = sf["topographic_shielding_raster_prefix"];
    site_cfg.topo_shield_value = num(ff, "topo_shield_value");
    site_cfg.read_path = pp.get_read_path();
    constexpr CosmoSiteCaps caps = CosmoSiteCaps::Production | CosmoSiteCaps::ShieldingScalars
                                   | CosmoSiteCaps::ShieldingRasters;
    validate_cosmo_site_config(site_cfg, caps);

    // DEM and routing, as lsdtt-cosmo-prediction does them.
    lsdtt_data_loader loader;
    std::cout << "Loading DEM: " << pp.get_full_read_path() << "\n";
    loader.open_raster(pp.get_full_read_path());
    lsdtt_raster_cpu dem(loader);
    std::cout << apply_interior_nodata_method(dem, sf["interior_nodata_method"],
                                              sf["nodata_fill_method_choice"],
                                              ifs["nodata_fill_max_iter"], 0) << "\n";
    const lsdtt_raster_meta& meta = dem.get_meta();
    lsdtt_raster_cpu dem_for_flow = dem;
    if (bf["fill_before_routing"])
        dem_for_flow = fill_pits(dem, static_cast<float>(ff["min_slope_for_fill"]));
    lsdtt_flowinfo_options fo;
    fo.boundary_conditions = sf["boundary_conditions"];
    fo.build_topological_order = true;
    fo.build_s_vector = true;   // the channel sources need it, samples or not
    std::unique_ptr<lsdtt_flow_base> flow_ptr =
        make_flow_base(dem_for_flow.get_data_array(), dem_for_flow.get_mask_array(), dem_for_flow.get_meta(), fo);
    const auto& flow = dynamic_cast<const lsdtt_flowinfo&>(*flow_ptr);
    const lsdtt_junction_network_cpu junctions(
        flow, flow.get_sources_index_threshold(ifs["threshold_contributing_pixels"]));

    // Source rasters.
    auto load = [&](const std::string& prefix) {
        const std::string path = pp.add_read_path_if_needed(prefix + ".tif");
        std::cout << "Loading " << path << "\n";
        lsdtt_data_loader ld;
        ld.open_raster(path);
        return lsdtt_raster_cpu(ld);
    };
    const bool have_al26 = sf["al26_concentration_raster_prefix"] != "NULL";
    lsdtt_raster_cpu be10 = load(sf["be10_concentration_raster_prefix"]);
    lsdtt_raster_cpu c14 = load(sf["c14_concentration_raster_prefix"]);
    lsdtt_raster_cpu al26 = have_al26 ? load(sf["al26_concentration_raster_prefix"])
                                      : load_raster_or_uniform(be10, "NULL", "", 0.0);
    const MultiNuclideRasters conc{std::move(be10), std::move(al26), std::move(c14)};
    const lsdtt_raster_cpu erate = load_raster_or_uniform(
        dem, sf["background_erosion_rate_raster_prefix"], pp.get_read_path(), num(ff, "effective_erosion_rate"));
    const bool have_quartz = sf["quartz_weight_raster_prefix"] != "NULL";
    const lsdtt_raster_cpu weight = have_quartz ? load(sf["quartz_weight_raster_prefix"]) : erate;
    std::unique_ptr<lsdtt_raster_cpu> window;
    if (sf["sieve_window_fraction_raster_prefix"] != "NULL")
        window = std::make_unique<lsdtt_raster_cpu>(load(sf["sieve_window_fraction_raster_prefix"]));
    else if (num(ff, "sieve_window_fraction") != 1.0)
        window = std::make_unique<lsdtt_raster_cpu>(
            load_raster_or_uniform(dem, "NULL", "", num(ff, "sieve_window_fraction")));
    const NetworkSources sources = build_network_sources(
        conc, weight, have_quartz ? WeightKind::quartz_kg_m2_yr : WeightKind::erosion_eff, erate, window.get());

    // Site (production, shielding) for the inversion and P_source; Be-10 and
    // C-14 rasters differ under lsdn.
    site_cfg.nuclide = "Be10";
    const CosmoSite site_be = build_cosmo_site(dem, site_cfg, caps);
    std::cout << site_be.summary() << "\n";
    site_cfg.nuclide = "C14";
    const CosmoSite site_c = build_cosmo_site(dem, site_cfg, caps);

    // Network and per-pixel geometry. The reference and full runs are copies
    // of the instantaneous network: they share its description.
    StorageNetwork inst_net(flow, junctions, sources);
    const std::int64_t n = inst_net.n_pixels();
    std::cout << "Channel network: " << inst_net.channel_order().size() << " channel pixels, "
              << inst_net.links().size() << " links\n";
    const std::vector<double> area = flow.accumulate();
    std::vector<double> length(static_cast<std::size_t>(n), meta.cell_size);
    for (std::int64_t k = 0; k < n; ++k)
    {
        if (!flow.is_valid_cell(k)) continue;
        const std::int64_t r = flow.receiver_of_unchecked(k);
        if (r >= 0 && r != k && (r / meta.n_cols) != (k / meta.n_cols) && (r % meta.n_cols) != (k % meta.n_cols))
            length[k] = meta.cell_size * std::sqrt(2.0);
    }
    const ProductionChoice choice{sf["scaling_scheme"], sf["muon_scheme"], sf["atmosphere"]};
    std::vector<double> p_store;
    const auto link_prod = build_link_production(inst_net, dem, &site_be.topographic_shielding(), choice,
                                                 site_be.crn_nc(), &p_store);
    // Quartz-weighted mean source scaling (x shielding) upstream of every pixel.
    std::vector<double> p_source(static_cast<std::size_t>(n), 0.0);
    {
        lsdtt_raster_cpu ps = site_be.production();
        auto& d = ps.get_data_array();
        const auto& t = site_be.topographic_shielding().get_data_array();
        for (int r = 0; r < meta.n_rows; ++r)
            for (int c = 0; c < meta.n_cols; ++c) d(r, c) *= t(r, c);
        const lsdtt_raster_cpu acc = calculate_accumulated_crn_raster(ps, weight, flow);
        for (std::int64_t k = 0; k < n; ++k)
            if (acc.get_mask_array().data()[k]) p_source[k] = acc.get_data()[static_cast<std::size_t>(k)];
    }

    // Models.
    StorageNetwork ref_net = inst_net, full_net = inst_net;
    const bool lw = model_name == "well_mixed_lauer_willenbring";
    const std::string res = sf["active_layer_resolution"];
    if (res != "auto" && res != "reach" && res != "pixel")
        throw std::invalid_argument("active_layer_resolution must be auto, reach or pixel");
    if (res == "reach" && lw)
        throw std::invalid_argument("active_layer_resolution reach cannot run with "
                                    "well_mixed_lauer_willenbring, which traces every pixel; use auto or pixel");
    ActiveLayerParams ap;
    ap.resolution = (res == "pixel" || (res == "auto" && lw)) ? ActiveLayerParams::Resolution::pixel
                                                               : ActiveLayerParams::Resolution::reach;
    std::cout << "Active bed per " << (ap.resolution == ActiveLayerParams::Resolution::reach ? "reach" : "pixel")
              << "\n";
    ap.virtual_velocity_m_yr = num(ff, "virtual_velocity_m_yr");
    ap.thickness_m = num(ff, "active_layer_thickness_metres");
    ap.fill_density_kg_m3 = num(ff, "fill_density_kg_m3");
    ap.water_depth_m = num(ff, "water_depth_metres");
    ActiveLayerModel al_ref(ref_net, length, link_prod, ap), al_full(full_net, length, link_prod, ap);
    al_ref.initialise_at_instantaneous(ref_net);
    al_full.initialise_at_instantaneous(full_net);

    std::unique_ptr<ReachCapacityModel> rcm;
    std::unique_ptr<WellMixedModel> wmm;
    std::unique_ptr<EventFillModel> efm;
    StorageModel* store = nullptr;
    if (model_name == "reach_capacity")
    {
        ReachCapacityParams rp;
        rp.width_coefficient = num(ff, "channel_width_coefficient");
        rp.width_exponent = num(ff, "channel_width_exponent");
        rp.valley_to_channel_width_ratio = num(ff, "valley_to_channel_width_ratio");
        rp.max_storage_thickness_m = num(ff, "max_storage_thickness_metres");
        rp.fill_density_kg_m3 = num(ff, "fill_density_kg_m3");
        rp.flood_anchor_return_period_1_yr = num(ff, "flood_anchor_return_period_1_yr");
        rp.flood_anchor_load_years_1 = num(ff, "flood_anchor_load_years_1");
        rp.flood_anchor_return_period_2_yr = num(ff, "flood_anchor_return_period_2_yr");
        rp.flood_anchor_load_years_2 = num(ff, "flood_anchor_load_years_2");
        rp.basin_wide_floods = sf["flood_extent"] == "basin";
        rp.flood_erodes_or_deposits = sf["flood_response"] == "erode_or_deposit";
        rp.target_fill_fraction = num(ff, "target_fill_fraction");
        rp.target_fill_drift_per_kyr = num(ff, "target_fill_drift_per_kyr");
        rp.withhold_fraction = num(ff, "withhold_fraction");
        rp.controller_window_yr = num(ff, "controller_window_yr");
        rp.seed = static_cast<std::uint64_t>(ifs["random_seed"]);
        rcm = std::make_unique<ReachCapacityModel>(full_net, sources, area, length, link_prod, rp);
        store = rcm.get();
    }
    else if (model_name != "none" && !hollow_network && !event_fill)
    {
        WellMixedParams wp;
        wp.form = model_name == "well_mixed_yanites" ? WellMixedForm::yanites_bucket
                                                     : WellMixedForm::lauer_willenbring;
        wp.width_coefficient = num(ff, "channel_width_coefficient");
        wp.width_exponent = num(ff, "channel_width_exponent");
        wp.valley_to_channel_width_ratio = num(ff, "valley_to_channel_width_ratio");
        wp.storage_depth_coefficient = num(ff, "storage_depth_coefficient");
        wp.storage_depth_exponent = num(ff, "storage_depth_exponent");
        wp.fill_density_kg_m3 = num(ff, "fill_density_kg_m3");
        wp.migration_rate_m_yr = num(ff, "migration_rate_m_yr");
        wp.sinuosity = num(ff, "sinuosity");
        wp.aggradation_rate_m_yr = num(ff, "aggradation_rate_m_yr");
        wp.floodplain_class_fraction = num(ff, "floodplain_class_fraction");
        wmm = std::make_unique<WellMixedModel>(full_net, sources, area, length, link_prod, wp);
        wmm->initialise_at_instantaneous(full_net);
        store = wmm.get();
    }
    // Hollows (full run only), first in the chain: they act on the head input
    // before the active bed sees it.
    HollowSet hollows;
    std::unique_ptr<HollowModel> hm;
    std::vector<HollowModel::FailureRecord> failure_log;
    std::vector<std::array<PathwayProduction, kNuclides>> hollow_prod;
    if (hollow_name != "none")
    {
        HollowPlacementParams hp;
        hp.geometry = hollow_name == "geometric" ? HollowGeometry::geometric : HollowGeometry::prescribed;
        hp.capacity_m3 = num(ff, "hollow_capacity_m3");
        hp.critical_gradient = num(ff, "hollow_critical_gradient");
        hp.colluvium_depth_m = num(ff, "hollow_colluvium_depth_metres");
        std::unique_ptr<lsdtt_raster_cpu> grad;
        if (hp.geometry == HollowGeometry::geometric)
            grad = std::make_unique<lsdtt_raster_cpu>(compute_gradient_magnitude_3x3_square(dem));
        hollows = place_hollows(flow, full_net, grad.get(), hp);
        hollow_prod = build_hollow_production(hollows, dem, &site_be.topographic_shielding(), choice,
                                              site_be.crn_nc());
        HollowStoreParams hs;
        hs.fill_density_kg_m3 = num(ff, "fill_density_kg_m3");
        hs.packet_interval_yr = ifs["hollow_packet_interval_yr"];
        hs.trigger_return_period_yr = num(ff, "hollow_trigger_return_period_yr");
        hs.mean_recurrence_yr = num(ff, "hollow_mean_recurrence_yr");
        hs.seed = static_cast<std::uint64_t>(ifs["random_seed"]);
        hs.basin_wide_storms = sf["flood_extent"] == "basin";
        hm = std::make_unique<HollowModel>(full_net, sources, hollows, hollow_prod, hs);
        hm->set_failure_log(&failure_log);
        double cap = 0.0;
        for (const Hollow& h : hollows.hollows) cap += h.capacity_m3;
        std::cout << "Hollows (" << hollow_name << "): " << hollows.hollows.size() << " of "
                  << hollows.n_first_order_heads << " channel heads, total capacity " << cap << " m^3\n";
    }
    // event_fill: hollows' failures (through the hollow sink) and prescribed
    // events fill the valley floors.
    ThreeRunParams tp;
    tp.spin_up_yr = ifs["spin_up_yr"];
    tp.report_yr = ifs["report_window_yr"];
    if (rcm) rcm->start_relaxed(tp.t_start + tp.spin_up_yr);   // target_fill_drift_per_kyr acts after spin-up
    long ef_events_read = 0, ef_events_snapped = 0;
    std::vector<double> ef_gradient;
    if (event_fill)
    {
        const double rho = num(ff, "fill_density_kg_m3");
        const auto g_cm2 = [rho](double m) { return m * rho / 10.0; };
        EventFillParams ep;
        ep.width_coefficient = num(ff, "channel_width_coefficient");
        ep.width_exponent = num(ff, "channel_width_exponent");
        ep.valley_to_channel_width_ratio = num(ff, "valley_to_channel_width_ratio");
        ep.fill_density_kg_m3 = rho;
        ep.reach.slot_width_fraction = num(ff, "event_fill_slot_width_fraction");
        ep.reach.incision_rate = g_cm2(num(ff, "event_fill_incision_rate_m_yr"));
        ep.reach.riser_retreat_rate_m_yr = num(ff, "event_fill_riser_retreat_rate_m_yr");
        ep.reach.order = sf["event_fill_riser_retreat_order"] == "proportional" ? RiserRetreatOrder::proportional
                                                                               : RiserRetreatOrder::nearest_first;
        ep.reach.stranded_fraction = num(ff, "event_fill_stranded_fraction");
        ep.reach.flood_scour_depth = g_cm2(num(ff, "event_fill_flood_scour_depth_metres"));
        ep.reach.flood_return_period_yr = num(ff, "event_fill_flood_return_period_yr");
        ep.reach.debris_flow_scour_depth = g_cm2(num(ff, "event_fill_debris_flow_scour_depth_metres"));
        ep.deposition_gradient = num(ff, "event_fill_deposition_gradient");
        ep.geometry = sf["event_fill_deposit_geometry"] == "wedge" ? EventFillGeometry::wedge : EventFillGeometry::sheet;
        ep.wedge_length_m = num(ff, "event_fill_wedge_length_metres");
        ep.debris_flow_path_width_m = num(ff, "event_fill_debris_flow_path_width_metres");
        ep.basin_wide_floods = sf["flood_extent"] == "basin";
        ep.seed = static_cast<std::uint64_t>(ifs["random_seed"]);   // as the hollows: same storms
        ep.withhold_fraction = num(ff, "withhold_fraction");
        ep.record_from_yr = tp.t_start + tp.spin_up_yr;
        ep.inventory_interval_yr = num(ff, "event_fill_inventory_interval_yr");
        // Link gradients on the routed DEM.
        std::vector<double> zf(static_cast<std::size_t>(n), 0.0);
        for (std::int64_t k = 0; k < n; ++k)
            zf[k] = dem_for_flow.get_data_array()(static_cast<int>(k / meta.n_cols), static_cast<int>(k % meta.n_cols));
        ef_gradient = link_mean_gradient(full_net, zf, length);
        // Prescribed events, snapped to the channel as samples are.
        std::vector<EventFillEvent> events;
        if (sf["event_fill_events_fname"] != "NULL")
        {
            const std::string path = pp.add_read_path_if_needed(sf["event_fill_events_fname"]);
            const lsdtt_point_attribute_read_result loaded =
                load_point_layer_with_attributes(path, meta, {"year", "volume_m3", "event_type"});
            for (const std::string& missing : loaded.fields_missing)
                throw std::invalid_argument("event_fill_events_fname: no column " + missing);
            // The shared snap stage, searching from the point's own pixel (ring 0):
            // a point already on a qualifying channel pixel stays there.
            outlet_resolution_options so;
            so.snapping_method = "expanding_square";
            so.square_snap.contributing_pixels_threshold = static_cast<std::uint64_t>(ifs["threshold_contributing_pixels"]);
            so.square_snap.max_search_radius_pixels = ifs["event_fill_events_snap_max_search_radius_pixels"];
            so.square_snap.min_search_radius_pixels = 0;
            std::vector<lsdtt_input_point> event_points;
            event_points.reserve(loaded.records.size());
            for (const auto& rec : loaded.records) event_points.push_back(rec.point);
            const std::vector<lsdtt_snap_result> event_snaps = snap_outlet_points(flow, event_points, so);
            for (std::size_t i_rec = 0; i_rec < loaded.records.size(); ++i_rec)
            {
                const auto& rec = loaded.records[i_rec];
                ++ef_events_read;
                EventFillEvent e;
                std::string type;
                if (!rec.attributes.at("year").as_int64(e.year) || !rec.attributes.at("volume_m3").as_double(e.volume_m3)
                    || !rec.attributes.at("event_type").as_string(type))
                    throw std::invalid_argument("event_fill_events_fname: row " + std::to_string(rec.point.point_id + 1)
                                                + " has no usable year, volume_m3 or event_type");
                e.type = event_fill_event_type(type);
                if (rec.point.status != lsdtt_point_input_status::success)
                {
                    std::cout << "WARNING: event " << rec.point.point_id + 1 << " is outside the DEM; skipped\n";
                    continue;
                }
                const lsdtt_snap_result& sn = event_snaps[i_rec];
                if (sn.status != lsdtt_snap_status::success || full_net.link_of(sn.snapped_flat) < 0)
                {
                    std::cout << "WARNING: event " << rec.point.point_id + 1 << " did not snap to the channel; skipped\n";
                    continue;
                }
                e.link = full_net.link_of(sn.snapped_flat);
                events.push_back(e);
                ++ef_events_snapped;
            }
            std::cout << "event_fill events: " << ef_events_snapped << " of " << ef_events_read << " snapped\n";
        }
        efm = std::make_unique<EventFillModel>(full_net, sources, area, length, ef_gradient, link_prod, events, ep);
        store = efm.get();
        if (hm) hm->set_failure_sink(efm.get());
        if (!hm && events.empty())
            std::cout << "event_fill: no hollows and no events, so nothing will be stored (full run = reference run)\n";
    }
    // hollow_network: Benda & Dunne's upland timing the budget, then their
    // routing in place of the active bed.
    std::unique_ptr<BendaDunneUplandModel> bdu;
    std::unique_ptr<BendaDunneRoutingModel> bdr;
    if (hollow_network)
    {
        BendaDunneUplandParams up;
        up.cell_size_m = num(ff, "hollow_network_cell_size_metres");
        up.supply_spinup_yr = ifs["hollow_network_supply_spin_up_yr"];
        up.fan_terrace_residence_yr = num(ff, "fan_terrace_residence_yr");
        up.fan_terrace_thickness_m = num(ff, "fan_terrace_thickness_metres");
        up.fan_terrace_residence_log10_sd = num(ff, "fan_terrace_residence_log10_sd");
        up.low_order_channel_residence_yr = num(ff, "low_order_channel_residence_yr");
        up.low_order_channel_residence_log10_sd = num(ff, "low_order_channel_residence_log10_sd");
        up.low_order_channel_width_m = num(ff, "low_order_channel_width_metres");
        up.hollow_length_m = num(ff, "hollow_length_metres");
        // Benda & Dunne's units (150 t = 140 m^3) unless fill_density_kg_m3 is given.
        const double rho_bd = supplied("fill_density_kg_m3") ? num(ff, "fill_density_kg_m3") : 1070.0;
        up.fill_density_kg_m3 = rho_bd;
        const std::string ftr = sf["fan_terrace_release"];
        if (ftr != "bank_erosion" && ftr != "residence")
            throw std::invalid_argument("fan_terrace_release must be bank_erosion or residence");
        up.fan_terrace_release = ftr == "bank_erosion" ? FanTerraceRelease::bank_erosion : FanTerraceRelease::residence;
        up.supply.seed = static_cast<std::uint64_t>(ifs["random_seed"]);
        up.supply.min_failure_depth_m = num(ff, "hollow_min_failure_depth_metres");
        const auto cell_prod = build_grid_cell_production(dem, &site_be.topographic_shielding(), choice,
                                                          site_be.crn_nc(), up.cell_size_m);
        std::cout << "Benda & Dunne supply: spinning up " << up.supply_spinup_yr << " yr...\n";
        bdu = std::make_unique<BendaDunneUplandModel>(full_net, sources, meta.n_rows, meta.n_cols, meta.cell_size,
                                                      length, cell_prod, link_prod, up);
        BendaDunneRoutingParams bp;
        bp.transport_capacity_t_km2_yr = num(ff, "transport_capacity_t_km2_yr");
        bp.width_exponent = num(ff, "channel_width_exponent");
        // hollow_network: unless channel_width_coefficient is given, the
        // routing channels are 3 m wide at 3 km^2 (with the given exponent).
        bp.width_coefficient = supplied("channel_width_coefficient")
                                   ? num(ff, "channel_width_coefficient")
                                   : 3.0 / std::pow(3.0e6, bp.width_exponent);
        bp.fill_density_kg_m3 = rho_bd;
        bp.max_storage_thickness_m = num(ff, "max_storage_thickness_metres");
        {
            const std::string om = sf["segment_overflow_material"];
            if (om != "alluvium" && om != "colluvium")
                throw std::invalid_argument("segment_overflow_material must be alluvium or colluvium");
            bp.overflow_material = om == "colluvium" ? BendaDunneRoutingParams::OverflowMaterial::colluvium
                                                     : BendaDunneRoutingParams::OverflowMaterial::alluvium;
        }
        bp.seed = static_cast<std::uint64_t>(ifs["random_seed"]);
        bp.basin_wide = sf["flood_extent"] == "basin";
        bdr = std::make_unique<BendaDunneRoutingModel>(full_net, sources, area, length, link_prod, bp);
        if (bf["write_segment_depth_series_csv"]) bdr->record_depths_from(tp.t_start + tp.spin_up_yr);
        std::cout << "Benda & Dunne cells: " << bdu->supply().n_cells() << " (" << bdu->grid_rows() << " x "
                  << bdu->grid_cols() << " grid), failures per hollow-year " << bdu->failures_per_hollow_year()
                  << "; routing segments: " << bdr->segments().size() << "\n";
    }
    std::vector<StorageModel*> chain;
    if (hollow_network)
    {
        chain.push_back(bdu.get());
        chain.push_back(bdr.get());
    }
    else
    {
        if (hm) chain.push_back(hm.get());
        chain.push_back(&al_full);
        if (store) chain.push_back(store);
    }
    CompositeStorageModel full(chain);

    // Sample points are snapped before the run so the single-sample model
    // can record their yearly fluxes.
    std::vector<std::int64_t> sample_nodes;
    std::vector<int> sample_ids;
    std::size_t n_sample_points = 0;
    if (sf["sample_points_fname"] != "NULL")
    {
        const std::string pts_path = pp.add_read_path_if_needed(sf["sample_points_fname"]);
        std::vector<lsdtt_input_point> pts = load_csv_latitude_longitude_points_in_raster_crs(pts_path, meta);
        n_sample_points = pts.size();
        // The shared snap stage, searching from the point's own pixel (ring 0):
        // a point already on a qualifying channel pixel stays there.
        outlet_resolution_options so;
        try
        {
            so = sample_basin_point_snap_options(
                sf["sample_basin_snapping_method"], ff["sample_basin_snap_max_search_radius_metres"],
                ifs["sample_snap_max_search_radius_pixels"], flow.cell_size(), static_cast<std::uint64_t>(ifs["threshold_contributing_pixels"]));
        }
        catch (const std::exception& e)
        {
            std::cerr << "FATAL: " << e.what() << "\n";
            return 1;
        }
        if (ifs["sample_snap_max_search_radius_pixels"] >= 0)
            std::cerr << "WARNING: 'sample_snap_max_search_radius_pixels' is deprecated; use "
                         "sample_basin_snap_max_search_radius_metres (the radius in pixels is used as given).\n";
        const std::vector<lsdtt_snap_result> sample_snaps = snap_outlet_points(flow, pts, so);
        for (std::size_t i_pt = 0; i_pt < pts.size(); ++i_pt)
        {
            const lsdtt_input_point& pt = pts[i_pt];
            if (pt.status != lsdtt_point_input_status::success)
            {
                std::cout << "WARNING: sample " << pt.point_id
                          << " (outside_dem): the point is not on the DEM grid; skipped\n";
                continue;
            }
            const lsdtt_snap_result& sn = sample_snaps[i_pt];
            if (sn.status != lsdtt_snap_status::success)
            {
                std::cout << "WARNING: sample " << pt.point_id << " (snap_failed): "
                          << snap_status_to_string(sn.status) << " (threshold_contributing_pixels "
                          << ifs["threshold_contributing_pixels"] << "); skipped\n";
                continue;
            }
            // A basin cut by the DEM edge or nodata is missing part of its
            // catchment, so it is not inverted.
            if (!bf["sample_basin_keep_incomplete"] && !sample_basin_is_complete(flow, sn.snapped_flat))
            {
                std::cout << "WARNING: sample " << pt.point_id
                          << " (incomplete_basin): its basin reaches the DEM edge or nodata; skipped\n";
                continue;
            }
            sample_nodes.push_back(sn.snapped_flat);
            sample_ids.push_back(pt.point_id);
        }
    }
    std::vector<double> mixing_lengths;
    if (sf["single_sample_mixing_lengths_metres"] != "NULL")
    {
        mixing_lengths = pp.parse_double_vector("single_sample_mixing_lengths_metres");
        for (double L : mixing_lengths)
            if (!(L > 0.0)) throw std::invalid_argument("single_sample_mixing_lengths_metres must be > 0");
        // Series at the network outlet (largest drainage area on the channel)
        // and at every snapped sample point.
        std::int64_t outlet = -1;
        for (std::int64_t k : full_net.channel_order())
            if (outlet < 0 || area[static_cast<std::size_t>(k)] > area[static_cast<std::size_t>(outlet)]) outlet = k;
        tp.series_nodes.push_back(outlet);
        for (std::int64_t k : sample_nodes) tp.series_nodes.push_back(k);
    }

    std::cout << "Running " << tp.spin_up_yr << " spin-up + " << tp.report_yr
              << " reported years (instantaneous, reference, full: " << model_name
              << (hm ? " + hollows" : "") << ")...\n";
    const ThreeRunResult r = run_three(inst_net, ref_net, al_ref, full_net, full, tp);
    const Signals sig = compute_signals(r);

    // ---- rasters ----------------------------------------------------------------
    const float nodata = static_cast<float>(meta.no_data_value);
    auto write = [&](const std::vector<double>& v, const std::string& suffix) {
        std::vector<float> d(static_cast<std::size_t>(n), nodata);
        for (std::int64_t k = 0; k < n; ++k)
            if (std::isfinite(v[k])) d[k] = static_cast<float>(v[k]);
        const std::string path = pp.make_output_path(suffix, ".tif");
        std::cout << "Writing " << path << "\n";
        loader.write_full(d, meta, path, out_fmt);
    };
    const char* nucs[3] = {"Be10", "Al26", "C14"};
    const char* runs[3] = {"inst", "ref", "full"};
    if (ctl.write_files && bf["write_run_concentration_rasters"])
    {
        // The instantaneous run is written from the one-year accumulated flux,
        // which is the lsdtt-cosmo-prediction accumulation exactly.
        for (int c = 0; c < kNuclides; ++c)
        {
            if (c == 1 && !have_al26) continue;
            std::vector<double> inst(static_cast<std::size_t>(n), std::numeric_limits<double>::quiet_NaN());
            for (std::int64_t k = 0; k < n; ++k)
                if (inst_net.instantaneous()[k].weight > 0.0) inst[k] = inst_net.instantaneous()[k].concentration(c);
            write(inst, std::string("_storage_inst_") + nucs[c] + "_conc");
            for (int run = 1; run < kRuns; ++run)
                write(r.conc[run][c], std::string("_storage_") + runs[run] + "_" + nucs[c] + "_conc");
        }
        for (int run = 0; run < kRuns; ++run)
        {
            std::vector<double> ratio(static_cast<std::size_t>(n));
            for (std::int64_t k = 0; k < n; ++k) ratio[k] = r.conc[run][2][k] / r.conc[run][0][k];
            write(ratio, std::string("_storage_") + runs[run] + "_R1410");
        }
    }
    if (ctl.write_files && bf["write_storage_signal_rasters"])
    {
        write(sig.storage[0], "_storage_signal_Be10");
        write(sig.storage[2], "_storage_signal_C14");
        write(sig.storage_c14_be10, "_storage_signal_R1410");
        write(sig.transit[0], "_transit_signal_Be10");
        write(sig.transit[2], "_transit_signal_C14");
        write(sig.transit_c14_be10, "_transit_signal_R1410");
    }
    if (ctl.write_files && bf["write_stored_fraction_raster"]) write(r.stored_fraction, "_storage_stored_fraction");

    // ---- hollows ----------------------------------------------------------------
    if (hm && ctl.write_files)
    {
        if (bf["write_hollow_patch_raster"])
        {
            std::vector<double> id(static_cast<std::size_t>(n), std::numeric_limits<double>::quiet_NaN());
            for (std::size_t i = 0; i < hollows.hollows.size(); ++i)
            {
                const Hollow& h = hollows.hollows[i];
                if (h.patch.empty()) id[h.head] = static_cast<double>(i);
                for (std::int64_t k : h.patch) id[k] = static_cast<double>(i);
            }
            write(id, "_storage_hollow_patch");
        }
        // Failures over the whole run, and over the reported window.
        std::vector<long> n_fail(hollows.hollows.size(), 0), n_fail_rep(hollows.hollows.size(), 0);
        std::vector<double> rel_t(hollows.hollows.size(), 0.0);
        for (const auto& f : failure_log)
        {
            ++n_fail[f.hollow];
            rel_t[f.hollow] += f.released_g * 1.0e-6;
            if (f.year >= tp.t_start + tp.spin_up_yr) ++n_fail_rep[f.hollow];
        }
        const double rho_g_m3 = num(ff, "fill_density_kg_m3") * 1.0e3;
        const std::string path = pp.make_output_path("_storage_hollows", ".csv");
        std::ofstream o(path);
        o << std::setprecision(10)
          << "hollow_id,row,col,n_upslope_pixels,patch_pixels,area_m2,capacity_m3,supply_m3_yr,"
             "fill_timescale_yr,final_fill_fraction,Be10_surface_production,n_failures,"
             "n_failures_reported_window,released_t\n";
        for (std::size_t i = 0; i < hollows.hollows.size(); ++i)
        {
            const Hollow& h = hollows.hollows[i];
            const double Q = full_net.lateral(h.head).bulk / rho_g_m3;
            o << i << "," << h.head / meta.n_cols << "," << h.head % meta.n_cols << "," << h.n_upslope << ","
              << h.patch.size() << "," << h.area_m2 << "," << h.capacity_m3 << "," << Q << ","
              << (Q > 0.0 ? h.capacity_m3 / Q : std::numeric_limits<double>::infinity()) << ","
              << hm->stored_g(i) / hm->capacity_g(i) << "," << hollow_prod[i][0].total() << "," << n_fail[i]
              << "," << n_fail_rep[i] << "," << rel_t[i] << "\n";
        }
        std::cout << "Wrote " << path << " (" << hollows.hollows.size() << " hollows, " << failure_log.size()
                  << " failures)\n";
    }

    // ---- event_fill ---------------------------------------------------------------
    if (efm && ctl.write_files)
    {
        const double rho = num(ff, "fill_density_kg_m3");
        const double m_per_g_cm2 = 10.0 / rho;            // thickness g cm^-2 -> m
        const double g_per_m3 = rho * 1.0e3;
        const std::int32_t max_link = full_net.links().back();
        // Residence pieces by link; the tail slope is fitted above the median.
        std::vector<std::vector<std::pair<double, double>>> tr(static_cast<std::size_t>(max_link + 1)),
            inv(static_cast<std::size_t>(max_link + 1));
        for (const auto& pc : efm->transit_pieces()) tr[pc.link].emplace_back(pc.mass_g, pc.time_yr);
        for (const auto& pc : efm->inventory_pieces()) inv[pc.link].emplace_back(pc.mass_g, pc.time_yr);
        const auto stats = [](const std::vector<std::pair<double, double>>& pieces) {
            const ResidenceStatistics first = residence_statistics(pieces, std::numeric_limits<double>::quiet_NaN());
            return residence_statistics(pieces, first.median_yr);
        };
        const auto stats_header = [](const std::string& p) {
            return p + "_mass_g," + p + "_mean_yr," + p + "_sd_yr," + p + "_cv," + p + "_median_yr," + p + "_p90_yr,"
                   + p + "_p90_over_median," + p + "_tail_slope," + p + "_tail_min_yr," + p + "_n_pieces";
        };
        const auto stats_row = [](std::ostream& o, const ResidenceStatistics& r) {
            o << "," << r.mass_g << "," << r.mean_yr << "," << r.sd_yr << "," << r.cv << "," << r.median_yr << ","
              << r.p90_yr << "," << r.p90_over_median << "," << r.tail_slope << "," << r.tail_min_yr << ","
              << r.n_pieces;
        };
        {
            const std::string path = pp.make_output_path("_storage_event_fill_links", ".csv");
            std::ofstream o(path);
            o << std::setprecision(10)
              << "link,outlet_row,outlet_col,drainage_area_km2,length_m,mean_valley_width_m,gradient,"
                 "final_fill_mean_m,final_fill_max_m,terrace_m3,channel_level_m,slot_fraction,debris_flows_in,"
                 "debris_flows_scouring,debris_flows_depositing,landslides,flush_years,deposited_debris_flow_g,"
                 "deposited_landslide_g,scoured_g,flushed_g,incised_g,riser_g,debris_flow_exported_g,"
              << stats_header("transit") << "," << stats_header("inventory") << "\n";
            for (std::int32_t l : full_net.links())
            {
                const EventFillReach& rc = efm->reach(l);
                const EventFillLinkTotals& lt = efm->link_totals(l);
                const std::int64_t op = full_net.link_pixels(l).back();
                double max_th = 0.0;
                for (const auto& st : rc.floor().strips()) max_th = std::max(max_th, st.stack.total_thickness());
                const double floor_cm2 = rc.floor().floor_area_m2() * 1.0e4;
                o << l << "," << op / meta.n_cols << "," << op % meta.n_cols << "," << area[op] * 1e-6 << ","
                  << efm->link_length_m(l) << "," << rc.mean_valley_width_m() << "," << efm->link_gradient(l) << ","
                  << rc.floor().stored_g() / floor_cm2 * m_per_g_cm2 << "," << max_th * m_per_g_cm2 << ","
                  << rc.terrace_g() / g_per_m3 << "," << rc.channel_level() * m_per_g_cm2 << "," << rc.slot_fraction()
                  << "," << lt.flows_in << "," << lt.flows_scouring << "," << lt.flows_depositing << ","
                  << lt.landslides << "," << lt.flush_years << "," << lt.deposited_debris_flow_g << ","
                  << lt.deposited_landslide_g << "," << lt.scoured_g << "," << lt.flushed_g << "," << lt.incised_g
                  << "," << lt.riser_g << "," << lt.exported_g;
                stats_row(o, stats(tr[l]));
                stats_row(o, stats(inv[l]));
                o << "\n";
            }
            std::cout << "Wrote " << path << " (" << full_net.links().size() << " links)\n";
        }
        if (!ef_bands.empty())
        {
            const std::string path = pp.make_output_path("_storage_event_fill_bands", ".csv");
            std::ofstream o(path);
            o << std::setprecision(10) << "band,min_km2,max_km2,min_gradient,max_gradient,n_links,"
              << stats_header("transit") << "," << stats_header("inventory") << "\n";
            for (std::size_t b = 0; b < ef_bands.size(); ++b)
            {
                const EventFillBand& bd = ef_bands[b];
                std::vector<std::pair<double, double>> t_pool, i_pool;
                long nlinks = 0;
                for (std::int32_t l : full_net.links())
                {
                    const double a = area[full_net.link_pixels(l).back()] * 1e-6, g = efm->link_gradient(l);
                    if (!(a >= bd.min_km2 && a < bd.max_km2 && g >= bd.min_g && g < bd.max_g)) continue;
                    ++nlinks;
                    t_pool.insert(t_pool.end(), tr[l].begin(), tr[l].end());
                    i_pool.insert(i_pool.end(), inv[l].begin(), inv[l].end());
                }
                o << b << "," << bd.min_km2 << "," << bd.max_km2 << "," << bd.min_g << "," << bd.max_g << "," << nlinks;
                stats_row(o, stats(t_pool));
                stats_row(o, stats(i_pool));
                o << "\n";
            }
            std::cout << "Wrote " << path << " (" << ef_bands.size() << " bands)\n";
        }
        if (bf["write_event_fill_inventory_csv"])
        {
            const std::string path = pp.make_output_path("_storage_event_fill_inventory", ".csv");
            std::ofstream o(path);
            const double t_end = tp.t_start + tp.spin_up_yr + tp.report_yr - 1;
            o << std::setprecision(10) << "link,strip,width_fraction,deposit,thickness_m,age_yr,mass_g\n";
            long rows = 0;
            for (std::int32_t l : full_net.links())
            {
                const EventFillFloor& fl = efm->reach(l).floor();
                const double floor_cm2 = fl.floor_area_m2() * 1.0e4;
                for (std::size_t j = 0; j < fl.strips().size(); ++j)
                {
                    const EventFillStrip& st = fl.strips()[j];
                    const auto& deps = st.stack.deposits();
                    for (std::size_t d = 0; d < deps.size(); ++d, ++rows)
                        o << l << "," << j << "," << st.width_fraction << "," << d << ","
                          << deps[d].thickness * m_per_g_cm2 << "," << t_end - deps[d].t_deposited << ","
                          << deps[d].thickness * st.width_fraction * floor_cm2 << "\n";
                }
            }
            std::cout << "Wrote " << path << " (" << rows << " deposits)\n";
        }
    }

    // ---- hollow_network segments ---------------------------------------------------
    if (bdr && ctl.write_files)
    {
        const auto& segs = bdr->segments();
        const auto& rd = bdr->depth_record();
        const auto& ra = bdr->alluvial_record();
        auto quant = [](std::vector<float> v, double q) {
            if (v.empty()) return std::numeric_limits<double>::quiet_NaN();
            const std::size_t k = static_cast<std::size_t>(q * (v.size() - 1));
            std::nth_element(v.begin(), v.begin() + k, v.end());
            return static_cast<double>(v[k]);
        };
        const double thr = 0.3;   // Benda & Dunne's sediment-wave state
        const std::string path = pp.make_output_path("_storage_segments", ".csv");
        std::ofstream o(path);
        o << std::setprecision(8)
          << "segment_id,link,index_in_link,outlet_row,outlet_col,drainage_area_km2,length_m,width_m,"
             "travel_distance_m_yr,final_depth_m,mean_depth_m,median_depth_m,p90_depth_m,max_depth_m,"
             "median_alluvial_depth_m,wave_state_fraction,overflow_g\n";
        for (std::size_t i = 0; i < segs.size(); ++i)
        {
            const auto& sg = segs[i];
            const std::int64_t op = full_net.link_pixels(sg.link).back();
            double mean = std::numeric_limits<double>::quiet_NaN(), med = mean, p90 = mean, mx = mean, amed = mean,
                   wave = mean;
            if (i < rd.size() && !rd[i].empty())
            {
                double sum = 0.0;
                mx = 0.0;
                for (float d : rd[i]) { sum += d; mx = std::max(mx, static_cast<double>(d)); }
                mean = sum / rd[i].size();
                med = quant(rd[i], 0.5);
                p90 = quant(rd[i], 0.9);
                amed = quant(ra[i], 0.5);
                long nw = 0;
                for (float d : ra[i]) nw += d > amed + thr;
                wave = static_cast<double>(nw) / ra[i].size();
            }
            o << i << "," << sg.link << "," << sg.index << "," << op / meta.n_cols << "," << op % meta.n_cols << ","
              << sg.area_m2 * 1e-6 << "," << sg.length_m << "," << sg.width_m << ","
              << bdr->travel_distance_m(sg.area_m2) << "," << bdr->depth_m(i) << "," << mean << "," << med << ","
              << p90 << "," << mx << "," << amed << "," << wave << "," << sg.overflow_g << "\n";
        }
        std::cout << "Wrote " << path << " (" << segs.size() << " segments)\n";
        if (bf["write_segment_depth_series_csv"] && !series_areas_km2.empty() && !rd.empty())
        {
            // The segment nearest each area (log distance), the middle one of its link.
            std::vector<std::size_t> pick;
            for (double a : series_areas_km2)
            {
                std::size_t best = 0;
                double bd = std::numeric_limits<double>::infinity();
                for (std::size_t i = 0; i < segs.size(); ++i)
                {
                    if (segs[i].index != bdr->n_segments(segs[i].link) / 2) continue;
                    const double d = std::fabs(std::log(segs[i].area_m2 * 1e-6 / a));
                    if (d < bd) { bd = d; best = i; }
                }
                pick.push_back(best);
            }
            const std::string sp = pp.make_output_path("_storage_segment_depth_series", ".csv");
            std::ofstream so(sp);
            so << std::setprecision(6) << "year";
            for (std::size_t k = 0; k < pick.size(); ++k)
                so << ",depth_m_seg" << pick[k] << "_A" << segs[pick[k]].area_m2 * 1e-6 << "km2"
                   << ",alluvial_depth_m_seg" << pick[k];
            so << "\n";
            for (std::size_t y = 0; y < rd[0].size(); ++y)
            {
                so << tp.t_start + tp.spin_up_yr + static_cast<double>(y);
                for (std::size_t k : pick) so << "," << rd[k][y] << "," << ra[k][y];
                so << "\n";
            }
            std::cout << "Wrote " << sp << "\n";
        }
    }

    // ---- profile ----------------------------------------------------------------
    DetectionLimits lim;
    lim.be10_relative_uncertainty = num(ff, "be10_relative_uncertainty");
    lim.c14_relative_uncertainty = num(ff, "c14_relative_uncertainty");
    lim.detection_buffer = num(ff, "detection_buffer");
    const auto prof = network_profile(full_net, r, sig, area, length, p_source, p_store, lim);
    if (ctl.write_files)
    {
        const std::string path = pp.make_output_path("_storage_profile", ".csv");
        std::ofstream o(path);
        o << std::setprecision(10)
          << "row,col,on_trunk,confluence,drainage_area_m2,distance_from_outlet_metres,stored_fraction,"
             "storage_signal_Be10,storage_signal_R1410,transit_signal_Be10,transit_signal_R1410,"
             "p_store_over_p_source,storage_Be10_below_limit,storage_R1410_below_limit\n";
        for (const auto& p : prof)
            o << p.node / meta.n_cols << "," << p.node % meta.n_cols << "," << p.on_trunk << ","
              << p.confluence << "," << p.drainage_area_m2 << "," << p.distance_from_outlet_m << ","
              << p.stored_fraction << "," << p.storage_be10 << "," << p.storage_c14_be10 << ","
              << p.transit_be10 << "," << p.transit_c14_be10 << "," << p.p_store_over_p_source << ","
              << p.be10_below_limit << "," << p.ratio_below_limit << "\n";
        std::cout << "Wrote " << path << " (" << prof.size() << " rows)\n";
    }

    // ---- samples ----------------------------------------------------------------
    if (sf["sample_points_fname"] != "NULL")
    {
        const std::vector<std::int64_t>& nodes = sample_nodes;
        const std::vector<int>& ids = sample_ids;
        InversionInputs inv;
        inv.muon_scheme = sf["muon_scheme"];
        inv.production = {&site_be.production(), nullptr, &site_c.production()};
        inv.topo_shield = &site_be.topographic_shielding();
        inv.snow_shield = &site_be.snow_shielding();
        inv.self_shield = &site_be.self_shielding();
        inv.flow = &flow;
        inv.emulator = site_be.emulator_inputs();
        const auto res = invert_at_samples(r, nodes, inv);
        const lsdtt_raster_cpu true_mean = calculate_upstream_arithmetic_mean_raster(erate, flow);
        const double to_mm_kyr = 1.0e7 / num(ff, "rock_density_kg_m3");
        // The values are gathered once and both written and handed back, so the
        // ensemble rows carry exactly what this file prints (at 17 digits).
        std::vector<NetworkSampleOutput> samples(res.size());
        for (std::size_t i = 0; i < res.size(); ++i)
        {
            const std::int64_t k = res[i].node;
            NetworkSampleOutput& so = samples[i];
            so.point_id = ids[i];
            so.row = k / meta.n_cols;
            so.col = k % meta.n_cols;
            so.drainage_area_m2 = area[k];
            so.stored_fraction = r.stored_fraction[k];
            so.true_mean_erate_mm_kyr = true_mean.get_data()[static_cast<std::size_t>(k)] * to_mm_kyr;
            for (int run = 0; run < kRuns; ++run)
            {
                so.be10[run] = r.conc[run][0][k];
                so.c14[run] = r.conc[run][2][k];
                so.r1410[run] = r.conc[run][2][k] / r.conc[run][0][k];
                so.erate_be10_mm_kyr[run] = res[i].eff_erate[run][0] * to_mm_kyr;
                so.erate_c14_mm_kyr[run] = res[i].eff_erate[run][2] * to_mm_kyr;
            }
            const std::int32_t l = full_net.link_of(k);
            if (!p_store.empty() && l >= 0 && p_source[static_cast<std::size_t>(k)] > 0.0)
                so.p_store_over_p_source = p_store[static_cast<std::size_t>(l)] / p_source[static_cast<std::size_t>(k)];
        }
        if (ctl.write_files)
        {
            const std::string path = pp.make_output_path("_storage_samples", ".csv");
            std::ofstream o(path);
            o << std::setprecision(10) << "point_id,row,col,drainage_area_m2,stored_fraction,true_mean_erate_mm_kyr";
            for (const char* run : runs)
                o << "," << run << "_Be10_conc," << run << "_C14_conc," << run << "_R1410," << run
                  << "_apparent_erate_Be10_mm_kyr," << run << "_apparent_erate_C14_mm_kyr";
            o << "\n";
            for (const NetworkSampleOutput& so : samples)
            {
                o << so.point_id << "," << so.row << "," << so.col << "," << so.drainage_area_m2 << ","
                  << so.stored_fraction << "," << so.true_mean_erate_mm_kyr;
                for (int run = 0; run < kRuns; ++run)
                    o << "," << so.be10[run] << "," << so.c14[run] << "," << so.r1410[run] << ","
                      << so.erate_be10_mm_kyr[run] << "," << so.erate_c14_mm_kyr[run];
                o << "\n";
            }
            std::cout << "Wrote " << path << " (" << res.size() << " of " << n_sample_points << " points snapped)\n";
        }
        if (out)
        {
            out->samples = std::move(samples);
            out->n_sample_points = n_sample_points;
        }
    }

    // ---- single samples ---------------------------------------------------------
    if (!mixing_lengths.empty() && ctl.write_files)
    {
        const double v = num(ff, "virtual_velocity_m_yr");
        const std::string path = pp.make_output_path("_storage_single_samples", ".csv");
        std::ofstream o(path);
        o << std::setprecision(10)
          << "point_id,row,col,mixing_length_m,window_yr,n_samples,"
             "full_Be10_conc,reference_Be10_conc,Be10_p05,Be10_median,Be10_p95,"
             "storage_Be10_p05,storage_Be10_median,storage_Be10_p95,frac_storage_Be10_above_limit,"
             "full_R1410,reference_R1410,R1410_p05,R1410_median,R1410_p95,"
             "storage_R1410_p05,storage_R1410_median,storage_R1410_p95,frac_storage_R1410_above_limit\n";
        auto q = [](const std::vector<double>& x, double qq) {
            std::vector<double> f;
            for (double y : x) if (std::isfinite(y)) f.push_back(y);
            return f.empty() ? std::nan("") : lsdtt::compute_quantile_interpolated_in_place(f, qq);
        };
        auto frac_above = [](const std::vector<double>& x, double lim_) {
            std::size_t n = 0, a = 0;
            for (double y : x) if (std::isfinite(y)) { ++n; if (std::fabs(y) > lim_) ++a; }
            return n ? static_cast<double>(a) / n : std::nan("");
        };
        for (std::size_t k = 0; k < tp.series_nodes.size(); ++k)
        {
            const std::int64_t node = tp.series_nodes[k];
            const int pid = k == 0 ? -1 : sample_ids[k - 1];
            const double be_ref = r.conc[kReference][0][static_cast<std::size_t>(node)];
            const double c_ref = r.conc[kReference][2][static_cast<std::size_t>(node)];
            const double R_ref = be_ref > 0.0 ? c_ref / be_ref : std::nan("");
            const double be_full = r.conc[kFull][0][static_cast<std::size_t>(node)];
            const double R_full = be_full > 0.0 ? r.conc[kFull][2][static_cast<std::size_t>(node)] / be_full : std::nan("");
            for (double L : mixing_lengths)
            {
                int w = static_cast<int>(std::lround(L / v));
                w = std::max(1, std::min(w, tp.report_yr));
                const auto be = single_sample_concentrations(r.series[kFull][k], w, 0);
                const auto c = single_sample_concentrations(r.series[kFull][k], w, 2);
                std::vector<double> R(be.size()), sb(be.size()), sR(be.size());
                for (std::size_t y = 0; y < be.size(); ++y)
                {
                    R[y] = be[y] > 0.0 ? c[y] / be[y] : std::nan("");
                    sb[y] = be_ref > 0.0 ? be[y] / be_ref - 1.0 : std::nan("");
                    sR[y] = R_ref > 0.0 ? R[y] / R_ref - 1.0 : std::nan("");
                }
                o << pid << "," << node / meta.n_cols << "," << node % meta.n_cols << "," << L << "," << w << ","
                  << be.size() << "," << be_full << "," << be_ref << "," << q(be, 0.05) << "," << q(be, 0.5) << ","
                  << q(be, 0.95) << "," << q(sb, 0.05) << "," << q(sb, 0.5) << "," << q(sb, 0.95) << ","
                  << frac_above(sb, lim.be10()) << "," << R_full << "," << R_ref << "," << q(R, 0.05) << ","
                  << q(R, 0.5) << "," << q(R, 0.95) << "," << q(sR, 0.05) << "," << q(sR, 0.5) << ","
                  << q(sR, 0.95) << "," << frac_above(sR, lim.c14_be10()) << "\n";
            }
        }
        std::cout << "Wrote " << path << " (" << tp.series_nodes.size() << " points x " << mixing_lengths.size()
                  << " mixing lengths)\n";
    }

    // ---- emergent run-level quantities (ensemble mode) ----------------------------
    if (out)
    {
        const std::int64_t o = prof.empty() ? -1 : prof.front().node;
        if (o >= 0) out->outlet_stored_fraction = r.stored_fraction[o];
        double supply = 0.0;
        for (std::int32_t l : full_net.links()) supply += full_net.link_lateral(l).bulk;
        out->network_supply_g_yr = supply;
        if (!link_prod.empty()) out->lambda_c14_per_yr = link_prod.front()[2].lambda;
        if (rcm)
        {
            out->network_stored_mass_g = rcm->total_stored_g();
            out->final_fill_fraction = rcm->total_stored_g() / rcm->total_capacity_g();
        }
        else if (efm)
            out->network_stored_mass_g = efm->total_stored_g();
        else if (bdu)
            out->network_stored_mass_g = bdu->total_stock().bulk + bdr->total_stock().bulk;
        else if (model_name == "none")
            out->network_stored_mass_g = 0.0;
        if (hm && std::isfinite(out->network_stored_mass_g)) out->network_stored_mass_g += hm->total_stored_g();
    }

    // ---- summary ----------------------------------------------------------------
    if (ctl.write_files)
    {
        const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        const std::int64_t o = prof.empty() ? -1 : prof.front().node;
        const std::string path = pp.make_output_path("_storage_summary", ".csv");
        std::ofstream s(path);
        s << std::setprecision(10) << "quantity,value\n"
          << "storage_model," << model_name << "\n"
          << "channel_pixels," << full_net.channel_order().size() << "\n"
          << "links," << full_net.links().size() << "\n"
          << "spin_up_yr," << tp.spin_up_yr << "\nreport_window_yr," << tp.report_yr << "\n"
          << "run_seconds," << secs << "\n";
        if (o >= 0)
            s << "outlet_drainage_area_m2," << area[o] << "\noutlet_stored_fraction," << r.stored_fraction[o]
              << "\noutlet_storage_signal_Be10," << sig.storage[0][o]
              << "\noutlet_storage_signal_R1410," << sig.storage_c14_be10[o]
              << "\noutlet_transit_signal_Be10," << sig.transit[0][o]
              << "\noutlet_transit_signal_R1410," << sig.transit_c14_be10[o] << "\n";
        if (rcm)
        {
            const auto& t = rcm->totals();
            s << "deposited_g," << t.deposited_g << "\nreleased_g," << t.released_g << "\nborrowed_g,"
              << t.borrowed_g << "\nwithheld_g," << t.withheld_g << "\nn_deposits," << t.n_deposits
              << "\nn_removals," << t.n_removals << "\nfinal_fill_fraction," << rcm->total_stored_g() / rcm->total_capacity_g()
              << "\n";
        }
        if (hm)
        {
            const auto& t = hm->totals();
            s << "hollow_model," << hollow_name << "\nhollows," << hollows.hollows.size()
              << "\nchannel_heads," << hollows.n_first_order_heads
              << "\nchannel_heads_without_hollow," << hollows.n_heads_without_hollow
              << "\nhollow_capacity_m3," << hm->total_capacity_g() / (num(ff, "fill_density_kg_m3") * 1.0e3)
              << "\nhollow_final_fill_fraction," << hm->total_stored_g() / hm->total_capacity_g()
              << "\nhollow_supplied_g," << t.supplied_g << "\nhollow_trapped_g," << t.trapped_g
              << "\nhollow_released_g," << t.released_g << "\nhollow_failures," << t.n_failures << "\n";
        }
        if (bdu)
        {
            const auto& t = bdu->totals();
            const auto& rt = bdr->totals();
            double hs = 0.0, ls = 0.0, ts = 0.0;
            for (int c = 0; c < bdu->supply().n_cells(); ++c)
            {
                hs += bdu->hollow_share(c); ls += bdu->low_order_share(c); ts += bdu->toeslope_share(c);
            }
            const double nc = bdu->supply().n_cells();
            s << "hollow_network_preset," << sf["hollow_network_preset"] << "\nhollow_network_cells," << nc
              << "\nfailures_per_hollow_year," << bdu->failures_per_hollow_year()
              << "\nmean_hollow_share," << hs / nc << "\nmean_low_order_channel_share," << ls / nc
              << "\nmean_toeslope_share," << ts / nc << "\nupland_budget_g," << t.budget_g
              << "\nupland_delivered_g," << t.delivered_g << "\nto_fans_terraces_g," << t.to_fans_g
              << "\nfrom_fans_terraces_g," << t.from_fans_g << "\nfrom_low_order_channels_g," << t.from_low_order_g << "\nupland_initial_stock_g," << bdu->initial_stock().bulk << "\nhollow_failures," << t.n_failures
              << "\nmean_failure_depth_m," << (t.n_failures > 0 ? t.failure_depth_sum_m / t.n_failures : 0.0)
              << "\ndebris_flows," << t.n_debris_flows << "\nupland_stock_g," << bdu->total_stock().bulk
              << "\nrouting_segments," << bdr->segments().size() << "\nrouting_stock_g,"
              << bdr->total_stock().bulk << "\nrouting_lateral_g," << rt.lateral_g << "\nrouting_out_g,"
              << rt.out_g << "\nabraded_g," << rt.abraded_g << "\noverflow_g," << rt.overflow_g << "\n";
            s << "fan_terrace_release," << sf["fan_terrace_release"] << "\n";
            if (sf["fan_terrace_release"] == "bank_erosion")
            {
                // Bank length implied by each store's constant release at Benda &
                // Dunne's rates (0.02 m/yr fans, 0.06 m/yr terraces).
                std::vector<double> lf, lt;
                double sf_g = 0.0, st_g = 0.0;
                for (std::int32_t l : full_net.links())
                {
                    if (!(bdu->bank_release_g_yr(l) > 0.0)) continue;
                    (bdu->is_terrace(l) ? lt : lf).push_back(bdu->bank_length_m(l));
                    (bdu->is_terrace(l) ? st_g : sf_g) += bdu->bank_store(l).bulk;
                }
                auto med = [](std::vector<double> v) {
                    if (v.empty()) return std::numeric_limits<double>::quiet_NaN();
                    std::nth_element(v.begin(), v.begin() + v.size() / 2, v.end());
                    return v[v.size() / 2];
                };
                s << "fan_stores," << lf.size() << "\nterrace_stores," << lt.size()
                  << "\nfan_implied_bank_length_median_m," << med(lf)
                  << "\nterrace_implied_bank_length_median_m," << med(lt) << "\nfan_stock_g," << sf_g
                  << "\nterrace_stock_g," << st_g << "\n";
            }
        }
        if (efm)
        {
            const auto& t = efm->totals();
            const double released = t.scoured_g + t.flushed_g + t.incised_g + t.riser_g;
            const double stored = efm->total_stored_g(), debt = efm->total_debt_g();
            // Floor: deposited = released + stored; debt: borrowed = withheld + owed.
            double bal = 0.0;
            if (t.deposited_g > 0.0) bal = std::fabs(t.deposited_g - released - stored) / t.deposited_g;
            if (t.borrowed_g > 0.0) bal = std::max(bal, std::fabs(t.borrowed_g - t.withheld_g - debt) / t.borrowed_g);
            s << "model_status,hybrid\nevent_fill_events_read," << ef_events_read << "\nevent_fill_events_snapped,"
              << ef_events_snapped << "\nevent_fill_hollow_debris_flow_g," << t.hollow_debris_flow_g
              << "\nevent_fill_prescribed_g," << t.prescribed_g << "\nevent_fill_borrowed_g," << t.borrowed_g
              << "\nevent_fill_withheld_g," << t.withheld_g << "\nevent_fill_debt_g," << debt
              << "\nevent_fill_deposited_g," << t.deposited_g << "\nevent_fill_scoured_g," << t.scoured_g
              << "\nevent_fill_flushed_g," << t.flushed_g << "\nevent_fill_incised_g," << t.incised_g
              << "\nevent_fill_riser_g," << t.riser_g << "\nevent_fill_debris_flow_exported_g,"
              << t.debris_flow_exported_g << "\nevent_fill_stored_g," << stored << "\nn_debris_flows,"
              << t.n_debris_flows << "\nn_landslides," << t.n_landslides << "\nn_flush_link_years,"
              << t.n_flush_link_years << "\nevent_fill_balance_relative_error," << bal << "\n";
            std::cout << "event_fill: " << t.n_debris_flows << " debris flows (" << (hm ? hm->totals().n_failures : 0)
                      << " hollow failures), " << t.n_landslides << " landslides, " << t.n_flush_link_years
                      << " flush link-years; deposited " << t.deposited_g * 1e-6 << " t, stored " << stored * 1e-6
                      << " t; balance relative error " << bal << "\n";
        }
        if (wmm)
        {
            const auto& t = wmm->totals();
            s << "to_store_g," << t.to_store_g << "\nreturned_g," << t.returned_g << "\nto_valley_fill_g,"
              << t.to_valley_fill_g << "\nn_depleted_pixel_years," << t.n_depleted << "\n";
        }
        std::cout << "Wrote " << path << "\n";
        if (o >= 0)
            std::cout << "Outlet: stored fraction " << r.stored_fraction[o] << "; storage signal Be-10 "
                      << 100.0 * sig.storage[0][o] << " %, C-14/Be-10 " << 100.0 * sig.storage_c14_be10[o]
                      << " %; transit signal Be-10 " << 100.0 * sig.transit[0][o] << " %\n";
        std::cout << "Network run took " << secs << " s\n";
    }
    return 0;
}

// -----------------------------------------------------------------------------
// analysis_mode: ensemble
//
// Network mode run repeatedly in this process with parameter overrides, for
// seed ensembles, Morris screening and Sobol indices over network parameters.
// The designs and estimators are src/utils/lsdtt_sensitivity (Morris 1991 with
// Campolongo et al. 2007 mu*; Saltelli et al. 2010 S1 and Jansen 1999 ST).
// Every run of a design uses the same model seed (common random numbers), and
// the whole design is repeated for each seed of ensemble_random_seeds. Factors
// are physical network inputs: the dimensionless groups the response is read
// against (stored fraction, turnover M0/Q0, lambda_C14 M0/Q0,
// P_store/P_source) are outputs of each run and are written with it.
// -----------------------------------------------------------------------------
static void declare_ensemble_parameters(std::map<std::string, bool>& b,
                                        std::map<std::string, float>& /*f*/,
                                        std::map<std::string, int>& i,
                                        std::map<std::string, std::string>& s,
                                        lsdtt::lsdtt_help_registry& h)
{
    const std::string en = "Ensemble";
    s["ensemble_design"] = "seeds";
    h["ensemble_design"] = {"string", "seeds",
        "seeds, morris, sobol or list: the runs of analysis_mode ensemble.",
        "Every run is a network-mode run with the network parameters of this file as the base. "
        "seeds = one run per ensemble_random_seeds value. morris = Morris (1991) trajectories over "
        "the factors of ensemble_factors_fname (morris_trajectories x (factors + 1) runs). sobol = "
        "the Saltelli et al. (2010) A, B, AB_i design (sobol_base_samples x (factors + 2) runs). "
        "list = one run per row of ensemble_list_fname. morris, sobol and list designs are repeated "
        "for each model seed. Sample points are required. Outputs: <write_fname>_ensemble_runs.csv "
        "(one row per run and sample point), _ensemble_design.csv (morris, sobol), "
        "_ensemble_morris.csv and _ensemble_morris_summary.csv, _ensemble_sobol.csv.",
        en, "param", ""};
    s["ensemble_random_seeds"] = "33";
    h["ensemble_random_seeds"] = {"string", "33",
        "Comma-separated model random_seed values.",
        "seeds: the realisations. morris, sobol, list: every run of the design uses one seed "
        "(common random numbers) and the design is repeated for each seed.",
        en, "param", ""};
    s["ensemble_factors_fname"] = "NULL";
    h["ensemble_factors_fname"] = {"string", "NULL",
        "CSV of factors for morris and sobol: factor,low,high,scale (scale linear or log10).",
        "Relative to read_path. Each factor is a float or int network parameter (an int is "
        "rounded to the nearest whole number; the value used is written). String and bool "
        "parameters, output switches, random_seed and unknown names are refused.",
        en, "param", ""};
    s["ensemble_list_fname"] = "NULL";
    h["ensemble_list_fname"] = {"string", "NULL",
        "CSV for the list design: header = network parameter names, one run per row.",
        "Relative to read_path. Any network parameter type, strings included (source raster "
        "prefixes, storage_model). Output switches, random_seed, sample_points_fname and "
        "single_sample_mixing_lengths_metres are refused.",
        en, "param", ""};
    i["morris_trajectories"] = 10;
    h["morris_trajectories"] = {"int", "10", "Number of Morris trajectories (r).", "", en, "param", ""};
    i["morris_levels"] = 4;
    h["morris_levels"] = {"int", "4", "Number of Morris grid levels (p, even).", "", en, "param", ""};
    i["sobol_base_samples"] = 64;
    h["sobol_base_samples"] = {"int", "64", "Base sample size N of the Saltelli design.",
        "Indices converge as N^-1/2 (pseudo-random draws).", en, "param", ""};
    i["sobol_bootstrap_samples"] = 200;
    h["sobol_bootstrap_samples"] = {"int", "200",
        "Bootstrap resamples for the Sobol standard errors and 95 % intervals.",
        "The bootstrap seed is ensemble_design_seed + 1.", en, "param", ""};
    i["ensemble_design_seed"] = 1;
    h["ensemble_design_seed"] = {"int", "1", "Seed of the Morris or Saltelli design.",
        "The design is a function of this seed only, on every platform.", en, "param", ""};
    s["ensemble_process_name"] = "NULL";
    h["ensemble_process_name"] = {"string", "NULL",
        "Process label written in every row (e.g. storage_reach_capacity, step_change).",
        "analysis_mode attribution names its ensembles itself; this label is for the reader. "
        "NULL writes the storage_model.", en, "param", ""};
    b["ensemble_write_run_files"] = false;
    h["ensemble_write_run_files"] = {"bool", "false",
        "Write each run's network CSVs as <write_fname>_e<run>_*.csv.",
        "Rasters are never written in ensemble runs.", en, "switch", ""};
    i["ensemble_max_runs"] = 2000;
    h["ensemble_max_runs"] = {"int", "2000",
        "Refuse to start a design with more runs than this.",
        "A guard against a mistyped design running for days.", en, "param", ""};
}

// Keys network mode reads: everything declare_network_parameters declares,
// plus the production and detection keys it shares with detectability.
static std::set<std::string> network_parameter_keys()
{
    std::map<std::string, bool> b;
    std::map<std::string, float> f;
    std::map<std::string, int> i;
    std::map<std::string, std::string> s;
    lsdtt::lsdtt_help_registry h;
    declare_network_parameters(b, f, i, s, h);
    std::set<std::string> keys;
    for (const auto& kv : b) keys.insert(kv.first);
    for (const auto& kv : f) keys.insert(kv.first);
    for (const auto& kv : i) keys.insert(kv.first);
    for (const auto& kv : s) keys.insert(kv.first);
    for (const char* k : {"muon_scheme", "scaling_scheme", "atmosphere", "crn_nc_fname", "rock_density_kg_m3",
                          "fill_density_kg_m3", "be10_relative_uncertainty", "c14_relative_uncertainty",
                          "detection_buffer"})
        keys.insert(k);
    return keys;
}

static bool parse_whole_double(const std::string& t, double& x)
{
    const char* c = t.c_str();
    char* e = nullptr;
    x = std::strtod(c, &e);
    if (e == c) return false;
    while (*e == ' ' || *e == '\t' || *e == '\r') ++e;
    return *e == '\0';
}

static double csv_double(const lsdtt::lsdtt_csv_row& row, const std::string& col, const std::string& file)
{
    double x = 0.0;
    if (!parse_whole_double(row.at(col), x))
        throw std::invalid_argument(file + ": column " + col + " has a value that is not a number (\"" + row.at(col) +
                                    "\")");
    return x;
}

// A CSV field, quoted when it holds a comma, a quote or a newline (RFC 4180).
static std::string csv_field(const std::string& v)
{
    if (v.find_first_of(",\"\n") == std::string::npos) return v;
    std::string o = "\"";
    for (char c : v) o += c == '"' ? std::string("\"\"") : std::string(1, c);
    return o + "\"";
}

static std::string fmt17(double x)
{
    std::ostringstream o;
    o << std::setprecision(17) << x;
    return o.str();
}

// Signals and apparent-rate coordinates of one sample in one run:
// x = eps_app,Be10 / eps_true - 1, y = eps_app,C14 / eps_app,Be10 - 1.
struct EnsembleSampleDerived
{
    double storage_be10, storage_r1410, x_ref, y_ref, x_full, y_full;
};

static EnsembleSampleDerived ensemble_derived(const NetworkSampleOutput& s)
{
    using lsdtt::cosmo_storage::kFull;
    using lsdtt::cosmo_storage::kReference;
    EnsembleSampleDerived d;
    d.storage_be10 = s.be10[kFull] / s.be10[kReference] - 1.0;
    d.storage_r1410 = s.r1410[kFull] / s.r1410[kReference] - 1.0;
    d.x_ref = s.erate_be10_mm_kyr[kReference] / s.true_mean_erate_mm_kyr - 1.0;
    d.y_ref = s.erate_c14_mm_kyr[kReference] / s.erate_be10_mm_kyr[kReference] - 1.0;
    d.x_full = s.erate_be10_mm_kyr[kFull] / s.true_mean_erate_mm_kyr - 1.0;
    d.y_full = s.erate_c14_mm_kyr[kFull] / s.erate_be10_mm_kyr[kFull] - 1.0;
    return d;
}

// The outputs Morris and Sobol analyse, by name.
static const char* const k_ensemble_gsa_outputs[] = {"storage_Be10", "storage_R1410", "x_full", "y_full",
                                                     "stored_fraction"};

static double ensemble_gsa_output(const NetworkSampleOutput& s, int which)
{
    const EnsembleSampleDerived d = ensemble_derived(s);
    switch (which)
    {
    case 0: return d.storage_be10;
    case 1: return d.storage_r1410;
    case 2: return d.x_full;
    case 3: return d.y_full;
    default: return s.stored_fraction;
    }
}

static int run_ensemble(lsdtt::lsdtt_param_parser& pp,
                        std::map<std::string, bool>& bf,
                        std::map<std::string, float>& ff,
                        std::map<std::string, int>& ifs,
                        std::map<std::string, std::string>& sf)
{
    namespace gsa = lsdtt::sensitivity;
    const auto t_start = std::chrono::steady_clock::now();
    const std::string design = sf["ensemble_design"];
    if (design != "seeds" && design != "morris" && design != "sobol" && design != "list")
        throw std::invalid_argument("ensemble_design must be seeds, morris, sobol or list (got \"" + design + "\")");
    if (sf["sample_points_fname"] == "NULL")
        throw std::invalid_argument("analysis_mode ensemble needs sample_points_fname: its outputs are per sample point");
    const std::vector<int> seeds = pp.parse_int_vector("ensemble_random_seeds");
    if (seeds.empty()) throw std::invalid_argument("ensemble_random_seeds is empty");
    for (int sd : seeds)
        if (sd < 0) throw std::invalid_argument("ensemble_random_seeds must be >= 0");
    const int max_runs = ifs["ensemble_max_runs"];
    if (max_runs < 1) throw std::invalid_argument("ensemble_max_runs must be >= 1");

    // Which parameters a design may set, and their types.
    const std::set<std::string> net_keys = network_parameter_keys();
    const auto type_of = [&](const std::string& k) -> char {
        if (!net_keys.count(k)) return 0;
        if (ff.count(k)) return 'f';
        if (ifs.count(k)) return 'i';
        if (sf.count(k)) return 's';
        if (bf.count(k)) return 'b';
        return 0;
    };
    const auto check_key = [&](const std::string& k, const std::string& where) {
        if (k == "random_seed")
            throw std::invalid_argument(where + ": random_seed cannot be a factor or list column; the model seeds "
                                                "are ensemble_random_seeds");
        if (type_of(k) == 0)
            throw std::invalid_argument(where + ": \"" + k + "\" is not a network-mode parameter");
        if (k.rfind("write_", 0) == 0)
            throw std::invalid_argument(where + ": " + k + " is an output switch; ensemble runs write no rasters "
                                                "and ensemble_write_run_files sets the CSVs");
        if (k == "sample_points_fname" || k == "single_sample_mixing_lengths_metres")
            throw std::invalid_argument(where + ": " + k + " is fixed for the whole ensemble");
    };

    // Factors (morris, sobol).
    std::vector<gsa::factor> factors;
    std::vector<char> ftype;
    if (design == "morris" || design == "sobol")
    {
        if (sf["ensemble_factors_fname"] == "NULL")
            throw std::invalid_argument("ensemble_design " + design + " needs ensemble_factors_fname");
        const std::string path = pp.add_read_path_if_needed(sf["ensemble_factors_fname"]);
        const lsdtt::lsdtt_csv_table t = lsdtt::load_csv_table(path);
        for (const char* c : {"factor", "low", "high", "scale"})
            if (!lsdtt::csv_has_column(t, c))
                throw std::invalid_argument("ensemble_factors_fname: missing column " + std::string(c));
        for (const auto& row : t.rows)
        {
            const std::string name = row.at("factor");
            check_key(name, "ensemble_factors_fname");
            const char ty = type_of(name);
            if (ty == 's' || ty == 'b')
                throw std::invalid_argument("ensemble_factors_fname: " + name + " is a " +
                                            (ty == 's' ? "string" : "bool") +
                                            " parameter; morris and sobol vary float and int parameters only "
                                            "(use ensemble_design list)");
            for (const auto& g : factors)
                if (g.name == name) throw std::invalid_argument("ensemble_factors_fname: " + name + " is listed twice");
            gsa::factor g;
            g.name = name;
            g.low = csv_double(row, "low", "ensemble_factors_fname");
            g.high = csv_double(row, "high", "ensemble_factors_fname");
            const std::string sc = row.at("scale");
            if (sc != "linear" && sc != "log10")
                throw std::invalid_argument("ensemble_factors_fname: scale of " + name + " must be linear or log10");
            g.scale = sc == "log10" ? gsa::factor_scale::log10 : gsa::factor_scale::linear;
            factors.push_back(g);
            ftype.push_back(ty);
        }
        gsa::validate_factors(factors);
    }

    // List (list).
    std::vector<std::string> list_keys;
    std::vector<std::vector<std::string>> list_rows;
    if (design == "list")
    {
        if (sf["ensemble_list_fname"] == "NULL")
            throw std::invalid_argument("ensemble_design list needs ensemble_list_fname");
        const lsdtt::lsdtt_csv_table t =
            lsdtt::load_csv_table(pp.add_read_path_if_needed(sf["ensemble_list_fname"]));
        list_keys = t.headers;
        if (list_keys.empty()) throw std::invalid_argument("ensemble_list_fname has no columns");
        std::set<std::string> seen;
        for (const auto& k : list_keys)
        {
            check_key(k, "ensemble_list_fname");
            if (!seen.insert(k).second)
                throw std::invalid_argument("ensemble_list_fname: column " + k + " appears twice");
        }
        for (const auto& row : t.rows)
        {
            std::vector<std::string> v;
            for (const auto& k : list_keys)
            {
                const std::string& x = row.at(k);
                const char ty = type_of(k);
                double d = 0.0;
                if ((ty == 'f' || ty == 'i') && !parse_whole_double(x, d))
                    throw std::invalid_argument("ensemble_list_fname: " + k + " = \"" + x + "\" is not a number");
                if (ty == 'i' && d != std::floor(d))
                    throw std::invalid_argument("ensemble_list_fname: " + k + " = \"" + x + "\" is not a whole number");
                if (ty == 'b' && x != "true" && x != "false" && x != "1" && x != "0")
                    throw std::invalid_argument("ensemble_list_fname: " + k + " = \"" + x + "\" is not true or false");
                v.push_back(x);
            }
            list_rows.push_back(v);
        }
        if (list_rows.empty()) throw std::invalid_argument("ensemble_list_fname has no rows");
    }

    // The design.
    const std::uint64_t design_seed = static_cast<std::uint64_t>(ifs["ensemble_design_seed"]);
    gsa::morris_design md;
    gsa::saltelli_design sd;
    std::size_t n_rows = 1;
    if (design == "morris")
    {
        if (ifs["morris_trajectories"] < 1) throw std::invalid_argument("morris_trajectories must be >= 1");
        if (ifs["morris_levels"] < 2 || ifs["morris_levels"] % 2 != 0)
            throw std::invalid_argument("morris_levels must be even and >= 2");
        md = gsa::make_morris_design(factors.size(), static_cast<std::size_t>(ifs["morris_trajectories"]),
                                     static_cast<std::size_t>(ifs["morris_levels"]), design_seed);
        n_rows = md.n_rows();
    }
    else if (design == "sobol")
    {
        if (ifs["sobol_base_samples"] < 2) throw std::invalid_argument("sobol_base_samples must be >= 2");
        if (ifs["sobol_bootstrap_samples"] < 0) throw std::invalid_argument("sobol_bootstrap_samples must be >= 0");
        sd = gsa::make_saltelli_design(factors.size(), static_cast<std::size_t>(ifs["sobol_base_samples"]),
                                       design_seed);
        n_rows = sd.n_rows();
    }
    else if (design == "list")
        n_rows = list_rows.size();
    const std::size_t n_runs = n_rows * seeds.size();
    if (n_runs > static_cast<std::size_t>(max_runs))
        throw std::invalid_argument("the design has " + std::to_string(n_runs) + " runs (" + std::to_string(n_rows) +
                                    " design rows x " + std::to_string(seeds.size()) + " model seed" +
                                    (seeds.size() == 1 ? "" : "s") + "), more than ensemble_max_runs (" +
                                    std::to_string(max_runs) + ")");
    const auto unit_at = [&](std::size_t row, std::size_t j) {
        return design == "morris" ? md.unit(row, j) : sd.unit(row, j);
    };
    // The value a run uses: a float parameter is held as a float, an int is rounded.
    const auto used_value = [&](std::size_t row, std::size_t j) {
        const double x = gsa::factor_value_from_unit(factors[j], unit_at(row, j));
        return ftype[j] == 'i' ? static_cast<double>(std::llround(x)) : static_cast<double>(static_cast<float>(x));
    };

    const std::string base = pp.get_write_fname();
    const std::string process = sf["ensemble_process_name"] == "NULL" ? sf["storage_model"] : sf["ensemble_process_name"];
    if (process.find_first_of(",\"\n") != std::string::npos)
        throw std::invalid_argument("ensemble_process_name must not contain commas or quotes");
    const bool write_run_files = bf["ensemble_write_run_files"];

    // Design file (morris, sobol): unit coordinates and the values used.
    if (design == "morris" || design == "sobol")
    {
        const std::string path = pp.make_output_path("_ensemble_design", ".csv");
        std::ofstream o(path);
        o << std::setprecision(17) << "design_row";
        if (design == "morris") o << ",trajectory,changed_factor,step_sign";
        else o << ",block,base_row";
        for (const auto& g : factors) o << ",u_" << g.name;
        for (const auto& g : factors) o << "," << g.name;
        o << "\n";
        const std::size_t N = sd.n_base;
        for (std::size_t row = 0; row < n_rows; ++row)
        {
            o << row;
            if (design == "morris")
            {
                const std::size_t cf = md.changed_factor[row];
                o << "," << row / (factors.size() + 1) << ","
                  << (cf == gsa::morris_design::k_no_factor ? std::string("none") : factors[cf].name) << ","
                  << md.step_sign[row];
            }
            else
            {
                const std::size_t blk = row / N;
                o << "," << (blk == 0 ? std::string("A") : blk == 1 ? std::string("B") : "AB_" + factors[blk - 2].name)
                  << "," << row % N;
            }
            for (std::size_t j = 0; j < factors.size(); ++j) o << "," << unit_at(row, j);
            for (std::size_t j = 0; j < factors.size(); ++j) o << "," << used_value(row, j);
            o << "\n";
        }
        std::cout << "Wrote " << path << "\n";
    }

    std::cout << "Ensemble (" << design << "): " << n_rows << " design row" << (n_rows == 1 ? "" : "s") << " x "
              << seeds.size() << " model seed" << (seeds.size() == 1 ? "" : "s") << " = " << n_runs << " runs\n";

    const std::string runs_path = pp.make_output_path("_ensemble_runs", ".csv");
    std::ofstream ro(runs_path);
    ro << std::setprecision(17) << "run,design_row,model_seed,process";
    if (design == "morris" || design == "sobol")
        for (const auto& g : factors) ro << "," << g.name;
    for (const auto& k : list_keys) ro << "," << k;
    ro << ",point_id,row,col,drainage_area_m2,stored_fraction,true_mean_erate_mm_kyr";
    for (const char* run : {"inst", "ref", "full"})
        ro << "," << run << "_Be10_conc," << run << "_C14_conc," << run << "_R1410," << run
           << "_apparent_erate_Be10_mm_kyr," << run << "_apparent_erate_C14_mm_kyr";
    ro << ",storage_Be10,storage_R1410,x_ref,y_ref,x_full,y_full,p_store_over_p_source,outlet_stored_fraction,"
          "network_stored_mass_g,network_supply_g_yr,turnover_yr,lambda_c14_turnover,final_fill_fraction,"
          "run_seconds\n";

    std::vector<NetworkRunOutput> outs(n_runs);
    for (std::size_t si = 0; si < seeds.size(); ++si)
        for (std::size_t row = 0; row < n_rows; ++row)
        {
            const std::size_t run = si * n_rows + row;
            std::map<std::string, bool> b = bf;
            std::map<std::string, float> f = ff;
            std::map<std::string, int> i = ifs;
            std::map<std::string, std::string> s = sf;
            NetworkRunControl ctl;
            ctl.write_files = write_run_files;
            std::vector<std::string> value_text;
            if (design == "morris" || design == "sobol")
                for (std::size_t j = 0; j < factors.size(); ++j)
                {
                    const double x = gsa::factor_value_from_unit(factors[j], unit_at(row, j));
                    if (ftype[j] == 'i') i[factors[j].name] = static_cast<int>(std::llround(x));
                    else f[factors[j].name] = static_cast<float>(x);
                    ctl.supplied.insert(factors[j].name);
                    value_text.push_back(fmt17(used_value(row, j)));
                }
            for (std::size_t j = 0; j < list_keys.size(); ++j)
            {
                const std::string& k = list_keys[j];
                const std::string& x = list_rows[row][j];
                double d = 0.0;
                switch (type_of(k))
                {
                case 'f': parse_whole_double(x, d); f[k] = static_cast<float>(d); break;
                case 'i': parse_whole_double(x, d); i[k] = static_cast<int>(d); break;
                case 'b': b[k] = x == "true" || x == "1"; break;
                default: s[k] = x; break;
                }
                ctl.supplied.insert(k);
                value_text.push_back(csv_field(x));
            }
            i["random_seed"] = seeds[si];
            for (const char* k : {"write_run_concentration_rasters", "write_storage_signal_rasters",
                                  "write_stored_fraction_raster", "write_hollow_patch_raster"})
                b[k] = false;
            lsdtt::lsdtt_param_parser rpp = pp;
            rpp.set_write_fname(base + "_e" + std::to_string(run));
            std::cout << "\n==== ensemble run " << run + 1 << " of " << n_runs << " (design row " << row
                      << ", model seed " << seeds[si] << ") ====\n";
            const auto t0 = std::chrono::steady_clock::now();
            NetworkRunOutput& out = outs[run];
            run_network(rpp, b, f, i, s, ctl, &out);
            const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            if (out.samples.empty())
                throw std::invalid_argument("ensemble run " + std::to_string(run) + ": no sample point snapped to the channel");

            const double turnover = out.network_stored_mass_g / out.network_supply_g_yr;
            for (const NetworkSampleOutput& so : out.samples)
            {
                const EnsembleSampleDerived d = ensemble_derived(so);
                ro << run << "," << row << "," << seeds[si] << "," << process;
                for (const auto& v : value_text) ro << "," << v;
                ro << "," << so.point_id << "," << so.row << "," << so.col << "," << so.drainage_area_m2 << ","
                   << so.stored_fraction << "," << so.true_mean_erate_mm_kyr;
                for (int r = 0; r < 3; ++r)
                    ro << "," << so.be10[r] << "," << so.c14[r] << "," << so.r1410[r] << ","
                       << so.erate_be10_mm_kyr[r] << "," << so.erate_c14_mm_kyr[r];
                ro << "," << d.storage_be10 << "," << d.storage_r1410 << "," << d.x_ref << "," << d.y_ref << ","
                   << d.x_full << "," << d.y_full << "," << so.p_store_over_p_source << ","
                   << out.outlet_stored_fraction << "," << out.network_stored_mass_g << ","
                   << out.network_supply_g_yr << "," << turnover << "," << out.lambda_c14_per_yr * turnover << ","
                   << out.final_fill_fraction << "," << secs << "\n";
            }
            ro.flush();
            if (run == 0)
                std::cout << "run 1 took " << secs << " s; estimated total "
                          << secs * static_cast<double>(n_runs) / 60.0 << " min\n";
        }
    std::cout << "\nWrote " << runs_path << "\n";

    // Per run and sample point: the analysed output, NaN where the point is
    // missing from a run.
    std::vector<int> point_ids;
    for (const auto& so : outs.front().samples) point_ids.push_back(so.point_id);
    const auto output_series = [&](std::size_t si, int pid, int which) {
        std::vector<double> y(n_rows, std::numeric_limits<double>::quiet_NaN());
        for (std::size_t row = 0; row < n_rows; ++row)
            for (const auto& so : outs[si * n_rows + row].samples)
                if (so.point_id == pid) { y[row] = ensemble_gsa_output(so, which); break; }
        return y;
    };
    const int n_outputs = static_cast<int>(sizeof(k_ensemble_gsa_outputs) / sizeof(k_ensemble_gsa_outputs[0]));

    if (design == "morris")
    {
        const std::string path = pp.make_output_path("_ensemble_morris", ".csv");
        std::ofstream o(path);
        o << std::setprecision(17)
          << "model_seed,point_id,output,factor,mu,mu_star,sigma,mu_scaled,mu_star_scaled,sigma_scaled,n_effects,"
             "n_skipped\n";
        // (point, output, factor) -> mu* and scaled mu* over seeds.
        std::map<std::tuple<int, int, std::size_t>, std::pair<std::vector<double>, std::vector<double>>> over_seeds;
        for (std::size_t si = 0; si < seeds.size(); ++si)
            for (int pid : point_ids)
                for (int w = 0; w < n_outputs; ++w)
                {
                    const auto res = gsa::estimate_morris(md, output_series(si, pid, w), factors);
                    for (std::size_t j = 0; j < factors.size(); ++j)
                    {
                        const auto& m = res[j];
                        o << seeds[si] << "," << pid << "," << k_ensemble_gsa_outputs[w] << "," << factors[j].name
                          << "," << m.mu << "," << m.mu_star << "," << m.sigma << "," << m.mu_scaled << ","
                          << m.mu_star_scaled << "," << m.sigma_scaled << "," << m.n_effects << "," << m.n_skipped
                          << "\n";
                        auto& acc = over_seeds[std::make_tuple(pid, w, j)];
                        acc.first.push_back(m.mu_star);
                        acc.second.push_back(m.mu_star_scaled);
                    }
                }
        std::cout << "Wrote " << path << "\n";
        // Seed-to-seed spread of mu* (finite values only).
        const std::string spath = pp.make_output_path("_ensemble_morris_summary", ".csv");
        std::ofstream so(spath);
        so << std::setprecision(17)
           << "point_id,output,factor,n_seeds,mu_star_mean,mu_star_min,mu_star_max,mu_star_scaled_mean,"
              "mu_star_scaled_min,mu_star_scaled_max\n";
        const auto stats = [](const std::vector<double>& v, std::ostream& os) {
            double sum = 0.0, mn = std::numeric_limits<double>::infinity(), mx = -mn;
            std::size_t n = 0;
            for (double x : v)
                if (std::isfinite(x)) { sum += x; mn = std::min(mn, x); mx = std::max(mx, x); ++n; }
            const double nan = std::numeric_limits<double>::quiet_NaN();
            os << "," << (n ? sum / n : nan) << "," << (n ? mn : nan) << "," << (n ? mx : nan);
            return n;
        };
        for (int pid : point_ids)
            for (int w = 0; w < n_outputs; ++w)
                for (std::size_t j = 0; j < factors.size(); ++j)
                {
                    const auto& acc = over_seeds[std::make_tuple(pid, w, j)];
                    std::size_t n = 0;
                    for (double x : acc.first) n += std::isfinite(x) ? 1 : 0;
                    so << pid << "," << k_ensemble_gsa_outputs[w] << "," << factors[j].name << "," << n;
                    stats(acc.first, so);
                    stats(acc.second, so);
                    so << "\n";
                }
        std::cout << "Wrote " << spath << "\n";
    }

    if (design == "sobol")
    {
        const std::size_t n_boot = static_cast<std::size_t>(ifs["sobol_bootstrap_samples"]);
        const std::uint64_t boot_seed = design_seed + 1;
        const std::string path = pp.make_output_path("_ensemble_sobol", ".csv");
        std::ofstream o(path);
        o << std::setprecision(17)
          << "model_seed,point_id,output,factor,S1,S1_bootstrap_se,S1_ci_low,S1_ci_high,ST,ST_bootstrap_se,"
             "ST_ci_low,ST_ci_high,n_base_used,n_base_dropped,output_mean,output_variance,n_bootstrap,confidence\n";
        for (std::size_t si = 0; si < seeds.size(); ++si)
            for (int pid : point_ids)
                for (int w = 0; w < n_outputs; ++w)
                {
                    const gsa::sobol_result res = gsa::estimate_sobol(sd, output_series(si, pid, w), n_boot, boot_seed);
                    for (std::size_t j = 0; j < factors.size(); ++j)
                    {
                        const auto& s1 = res.factors[j].first_order;
                        const auto& st = res.factors[j].total;
                        o << seeds[si] << "," << pid << "," << k_ensemble_gsa_outputs[w] << "," << factors[j].name
                          << "," << s1.estimate << "," << s1.bootstrap_se << "," << s1.ci_low << "," << s1.ci_high
                          << "," << st.estimate << "," << st.bootstrap_se << "," << st.ci_low << "," << st.ci_high
                          << "," << res.n_base_used << "," << res.n_base_dropped << "," << res.mean << ","
                          << res.variance << "," << res.n_boot << "," << res.confidence << "\n";
                    }
                }
        std::cout << "Wrote " << path << "\n";
    }

    const double total = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
    std::cout << "Ensemble: " << n_runs << " runs in " << total << " s\n";
    return 0;
}

// -----------------------------------------------------------------------------
// analysis_mode: attribution
//
// Reads _ensemble_runs.csv files, one per process (storage, a step change in
// erosion rate, ...), and asks at each sample point: given an observed signal,
// how likely is each process to have produced it (lsdtt_cosmo_storage_
// attribution_cpu)? Two views, three readings (pair, Be-10 only, ratio only).
//   apparent view:    a = x_full = eps_app,Be10 / eps_true - 1,
//                     b = y_full = eps_app,C14 / eps_app,Be10 - 1
//   two-isotope view: a = full_Be10 / baseline_ref_Be10 - 1,
//                     b = full_R1410 / baseline_ref_R1410 - 1, the baseline
//                     being the reference run of a steady, no-storage ensemble
//                     (attribution_baseline_fname; mean over its rows at the
//                     point).
// PLACEHOLDER: the apparent-rate view uses the relative CONCENTRATION limits
// (attribution_sigma_be10, attribution_sigma_c14, attribution_buffer) as rate
// limits; see the attribution module header.
// The priors are inputs, not results; they are written next to the
// posteriors.
// -----------------------------------------------------------------------------
static void declare_attribution_parameters(std::map<std::string, bool>& /*b*/,
                                           std::map<std::string, float>& f,
                                           std::map<std::string, int>& i,
                                           std::map<std::string, std::string>& s,
                                           lsdtt::lsdtt_help_registry& h)
{
    const std::string at = "Attribution";
    s["attribution_ensembles"] = "NULL";
    h["attribution_ensembles"] = {"string", "NULL",
        "Process ensembles: name:file[:prior];name:file[:prior] (files relative to read_path).",
        "Each file is an <write_fname>_ensemble_runs.csv of analysis_mode ensemble; the name labels "
        "the process (letters, digits, _ and -). prior is a relative weight (default 1): an input, "
        "not a result. Every file must carry the same sample points. Outputs: "
        "<write_fname>_attribution_grid.csv, _attribution_detectable.csv, _attribution_members.csv, "
        "_attribution_summary.csv.",
        at, "param", ""};
    s["attribution_baseline_fname"] = "NULL";
    h["attribution_baseline_fname"] = {"string", "NULL",
        "_ensemble_runs.csv of a steady, no-storage run: the baseline of the two-isotope view.",
        "Its reference-run Be-10 and C-14/Be-10 at each point (mean over its rows there) are the "
        "baseline. NULL: the two-isotope view is skipped.",
        at, "param", ""};
    f["attribution_sigma_be10"] = 0.03f;
    h["attribution_sigma_be10"] = {"float", "0.03", "Relative analytical uncertainty of Be-10.",
        "The Be-10 detection limit is this plus attribution_buffer. The apparent-rate view uses the "
        "same limit for the rate (PLACEHOLDER).", at, "param", ""};
    f["attribution_sigma_c14"] = 0.03f;
    h["attribution_sigma_c14"] = {"float", "0.03", "Relative analytical uncertainty of C-14.",
        "The ratio limit is the two uncertainties in quadrature plus attribution_buffer.", at, "param", ""};
    f["attribution_buffer"] = 0.0f;
    h["attribution_buffer"] = {"float", "0", "Margin added to both detection limits.", "", at, "param", ""};
    const auto axis = [&](const std::string& view, const std::string& ax, const std::string& what) {
        f["attribution_" + view + "_min_" + ax] = -0.5f;
        h["attribution_" + view + "_min_" + ax] = {"float", "-0.5", "Lowest observation of the grid on " + what + ".",
                                                    "", at, "param", ""};
        f["attribution_" + view + "_max_" + ax] = 0.5f;
        h["attribution_" + view + "_max_" + ax] = {"float", "0.5", "Highest observation of the grid on " + what + ".",
                                                    "", at, "param", ""};
        i["attribution_" + view + "_" + ax + "_nodes"] = 101;
        h["attribution_" + view + "_" + ax + "_nodes"] = {"int", "101", "Grid nodes on " + what + ".", "", at,
                                                          "param", ""};
    };
    axis("apparent", "x", "x = eps_app,Be10 / eps_true - 1 (apparent view)");
    axis("apparent", "y", "y = eps_app,C14 / eps_app,Be10 - 1 (apparent view)");
    axis("two_isotope", "dbe10", "Be-10 / baseline - 1 (two-isotope view)");
    axis("two_isotope", "dr1410", "C-14/Be-10 / baseline - 1 (two-isotope view)");
}

struct AttributionMember
{
    std::string run;
    double full_be10, full_r1410, x_full, y_full;
};

using AttributionPoints = std::map<int, std::vector<AttributionMember>>;

static AttributionPoints load_attribution_members(const std::string& path)
{
    const lsdtt::lsdtt_csv_table t = lsdtt::load_csv_table(path);
    for (const char* c : {"run", "point_id", "full_Be10_conc", "full_R1410", "x_full", "y_full"})
        if (!lsdtt::csv_has_column(t, c))
            throw std::invalid_argument(path + ": missing column " + std::string(c) + " (not an _ensemble_runs.csv?)");
    AttributionPoints pts;
    for (const auto& row : t.rows)
    {
        double pid = 0.0;
        if (!parse_whole_double(row.at("point_id"), pid)) throw std::invalid_argument(path + ": bad point_id");
        pts[static_cast<int>(pid)].push_back({row.at("run"), csv_double(row, "full_Be10_conc", path),
                                              csv_double(row, "full_R1410", path), csv_double(row, "x_full", path),
                                              csv_double(row, "y_full", path)});
    }
    if (pts.empty()) throw std::invalid_argument(path + " has no rows");
    return pts;
}

static int run_attribution(lsdtt::lsdtt_param_parser& pp,
                           std::map<std::string, float>& ff,
                           std::map<std::string, int>& ifs,
                           std::map<std::string, std::string>& sf)
{
    using namespace lsdtt::cosmo_storage;
    struct Spec { std::string name, file; double prior; AttributionPoints pts; };
    std::vector<Spec> specs;
    {
        const std::string list = sf["attribution_ensembles"];
        if (list == "NULL") throw std::invalid_argument("analysis_mode attribution needs attribution_ensembles");
        std::stringstream ss(list);
        std::string item;
        while (std::getline(ss, item, ';'))
        {
            item = lsdtt::csv_trim(item);
            if (item.empty()) continue;
            std::vector<std::string> parts;
            std::stringstream is(item);
            std::string p;
            while (std::getline(is, p, ':')) parts.push_back(lsdtt::csv_trim(p));
            if (parts.size() < 2 || parts.size() > 3 || parts[0].empty() || parts[1].empty())
                throw std::invalid_argument("attribution_ensembles: each entry is name:file[:prior] (got \"" + item + "\")");
            for (char c : parts[0])
                if (!(std::isalnum(static_cast<unsigned char>(c)) || c == '_' || c == '-'))
                    throw std::invalid_argument("attribution_ensembles: process names use letters, digits, _ and - (got \"" +
                                                parts[0] + "\")");
            double prior = 1.0;
            if (parts.size() == 3 && !parse_whole_double(parts[2], prior))
                throw std::invalid_argument("attribution_ensembles: prior of " + parts[0] + " is not a number");
            for (const auto& s : specs)
                if (s.name == parts[0]) throw std::invalid_argument("attribution_ensembles: " + parts[0] + " is listed twice");
            const std::string path = pp.add_read_path_if_needed(parts[1]);
            std::cout << "Process " << parts[0] << " (prior " << prior << "): " << path << "\n";
            specs.push_back({parts[0], path, prior, load_attribution_members(path)});
        }
        if (specs.empty()) throw std::invalid_argument("attribution_ensembles lists no ensemble");
    }
    const auto point_set = [](const AttributionPoints& p) {
        std::set<int> s;
        for (const auto& kv : p) s.insert(kv.first);
        return s;
    };
    const std::set<int> points = point_set(specs.front().pts);
    for (const auto& s : specs)
        if (point_set(s.pts) != points)
            throw std::invalid_argument("attribution_ensembles: " + s.name + " and " + specs.front().name +
                                        " do not carry the same sample points");

    // Baseline of the two-isotope view: mean reference-run Be-10 and R at each point.
    std::map<int, std::pair<double, double>> baseline;
    const bool two_isotope = sf["attribution_baseline_fname"] != "NULL";
    if (two_isotope)
    {
        const std::string path = pp.add_read_path_if_needed(sf["attribution_baseline_fname"]);
        const lsdtt::lsdtt_csv_table t = lsdtt::load_csv_table(path);
        for (const char* c : {"point_id", "ref_Be10_conc", "ref_R1410"})
            if (!lsdtt::csv_has_column(t, c))
                throw std::invalid_argument("attribution_baseline_fname: missing column " + std::string(c));
        std::map<int, std::array<double, 3>> acc;
        for (const auto& row : t.rows)
        {
            double pid = 0.0;
            if (!parse_whole_double(row.at("point_id"), pid))
                throw std::invalid_argument("attribution_baseline_fname: bad point_id");
            auto& a = acc[static_cast<int>(pid)];
            a[0] += csv_double(row, "ref_Be10_conc", path);
            a[1] += csv_double(row, "ref_R1410", path);
            a[2] += 1.0;
        }
        std::set<int> bp;
        for (const auto& kv : acc)
        {
            bp.insert(kv.first);
            baseline[kv.first] = {kv.second[0] / kv.second[2], kv.second[1] / kv.second[2]};
        }
        if (bp != points)
            throw std::invalid_argument("attribution_baseline_fname does not carry the sample points of the ensembles");
        std::cout << "Baseline: " << path << "\n";
    }
    else
        std::cout << "No attribution_baseline_fname: the two-isotope view is skipped\n";

    AttributionLimits lim;
    lim.sigma_be10 = num(ff, "attribution_sigma_be10");
    lim.sigma_c14 = num(ff, "attribution_sigma_c14");
    lim.buffer = num(ff, "attribution_buffer");
    lim.validate();

    struct View { std::string name; AttributionGrid grid; };
    std::vector<View> views;
    {
        const auto grid = [&](const std::string& v, const std::string& a, const std::string& b) {
            AttributionGrid g;
            g.a_min = num(ff, ("attribution_" + v + "_min_" + a).c_str());
            g.a_max = num(ff, ("attribution_" + v + "_max_" + a).c_str());
            g.n_a = ifs["attribution_" + v + "_" + a + "_nodes"];
            g.b_min = num(ff, ("attribution_" + v + "_min_" + b).c_str());
            g.b_max = num(ff, ("attribution_" + v + "_max_" + b).c_str());
            g.n_b = ifs["attribution_" + v + "_" + b + "_nodes"];
            return g;
        };
        views.push_back({"apparent", grid("apparent", "x", "y")});
        if (two_isotope) views.push_back({"two_isotope", grid("two_isotope", "dbe10", "dr1410")});
    }
    const auto member_ab = [&](const std::string& view, int pid, const AttributionMember& m) {
        if (view == "apparent") return std::make_pair(m.x_full, m.y_full);
        const auto& bl = baseline.at(pid);
        return std::make_pair(m.full_be10 / bl.first - 1.0, m.full_r1410 / bl.second - 1.0);
    };

    const std::string gpath = pp.make_output_path("_attribution_grid", ".csv");
    const std::string dpath = pp.make_output_path("_attribution_detectable", ".csv");
    const std::string mpath = pp.make_output_path("_attribution_members", ".csv");
    std::ofstream go(gpath), dout(dpath), mo(mpath);
    go << std::setprecision(17) << "point_id,view,reading,i_a,i_b,o_a,o_b";
    for (const auto& s : specs) go << ",f_" << s.name << ",posterior_" << s.name;
    go << ",no_process\n";
    dout << std::setprecision(17)
         << "point_id,view,reading,process,prior,n_members,n_excluded,n_detectable,fraction\n";
    mo << std::setprecision(17) << "point_id,process,view,run,a,b\n";
    const AttributionReading readings[3] = {AttributionReading::pair, AttributionReading::be10_only,
                                            AttributionReading::ratio_only};
    long n_skipped = 0;
    for (const View& v : views)
        for (int pid : points)
        {
            std::vector<ProcessEnsemble> ens;
            bool all_finite_member = true;
            for (const auto& s : specs)
            {
                ProcessEnsemble pe;
                pe.name = s.name;
                pe.prior = s.prior;
                bool any = false;
                for (const auto& m : s.pts.at(pid))
                {
                    const auto ab = member_ab(v.name, pid, m);
                    pe.a.push_back(ab.first);
                    pe.b.push_back(ab.second);
                    any = any || (std::isfinite(ab.first) && std::isfinite(ab.second));
                    mo << pid << "," << s.name << "," << v.name << "," << m.run << "," << ab.first << "," << ab.second
                       << "\n";
                }
                all_finite_member = all_finite_member && any;
                ens.push_back(std::move(pe));
            }
            if (!all_finite_member)
            {
                // The attribution refuses an ensemble with no finite member.
                std::cout << "WARNING: point " << pid << ", " << v.name
                          << " view: a process has no member with finite a and b; skipped\n";
                ++n_skipped;
                continue;
            }
            for (AttributionReading rd : readings)
            {
                const char* rname = attribution_reading_name(rd);
                for (const ProcessEnsemble& pe : ens)
                {
                    const DetectableFraction df = cosmo_storage_detectable_fraction(pe, lim, rd);
                    dout << pid << "," << v.name << "," << rname << "," << pe.name << "," << pe.prior << ","
                         << df.n_members << "," << df.n_excluded << "," << df.n_detectable << "," << df.fraction << "\n";
                }
                for (const AttributionGridRow& gr : cosmo_storage_attribute_grid(v.grid, ens, lim, rd))
                {
                    go << pid << "," << v.name << "," << rname << "," << gr.i_a << "," << gr.i_b << ","
                       << gr.result.o_a << "," << gr.result.o_b;
                    for (const ProcessAttribution& pa : gr.result.processes) go << "," << pa.f << "," << pa.posterior;
                    go << "," << (gr.result.no_process_produces ? 1 : 0) << "\n";
                }
            }
        }
    std::cout << "Wrote " << gpath << "\n      " << dpath << "\n      " << mpath << "\n";

    const std::string spath = pp.make_output_path("_attribution_summary", ".csv");
    std::ofstream so(spath);
    so << std::setprecision(17) << "quantity,value\n"
       << "sigma_be10," << lim.sigma_be10 << "\nsigma_c14," << lim.sigma_c14 << "\nbuffer," << lim.buffer
       << "\nbe10_limit," << lim.be10_limit() << "\nratio_limit," << lim.ratio_limit()
       << "\napparent_view_limits,PLACEHOLDER (relative concentration limits used as rate limits)"
       << "\nsample_points," << points.size() << "\npoint_views_skipped," << n_skipped << "\n";
    for (const auto& s : specs)
    {
        std::size_t n = 0;
        for (const auto& kv : s.pts) n += kv.second.size();
        so << "prior_" << s.name << "," << s.prior << "\nrows_" << s.name << "," << n << "\n";
    }
    if (two_isotope)
        for (const auto& kv : baseline)
            so << "baseline_ref_Be10_point_" << kv.first << "," << kv.second.first << "\nbaseline_ref_R1410_point_"
               << kv.first << "," << kv.second.second << "\n";
    std::cout << "Wrote " << spath << "\n";
    return 0;
}

// -----------------------------------------------------------------------------
// analysis_mode: grain_history
// -----------------------------------------------------------------------------
static void declare_grain_history_parameters(std::map<std::string, bool>& b,
                                             std::map<std::string, float>& f,
                                             std::map<std::string, int>& i,
                                             std::map<std::string, std::string>& s,
                                             lsdtt::lsdtt_help_registry& h)
{
    const std::string g = "Grain history", tg = "Grain history: Torres durations";
    s["grain_history_mode"] = "sedres_match";
    h["grain_history_mode"] = {"string", "sedres_match",
        "sedres_match or forward.",
        "sedres_match = Ben-Israel et al. (2022) SedRes: each grain is followed "
        "through burial episodes until its Be-10 and Al-26 both match a sample "
        "(residence time: grain_residence_time). "
        "forward = grains start at given concentrations and go through "
        "grain_n_episodes episodes; their transit times and concentrations are "
        "written.", g, "param", ""};
    s["grain_samples_fname"] = "NULL";
    h["grain_samples_fname"] = {"string", "NULL",
        "CSV of samples for sedres_match, relative to read_path.",
        "Columns sample_name, be10_atoms_g, be10_uncertainty_atoms_g, al26_atoms_g, "
        "al26_uncertainty_atoms_g (1 sigma).", g, "param", ""};
    f["grain_site_latitude_degrees"] = 45.0f;
    h["grain_site_latitude_degrees"] = {"float", "45",
        "Mean latitude of the river, for production.",
        "Production is Stone (2000) scaling as SedRes's Stone2000.m does it (latitude "
        "rounded to the nearest 10 degrees picks the coefficients; |latitude| is "
        "used), with the SedRes sea-level high-latitude rates.", g, "param", ""};
    f["grain_site_elevation_metres"] = 50.0f;
    h["grain_site_elevation_metres"] = {"float", "50",
        "Mean elevation of the river (m), for production.", "", g, "param", ""};
    s["grain_depth_distribution"] = "exponential";
    h["grain_depth_distribution"] = {"string", "exponential",
        "exponential or uniform: burial depth of each episode.",
        "exponential has mean grain_mean_depth_metres; with grain_residence_time "
        "first_match it reproduces Ben-Israel et al. (2022) Table 1. uniform draws "
        "on [0, 2 grain_mean_depth_metres] (SedRes HdistType 2, the setting in "
        "BeAlResTime_father.m and the paper's text, which gives medians 1.2-2x "
        "the published ones).", g, "param", ""};
    s["grain_residence_time"] = "first_match";
    h["grain_residence_time"] = {"string", "first_match",
        "first_match or midpoint: a matched grain's residence time.",
        "first_match = the first time both nuclides match (reproduces Ben-Israel "
        "et al. 2022 Table 1). midpoint = midpoint of the first and last "
        "matching times (the paper's Section 2.3.2 text).", g, "param", ""};
    f["grain_mean_depth_metres"] = 10.0f;
    h["grain_mean_depth_metres"] = {"float", "10",
        "Mean burial depth of an episode (m).", "", g, "param", ""};
    s["grain_duration_distribution"] = "exponential";
    h["grain_duration_distribution"] = {"string", "exponential",
        "exponential, uniform or tempered_pareto: duration of each episode.",
        "exponential has mean grain_duration_yr (SedRes TdistType 1, rounded to "
        "whole years when grain_round_durations); uniform draws on [0, "
        "grain_duration_yr]; tempered_pareto is Torres et al. (2017) Eq. 14 "
        "scaled by T_cut (a HYBRID with SedRes depths).", g, "param", ""};
    f["grain_duration_yr"] = 20.0f;
    h["grain_duration_yr"] = {"float", "20",
        "Mean (exponential) or maximum (uniform) episode duration (yr).", "", g, "param", ""};
    b["grain_round_durations"] = true;
    h["grain_round_durations"] = {"bool", "true",
        "Round exponential durations to whole years, as SedRes does.", "", g, "param", ""};
    i["n_grains"] = 1000;
    h["n_grains"] = {"int", "1000",
        "Grains per sample (sedres_match) or in total (forward).",
        "Ben-Israel et al. (2022) used 1000.", g, "param", ""};
    f["grain_max_time_yr"] = 1.0e6f;
    h["grain_max_time_yr"] = {"float", "1e6",
        "sedres_match: a grain is followed for at most this long (yr).", "", g, "param", ""};
    i["grain_max_steps"] = 1000000;
    h["grain_max_steps"] = {"int", "1000000",
        "sedres_match: at most this many episodes per grain.", "", g, "param", ""};
    f["grain_max_inherited_be10_atoms_g"] = -1.0f;
    h["grain_max_inherited_be10_atoms_g"] = {"float", "-1",
        "sedres_match: inherited Be-10 is drawn on [0, this] (atoms/g).",
        "Negative: the SedRes rule, min over the samples of (Be-10 - its "
        "uncertainty). Inherited Al-26 is 6.75 x Be-10.", g, "param", ""};
    i["grain_n_episodes"] = 0;
    h["grain_n_episodes"] = {"int", "0",
        "forward: episodes per grain.",
        "0: Torres et al. (2017) n_x = nearest integer of torres_channel_length_metres "
        "/ x_tran with x_tran = Q_s / (E_L h) (Eq. 4), at least 1.", g, "param", ""};
    f["grain_initial_be10_atoms_g"] = 0.0f;
    h["grain_initial_be10_atoms_g"] = {"float", "0",
        "forward: Be-10 of every grain at the start (atoms/g).", "", g, "param", ""};
    f["grain_initial_al26_atoms_g"] = 0.0f;
    h["grain_initial_al26_atoms_g"] = {"float", "0",
        "forward: Al-26 of every grain at the start (atoms/g).", "", g, "param", ""};
    b["write_grain_histories_csv"] = true;
    h["write_grain_histories_csv"] = {"bool", "true",
        "Output file: <stem>_grain_history_grains.csv, one row per grain.", "", g, "output", ""};

    f["torres_gamma"] = 1.2f;
    h["torres_gamma"] = {"float", "1.2", "Torres et al. (2017) Eq. 14 scale gamma.",
        "Their fit to meandering-model storage durations (Fig. 3a).", tg, "param", ""};
    f["torres_alpha"] = 0.8f;
    h["torres_alpha"] = {"float", "0.8", "Torres et al. (2017) Eq. 14 tail index alpha.", "", tg, "param", ""};
    f["torres_beta"] = 120.0f;
    h["torres_beta"] = {"float", "120", "Torres et al. (2017) Eq. 14 tempering beta (units of T_cut).",
        "", tg, "param", ""};
    f["torres_t_cut_yr"] = 0.0f;
    h["torres_t_cut_yr"] = {"float", "0",
        "Cutoff time T_cut (yr) scaling the tempered Pareto.",
        "0: T_cut = torres_c1 x torres_channel_width_metres / "
        "torres_max_lateral_migration_m_yr (Eq. 3). Torres et al.'s meandering "
        "model had T_cut = 350 yr.", tg, "param", ""};
    f["torres_c1"] = 13.6f;
    h["torres_c1"] = {"float", "13.6", "Torres et al. (2017) Eq. 3 constant c1 (13.6 +- 3.3).", "", tg, "param", ""};
    f["torres_channel_width_metres"] = 0.0f;
    h["torres_channel_width_metres"] = {"float", "0", "Channel width w (m), Eq. 3.", "", tg, "param", ""};
    f["torres_max_lateral_migration_m_yr"] = 0.0f;
    h["torres_max_lateral_migration_m_yr"] = {"float", "0",
        "Maximum lateral migration rate E_L,max (m/yr), Eq. 3.", "", tg, "param", ""};
    f["torres_channel_length_metres"] = 0.0f;
    h["torres_channel_length_metres"] = {"float", "0", "Channel length L (m) for n_x.", "", tg, "param", ""};
    f["torres_sediment_flux_m3_yr"] = 0.0f;
    h["torres_sediment_flux_m3_yr"] = {"float", "0", "Volumetric sediment flux Q_s (m^3/yr), Eq. 4.", "", tg, "param", ""};
    f["torres_mean_lateral_migration_m_yr"] = 0.0f;
    h["torres_mean_lateral_migration_m_yr"] = {"float", "0", "Mean lateral migration rate E_L (m/yr), Eq. 4.", "", tg, "param", ""};
    f["torres_channel_depth_metres"] = 0.0f;
    h["torres_channel_depth_metres"] = {"float", "0", "Channel depth h (m), Eq. 4.", "", tg, "param", ""};
}

static double quantile_of(std::vector<double> v, double q)
{
    if (v.empty()) return std::numeric_limits<double>::quiet_NaN();
    return lsdtt::compute_quantile_interpolated_in_place(v, q);
}

static int run_grain_history(lsdtt::lsdtt_param_parser& pp, std::map<std::string, bool>& bf,
                             std::map<std::string, float>& ff, std::map<std::string, int>& ifs,
                             std::map<std::string, std::string>& sf)
{
    using namespace lsdtt::cosmo_storage;
    const std::string mode = sf["grain_history_mode"];
    if (mode != "sedres_match" && mode != "forward")
        throw std::invalid_argument("grain_history_mode must be sedres_match or forward");
    GrainHistoryParams gp;
    const std::string dd = sf["grain_depth_distribution"], td = sf["grain_duration_distribution"];
    if (dd != "uniform" && dd != "exponential")
        throw std::invalid_argument("grain_depth_distribution must be uniform or exponential");
    if (td != "exponential" && td != "uniform" && td != "tempered_pareto")
        throw std::invalid_argument("grain_duration_distribution must be exponential, uniform or tempered_pareto");
    gp.depth_distribution = dd == "uniform" ? GrainDepthDistribution::uniform : GrainDepthDistribution::exponential;
    gp.depth_m = ff["grain_mean_depth_metres"];
    gp.duration_distribution = td == "exponential" ? GrainDurationDistribution::exponential
                             : td == "uniform"     ? GrainDurationDistribution::uniform
                                                   : GrainDurationDistribution::tempered_pareto;
    gp.duration_yr = ff["grain_duration_yr"];
    gp.round_durations = bf["grain_round_durations"];
    gp.tempered_pareto = {ff["torres_gamma"], ff["torres_alpha"], ff["torres_beta"]};
    double t_cut = ff["torres_t_cut_yr"];
    if (gp.duration_distribution == GrainDurationDistribution::tempered_pareto && !(t_cut > 0.0))
        t_cut = torres_t_cut_yr(ff["torres_c1"], ff["torres_channel_width_metres"],
                                ff["torres_max_lateral_migration_m_yr"]);
    gp.t_cut_yr = t_cut > 0.0 ? t_cut : 350.0;
    const double lat = ff["grain_site_latitude_degrees"], elev = ff["grain_site_elevation_metres"];
    gp.production = sedres_production(elev, lat);
    gp.validate();
    const int n_grains = ifs["n_grains"];
    if (n_grains < 1) throw std::invalid_argument("n_grains must be >= 1");
    const std::uint64_t seed = static_cast<std::uint64_t>(ifs["random_seed"]);
    const double Pbe = gp.production.nuclide[0].P_sp + gp.production.nuclide[0].P_mu;
    const double Pal = gp.production.nuclide[1].P_sp + gp.production.nuclide[1].P_mu;
    std::cout << "grain_history (" << mode << "): surface production Be-10 " << Pbe << ", Al-26 " << Pal
              << " atoms/g/yr at " << lat << " deg, " << elev << " m\n";
    if (gp.duration_distribution == GrainDurationDistribution::tempered_pareto)
        std::cout << "  Torres tempered-Pareto durations (HYBRID with SedRes depths), T_cut " << gp.t_cut_yr << " yr\n";
    const bool write_grains = bf["write_grain_histories_csv"];
    const auto t0 = std::chrono::steady_clock::now();

    if (mode == "sedres_match")
    {
        if (sf["grain_samples_fname"] == "NULL")
            throw std::invalid_argument("grain_history_mode sedres_match needs grain_samples_fname");
        const lsdtt::lsdtt_csv_table t = lsdtt::load_csv_table(pp.add_read_path_if_needed(sf["grain_samples_fname"]));
        for (const char* c : {"sample_name", "be10_atoms_g", "be10_uncertainty_atoms_g", "al26_atoms_g",
                              "al26_uncertainty_atoms_g"})
            if (!lsdtt::csv_has_column(t, c))
                throw std::invalid_argument(std::string("grain_samples_fname: missing column ") + c);
        std::vector<std::string> names;
        std::vector<GrainObservation> obs;
        for (const auto& r : t.rows)
        {
            GrainObservation o;
            o.conc = {std::stod(r.at("be10_atoms_g")), std::stod(r.at("al26_atoms_g"))};
            o.unc = {std::stod(r.at("be10_uncertainty_atoms_g")), std::stod(r.at("al26_uncertainty_atoms_g"))};
            if (!(o.conc[0] > 0.0) || !(o.conc[1] > 0.0) || !(o.unc[0] >= 0.0) || !(o.unc[1] >= 0.0))
                throw std::invalid_argument("grain_samples_fname: concentrations must be > 0 and uncertainties >= 0");
            names.push_back(r.at("sample_name"));
            obs.push_back(o);
        }
        if (obs.empty()) throw std::invalid_argument("grain_samples_fname has no samples");
        SedResMatchParams mp;
        if (sf["grain_residence_time"] != "first_match" && sf["grain_residence_time"] != "midpoint")
            throw std::invalid_argument("grain_residence_time must be first_match or midpoint");
        mp.residence = sf["grain_residence_time"] == "first_match" ? SedResResidence::first_match
                                                                   : SedResResidence::midpoint;
        mp.max_steps = ifs["grain_max_steps"];
        mp.max_time_yr = ff["grain_max_time_yr"];
        mp.max_inherited_be10 = ff["grain_max_inherited_be10_atoms_g"];
        if (mp.max_inherited_be10 < 0.0)
        {
            double m = std::numeric_limits<double>::infinity();
            for (const auto& o : obs) m = std::min(m, o.conc[0] - o.unc[0]);
            mp.max_inherited_be10 = std::max(0.0, m);
        }
        std::ofstream gfile;
        if (write_grains)
        {
            gfile.open(pp.make_output_path("_grain_history_grains", ".csv"));
            gfile << std::setprecision(10)
                  << "sample_name,grain,success,t_first_yr,t_last_yr,residence_yr,inherited_be10_atoms_g,episodes\n";
        }
        const std::string sp = pp.make_output_path("_grain_history_summary", ".csv");
        std::ofstream so(sp);
        so << std::setprecision(10)
           << "sample_name,be10_atoms_g,be10_uncertainty_atoms_g,al26_atoms_g,al26_uncertainty_atoms_g,"
              "n_grains,n_success,success_percent,residence_median_yr,residence_p25_yr,residence_p75_yr,"
              "residence_min_yr,residence_max_yr,first_match_median_yr,last_match_median_yr,"
              "max_inherited_be10_atoms_g,p_surface_be10,p_surface_al26\n";
        for (std::size_t j = 0; j < obs.size(); ++j)
        {
            GrainEpisodeSampler smp(gp, lsdtt::random::splitmix64(seed + 0x9E3779B97F4A7C15ULL * (j + 1)));
            std::vector<double> res, first, last;
            for (int k = 0; k < n_grains; ++k)
            {
                const GrainMatch m = sedres_match_grain(obs[j], mp, smp);
                if (m.success)
                {
                    res.push_back(m.residence_yr);
                    first.push_back(m.t_first_yr);
                    last.push_back(m.t_last_yr);
                }
                if (write_grains)
                    gfile << names[j] << "," << k << "," << (m.success ? 1 : 0) << ","
                          << (m.success ? m.t_first_yr : std::nan("")) << ","
                          << (m.success ? m.t_last_yr : std::nan("")) << ","
                          << (m.success ? m.residence_yr : std::nan("")) << "," << m.inherited_be10 << ","
                          << m.episodes << "\n";
            }
            double mn = std::numeric_limits<double>::quiet_NaN(), mx = mn;
            if (!res.empty())
            {
                mn = *std::min_element(res.begin(), res.end());
                mx = *std::max_element(res.begin(), res.end());
            }
            so << names[j] << "," << obs[j].conc[0] << "," << obs[j].unc[0] << "," << obs[j].conc[1] << ","
               << obs[j].unc[1] << "," << n_grains << "," << res.size() << ","
               << 100.0 * static_cast<double>(res.size()) / n_grains << "," << quantile_of(res, 0.5) << ","
               << quantile_of(res, 0.25) << "," << quantile_of(res, 0.75) << "," << mn << "," << mx << ","
               << quantile_of(first, 0.5) << "," << quantile_of(last, 0.5) << "," << mp.max_inherited_be10 << "," << Pbe << "," << Pal << "\n";
            std::cout << "  " << names[j] << ": " << res.size() << " of " << n_grains
                      << " grains matched, median residence " << quantile_of(res, 0.5) << " yr\n";
        }
        std::cout << "Wrote " << sp << "\n";
    }
    else
    {
        int n_ep = ifs["grain_n_episodes"];
        if (n_ep <= 0)
            n_ep = torres_n_events(ff["torres_channel_length_metres"],
                                   torres_x_tran_m(ff["torres_sediment_flux_m3_yr"],
                                                   ff["torres_mean_lateral_migration_m_yr"],
                                                   ff["torres_channel_depth_metres"]));
        const std::array<double, kGrainNuclides> N0{{ff["grain_initial_be10_atoms_g"], ff["grain_initial_al26_atoms_g"]}};
        if (!(N0[0] >= 0.0) || !(N0[1] >= 0.0))
            throw std::invalid_argument("grain_initial_*_atoms_g must be >= 0");
        GrainEpisodeSampler smp(gp, lsdtt::random::splitmix64(seed));
        std::vector<double> tt, be, al, ratio;
        std::ofstream gfile;
        if (write_grains)
        {
            gfile.open(pp.make_output_path("_grain_history_grains", ".csv"));
            gfile << std::setprecision(10) << "grain,transit_yr,be10_atoms_g,al26_atoms_g,al26_be10\n";
        }
        for (int k = 0; k < n_grains; ++k)
        {
            const ForwardGrain g = forward_grain(N0, n_ep, smp);
            tt.push_back(g.transit_yr);
            be.push_back(g.conc[0]);
            al.push_back(g.conc[1]);
            ratio.push_back(g.conc[0] > 0.0 ? g.conc[1] / g.conc[0] : std::nan(""));
            if (write_grains)
                gfile << k << "," << g.transit_yr << "," << g.conc[0] << "," << g.conc[1] << "," << ratio.back() << "\n";
        }
        double mean_t = 0.0;
        for (double x : tt) mean_t += x;
        mean_t /= n_grains;
        const std::string sp = pp.make_output_path("_grain_history_summary", ".csv");
        std::ofstream so(sp);
        so << std::setprecision(10) << "quantity,value\n"
           << "n_grains," << n_grains << "\nn_episodes," << n_ep << "\nt_cut_yr," << gp.t_cut_yr
           << "\np_surface_be10," << Pbe << "\np_surface_al26," << Pal << "\ntransit_mean_yr," << mean_t;
        const std::pair<const char*, std::vector<double>*> cols[] = {
            {"transit_yr", &tt}, {"be10_atoms_g", &be}, {"al26_atoms_g", &al}, {"al26_be10", &ratio}};
        for (const auto& c : cols)
            for (const auto& q : {std::make_pair("p05", 0.05), std::make_pair("median", 0.5), std::make_pair("p95", 0.95)})
                so << "\n" << c.first << "_" << q.first << "," << quantile_of(*c.second, q.second);
        so << "\n";
        std::cout << "  " << n_grains << " grains, " << n_ep << " episodes each, median transit "
                  << quantile_of(tt, 0.5) << " yr\nWrote " << sp << "\n";
    }
    const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::cout << "grain_history: " << secs << " s\n";
    return 0;
}

int main(int argc, char* argv[])
{
    using namespace lsdtt::cosmo_storage;

    if (!lsdtt::lsdtt_param_parser::help_json_requested(argc, argv))
        print_banner();

    lsdtt::lsdtt_cli_args cli_args = lsdtt::lsdtt_param_parser::parse_args_deferred(
        argc, argv, k_tool_name, k_status, k_citation);

    std::map<std::string, bool>        bool_default_map;
    std::map<std::string, float>       float_default_map;
    std::map<std::string, int>         int_default_map;
    std::map<std::string, std::string> string_default_map;
    lsdtt::lsdtt_help_registry help_map;

    // --- Analysis ------------------------------------------------------------
    string_default_map["analysis_mode"] = "detectability";
    help_map["analysis_mode"] = {"string","detectability",
        "Which analysis to run: detectability, network, ensemble, attribution or grain_history.",
        "detectability = idealised single-site histories (storage, step change, "
        "landslide supply) and whether their effect on Be-10 and on C-14/Be-10 "
        "exceeds the detection limit. network = sand routed through the channel "
        "network of a DEM with a storage model, from the source rasters that "
        "lsdtt-cosmo-prediction writes; three runs (instantaneous, active-bed "
        "reference, full) give the transit and storage signals at every pixel. "
        "grain_history = Be-10 / Al-26 histories of single sand grains through "
        "burial episodes in a large river (Ben-Israel et al. 2022 SedRes; "
        "Torres et al. 2017 storage durations), no DEM. "
        "ensemble = network mode run repeatedly in this process (seeds, Morris, Sobol or a list "
        "of parameter sets), one row per run and sample point. "
        "attribution = from ensembles of network runs, one per process, how likely each "
        "process is to have produced an observed signal at a sample point.",
        "Analysis", "param", ""};

    // --- Production (same names and meanings as lsdtt-cosmo-prediction) ------
    string_default_map["muon_scheme"] = "BraucherBorchers";
    help_map["muon_scheme"] = {"string","BraucherBorchers",
        "Muon production scheme.",
        "Braucher, BraucherBorchers, Granger, Schaller, newCRONUS, "
        "cronusEmulatorSt, cronusEmulatorLSDn. cronusEmulatorSt needs "
        "scaling_scheme stone and cronusEmulatorLSDn needs lsdn. lsdtt3 otherwise "
        "uses the emulator schemes for steady state only; burial and step changes "
        "with them are a new use of the emulator production.",
        "Production", "param", ""};

    string_default_map["scaling_scheme"] = "stone";
    help_map["scaling_scheme"] = {"string","stone",
        "Production-rate scaling scheme: stone or lsdn.",
        "stone = Stone (2000)/Lal, one factor for every nuclide. lsdn = Lifton, "
        "Sato & Dunai (2014), nuclide-specific, so the C-14/Be-10 production ratio "
        "changes with elevation and latitude; needs the LSDn grids in "
        "crn_parameters.nc.",
        "Production", "param", ""};

    string_default_map["atmosphere"] = "ERA40";
    help_map["atmosphere"] = {"string","ERA40",
        "Atmosphere model: ERA40 (default), NCEP, or standard.",
        "ERA40 and NCEP fall back to the standard atmosphere if their grids are "
        "absent; the summary CSV reports which was used.",
        "Production", "param", ""};

    string_default_map["crn_nc_fname"] = "";
    help_map["crn_nc_fname"] = {"string","",
        "crn_parameters.nc, relative to read_path or an absolute path. "
        "A named file that does not exist stops the run.",
        "Leave empty to use the crn_parameters.nc bundled with lsdtt3.",
        "Production", "param", ""};

    bool_default_map["run_production_comparison"] = false;
    help_map["run_production_comparison"] = {"bool","false",
        "Run four production choices instead of the one set above.",
        "stone + BraucherBorchers, lsdn + BraucherBorchers, stone + "
        "cronusEmulatorSt and lsdn + cronusEmulatorLSDn, written to the same "
        "CSVs. Each row names its scaling and muon scheme.",
        "Production", "switch", ""};

    // --- Sites ---------------------------------------------------------------
    string_default_map["site_names"] = "sea_level_60N,alps_2000m_46N,altiplano_4000m_17S";
    help_map["site_names"] = {"string","sea_level_60N,alps_2000m_46N,altiplano_4000m_17S",
        "Comma-separated names of the source sites.",
        "One entry per site; the latitude, longitude, elevation and shielding "
        "lists must have the same length.",
        "Sites", "param", ""};

    string_default_map["site_latitudes_degrees"] = "60.4,46.5,-17.0";
    help_map["site_latitudes_degrees"] = {"string","60.4,46.5,-17.0",
        "Comma-separated site latitudes (WGS84 degrees).", "",
        "Sites", "param", ""};

    string_default_map["site_longitudes_degrees"] = "5.3,8.0,-67.5";
    help_map["site_longitudes_degrees"] = {"string","5.3,8.0,-67.5",
        "Comma-separated site longitudes (WGS84 degrees).",
        "Used by the ERA40/NCEP atmosphere and by LSDn scaling.",
        "Sites", "param", ""};

    string_default_map["site_elevations_metres"] = "0,2000,4000";
    help_map["site_elevations_metres"] = {"string","0,2000,4000",
        "Comma-separated source-site elevations (metres).", "",
        "Sites", "param", ""};

    string_default_map["site_topographic_shielding_values"] = "1,1,1";
    help_map["site_topographic_shielding_values"] = {"string","1,1,1",
        "Comma-separated topographic shielding factors (0-1) of the source sites.", "",
        "Sites", "param", ""};

    // --- Storage cases -------------------------------------------------------
    string_default_map["erosion_rates_mm_kyr"] = "10,30,100,300,1000,3000";
    help_map["erosion_rates_mm_kyr"] = {"string","10,30,100,300,1000,3000",
        "Comma-separated true source erosion rates (mm/kyr).",
        "Inherited concentrations are the steady state at these rates.",
        "Storage", "param", ""};

    string_default_map["storage_depths_metres"] = "0.25,0.5,1,2,5,10,20";
    help_map["storage_depths_metres"] = {"string","0.25,0.5,1,2,5,10,20",
        "Comma-separated burial depths (metres of fill).", "",
        "Storage", "param", ""};

    string_default_map["storage_times_yr"] = "10,30,100,300,1000,3000,10000,30000";
    help_map["storage_times_yr"] = {"string","10,30,100,300,1000,3000,10000,30000",
        "Comma-separated storage durations (yr).", "",
        "Storage", "param", ""};

    string_default_map["stored_fractions"] = "0.1,0.25,0.5,1";
    help_map["stored_fractions"] = {"string","0.1,0.25,0.5,1",
        "Comma-separated fractions (by quartz mass) of the sample that was stored.",
        "The rest comes straight from the source at its steady state.",
        "Storage", "param", ""};

    string_default_map["store_elevation_drops_metres"] = "0,500,1500";
    help_map["store_elevation_drops_metres"] = {"string","0,500,1500",
        "Comma-separated heights of the store below its source (metres).",
        "Production during storage uses the store's elevation. Drops that would "
        "put a store below sea level are skipped.",
        "Storage", "param", ""};

    string_default_map["store_topographic_shielding_values"] = "1,0.9";
    help_map["store_topographic_shielding_values"] = {"string","1,0.9",
        "Comma-separated topographic shielding factors (0-1) of the store.",
        "Confined valleys shield their floors.",
        "Storage", "param", ""};

    float_default_map["rock_density_kg_m3"] = 2650.0f;
    help_map["rock_density_kg_m3"] = {"float","2650",
        "Rock density (kg/m3), for erosion rates and landslide depths.", "",
        "Storage", "param", ""};

    float_default_map["fill_density_kg_m3"] = 1800.0f;
    help_map["fill_density_kg_m3"] = {"float","1800",
        "Bulk density of the valley fill (kg/m3), for burial depths.",
        "With storage_model hollow_network, if this is not given the Benda & Dunne upland and "
        "routing use 1070 kg/m3: their volumes and tonnages are linked by 150 t = 140 m^3 "
        "(1997b section 3.5). The active bed of the reference run keeps this value.",
        "Storage", "param", ""};

    // --- Comparison cases ----------------------------------------------------
    string_default_map["step_change_factors"] = "0.25,0.5,2,4,10";
    help_map["step_change_factors"] = {"string","0.25,0.5,2,4,10",
        "Comma-separated ratios of new to old erosion rate for the step changes.", "",
        "Comparison", "param", ""};

    string_default_map["step_change_times_yr"] = "30,100,300,1000,3000,10000,30000";
    help_map["step_change_times_yr"] = {"string","30,100,300,1000,3000,10000,30000",
        "Comma-separated times since the step change (yr).", "",
        "Comparison", "param", ""};

    string_default_map["landslide_depths_metres"] = "1,2,5,10,20";
    help_map["landslide_depths_metres"] = {"string","1,2,5,10,20",
        "Comma-separated landslide depths (metres of rock).",
        "Landslide material is the steady profile averaged from the surface to "
        "this depth.",
        "Comparison", "param", ""};

    string_default_map["landslide_fractions"] = "0.1,0.25,0.5,1";
    help_map["landslide_fractions"] = {"string","0.1,0.25,0.5,1",
        "Comma-separated fractions (by quartz mass) of the sample from landslides.", "",
        "Comparison", "param", ""};

    // --- Detection -----------------------------------------------------------
    float_default_map["be10_relative_uncertainty"] = 0.03f;
    help_map["be10_relative_uncertainty"] = {"float","0.03",
        "Relative analytical uncertainty of Be-10 (negative = not set).",
        "A change is flagged detectable when it exceeds this plus "
        "detection_buffer.",
        "Detection", "param", ""};

    float_default_map["c14_relative_uncertainty"] = 0.03f;
    help_map["c14_relative_uncertainty"] = {"float","0.03",
        "Relative analytical uncertainty of C-14 (negative = not set).",
        "Same default as Be-10. The C-14/Be-10 ratio limit is the two combined in "
        "quadrature, plus detection_buffer.",
        "Detection", "param", ""};

    float_default_map["al26_relative_uncertainty"] = -1.0f;
    help_map["al26_relative_uncertainty"] = {"float","-1",
        "Relative analytical uncertainty of Al-26 (negative = not set).",
        "When not set, the Al-26/Be-10 flags are nan.",
        "Detection", "param", ""};

    float_default_map["detection_buffer"] = 0.0f;
    help_map["detection_buffer"] = {"float","0",
        "Extra relative margin added to every detection limit.", "",
        "Detection", "param", ""};

    declare_network_parameters(bool_default_map, float_default_map, int_default_map,
                               string_default_map, help_map);
    declare_grain_history_parameters(bool_default_map, float_default_map, int_default_map,
                                     string_default_map, help_map);
    declare_ensemble_parameters(bool_default_map, float_default_map, int_default_map,
                                string_default_map, help_map);
    declare_attribution_parameters(bool_default_map, float_default_map, int_default_map,
                                   string_default_map, help_map);

    if (cli_args.help_requested)
    {
        lsdtt::lsdtt_param_parser::print_terminal_help(
            k_tool_name, k_status, k_citation, help_map, cli_args);
        return 0;
    }

    lsdtt::lsdtt_run_record run_record(k_tool_name, argc, argv);

    lsdtt::lsdtt_param_parser pp;
    try
    {
        pp = lsdtt::lsdtt_param_parser(cli_args.path, cli_args.fname);
    }
    catch (const std::exception& e)
    {
        std::cerr << "Error loading parameter file: " << e.what() << "\n";
        return 1;
    }
    pp.parse_all_parameters(float_default_map, int_default_map, bool_default_map,
                            string_default_map);
    auto bf = pp.get_bool_parameters();
    auto ff = pp.get_float_parameters();
    auto ifs = pp.get_int_parameters();
    auto sf = pp.get_string_parameters();

    if (sf["analysis_mode"] == "network")
    {
        int rc = 1;
        try { rc = run_network(pp, bf, ff, ifs, sf); }
        catch (const std::exception& e)
        {
            std::cerr << "FATAL: " << e.what() << "\n";
            return 1;
        }
        if (rc != 0) return rc;
        pp.print_help(help_map, pp.get_write_fname() + "_README", k_status, k_citation);
        pp.print_parameters();
        std::cout << "\nlsdtt-cosmo-storage: done.\n";
        return run_record.succeed();
    }

    if (sf["analysis_mode"] == "ensemble" || sf["analysis_mode"] == "attribution")
    {
        int rc = 1;
        try
        {
            rc = sf["analysis_mode"] == "ensemble" ? run_ensemble(pp, bf, ff, ifs, sf)
                                                   : run_attribution(pp, ff, ifs, sf);
        }
        catch (const std::exception& e)
        {
            std::cerr << "FATAL: " << e.what() << "\n";
            return 1;
        }
        if (rc != 0) return rc;
        pp.print_help(help_map, pp.get_write_fname() + "_README", k_status, k_citation);
        pp.print_parameters();
        std::cout << "\nlsdtt-cosmo-storage: done.\n";
        return run_record.succeed();
    }

    if (sf["analysis_mode"] == "grain_history")
    {
        int rc = 1;
        try { rc = run_grain_history(pp, bf, ff, ifs, sf); }
        catch (const std::exception& e)
        {
            std::cerr << "FATAL: " << e.what() << "\n";
            return 1;
        }
        if (rc != 0) return rc;
        pp.print_help(help_map, pp.get_write_fname() + "_README", k_status, k_citation);
        pp.print_parameters();
        std::cout << "\nlsdtt-cosmo-storage: done.\n";
        return run_record.succeed();
    }

    try
    {
        if (sf["analysis_mode"] != "detectability")
            throw std::invalid_argument("analysis_mode must be detectability, network, ensemble, attribution or "
                                        "grain_history (got \"" +
                                        sf["analysis_mode"] + "\")");

        // Sites
        const std::vector<std::string> names = pp.parse_string_vector("site_names");
        const std::vector<double> lats  = pp.parse_double_vector("site_latitudes_degrees");
        const std::vector<double> lons  = pp.parse_double_vector("site_longitudes_degrees");
        const std::vector<double> elevs = pp.parse_double_vector("site_elevations_metres");
        const std::vector<double> topos =
            pp.parse_double_vector("site_topographic_shielding_values");
        if (names.empty() || lats.size() != names.size() || lons.size() != names.size() ||
            elevs.size() != names.size() || topos.size() != names.size())
            throw std::invalid_argument(
                "site_names, site_latitudes_degrees, site_longitudes_degrees, "
                "site_elevations_metres and site_topographic_shielding_values must "
                "all have the same, non-zero, number of entries");
        std::vector<NamedSite> sites;
        for (std::size_t i = 0; i < names.size(); ++i)
            sites.push_back({names[i], {lats[i], lons[i], elevs[i], topos[i]}});

        // Settings
        DetectabilitySettings s;
        s.rock_density_kg_m3       = ff["rock_density_kg_m3"];
        s.fill_density_kg_m3       = ff["fill_density_kg_m3"];
        s.erosion_rates_mm_kyr     = pp.parse_double_vector("erosion_rates_mm_kyr");
        s.storage_depths_m         = pp.parse_double_vector("storage_depths_metres");
        s.storage_times_yr         = pp.parse_double_vector("storage_times_yr");
        s.stored_fractions         = pp.parse_double_vector("stored_fractions");
        s.store_elevation_drops_m  = pp.parse_double_vector("store_elevation_drops_metres");
        s.store_topo_shielding     = pp.parse_double_vector("store_topographic_shielding_values");
        s.step_change_factors      = pp.parse_double_vector("step_change_factors");
        s.step_change_times_yr     = pp.parse_double_vector("step_change_times_yr");
        s.landslide_depths_m       = pp.parse_double_vector("landslide_depths_metres");
        s.landslide_fractions      = pp.parse_double_vector("landslide_fractions");
        s.be10_relative_uncertainty = ff["be10_relative_uncertainty"];
        s.c14_relative_uncertainty  = ff["c14_relative_uncertainty"];
        s.al26_relative_uncertainty = ff["al26_relative_uncertainty"];
        s.detection_buffer          = ff["detection_buffer"];
        if (s.erosion_rates_mm_kyr.empty())
            throw std::invalid_argument("erosion_rates_mm_kyr is empty");
        for (double e : s.erosion_rates_mm_kyr)
            if (!(e > 0.0)) throw std::invalid_argument("erosion rates must be > 0");
        for (double f : s.stored_fractions)
            if (f < 0.0 || f > 1.0) throw std::invalid_argument("stored_fractions must be in [0,1]");
        for (double f : s.landslide_fractions)
            if (f < 0.0 || f > 1.0) throw std::invalid_argument("landslide_fractions must be in [0,1]");

        // Production data
        const std::string nc_path = sf["crn_nc_fname"].empty()
            ? lsdtt::default_crn_nc_path()
            : (std::filesystem::path(sf["crn_nc_fname"]).is_absolute()
                   ? sf["crn_nc_fname"] : pp.get_read_path() + sf["crn_nc_fname"]);
        lsdtt::CrnNcData nc;
        if (!nc_path.empty())
        {
            std::cout << "Loading CRN NC data: " << nc_path << "\n";
            nc = lsdtt::lsdtt_crn_parameters::load_nc_data(nc_path);
        }
        else
            std::cout << "No crn_parameters.nc found: standard atmosphere, stone only.\n";

        std::vector<ProductionChoice> choices;
        if (bf["run_production_comparison"])
            choices = {{"stone", "BraucherBorchers", sf["atmosphere"]},
                       {"lsdn", "BraucherBorchers", sf["atmosphere"]},
                       {"stone", "cronusEmulatorSt", sf["atmosphere"]},
                       {"lsdn", "cronusEmulatorLSDn", sf["atmosphere"]}};
        else
            choices = {{sf["scaling_scheme"], sf["muon_scheme"], sf["atmosphere"]}};
        for (const auto& c : choices) validate_production_choice(c, nc);

        DetectabilityFiles files{
            pp.make_output_path("_detectability_summary", ".csv"),
            pp.make_output_path("_detectability_storage", ".csv"),
            pp.make_output_path("_detectability_step_change", ".csv"),
            pp.make_output_path("_detectability_landslide", ".csv"),
            pp.make_output_path("_detectability_island", ".csv")};

        bool append = false;
        for (const auto& c : choices)
        {
            const DetectabilityCounts n = run_detectability_sweep(sites, c, nc, s, files, append);
            append = true;
            std::cout << c.scaling_scheme << " + " << c.muon_scheme << ": "
                      << n.n_storage << " storage, " << n.n_step << " step-change, "
                      << n.n_landslide << " landslide cases; "
                      << n.n_inversion_failures << " inversion failures; "
                      << n.n_skipped_store_below_sea_level
                      << " store settings skipped (below sea level)\n";
        }
        std::cout << "Wrote " << files.summary_csv << "\n      " << files.storage_csv
                  << "\n      " << files.step_change_csv << "\n      " << files.landslide_csv
                  << "\n      " << files.island_csv << "\n";
    }
    catch (const std::exception& e)
    {
        std::cerr << "FATAL: " << e.what() << "\n";
        return 1;
    }

    pp.print_help(help_map, pp.get_write_fname() + "_README", k_status, k_citation);
    pp.print_parameters();
    std::cout << "\nlsdtt-cosmo-storage: done.\n";
    return run_record.succeed();
}
