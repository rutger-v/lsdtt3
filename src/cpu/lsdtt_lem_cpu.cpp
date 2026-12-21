// lsdtt_lem_cpu.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html

#include <cstdint>
#include "lsdtt_lem_cpu.hpp"
#include "../utils/lsdtt_statistics.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <numeric>
#include <fstream>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <vector>

#include "lsdtt_flowgraph_cpu.hpp"
#include "lsdtt_hillslope_implicit_cpu.hpp"
#include "lsdtt_hillslope_newton_cpu.hpp"
#include "lsdtt_hillslope_transport_cpu.hpp"
#include "lsdtt_lem_parameter_rasters_cpu.hpp"
#include "lsdtt_raster_flow_preprocessing_cpu.hpp"
#include "lsdtt_stream_power_cpu.hpp"
#include "lsdtt_stream_power_tvd_cpu.hpp"
#include <iostream>

namespace lsdtt
{

const char* name_of(hillslope_coupling_regime r) noexcept
{
    switch (r)
    {
        case hillslope_coupling_regime::automatic:              return "auto";
        case hillslope_coupling_regime::coupled:                return "coupled";
        case hillslope_coupling_regime::channels_as_boundaries: return "channels_as_boundaries";
    }
    return "unknown";
}

const char* name_of(hillslope_coupling_scheme s) noexcept
{
    switch (s)
    {
        case hillslope_coupling_scheme::automatic: return "auto";
        case hillslope_coupling_scheme::split:     return "split";
        case hillslope_coupling_scheme::source:    return "source";
    }
    return "unknown";
}

hillslope_coupling_scheme parse_hillslope_coupling_scheme(const std::string& name)
{
    if (name == "auto")   return hillslope_coupling_scheme::automatic;
    if (name == "split")  return hillslope_coupling_scheme::split;
    if (name == "source") return hillslope_coupling_scheme::source;
    throw std::runtime_error("unrecognised hillslope_coupling_scheme '" + name +
                             "' - expected one of: auto, split, source");
}

std::string resolve_hillslope_transport_model(const std::string& model,
                                              bool enable_nonlinear_hillslopes)
{
    if (model != "auto") return model;
    return enable_nonlinear_hillslopes ? "roering_explicit_fv" : "linear_implicit";
}

hillslope_coupling_scheme resolve_hillslope_coupling_scheme(
    const lsdtt_lem_options& opts, bool has_particle_tracker)
{
    if (opts.coupling_scheme != hillslope_coupling_scheme::automatic)
        return opts.coupling_scheme;
    bool can = false;
    if (opts.hillslope_transport_model == "roering_explicit_fv")
        can = !(opts.explicit_fv_nonlocal_fraction > 0.0) && !has_particle_tracker;
#ifdef LSDTT_HAS_EIGEN
    if (is_backward_euler_hillslope_model(opts.hillslope_transport_model))
        can = !opts.hillslope_force_picard;
#endif
    return can ? hillslope_coupling_scheme::source : hillslope_coupling_scheme::split;
}

hillslope_coupling_regime parse_hillslope_coupling_regime(const std::string& name)
{
    std::string k;
    for (char ch : name)
        if (!std::isspace(static_cast<unsigned char>(ch)))
            k += static_cast<char>(std::tolower(static_cast<unsigned char>(ch)));

    if (k == "auto" || k == "automatic")   return hillslope_coupling_regime::automatic;
    if (k == "coupled")                    return hillslope_coupling_regime::coupled;
    if (k == "channels_as_boundaries" || k == "channels_as_boundary")
        return hillslope_coupling_regime::channels_as_boundaries;

    throw std::runtime_error(
        "unrecognised hillslope_channel_coupling '" + name +
        "' - expected one of: auto, coupled, channels_as_boundaries");
}

hillslope_coupling_regime resolve_hillslope_coupling_regime(
    hillslope_coupling_regime requested,
    float                     incision_threshold_area,
    bool                      has_explicit_channel_mask) noexcept
{
    if (requested != hillslope_coupling_regime::automatic) return requested;

    // The historical inference, unchanged: a channel set exists if a threshold
    // was given or a mask was supplied, and if one exists the channels are
    // Dirichlet nodes.
    return (incision_threshold_area > 0.0f || has_explicit_channel_mask)
        ? hillslope_coupling_regime::channels_as_boundaries
        : hillslope_coupling_regime::coupled;
}


namespace
{

// Shared core of the channel-mask logic: the explicit mask when the caller
// supplied one, else a drainage-area threshold on an already-built flow graph.
// `flow` may be null when an explicit mask makes the flow graph unnecessary.
std::vector<uint8_t>
build_channel_mask(
    const lsdtt_flowgraph_cpu* flow,
    const lsdtt_raster_meta&   meta,
    const lsdtt_lem_options&   opts)
{
    const std::int64_t n_cells =
        static_cast<std::int64_t>(meta.n_rows) * meta.n_cols;
    const float dx = static_cast<float>(meta.cell_size);

    std::vector<uint8_t> is_channel(static_cast<std::size_t>(n_cells), 0);

    // `coupled` means drainage density EMERGES, so there is no Dirichlet set --
    // whatever incision_threshold_area or an explicit mask say. Returning early
    // here is what makes the parameter override the threshold rather than
    // merely describe it.
    if (resolve_hillslope_coupling_regime(
            opts.coupling_regime, opts.incision_threshold_area,
            !opts.explicit_channel_mask.empty()) ==
        hillslope_coupling_regime::coupled)
    {
        return is_channel;
    }

    if (opts.explicit_channel_mask.size() == static_cast<std::size_t>(n_cells))
    {
        for (std::int64_t flat = 0; flat < n_cells; ++flat)
            is_channel[static_cast<std::size_t>(flat)] =
                opts.explicit_channel_mask[static_cast<std::size_t>(flat)] ? 1 : 0;
    }
    else if (opts.incision_threshold_area > 0.0f && flow != nullptr)
    {
        // The threshold convention lives in one place now
        // (lsdtt_stream_power_cpu.hpp): `incision_threshold_area` is a SPECIFIC
        // area in metres when divide_area_by_dx is set, and a map area in m^2
        // when it is not.
        std::vector<double> area = flow->accumulate();
        for (std::int64_t flat = 0; flat < n_cells; ++flat)
        {
            if (!flow->is_valid_flat(flat)) continue;
            const double q = channel_threshold_quantity(
                area[static_cast<std::size_t>(flat)],
                static_cast<double>(dx), opts.divide_area_by_dx);
            if (q >= static_cast<double>(opts.incision_threshold_area))
                is_channel[static_cast<std::size_t>(flat)] = 1;
        }
    }
    return is_channel;
}

// The D-infinity flow graph the hillslope step builds for channel identification.
lsdtt_flowgraph_cpu
build_hillslope_flowgraph(
    const lsdtt_raster_cpu&  dem,
    const lsdtt_lem_options& opts)
{
    lsdtt_flowgraph_options fg_opts;
    fg_opts.boundary_conditions       = opts.boundary_conditions;
    fg_opts.interior_nodata_is_outlet = true;
    fg_opts.method                    = lsdtt_flowgraph_method::d_infinity;
    fg_opts.n_threads                 = opts.n_threads;

    return lsdtt_flowgraph_cpu(
        dem.get_data_array(),
        dem.get_mask_array(),
        dem.get_meta(),
        fg_opts
    );
}

} // namespace

lsdtt_lem_forcing_point
lsdtt_lem_forcing_history::at(float time_yr) const
{
    if (points.empty()) return lsdtt_lem_forcing_point{};

    // Piecewise constant: the last row whose time_yr <= t.  Before the first
    // row, the first row applies.
    lsdtt_lem_forcing_point in_force = points.front();
    for (const lsdtt_lem_forcing_point& p : points)
    {
        if (p.time_yr > time_yr) break;
        in_force = p;
    }
    return in_force;
}

lsdtt_lem_forcing_history
load_lem_forcing_history(const std::string& csv_path)
{
    std::ifstream in(csv_path);
    if (!in.is_open())
        throw std::runtime_error("could not open forcing history CSV: " + csv_path);

    auto split = [](const std::string& line)
    {
        std::vector<std::string> cells;
        std::stringstream ss(line);
        std::string cell;
        while (std::getline(ss, cell, ','))
        {
            // trim whitespace
            const auto b = cell.find_first_not_of(" \t\r\n");
            const auto e = cell.find_last_not_of(" \t\r\n");
            cells.push_back(b == std::string::npos
                                ? std::string()
                                : cell.substr(b, e - b + 1));
        }
        return cells;
    };

    std::string line;
    if (!std::getline(in, line))
        throw std::runtime_error("forcing history CSV is empty: " + csv_path);

    // Column order is taken from the header, so columns may appear in any order.
    const std::vector<std::string> header = split(line);
    int col_time = -1, col_uplift = -1, col_fall = -1;
    int col_K = -1, col_D = -1;
    for (std::size_t i = 0; i < header.size(); ++i)
    {
        if (header[i] == "time_yr")             col_time   = static_cast<int>(i);
        else if (header[i] == "uplift_rate")    col_uplift = static_cast<int>(i);
        else if (header[i] == "baselevel_fall_rate") col_fall = static_cast<int>(i);
        else if (header[i] == "erodibility")    col_K      = static_cast<int>(i);
        else if (header[i] == "hillslope_diffusivity") col_D = static_cast<int>(i);
    }
    if (col_time < 0)
        throw std::runtime_error(
            "forcing history CSV needs a time_yr column: " + csv_path);

    lsdtt_lem_forcing_history hist;
    int data_row = 0;
    while (std::getline(in, line))
    {
        if (line.find_first_not_of(" \t\r\n") == std::string::npos) continue;

        const std::vector<std::string> cells = split(line);
        auto cell_value = [&](int col) -> float
        {
            if (col < 0 || col >= static_cast<int>(cells.size())) return 0.0f;
            if (cells[static_cast<std::size_t>(col)].empty())      return 0.0f;
            return std::stof(cells[static_cast<std::size_t>(col)]);
        };

        // Process parameters: absent column or empty cell = keep the
        // parameter-file value, which a 0 default would silently override.
        auto optional_value = [&](int col) -> float
        {
            if (col < 0 || col >= static_cast<int>(cells.size())) return -1.0f;
            if (cells[static_cast<std::size_t>(col)].empty())      return -1.0f;
            return std::stof(cells[static_cast<std::size_t>(col)]);
        };

        ++data_row;
        lsdtt_lem_forcing_point p;
        p.time_yr             = cell_value(col_time);
        p.uplift_rate         = cell_value(col_uplift);
        p.baselevel_fall_rate = cell_value(col_fall);
        p.erodibility           = optional_value(col_K);
        // An explicit K must be > 0: a written 0 would otherwise be read as
        // "not given" and silently keep the previous K.
        if (col_K >= 0 && col_K < static_cast<int>(cells.size()) &&
            !cells[static_cast<std::size_t>(col_K)].empty() && !(p.erodibility > 0.0f))
        {
            std::ostringstream msg;
            msg << "forcing history CSV " << csv_path << ": erodibility must be > 0 (row "
                << data_row << ", time " << p.time_yr << ", got "
                << cells[static_cast<std::size_t>(col_K)]
                << "); leave the cell empty to keep the previous value";
            throw std::runtime_error(msg.str());
        }
        p.hillslope_diffusivity = optional_value(col_D);
        hist.points.push_back(p);
    }

    std::sort(hist.points.begin(), hist.points.end(),
              [](const lsdtt_lem_forcing_point& a, const lsdtt_lem_forcing_point& b)
              { return a.time_yr < b.time_yr; });

    return hist;
}

std::vector<std::uint8_t>
compute_lem_channel_mask(
    const lsdtt_raster_cpu&  dem,
    const lsdtt_lem_options& opts)
{
    // An explicit mask needs no flow graph at all.
    const std::size_t n_cells =
        static_cast<std::size_t>(dem.get_meta().n_rows) * dem.get_meta().n_cols;
    if (opts.explicit_channel_mask.size() == n_cells)
        return opts.explicit_channel_mask;

    lsdtt_flowgraph_cpu flow = build_hillslope_flowgraph(dem, opts);
    return build_channel_mask(&flow, dem.get_meta(), opts);
}

std::pair<lsdtt_raster_cpu, lsdtt_lem_step_stats>
run_lem_step(
    const lsdtt_raster_cpu&           dem,
    const lsdtt_lem_options&          opts,
    const std::vector<std::int64_t>&  boundary_flats,
    lsdtt_hillslope_newton_workspace* hillslope_ws,
    lsdtt_hillslope_explicit_fv_workspace* explicit_fv_ws,
    lsdtt_hillslope_particle_tracker* particle_tracker)
{
    const lsdtt_raster_meta& meta = dem.get_meta();
    const std::size_t n_cells = static_cast<std::size_t>(meta.n_rows) * meta.n_cols;

    // Per-pixel erodibility: checked on every call, since a caller may rewrite
    // it between steps. Serial, before any parallel region.
    if (!opts.erodibility_field.empty())
    {
        try { check_lem_erodibility_field(opts.erodibility_field, dem); }
        catch (const std::invalid_argument& e)
        {
            throw std::invalid_argument(std::string("run_lem_step: ") + e.what());
        }
    }
    if (opts.enable_uplift && !opts.uplift_field.empty())
    {
        try { check_lem_uplift_field(opts.uplift_field, dem); }
        catch (const std::invalid_argument& e)
        {
            throw std::invalid_argument(std::string("run_lem_step: ") + e.what());
        }
    }
    if (!opts.hillslope_diffusivity_field.empty())
    {
        if (opts.enable_hillslope_transport && opts.hillslope_transport_model != "adi")
            throw std::invalid_argument(
                "run_lem_step: a per-pixel hillslope diffusivity field needs the hillslope "
                "model adi (got " + opts.hillslope_transport_model + ")");
        if (opts.hillslope_diffusivity_field.size() != n_cells)
            throw std::invalid_argument(
                "run_lem_step: hillslope_diffusivity_field has " +
                std::to_string(opts.hillslope_diffusivity_field.size()) +
                " cells for a grid of " + std::to_string(n_cells));
    }
    if (opts.enable_hillslope_transport && opts.hillslope_transport_model == "auto")
        throw std::invalid_argument(
            "run_lem_step: hillslope_transport_model 'auto' must be resolved first "
            "(resolve_hillslope_transport_model)");
    const bool source_coupling = opts.enable_hillslope_transport &&
        resolve_hillslope_coupling_scheme(opts, particle_tracker != nullptr)
            == hillslope_coupling_scheme::source;
    const bool source_is_automatic =
        opts.coupling_scheme == hillslope_coupling_scheme::automatic;
    if (source_coupling)
    {
        const std::string& hm = opts.hillslope_transport_model;
        if (!(hm == "roering_explicit_fv" ||
              (is_backward_euler_hillslope_model(hm) && !opts.hillslope_force_picard)))
            throw std::invalid_argument(
                "run_lem_step: the source coupling scheme needs the hillslope model "
                "roering_explicit_fv, or roering_implicit / linear_implicit with Newton (got " + hm +
                (opts.hillslope_force_picard ? " with Picard forced)" : ")"));
    }
    // Rock uplift of one pixel over the step (m).
    const float* const uplift_field =
        opts.uplift_field.empty() ? nullptr : opts.uplift_field.data();
    auto uplift_dz_at = [&](std::size_t i) -> float
    {
        if (!opts.enable_uplift) return 0.0f;
        return (uplift_field ? uplift_field[i] : opts.uplift_rate) * opts.timestep;
    };

    // Save pre-step elevations of boundary pixels
    const std::vector<float>& z_pre = dem.get_data();
    std::vector<float> boundary_elev(boundary_flats.size());
    for (std::size_t i = 0; i < boundary_flats.size(); ++i)
    {
        const auto flat = static_cast<std::size_t>(boundary_flats[i]);
        if (flat < n_cells)
            boundary_elev[i] = z_pre[flat];
    }

    // Snapshot of pre-step elevations for statistics (valid cells only)
    const std::vector<float> z_before = z_pre;

    lsdtt_raster_cpu current = dem;

    // -------------------------------------------------------------------------
    // 1. Uplift and base-level fall
    //
    // Applied BEFORE incision. The implicit stream-power update then solves
    //     (z_new - z_old)/dt = U - K A^m S^n
    // i.e. uplift acts during the erosion. Uplifting afterwards instead leaves
    // every eroding pixel U*dt too high above a fixed base level, at steady
    // state too. The fixed pixels are put at their end-of-step level here, so
    // the incision sees the same base level the step ends with. Flow is still
    // routed on the start-of-step surface `dem`.
    // -------------------------------------------------------------------------
    const float baselevel_dz = opts.baselevel_fall_rate * opts.timestep;
    {
        const std::vector<uint8_t>& m = current.get_mask();
        std::vector<float>& zc = current.get_data();
        if (opts.enable_uplift)
            for (std::size_t i = 0; i < n_cells; ++i)
                if (m[i]) zc[i] += uplift_dz_at(i);
        for (std::size_t i = 0; i < boundary_flats.size(); ++i)
        {
            const auto flat = static_cast<std::size_t>(boundary_flats[i]);
            if (flat < n_cells) zc[flat] = boundary_elev[i] - baselevel_dz;
        }
    }

    // -------------------------------------------------------------------------
    // 2. Fluvial incision
    // -------------------------------------------------------------------------
    lsdtt_fluvial_courant_report fluvial_courant;
    int fluvial_n_substeps = 0;
    if (opts.enable_d8_fluvial_erosion)
    {
        // Build D8 flow graph (only when needed)
        lsdtt_flowinfo_options fi_opts;
        fi_opts.boundary_conditions       = opts.boundary_conditions;
        fi_opts.interior_nodata_is_outlet = true;
        fi_opts.allow_pits_as_outlets     = true; // LEM surface may have transient pits

        lsdtt_flowinfo flow_d8(
            dem.get_data_array(),
            dem.get_mask_array(),
            dem.get_meta(),
            fi_opts
        );

        // The drainage area depends only on the routing, so it is built once here
        // and shared by the Courant report and whichever fluvial kernel runs.
        const std::vector<double> d8_area = compute_d8_stream_power_drainage_area(
            dem, flow_d8, opts.drainage_area_moving_average_kernel_size_pixels,
            opts.boundary_conditions);
        if (opts.fluvial_incision_algorithm_choice == fluvial_incision_algorithm::tvd)
        {
            // Explicit TVD: it starts from the surface BEFORE uplift (`dem`) and takes
            // uplift and base-level fall as rates through its substeps, at the same
            // time level as the erosion. Lumping the uplift before the substeps, as
            // the implicit sweep needs, would shift its steady state by U dt.
            std::vector<double> rate(n_cells, 0.0);
            const std::vector<uint8_t>& vm = dem.get_mask();
            const float* const uf = opts.uplift_field.empty() ? nullptr : opts.uplift_field.data();
            if (opts.enable_uplift)
                for (std::size_t i = 0; i < n_cells; ++i)
                    if (vm[i]) rate[i] = uf ? static_cast<double>(uf[i]) : static_cast<double>(opts.uplift_rate);
            for (const std::int64_t f : boundary_flats)
                if (f >= 0 && static_cast<std::size_t>(f) < n_cells)
                    rate[static_cast<std::size_t>(f)] = -static_cast<double>(opts.baselevel_fall_rate);

            const std::vector<float>& z0 = dem.get_data();
            std::vector<double> zt(z0.begin(), z0.end());
            lsdtt_stream_power_tvd_options to;
            to.cfl_safety = opts.fluvial_cfl_safety;
            to.limiter    = opts.fluvial_flux_limiter;
            to.n_threads  = opts.n_threads;
            const lsdtt_stream_power_tvd_result tr = compute_d8_stream_power_incision_tvd(
                zt, dem, flow_d8,
                opts.erodibility, opts.m_exponent, opts.n_exponent,
                static_cast<double>(opts.timestep),
                opts.incision_threshold_area, opts.divide_area_by_dx, opts.slope_clamp,
                opts.drainage_area_moving_average_kernel_size_pixels, opts.boundary_conditions,
                opts.erodibility_field, opts.multiply_stream_power_term_by_w_over_dx,
                opts.channel_width_w, rate, boundary_flats, to, &d8_area);
            std::vector<float>& zc = current.get_data();
            for (std::size_t i = 0; i < n_cells; ++i)
                if (vm[i]) zc[i] = static_cast<float>(zt[i]);
            fluvial_courant.max_courant_number  = tr.max_courant_number_at_dt;
            fluvial_courant.n_incising_cells    = tr.n_incising_cells;
            fluvial_courant.n_courant_above_one = tr.n_courant_above_one;
            fluvial_n_substeps = tr.n_substeps;
        }
        else
        {
        fluvial_courant = compute_d8_fluvial_courant(
            current, flow_d8,
            opts.erodibility, opts.m_exponent, opts.n_exponent, opts.timestep,
            opts.incision_threshold_area, opts.divide_area_by_dx, opts.slope_clamp,
            opts.drainage_area_moving_average_kernel_size_pixels, opts.boundary_conditions,
            opts.erodibility_field, opts.multiply_stream_power_term_by_w_over_dx,
            opts.channel_width_w, &d8_area, opts.n_threads);
        current = compute_d8_stream_power_incision(
            current, flow_d8,
            opts.erodibility,
            opts.m_exponent,
            opts.n_exponent,
            opts.timestep,
            opts.incision_threshold_area,
            opts.divide_area_by_dx,
            opts.slope_clamp,
            opts.drainage_area_moving_average_kernel_size_pixels,
            opts.boundary_conditions,
            opts.erodibility_field,
            opts.multiply_stream_power_term_by_w_over_dx,
            opts.channel_width_w,
            &d8_area
        );
        }
    }
    else if (opts.enable_dinf_fluvial_erosion)
    {
        if (opts.fluvial_incision_algorithm_choice == fluvial_incision_algorithm::tvd)
            throw std::invalid_argument(
                "run_lem_step: fluvial_incision_algorithm_choice tvd needs D8 routing "
                "(enable_d8_fluvial_erosion); D-infinity splits each knickpoint over two "
                "receivers, which the flux limiter cannot keep sharp");
        // Build D-infinity flow graph for fluvial incision
        lsdtt_flowgraph_options fg_opts;
        fg_opts.boundary_conditions       = opts.boundary_conditions;
        fg_opts.interior_nodata_is_outlet = true;
        fg_opts.method                    = lsdtt_flowgraph_method::d_infinity;
        fg_opts.n_threads                 = opts.n_threads;

        lsdtt_flowgraph_cpu flow_dinf(
            dem.get_data_array(),
            dem.get_mask_array(),
            dem.get_meta(),
            fg_opts
        );

        current = compute_dinf_stream_power_incision(
            current, flow_dinf,
            opts.erodibility,
            opts.m_exponent,
            opts.n_exponent,
            opts.timestep,
            opts.incision_threshold_area,
            opts.divide_area_by_dx,
            opts.slope_clamp,
            opts.n_threads,
            opts.drainage_area_moving_average_kernel_size_pixels,
            opts.boundary_conditions,
            opts.erodibility_field,
            opts.multiply_stream_power_term_by_w_over_dx,
            opts.channel_width_w
        );
    }

    // -------------------------------------------------------------------------
    // 3. Hillslope transport
    //    Built from the post-incision topography.
    //
    //    Cidre (default): builds a D-inf flow graph and uses the topological
    //      forward sweep for both routing and channel identification.
    //    Roering: builds a D-inf flow graph only for channel identification,
    //      then applies an explicit FD stencil (no topological ordering needed).
    // -------------------------------------------------------------------------
    if (opts.enable_hillslope_transport)
    {
        {
            // Cidre routes sediment on the flow graph, so it always needs one.
            // The grid models (adi / explicit finite-volume / linear / roering /
            // roering_implicit) use the flow graph only to identify channels -
            // which an explicit channel mask already does, and which the coupled
            // regime does not want at all - so skip the rebuild in those cases.
            // It is otherwise rebuilt every step, and on a long fixed-network run
            // that dominates.
            const bool have_explicit_mask =
                opts.explicit_channel_mask.size() == n_cells;
            const bool is_cidre = (opts.hillslope_transport_model == "cidre");
            const bool is_explicit_fv =
                (opts.hillslope_transport_model == "roering_explicit_fv");
            const bool coupled = resolve_hillslope_coupling_regime(
                opts.coupling_regime, opts.incision_threshold_area,
                have_explicit_mask) == hillslope_coupling_regime::coupled;

            std::optional<lsdtt_flowgraph_cpu> flow_hillslope;
            if (is_cidre || (!have_explicit_mask && !coupled))
                flow_hillslope.emplace(build_hillslope_flowgraph(current, opts));

            // The Dirichlet channel set, ONE definition for every model: the
            // explicit channel mask when supplied (Sec8), else the drainage-area
            // threshold, and empty in the coupled regime. Every model below must
            // take its channels from here, so that the channel elevations left by
            // the fluvial step are what the hillslopes relax toward.
            //
            // The pixels in boundary_flats (the rows and columns on 'o' and 'b'
            // edges) are base level and are fixed in EVERY hillslope step, split or
            // source coupled: step 1 has already put them at the level the step
            // leaves them. The solvers themselves only treat 'o' edges as fixed, so
            // without this a 'b' edge acted as a no-flux wall during a split
            // hillslope step and was then snapped back afterwards.
            auto build_is_channel = [&]() -> std::vector<uint8_t>
            {
                std::vector<uint8_t> fixed = build_channel_mask(
                    flow_hillslope ? &*flow_hillslope : nullptr, meta, opts);
                if (fixed.size() != n_cells) fixed.assign(n_cells, 0u);
                for (const std::int64_t flat : boundary_flats)
                    if (flat >= 0 && static_cast<std::size_t>(flat) < n_cells)
                        fixed[static_cast<std::size_t>(flat)] = 1u;
                return fixed;
            };

            // Source coupling: what uplift and incision have done to each cell, as
            // a rate, and the fixed set that moves at it (channels, and the pixels
            // in boundary_flats at the level the step will leave them).
            std::vector<double>       source_rate;
            std::vector<std::uint8_t> source_fixed;
            if (source_coupling)
            {
                source_fixed = build_is_channel();
                std::vector<float>& zf = current.get_data();
                for (std::size_t i = 0; i < boundary_flats.size(); ++i)
                {
                    const auto flat = static_cast<std::size_t>(boundary_flats[i]);
                    if (flat >= n_cells) continue;
                    zf[flat] = boundary_elev[i] - baselevel_dz;
                    source_fixed[flat] = 1u;
                }
                source_rate.assign(n_cells, 0.0);
                const std::vector<std::uint8_t>& m = current.get_mask();
                for (std::size_t i = 0; i < n_cells; ++i)
                    if (m[i])
                        source_rate[i] = (static_cast<double>(zf[i]) - z_before[i])
                                       / static_cast<double>(opts.timestep);
            }

            if (opts.hillslope_transport_model == "adi")
            {
                // Linear Crank-Nicolson ADI. Channels are identity rows, so they
                // hold their fluvial elevations. This model used to be called
                // with no channel set at all, which diffused the channels away and
                // left the domain edges as the only base level.
                const std::vector<uint8_t> is_channel = build_is_channel();
                current = compute_adi_hillslope_transport(
                    current,
                    opts.hillslope_diffusivity,
                    opts.timestep,
                    opts.boundary_conditions,
                    is_channel,
                    opts.hillslope_diffusivity_field
                );
            }
            else if (is_explicit_fv)
            {
                const std::vector<uint8_t> is_channel =
                    source_coupling ? source_fixed : build_is_channel();
                lsdtt_hillslope_explicit_fv_options explicit_fv_options;
                explicit_fv_options.source_rate = std::move(source_rate);
                explicit_fv_options.integrator = opts.explicit_fv_time_integrator;
                explicit_fv_options.rkl2_max_stages = opts.explicit_fv_rkl2_max_stages;
                explicit_fv_options.rkl2_error_tol = opts.explicit_fv_rkl2_error_tolerance_metres;
                explicit_fv_options.D = opts.hillslope_diffusivity;
                explicit_fv_options.U = 0.0;
                explicit_fv_options.Sc = opts.critical_hillslope_slope;
                explicit_fv_options.r_match = opts.explicit_fv_r_match;
                explicit_fv_options.cfl_safety = opts.explicit_fv_cfl_safety;
                explicit_fv_options.nonlocal_fraction =
                    opts.explicit_fv_nonlocal_fraction;
                explicit_fv_options.nonlocal_activation_ratio =
                    opts.explicit_fv_nonlocal_activation_ratio;
                explicit_fv_options.nonlocal_deposition_probability =
                    opts.explicit_fv_nonlocal_deposition_probability;
                explicit_fv_options.nonlocal_max_hops =
                    opts.explicit_fv_nonlocal_max_hops;
                explicit_fv_options.boundary_conditions = opts.boundary_conditions;
                explicit_fv_options.n_threads = opts.n_threads;
                const lsdtt_hillslope_explicit_fv_result explicit_fv =
                    compute_hillslope_explicit_fv_transport(
                        source_coupling ? dem : current, is_channel, opts.timestep,
                        explicit_fv_options, explicit_fv_ws, particle_tracker);
                if (!explicit_fv.completed)
                    throw std::runtime_error(
                        "explicit finite-volume hillslope step failed: "
                        + explicit_fv.message);
                current = explicit_fv.elevation;
            }
            else if (opts.hillslope_transport_model == "linear" ||
                opts.hillslope_transport_model == "roering")
            {
                // Explicit FD on the regular grid - flow graph used only for channel ID.
                std::vector<uint8_t> is_channel = build_is_channel();

                const bool nl = (opts.hillslope_transport_model == "roering")
                                && opts.enable_nonlinear_hillslopes;

                current = compute_roering_hillslope_transport(
                    current,
                    is_channel,
                    opts.hillslope_diffusivity,
                    opts.timestep,
                    nl,
                    opts.critical_hillslope_slope,
                    opts.boundary_conditions,
                    opts.n_threads
                );
            }
            else if (is_backward_euler_hillslope_model(opts.hillslope_transport_model))
            {
                // Unconditionally-stable backward-Euler solver (Sec8): the Roering
                // law for roering_implicit, linear diffusion for linear_implicit.
                const std::vector<uint8_t> is_channel =
                    source_coupling ? source_fixed : build_is_channel();

                // NOTE (2026-08-27): this step used to be SKIPPED whenever the
                // channel set was empty, on the reasoning that "without Dirichlet
                // channel sinks the solve degenerates to sink-free diffusion
                // toward the edges, which is meaningless".
                //
                // That reasoning applies to a STEADY solve with no Dirichlet data
                // anywhere -- an elliptic problem with pure Neumann data is
                // singular, and the field drifts without bound. It does NOT apply
                // to a transient step, which is what the guard was blocking:
                //
                //   * a diffusion step over dt is well posed under any boundary
                //     condition; mass simply redistributes;
                //   * in the COUPLED regime the fluvial term is the sink, applied
                //     to every cell in the same timestep;
                //   * an 'o' edge supplies base level regardless of channels.
                //
                // The empty channel set is exactly what `coupling_regime ==
                // coupled` produces on purpose, so the guard was disabling the
                // emergent-drainage-density mode it was meant to support. The
                // hillslope operator needs BOUNDARY CONDITIONS, not channels.
                {
                    lsdtt_roering_implicit_options ri = opts.roering_implicit_opts;
                    ri.D  = opts.hillslope_diffusivity;
                    ri.U  = 0.0f;                       // uplift applied in step 1
                    ri.Sc = opts.critical_hillslope_slope;
                    // The law is fixed by the model name, not by
                    // enable_nonlinear_hillslopes: roering_implicit is the Roering law.
                    ri.nonlinear = (opts.hillslope_transport_model == "roering_implicit");
                    ri.boundary_conditions = opts.boundary_conditions;
                    ri.n_threads = opts.n_threads;

                    // Transient-coupling rule 1 (Sec8): integrate exactly one LEM step
                    // (dt_total = opts.timestep), so channels are re-incised each step.
                    //
                    // NEWTON FIRST. The Picard path lags the face coefficients, so
                    // near Sc it limit-cycles and needs heavy under-relaxation;
                    // Newton differentiates alpha and converges in an iteration
                    // count that does not grow with the grid. Picard is kept as the
                    // automatic fallback -- it is the only option in an Eigen-free
                    // build, and a step Newton cannot take is worth retrying with
                    // Picard (damped only if hillslope_implicit_relaxation < 1)
                    // rather than failing the run.
                    bool done = false;
                    std::vector<uint8_t> picard_channels = is_channel;
                    if (!opts.hillslope_force_picard)
                    {
                        lsdtt_hillslope_newton_transient_options nt;
                        nt.newton.D  = ri.D;
                        nt.newton.U  = ri.U;
                        nt.newton.Sc = ri.Sc;
                        nt.newton.nonlinear           = ri.nonlinear;
                        nt.newton.boundary_conditions = ri.boundary_conditions;
                        nt.newton.n_threads           = ri.n_threads;
                        nt.dt_init = (ri.dt_init > 0.0f) ? ri.dt_init : opts.timestep;
                        nt.source_rate = std::move(source_rate);

                        // The workspace carries the factorisation between
                        // timesteps. For a LINEAR run with a fixed dt the matrix is
                        // identical every step, so this turns a per-step
                        // assemble-analyse-factorise-solve into a solve.
                        const lsdtt_hillslope_newton_transient_result nr =
                            compute_hillslope_newton_transient(
                                source_coupling ? dem : current, is_channel,
                                opts.timestep, nt, hillslope_ws);

                        if (nr.converged)
                        {
                            current = nr.elevation;
                            done    = true;
                        }
                        else if (source_coupling && !source_is_automatic)
                        {
                            throw std::runtime_error(
                                "Newton hillslope step with source coupling did not "
                                "converge: " + nr.message);
                        }
                        else
                        {
                            // Under automatic source coupling this one step is taken
                            // split. Newton is not retried from the split surface: backward
                            // Euler solves the same equations from it.
                            std::cerr << "[lem] Newton hillslope step did not "
                                         "converge (" << nr.message
                                      << "); falling back to Picard"
                                      << (source_coupling ? ", taking this step split" : "")
                                      << ".\n";
                            if (source_coupling) picard_channels = build_is_channel();
                        }
                    }

                    if (!done)
                    {
                        lsdtt_roering_implicit_result ri_res =
                            compute_roering_hillslope_transport_implicit(
                                current, picard_channels,
                                opts.timestep, ri);
                        current = std::move(ri_res.elevation);
                    }
                }
            }
            else if (opts.hillslope_transport_model == "cidre")
            {
                // Pass the shared channel set so an explicit channel mask and the
                // coupled regime reach Cidre. For a threshold-derived set on this
                // same flow graph it is the set Cidre would have built itself.
                const std::vector<uint8_t> is_channel = build_is_channel();
                current = compute_cidre_hillslope_transport(
                    current, *flow_hillslope,
                    opts.hillslope_diffusivity,
                    opts.timestep,
                    opts.enable_nonlinear_hillslopes,
                    opts.critical_hillslope_slope,
                    opts.incision_threshold_area,
                    opts.divide_area_by_dx,
                    opts.deposit_on_hillslope_baselevels,
                    opts.n_threads,
                    &is_channel
                );
            }
            else
                throw std::invalid_argument(
                    "unknown hillslope transport model '"
                    + opts.hillslope_transport_model + "'");
        }
    }

    const std::vector<uint8_t>& mask = current.get_mask();
    std::vector<float>& z = current.get_data();

    // -------------------------------------------------------------------------
    // 4. Fixed elevations, then statistics
    // -------------------------------------------------------------------------
    lsdtt_lem_step_stats stats{};
    stats.fluvial_max_courant_number = fluvial_courant.max_courant_number;
    stats.fluvial_incising_cells     = fluvial_courant.n_incising_cells;
    stats.fluvial_courant_above_one  = fluvial_courant.n_courant_above_one;
    stats.fluvial_n_substeps         = fluvial_n_substeps;
    // -------------------------------------------------------------------------
    // Restore the fixed-elevation boundaries BEFORE computing statistics.
    //
    // The order matters and used to be wrong. Base-level cells were uplifted like
    // everything else and then reset to their pinned value, so they never
    // actually moved -- but with the restore happening after the statistics, every
    // one of them contributed a spurious |dz| of exactly U*dt. The processes may
    // also have moved a fixed pixel (a held channel pixel is incised), and a
    // base-level fall leaves it fall_rate * dt below its pre-step elevation.
    //
    // On a 200 x 200 grid with two base-level rows that is 400 cells, a full 1% of
    // the domain, which pinned max|dz| AND the 99.9th percentile at U*dt for the
    // entire run. A steady-state test built on either could never be satisfied: a
    // 6 Myr run sat at "max|dz| = 0.4 m" while the landscape's real p99.9 was
    // 0.028 m and no cell anywhere moved by U*dt.
    // -------------------------------------------------------------------------
    for (std::size_t i = 0; i < boundary_flats.size(); ++i)
    {
        const auto flat = static_cast<std::size_t>(boundary_flats[i]);
        if (flat < n_cells)
            z[flat] = boundary_elev[i] - baselevel_dz;
    }

    {
        double sum_before = 0.0, sum_after = 0.0;
        double max_before = -1e30, max_after = -1e30;
        double max_local  = 0.0;
        std::vector<float> local_changes;
        local_changes.reserve(n_cells);
        double sum_erosion = 0.0;
        double max_erosion = 0.0;
        std::int64_t n_valid = 0;

        const double inv_dt_rate = 1.0 / static_cast<double>(opts.timestep);
        if (opts.compute_erosion_rate_field)
            stats.erosion_rate.assign(n_cells, 0.0f);

        for (std::size_t i = 0; i < n_cells; ++i)
        {
            if (!mask[i])
                continue;
            ++n_valid;
            const double zb = static_cast<double>(z_before[i]);
            const double za = static_cast<double>(z[i]);

            sum_before += zb;
            sum_after  += za;
            max_before  = std::max(max_before, zb);
            max_after   = std::max(max_after,  za);

            const double local_change = std::abs(za - zb);
            max_local = std::max(max_local, local_change);
            local_changes.push_back(static_cast<float>(local_change));

            // Erosion = how much lower the surface is now (before uplift, but
            // we already applied uplift, so we back it out for the rate)
            const double uplift_dz = static_cast<double>(uplift_dz_at(i));
            const double erosion = zb - (za - uplift_dz);  // positive = erosion

            // The per-pixel field keeps the sign: deposition is a real, negative
            // erosion rate, and clamping it away would hide sediment accumulation.
            if (opts.compute_erosion_rate_field)
                stats.erosion_rate[i] = static_cast<float>(erosion * inv_dt_rate);

            if (erosion > 0.0)
            {
                sum_erosion += erosion;
                max_erosion  = std::max(max_erosion, erosion);
            }
        }

        const double inv_dt = 1.0 / static_cast<double>(opts.timestep);
        const double inv_n  = n_valid > 0 ? 1.0 / static_cast<double>(n_valid) : 0.0;

        stats.delta_max_elevation        = static_cast<float>(std::abs(max_after - max_before));
        stats.delta_mean_elevation       = static_cast<float>(
            std::abs((sum_after - sum_before) * inv_n));
        stats.max_local_elevation_change = static_cast<float>(max_local);

        // p99.9 by partial sort: the whole array is never needed in order.
        if (!local_changes.empty())
        {
            stats.p999_local_elevation_change = static_cast<float>(
                compute_quantile_floor_in_place(local_changes, 0.999));
        }
        else stats.p999_local_elevation_change = 0.0f;
        stats.mean_erosion_rate          = static_cast<float>(sum_erosion * inv_n * inv_dt);
        stats.max_erosion_rate           = static_cast<float>(max_erosion * inv_dt);
    }

    return {std::move(current), stats};
}


std::vector<std::int64_t> build_boundary_flats(
    const lsdtt_raster_cpu& dem,
    const std::string&      boundary_conditions
)
{
    const lsdtt_raster_meta& meta = dem.get_meta();
    const int nr = meta.n_rows;
    const int nc = meta.n_cols;
    const std::vector<std::uint8_t>& mask = dem.get_mask();

    const std::string& bc = boundary_conditions;

    // 'o' open and 'b' baselevel are FIXED edges; 'n' no-flux and 'p' periodic
    // are not, so a pixel against them is not held at fixed elevation.
    const bool fix_n = (bc.length() > 0 && (bc[0] == 'o' || bc[0] == 'b'));
    const bool fix_e = (bc.length() > 1 && (bc[1] == 'o' || bc[1] == 'b'));
    const bool fix_s = (bc.length() > 2 && (bc[2] == 'o' || bc[2] == 'b'));
    const bool fix_w = (bc.length() > 3 && (bc[3] == 'o' || bc[3] == 'b'));

    std::vector<std::int64_t> out;

    for (int r = 0; r < nr; ++r)
    {
        for (int c = 0; c < nc; ++c)
        {
            const std::int64_t flat =
                static_cast<std::int64_t>(r) * static_cast<std::int64_t>(nc) + c;

            if (!mask[static_cast<std::size_t>(flat)]) continue;

            bool is_edge = false;

            for (int dr = -1; dr <= 1 && !is_edge; ++dr)
            {
                for (int dc = -1; dc <= 1; ++dc)
                {
                    if (dr == 0 && dc == 0) continue;

                    const int nr2 = r + dr;
                    const int nc2 = c + dc;

                    if      (nr2 < 0)    { if (fix_n) is_edge = true; }
                    else if (nr2 >= nr)  { if (fix_s) is_edge = true; }
                    else if (nc2 < 0)    { if (fix_w) is_edge = true; }
                    else if (nc2 >= nc)  { if (fix_e) is_edge = true; }
                    else
                    {
                        // A masked-out neighbour inside the grid: the mask edge
                        // of a non-rectangular domain. It counts only in a
                        // direction whose boundary is fixed.
                        const std::size_t nidx =
                            static_cast<std::size_t>(nr2) *
                            static_cast<std::size_t>(nc) +
                            static_cast<std::size_t>(nc2);

                        if (mask[nidx] == 0)
                        {
                            bool fix_dir = false;
                            if (dr == -1 && fix_n) fix_dir = true;
                            if (dr ==  1 && fix_s) fix_dir = true;
                            if (dc == -1 && fix_w) fix_dir = true;
                            if (dc ==  1 && fix_e) fix_dir = true;
                            if (fix_dir) is_edge = true;
                        }
                    }
                }
            }

            if (is_edge) out.push_back(flat);
        }
    }

    return out;
}

// -----------------------------------------------------------------------------
// snap_lem_surface_to_fluvial_steady_state
// -----------------------------------------------------------------------------
lsdtt_lem_snap_result snap_lem_surface_to_fluvial_steady_state(
    const lsdtt_raster_cpu&                   dem,
    lsdtt_fluvial_steady_state_options        ss_opts,
    bool                                      use_dinf,
    const lsdtt_flowinfo_options&             fi_opts,
    const lsdtt_flowgraph_options&            fg_opts,
    float                                     fill_min_slope,
    const std::string&                        boundary_conditions,
    int                                       n_threads,
    const std::function<void(const lsdtt_raster_cpu&,
                             lsdtt_fluvial_steady_state_options&)>& before_solve)
{
    const lsdtt_raster_cpu filled =
        fill_pits(dem, fill_min_slope, boundary_conditions, n_threads);
    if (before_solve) before_solve(filled, ss_opts);

    lsdtt_lem_snap_result out;
    if (use_dinf)
    {
        const lsdtt_flowgraph_cpu flow(filled.get_data_array(), filled.get_mask_array(),
                                       filled.get_meta(), fg_opts);
        out.drainage_area = flow.accumulate();
        out.steady = compute_dinf_fluvial_steady_state(flow, ss_opts);
    }
    else
    {
        const lsdtt_flowinfo flow(filled.get_data_array(), filled.get_mask_array(),
                                  filled.get_meta(), fi_opts);
        out.drainage_area = flow.accumulate();
        out.steady = compute_d8_fluvial_steady_state(flow, ss_opts);
    }
    return out;
}

} // namespace lsdtt
