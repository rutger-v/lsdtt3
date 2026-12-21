// lsdtt_cosmo_storage_network_cpu.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html
//
// See the header.

#include "lsdtt_cosmo_storage_network_cpu.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "lsdtt_flowinfo_cpu.hpp"
#include "lsdtt_junction_network_cpu.hpp"

namespace lsdtt
{
namespace cosmo_storage
{

NetworkSources build_network_sources(const MultiNuclideRasters& conc,
                                     const lsdtt_raster_cpu& weight,
                                     WeightKind kind,
                                     const lsdtt_raster_cpu& bulk_eff_erate,
                                     const lsdtt_raster_cpu* window_fraction)
{
    const lsdtt_raster_meta& meta = conc.Be10.get_meta();
    auto same_grid = [&](const lsdtt_raster_meta& m, const char* what)
    {
        if (m.n_rows != meta.n_rows || m.n_cols != meta.n_cols)
            throw std::invalid_argument(std::string("build_network_sources: ") + what
                                        + " does not match the Be10 grid");
    };
    same_grid(conc.Al26.get_meta(), "Al26 raster");
    same_grid(conc.C14.get_meta(), "C14 raster");
    same_grid(weight.get_meta(), "weight raster");
    same_grid(bulk_eff_erate.get_meta(), "erosion-rate raster");
    if (window_fraction) same_grid(window_fraction->get_meta(), "sieve-window fraction raster");

    const int nr = meta.n_rows, nc = meta.n_cols;
    const std::int64_t n = static_cast<std::int64_t>(nr) * nc;
    const double area_m2 = meta.cell_size * meta.cell_size;
    const double area_cm2 = area_m2 * 1.0e4;

    NetworkSources s;
    s.pixel.assign(static_cast<std::size_t>(n), Flux{});
    s.valid.assign(static_cast<std::size_t>(n), 0);
    s.cell_area_m2 = area_m2;
    s.weight_to_grams = (kind == WeightKind::erosion_eff) ? area_cm2 : area_m2 * 1000.0;

    const auto& b = conc.Be10.get_data_array();  const auto& bm = conc.Be10.get_mask_array();
    const auto& a = conc.Al26.get_data_array();  const auto& am = conc.Al26.get_mask_array();
    const auto& c = conc.C14.get_data_array();   const auto& cm = conc.C14.get_mask_array();
    const auto& w = weight.get_data_array();     const auto& wm = weight.get_mask_array();
    const auto& e = bulk_eff_erate.get_data_array();
    const auto& em = bulk_eff_erate.get_mask_array();

    for (std::int64_t k = 0; k < n; ++k)
    {
        const int row = static_cast<int>(k / nc), col = static_cast<int>(k % nc);
        // Same validity rule as calculate_accumulated_crn_raster_multi.
        if (!bm(row, col) || !am(row, col) || !cm(row, col) || !wm(row, col)) continue;
        double wv = static_cast<double>(w(row, col));
        if (window_fraction)
        {
            if (!window_fraction->get_mask_array()(row, col)) continue;
            const double fr = static_cast<double>(window_fraction->get_data_array()(row, col));
            if (!(fr >= 0.0 && fr <= 1.0))
                throw std::invalid_argument("build_network_sources: sieve-window fraction outside [0, 1]");
            wv *= fr;
        }
        Flux& f = s.pixel[static_cast<std::size_t>(k)];
        f.weight = wv;
        f.atoms[0] = static_cast<double>(b(row, col)) * wv;
        f.atoms[1] = static_cast<double>(a(row, col)) * wv;
        f.atoms[2] = static_cast<double>(c(row, col)) * wv;
        f.bulk = em(row, col) ? static_cast<double>(e(row, col)) * area_cm2 : 0.0;
        s.valid[static_cast<std::size_t>(k)] = 1;
    }
    return s;
}

StorageNetwork::StorageNetwork(const lsdtt_flowinfo& flow,
                               const lsdtt_junction_network_cpu& junctions,
                               const NetworkSources& sources)
{
    if (!flow.has_topological_order())
        throw std::invalid_argument("StorageNetwork: flow routing needs build_topological_order");
    const std::int64_t n = static_cast<std::int64_t>(sources.pixel.size());
    if (n != static_cast<std::int64_t>(flow.n_rows()) * flow.n_cols())
        throw std::invalid_argument("StorageNetwork: sources and flow routing differ in size");

    auto d = std::make_shared<Description>();
    const std::vector<std::int64_t>& topo = flow.topological_order();
    auto rec = [&](std::int64_t k) -> std::int64_t {
        if (!flow.is_valid_cell(k)) return -1;
        const std::int64_t r = flow.receiver_of_unchecked(k);
        return r >= 0 && r != k ? r : -1;
    };
    auto is_ch = [&](std::int64_t k) { return k >= 0 && flow.is_valid_cell(k) && junctions.is_channel(k); };

    // Instantaneous accumulation: the kernel's forward push, same order.
    d->instantaneous = sources.pixel;
    for (std::int64_t k : topo)
    {
        const std::int64_t r = rec(k);
        if (r >= 0) d->instantaneous[r] += d->instantaneous[k];
    }

    // Channel pixels in topological order.
    d->chan_index.assign(static_cast<std::size_t>(n), -1);
    for (std::int64_t k : topo)
        if (is_ch(k))
        {
            d->chan_index[k] = static_cast<std::int32_t>(d->channel_order.size());
            d->channel_order.push_back(k);
        }
    const std::size_t nc = d->channel_order.size();

    // Lateral inputs: hillslope pixels summed into the channel pixel they
    // reach (the same push as before, kept in a temporary grid).
    {
        std::vector<Flux> lat = sources.pixel;
        for (std::int64_t k : topo)
        {
            const std::int64_t r = rec(k);
            if (!is_ch(k) && r >= 0) lat[r] += lat[k];
        }
        d->chan_lateral.resize(nc);
        for (std::size_t c = 0; c < nc; ++c) d->chan_lateral[c] = lat[d->channel_order[c]];
    }

    // Links.
    const auto& jid = junctions.junction_id_of_flat_array();
    d->chan_receiver.assign(nc, -1);
    d->chan_link.assign(nc, -1);
    for (std::size_t c = 0; c < nc; ++c)
    {
        const std::int64_t k = d->channel_order[c];
        const std::int32_t j = jid.data()[k];
        if (j >= 0) d->chan_link[c] = j;
        if (d->chan_link[c] < 0)
            throw std::runtime_error("StorageNetwork: channel pixel with no upstream junction");
        const std::int64_t r = rec(k);
        if (r >= 0 && is_ch(r))
        {
            d->chan_receiver[c] = r;
            if (jid.data()[r] < 0) d->chan_link[d->chan_index[r]] = d->chan_link[c];
        }
    }
    d->chan_is_outlet.assign(nc, 0);
    std::int32_t max_link = -1;
    for (std::size_t c = 0; c < nc; ++c)
    {
        const std::int64_t r = d->chan_receiver[c];
        d->chan_is_outlet[c] = (r < 0 || d->chan_link[d->chan_index[r]] != d->chan_link[c]) ? 1 : 0;
        max_link = std::max(max_link, d->chan_link[c]);
    }
    const std::size_t nl = static_cast<std::size_t>(max_link + 1);
    d->link_pixels.assign(nl, {});
    for (std::size_t c = 0; c < nc; ++c) d->link_pixels[d->chan_link[c]].push_back(d->channel_order[c]);
    d->link_receiver.assign(nl, -1);
    d->link_lateral.assign(nl, Flux{});
    d->chan_prefix_lateral.resize(nc);
    for (std::int32_t l = 0; l <= max_link; ++l)
    {
        const auto& px = d->link_pixels[l];
        if (px.empty()) continue;
        d->links.push_back(l);
        Flux run;
        for (std::int64_t k : px)
        {
            run += d->chan_lateral[d->chan_index[k]];
            d->chan_prefix_lateral[d->chan_index[k]] = run;
        }
        d->link_lateral[l] = run;
        const std::int64_t r = d->chan_receiver[d->chan_index[px.back()]];
        if (r >= 0)
        {
            d->link_receiver[l] = d->chan_link[d->chan_index[r]];
            // Link stepping assumes channel inflow enters a link only at its head.
            if (d->link_pixels[d->link_receiver[l]].front() != r)
                throw std::runtime_error("StorageNetwork: a link joins another below its head pixel");
        }
    }
    // Links in order of their outlet pixel in the topological order, so every
    // link comes after the links that feed it.
    for (std::size_t c = 0; c < nc; ++c)
        if (d->chan_is_outlet[c]) d->link_order.push_back(d->chan_link[c]);
    d->link_first_order.assign(nl, 0);
    for (std::int32_t l : d->links) d->link_first_order[l] = 1;
    for (std::int32_t l : d->links)
        if (d->link_receiver[l] >= 0) d->link_first_order[d->link_receiver[l]] = 0;

    // Drainage link of every pixel: downstream first, so a hillslope pixel
    // takes its receiver's.
    d->drainage_link.assign(static_cast<std::size_t>(n), -1);
    for (auto it = topo.rbegin(); it != topo.rend(); ++it)
    {
        const std::int64_t k = *it;
        if (is_ch(k)) d->drainage_link[k] = d->chan_link[d->chan_index[k]];
        else
        {
            const std::int64_t r = rec(k);
            if (r >= 0) d->drainage_link[k] = d->drainage_link[r];
        }
    }

    d_ = std::move(d);
}

const std::vector<std::int64_t>& StorageNetwork::link_pixels(std::int32_t link) const
{
    return d_->link_pixels.at(static_cast<std::size_t>(link));
}

const Flux& StorageNetwork::lateral(std::int64_t flat) const
{
    static const Flux zero{};
    const std::int32_t c = d_->chan_index[flat];
    return c < 0 ? zero : d_->chan_lateral[c];
}

void StorageNetwork::start(Mode m)
{
    if (mode_ == m) return;
    if (mode_ != Mode::unset)
        throw std::logic_error("StorageNetwork: a network steps pixels or links, not both");
    mode_ = m;
    if (m == Mode::pixels)
    {
        const std::size_t nc = d_->channel_order.size();
        last_.resize(nc);
        for (std::size_t c = 0; c < nc; ++c) last_[c] = d_->instantaneous[d_->channel_order[c]];
        work_.assign(nc, Flux{});
        sum_.assign(nc, Flux{});
    }
    else
    {
        const std::size_t nl = d_->link_pixels.size();
        in_.assign(nl, Flux{});
        out_.assign(nl, Flux{});
        sum_in_.assign(nl, Flux{});
        sum_out_.assign(nl, Flux{});
    }
}

void StorageNetwork::run_year(double t, StorageModel* model)
{
    const bool wants_pixels = model && model->acts_on_pixels();
    if (mode_ == Mode::unset) start(wants_pixels ? Mode::pixels : Mode::links);
    else if (wants_pixels && mode_ == Mode::links)
        throw std::logic_error("StorageNetwork: a network steps pixels or links, not both");
    const bool pixels = mode_ == Mode::pixels;
    if (pixels && model && model->needs_link_stepping())
        throw std::invalid_argument("StorageNetwork: a per-reach model cannot run with pixel stepping "
                                    "(use the per-pixel active layer)");
    if (model) model->begin_year(t);
    const Description& d = *d_;
    const bool heads = model && model->acts_on_heads();
    if (pixels)
    {
        const std::size_t nc = d.channel_order.size();
        for (std::size_t c = 0; c < nc; ++c) work_[c] = d.chan_lateral[c];
        for (std::size_t c = 0; c < nc; ++c)
        {
            const std::int64_t k = d.channel_order[c];
            const std::int32_t lk = d.chan_link[c];
            if (heads && d.link_first_order[lk] && d.link_pixels[lk].front() == k)
                model->exchange_head(lk, work_[c], t);   // no inflow at a channel head
            Flux f = work_[c];
            if (wants_pixels) model->exchange_pixel(k, d.chan_link[c], f, t);
            if (model && d.chan_is_outlet[c]) model->exchange(d.chan_link[c], f, t);
            last_[c] = f;
            sum_[c] += f;
            const std::int64_t r = d.chan_receiver[c];
            if (r >= 0) work_[d.chan_index[r]] += f;
        }
    }
    else
    {
        for (std::int32_t l : d.links) in_[l] = Flux{};
        for (std::int32_t l : d.link_order)
        {
            Flux in = in_[l];
            Flux lat = d.link_lateral[l];
            if (heads && d.link_first_order[l])
            {
                const Flux& before = d.chan_lateral[d.chan_index[d.link_pixels[l].front()]];
                Flux head = before;
                model->exchange_head(l, head, t);
                lat.replace_part(before, head);
            }
            if (model) model->enter_link(l, in, lat, t);
            Flux f = in;
            f += lat;
            if (model) model->exchange(l, f, t);
            out_[l] = f;
            sum_in_[l] += in_[l];
            sum_out_[l] += f;
            const std::int32_t r = d.link_receiver[l];
            if (r >= 0) in_[r] += f;
        }
    }
    ++report_years_;
    if (model) model->end_year(t);
}

void StorageNetwork::use_pixel_stepping()
{
    start(Mode::pixels);
}

void StorageNetwork::reset_report()
{
    for (auto& f : sum_) f = Flux{};
    for (auto& f : sum_in_) f = Flux{};
    for (auto& f : sum_out_) f = Flux{};
    report_years_ = 0;
}

Flux StorageNetwork::last_flux(std::int64_t flat) const
{
    const std::int32_t c = d_->chan_index[flat];
    if (c < 0 || mode_ == Mode::unset) return d_->instantaneous[flat];
    if (mode_ == Mode::pixels) return last_[c];
    const std::int32_t l = d_->chan_link[c];
    if (d_->chan_is_outlet[c]) return out_[l];
    Flux f = in_[l];
    f += d_->chan_prefix_lateral[c];
    return f;
}

Flux StorageNetwork::reported_sum(std::int32_t c) const
{
    if (mode_ == Mode::pixels) return sum_[c];
    const std::int32_t l = d_->chan_link[c];
    if (d_->chan_is_outlet[c]) return sum_out_[l];
    Flux f = d_->chan_prefix_lateral[c];
    f.scale(static_cast<double>(report_years_));
    f += sum_in_[l];
    return f;
}

std::vector<double> StorageNetwork::reported_concentration(int nuclide) const
{
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const std::int64_t n = n_pixels();
    std::vector<double> out(static_cast<std::size_t>(n), nan);
    const bool rep = mode_ != Mode::unset && report_years_ > 0;
    for (std::int64_t k = 0; k < n; ++k)
    {
        const std::int32_t c = d_->chan_index[k];
        const Flux f = (c >= 0 && rep) ? reported_sum(c) : d_->instantaneous[k];
        if (f.weight > 0.0) out[k] = f.atoms[nuclide] / f.weight;
    }
    return out;
}

std::vector<double> StorageNetwork::reported_bulk_per_year() const
{
    const std::int64_t n = n_pixels();
    std::vector<double> out(static_cast<std::size_t>(n), 0.0);
    const bool rep = mode_ != Mode::unset && report_years_ > 0;
    for (std::int64_t k = 0; k < n; ++k)
    {
        const std::int32_t c = d_->chan_index[k];
        out[k] = (c >= 0 && rep) ? reported_sum(c).bulk / report_years_ : d_->instantaneous[k].bulk;
    }
    return out;
}

std::vector<double> StorageNetwork::reported_stored_fraction() const
{
    const std::int64_t n = n_pixels();
    std::vector<double> out(static_cast<std::size_t>(n), 0.0);
    if (mode_ == Mode::unset || report_years_ == 0) return out;
    for (std::size_t c = 0; c < d_->channel_order.size(); ++c)
    {
        const Flux f = reported_sum(static_cast<std::int32_t>(c));
        if (f.bulk > 0.0) out[d_->channel_order[c]] = f.stored / f.bulk;
    }
    return out;
}

}  // namespace cosmo_storage
}  // namespace lsdtt
