// lsdtt_cosmo_storage_event_fill_cpu.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html
//
// See the header.

#include "lsdtt_cosmo_storage_event_fill_cpu.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>

#include "../utils/lsdtt_regression.hpp"
#include "../utils/lsdtt_statistics.hpp"

namespace lsdtt
{
namespace cosmo_storage
{

namespace
{

// Boundaries closer than this (in width fraction) are the same boundary.
constexpr double kSnap = 1e-12;

bool is_bare(const EventFillStrip& s) { return s.stack.deposits().empty(); }

}  // namespace

// ---- FloorRelease ------------------------------------------------------------

FloorRelease::FloorRelease()
    : mass_g(kEventFillClasses, 0.0), atoms(kEventFillClasses, {0.0, 0.0, 0.0})
{
}

double FloorRelease::bulk_g() const
{
    double s = 0.0;
    for (double m : mass_g) s += m;
    return s;
}

FloorRelease& FloorRelease::operator+=(const FloorRelease& o)
{
    for (std::size_t c = 0; c < mass_g.size(); ++c)
    {
        mass_g[c] += o.mass_g[c];
        for (int n = 0; n < kNuclides; ++n) atoms[c][n] += o.atoms[c][n];
    }
    pieces.insert(pieces.end(), o.pieces.begin(), o.pieces.end());
    return *this;
}

void add_release(Flux& f, const FloorRelease& r, double weight_to_grams)
{
    const double bulk = r.bulk_g();
    f.bulk += bulk;
    f.stored += bulk;
    f.weight += r.mass_g[0] / weight_to_grams;
    for (int n = 0; n < kNuclides; ++n) f.atoms[n] += r.atoms[0][n] / weight_to_grams;
}

// ---- EventFillFloor ----------------------------------------------------------

EventFillFloor::EventFillFloor(double floor_area_m2,
                               const std::array<PathwayProduction, kNuclides>& production,
                               double t_start)
    : area_m2_(floor_area_m2), prod_(production)
{
    if (!(floor_area_m2 > 0.0)) throw std::invalid_argument("EventFillFloor: floor area must be > 0");
    strips_.push_back({1.0, bare(t_start)});
}

std::size_t EventFillFloor::split_at(double x)
{
    if (x <= kSnap) return 0;
    double left = 0.0;
    for (std::size_t j = 0; j < strips_.size(); ++j)
    {
        if (std::fabs(x - left) <= kSnap) return j;
        const double right = left + strips_[j].width_fraction;
        if (x < right - kSnap)
        {
            const double wl = x - left;
            EventFillStrip outer{strips_[j].width_fraction - wl, strips_[j].stack};
            strips_[j].width_fraction = wl;
            strips_.insert(strips_.begin() + static_cast<std::ptrdiff_t>(j + 1), std::move(outer));
            return j + 1;
        }
        left = right;
    }
    return strips_.size();
}

void EventFillFloor::accumulate(const Released& r, double area_cm2, FloorRelease& out) const
{
    for (int c = 0; c < kEventFillClasses; ++c)
    {
        out.mass_g[c] += r.mass[c] * area_cm2;
        for (int n = 0; n < kNuclides; ++n) out.atoms[c][n] += r.atoms[c][n] * area_cm2;
    }
    for (const auto& piece : r.residence) out.pieces.emplace_back(piece.first * area_cm2, piece.second);
}

void EventFillFloor::deposit_sheet(double t, double thickness,
                                   const std::vector<double>& class_fractions,
                                   const std::vector<std::array<double, kNuclides>>& class_conc)
{
    for (auto& s : strips_) s.stack.deposit(t, thickness, class_fractions, class_conc);
}

FloorRelease EventFillFloor::cut_to_level(double t, double x, double level)
{
    if (!(level >= 0.0)) throw std::invalid_argument("cut_to_level: negative level");
    FloorRelease out;
    const std::size_t end = split_at(x);
    for (std::size_t j = 0; j < end; ++j)
    {
        EventFillStrip& s = strips_[j];
        const double th = s.stack.total_thickness();
        if (!(th > level)) continue;
        const double area = strip_area_cm2(s.width_fraction);
        if (level == 0.0)
        {
            // Whole columns: deliver the depth-integrated content exactly.
            accumulate(s.stack.column(t), area, out);
            s.stack = bare(t);
        }
        else
            accumulate(s.stack.remove_top(t, th - level), area, out);
    }
    return out;
}

FloorRelease EventFillFloor::remove_columns_proportional(double t, double x0, double x1, double share)
{
    if (!(share >= 0.0 && share <= 1.0))
        throw std::invalid_argument("remove_columns_proportional: share must be in [0, 1]");
    if (!(x1 >= x0)) throw std::invalid_argument("remove_columns_proportional: x1 < x0");
    FloorRelease out;
    if (share == 0.0) return out;
    const std::size_t i0 = split_at(x0);
    const std::size_t i1 = split_at(x1);
    double freed = 0.0;
    for (std::size_t j = i0; j < i1; ++j)
    {
        EventFillStrip& s = strips_[j];
        const double dw = share == 1.0 ? s.width_fraction : share * s.width_fraction;
        if (!(dw > 0.0)) continue;
        if (!is_bare(s)) accumulate(s.stack.column(t), strip_area_cm2(dw), out);
        s.width_fraction = share == 1.0 ? 0.0 : s.width_fraction - dw;
        freed += dw;
    }
    if (freed > 0.0)
        strips_.insert(strips_.begin() + static_cast<std::ptrdiff_t>(i0), EventFillStrip{freed, bare(t)});
    strips_.erase(std::remove_if(strips_.begin(), strips_.end(),
                                 [](const EventFillStrip& s) { return !(s.width_fraction > 0.0); }),
                  strips_.end());
    return out;
}

double EventFillFloor::add_far_strip(double t, double width, double thickness,
                                     const std::vector<double>& class_fractions,
                                     const std::vector<std::array<double, kNuclides>>& class_conc)
{
    if (!(width > 0.0)) throw std::invalid_argument("add_far_strip: width must be > 0");
    double available = 0.0;
    for (const auto& s : strips_)
        if (is_bare(s)) available += s.width_fraction;
    if (available < width - kSnap) throw std::invalid_argument("add_far_strip: not enough bare floor");

    StratigraphicStack stack = bare(t);
    stack.deposit(t, thickness, class_fractions, class_conc);

    double need = width, taken = 0.0;
    for (auto& s : strips_)
    {
        if (!(need > 0.0)) break;
        if (!is_bare(s)) continue;
        double take = std::min(s.width_fraction, need);
        if (s.width_fraction - take <= kSnap) take = s.width_fraction;   // no slivers
        s.width_fraction = take == s.width_fraction ? 0.0 : s.width_fraction - take;
        taken += take;
        need -= take;
    }
    strips_.erase(std::remove_if(strips_.begin(), strips_.end(),
                                 [](const EventFillStrip& s) { return !(s.width_fraction > 0.0); }),
                  strips_.end());
    strips_.push_back({taken, std::move(stack)});
    return taken;
}

void EventFillFloor::merge_neighbours()
{
    std::vector<EventFillStrip> out;
    out.reserve(strips_.size());
    for (auto& s : strips_)
    {
        if (!(s.width_fraction > 0.0)) continue;
        if (!out.empty()
            && ((is_bare(out.back()) && is_bare(s)) || same_column(out.back().stack, s.stack)))
            out.back().width_fraction += s.width_fraction;
        else
            out.push_back(std::move(s));
    }
    strips_ = std::move(out);
}

void EventFillFloor::advance_to(double t)
{
    for (auto& s : strips_) s.stack.advance_to(t);
}

double EventFillFloor::stored_g() const
{
    double m = 0.0;
    for (const auto& s : strips_) m += s.stack.total_thickness() * strip_area_cm2(s.width_fraction);
    return m;
}

double EventFillFloor::atoms(int c, int n) const
{
    double a = 0.0;
    for (const auto& s : strips_) a += s.stack.atoms(c, n) * strip_area_cm2(s.width_fraction);
    return a;
}

double EventFillFloor::class_mass_g(int c) const
{
    double m = 0.0;
    for (const auto& s : strips_)
    {
        double per_area = 0.0;
        for (const auto& d : s.stack.deposits()) per_area += d.classes[c].mass_fraction * d.thickness;
        m += per_area * strip_area_cm2(s.width_fraction);
    }
    return m;
}

void EventFillFloor::inventory(double t, std::vector<std::pair<double, double>>& out) const
{
    for (const auto& s : strips_)
        for (const auto& d : s.stack.deposits())
            out.emplace_back(d.thickness * strip_area_cm2(s.width_fraction), t - d.t_deposited);
}

double EventFillFloor::fill_width(double x0, double x1) const
{
    double left = 0.0, w = 0.0;
    for (const auto& s : strips_)
    {
        const double right = left + s.width_fraction;
        if (!is_bare(s)) w += std::max(0.0, std::min(right, x1) - std::max(left, x0));
        left = right;
    }
    return w;
}

double EventFillFloor::thickness_at(double x) const
{
    double left = 0.0;
    for (const auto& s : strips_)
    {
        const double right = left + s.width_fraction;
        if (x < right) return s.stack.total_thickness();
        left = right;
    }
    return strips_.back().stack.total_thickness();
}

double EventFillFloor::mass_above(double x0, double x1, double level) const
{
    double left = 0.0, m = 0.0;
    for (const auto& s : strips_)
    {
        const double right = left + s.width_fraction;
        const double overlap = std::max(0.0, std::min(right, x1) - std::max(left, x0));
        const double above = s.stack.total_thickness() - level;
        if (overlap > 0.0 && above > 0.0) m += above * strip_area_cm2(overlap);
        left = right;
    }
    return m;
}

// ---- EventFillReach ----------------------------------------------------------

EventFillReach::EventFillReach(double floor_area_m2, double length_m,
                               const std::array<PathwayProduction, kNuclides>& production,
                               const EventFillReachParams& p, double t_start)
    : floor_(floor_area_m2, production, t_start), length_m_(length_m), p_(p),
      s_(p.slot_width_fraction)
{
    if (!(length_m > 0.0)) throw std::invalid_argument("EventFillReach: length must be > 0");
    if (!(p.slot_width_fraction > 0.0) || !(p.stranded_fraction >= 0.0)
        || !(p.slot_width_fraction + p.stranded_fraction <= 1.0)
        || !(p.incision_rate >= 0.0) || !(p.riser_retreat_rate_m_yr >= 0.0)
        || !(p.flood_scour_depth >= 0.0) || !(p.debris_flow_scour_depth >= 0.0)
        || !(p.flood_return_period_yr > 1.0))
        throw std::invalid_argument("EventFillReach: parameter out of range");
    flush_variate_ = ReachCapacityModel::gumbel_reduced_variate(p.flood_return_period_yr);
}

void EventFillReach::deposit(double t, double thickness,
                             const std::vector<double>& class_fractions,
                             const std::vector<std::array<double, kNuclides>>& class_conc)
{
    // PLACEHOLDER rule: a sheet of uniform thickness over the whole floor.
    floor_.deposit_sheet(t, thickness, class_fractions, class_conc);
    floor_.merge_neighbours();
    z_c_ = floor_.strips().front().stack.total_thickness();
    // PLACEHOLDER rule: every new deposit resets the slot to s0 (a fresh fill
    // narrows the channel; Croissant et al. 2017).
    s_ = p_.slot_width_fraction;
}

FloorRelease EventFillReach::debris_flow_scour(double t, double path_fraction)
{
    const double p = std::min(1.0 - p_.stranded_fraction, path_fraction);
    if (!(p > 0.0)) return FloorRelease();
    // Benda & Dunne (1997a): debris flows scour to bedrock (depth 0).
    const double level = p_.debris_flow_scour_depth > 0.0
                       ? std::max(0.0, z_c_ - p_.debris_flow_scour_depth) : 0.0;
    FloorRelease out = floor_.cut_to_level(t, p, level);
    floor_.merge_neighbours();
    z_c_ = level;
    s_ = std::max(s_, p);
    return out;
}

FloorRelease EventFillReach::flood_flush(double t)
{
    if (!(p_.flood_scour_depth > 0.0)) return FloorRelease();
    const double level = std::max(0.0, z_c_ - p_.flood_scour_depth);
    FloorRelease out = floor_.cut_to_level(t, s_, level);
    floor_.merge_neighbours();
    z_c_ = level;
    return out;
}

FloorRelease EventFillReach::evolve_year(double t, double* incised_g)
{
    FloorRelease out;
    // Croissant et al. (2017) phase 1: vertical incision of the slot.
    if (p_.incision_rate > 0.0)
    {
        const double level = std::max(0.0, z_c_ - p_.incision_rate);
        out += floor_.cut_to_level(t, s_, level);
        z_c_ = level;
    }
    if (incised_g) *incised_g = out.bulk_g();
    // Croissant et al. (2017) phase 2: lateral widening, two banks.
    // PLACEHOLDER rule: only once the slot is at bedrock (z_c = 0).
    const double s_max = 1.0 - p_.stranded_fraction;
    if (z_c_ == 0.0 && p_.riser_retreat_rate_m_yr > 0.0 && s_ < s_max)
    {
        const double s_new = std::min(s_max, s_ + 2.0 * p_.riser_retreat_rate_m_yr / mean_valley_width_m());
        if (p_.order == RiserRetreatOrder::nearest_first)
            out += floor_.cut_to_level(t, s_new, 0.0);
        else
        {
            // Every fill strip in [s, 1 - sigma) loses the same share of its
            // width, as whole columns: Croissant's random lateral erosion in
            // expectation.
            const double fill = floor_.fill_width(s_, s_max);
            if (fill > 0.0)
                out += floor_.remove_columns_proportional(t, s_, s_max, std::min(1.0, (s_new - s_) / fill));
        }
        s_ = s_new;
    }
    floor_.merge_neighbours();
    return out;
}

double EventFillReach::terrace_g() const
{
    return floor_.mass_above(s_, 1.0, z_c_);
}

// ---- EventFillModel ----------------------------------------------------------

EventFillEvent::Type event_fill_event_type(const std::string& name)
{
    if (name == "debris_flow") return EventFillEvent::Type::debris_flow;
    if (name == "landslide") return EventFillEvent::Type::landslide;
    throw std::invalid_argument("event_fill: event type must be debris_flow or landslide (got \"" + name + "\")");
}

EventFillModel::EventFillModel(const StorageNetwork& net, const NetworkSources& sources,
                               const std::vector<double>& drainage_area_m2,
                               const std::vector<double>& flow_length_m,
                               const std::vector<double>& link_gradient,
                               const std::vector<std::array<PathwayProduction, kNuclides>>& link_production,
                               const std::vector<EventFillEvent>& events,
                               const EventFillParams& p)
    : net_(&net), p_(p), weight_to_grams_(sources.weight_to_grams),
      // Seeded exactly as HollowModel seeds its storms, so flushes fall in
      // the hollows' storm years.
      forcing_(p.seed, p.basin_wide_floods)
{
    auto finite = [](double v) { return std::isfinite(v); };
    const EventFillReachParams& r = p.reach;
    if (!(finite(p.width_coefficient) && p.width_coefficient > 0.0) || !finite(p.width_exponent)
        || !(finite(p.valley_to_channel_width_ratio) && p.valley_to_channel_width_ratio > 0.0)
        || !(finite(p.fill_density_kg_m3) && p.fill_density_kg_m3 > 0.0))
        throw std::invalid_argument("EventFillModel: width law and fill density must be positive");
    if (!(r.slot_width_fraction > 0.0 && r.slot_width_fraction <= 1.0))
        throw std::invalid_argument("EventFillModel: slot width fraction must be in (0, 1]");
    if (!(r.stranded_fraction >= 0.0 && r.stranded_fraction < 1.0 - r.slot_width_fraction))
        throw std::invalid_argument("EventFillModel: stranded fraction must be in [0, 1 - slot width fraction)");
    if (!(finite(r.incision_rate) && r.incision_rate >= 0.0)
        || !(finite(r.riser_retreat_rate_m_yr) && r.riser_retreat_rate_m_yr >= 0.0)
        || !(finite(r.flood_scour_depth) && r.flood_scour_depth >= 0.0)
        || !(finite(r.debris_flow_scour_depth) && r.debris_flow_scour_depth >= 0.0)
        || !(finite(r.flood_return_period_yr) && r.flood_return_period_yr > 1.0))
        throw std::invalid_argument("EventFillModel: rates and depths must be >= 0 and the flood return period > 1 yr");
    if (!(finite(p.deposition_gradient) && p.deposition_gradient >= 0.0))
        throw std::invalid_argument("EventFillModel: deposition gradient must be >= 0");
    if (!(finite(p.wedge_length_m) && p.wedge_length_m > 0.0)
        || !(finite(p.debris_flow_path_width_m) && p.debris_flow_path_width_m > 0.0))
        throw std::invalid_argument("EventFillModel: wedge length and debris-flow path width must be positive");
    if (!(p.withhold_fraction > 0.0 && p.withhold_fraction <= 1.0))
        throw std::invalid_argument("EventFillModel: withhold fraction must be in (0, 1]");
    if (!(finite(p.inventory_interval_yr) && p.inventory_interval_yr >= 1.0
          && p.inventory_interval_yr == std::floor(p.inventory_interval_yr))
        || !finite(p.record_from_yr))
        throw std::invalid_argument("EventFillModel: inventory interval must be a whole number of years >= 1");
    if (!(finite(weight_to_grams_) && weight_to_grams_ > 0.0))
        throw std::invalid_argument("EventFillModel: the sources carry no weight_to_grams");
    if (static_cast<std::int64_t>(drainage_area_m2.size()) != net.n_pixels()
        || static_cast<std::int64_t>(flow_length_m.size()) != net.n_pixels())
        throw std::invalid_argument("EventFillModel: per-pixel inputs differ in size");

    const std::int32_t max_link = net.links().empty() ? -1 : net.links().back();
    const std::size_t nl = static_cast<std::size_t>(max_link + 1);
    if (link_gradient.size() < nl)
        throw std::invalid_argument("EventFillModel: one gradient per link id");
    if (link_production.size() != 1 && link_production.size() < nl)
        throw std::invalid_argument("EventFillModel: one production entry per link id (or one for all)");
    reaches_.resize(nl);
    length_m_.assign(nl, 0.0);
    gradient_.assign(nl, 0.0);
    path_fraction_.assign(nl, 0.0);
    floor_cm2_.assign(nl, 0.0);
    debt_.assign(nl, 0.0);
    pending_.assign(nl, Flux{});
    pending_n_.assign(nl, 0);
    due_.assign(nl, Flux{});
    due_n_.assign(nl, 0);
    link_totals_.assign(nl, EventFillLinkTotals{});
    for (std::int32_t l : net.links())
    {
        double a = 0.0, len = 0.0;
        for (std::int64_t k : net.link_pixels(l))
        {
            // The reach_capacity width law, W_v = r_v k A^b.
            const double wc = p.width_coefficient * std::pow(std::max(drainage_area_m2[k], 0.0), p.width_exponent);
            a += p.valley_to_channel_width_ratio * wc * flow_length_m[k];
            len += flow_length_m[k];
        }
        if (!std::isfinite(link_gradient[l]))
            throw std::invalid_argument("EventFillModel: a link gradient is not finite");
        const auto& prod = link_production.size() == 1 ? link_production[0] : link_production[static_cast<std::size_t>(l)];
        reaches_[l] = std::make_unique<EventFillReach>(a, len, prod, r, 0.0);
        length_m_[l] = len;
        gradient_[l] = link_gradient[l];
        floor_cm2_[l] = a * 1.0e4;
        path_fraction_[l] = p.debris_flow_path_width_m / reaches_[l]->mean_valley_width_m();
    }
    for (const EventFillEvent& e : events)
    {
        if (e.link < 0 || e.link > max_link || !reaches_[e.link])
            throw std::invalid_argument("EventFillModel: an event is not on a link of the network");
        if (!(std::isfinite(e.volume_m3) && e.volume_m3 > 0.0))
            throw std::invalid_argument("EventFillModel: an event volume is not positive");
        if (e.type != EventFillEvent::Type::debris_flow && e.type != EventFillEvent::Type::landslide)
            throw std::invalid_argument("EventFillModel: unknown event type");
        const Flux& lat = net.link_lateral(e.link);
        if (!(lat.bulk > 0.0))
            throw std::invalid_argument("EventFillModel: an event link has no lateral input to take its composition from");
    }
    events_ = events;
    std::stable_sort(events_.begin(), events_.end(),
                     [](const EventFillEvent& a, const EventFillEvent& b) { return a.year < b.year; });
}

Flux EventFillModel::borrow(std::int32_t link, double mass_g)
{
    // PLACEHOLDER rule: prescribed events carry the composition of the
    // link's lateral input (atoms per weight and quartz share).
    Flux b = net_->link_lateral(link);
    b.stored = 0.0;
    b.scale(mass_g / b.bulk);
    b.bulk = mass_g;
    debt_[link] += mass_g;
    totals_.borrowed_g += mass_g;
    totals_.prescribed_g += mass_g;
    for (int n = 0; n < kNuclides; ++n) totals_.borrowed_atoms[n] += b.atoms[n];
    return b;
}

void EventFillModel::begin_year(double t)
{
    year_ = std::llround(t);
    if (p_.basin_wide_floods)
    {
        basin_y_ = forcing_.variate(year_, -1);
        if (flood_log_) flood_log_->push_back(basin_y_);
    }
    else
    {
        basin_y_ = std::numeric_limits<double>::quiet_NaN();
        if (flood_log_)
            for (std::int32_t l : net_->links()) flood_log_->push_back(forcing_.variate(year_, l));
    }
    while (next_event_ < events_.size() && events_[next_event_].year < year_) ++next_event_;
    for (; next_event_ < events_.size() && events_[next_event_].year == year_; ++next_event_)
    {
        const EventFillEvent& e = events_[next_event_];
        const double M = e.volume_m3 * p_.fill_density_kg_m3 * 1.0e3;
        if (e.type == EventFillEvent::Type::landslide)
        {
            // The fill is laid in step 2 of the link's exchange; its debt
            // starts now.
            due_[e.link] += borrow(e.link, M);
            ++due_n_[e.link];
            ++totals_.n_landslides;
            ++link_totals_[e.link].landslides;
        }
        else
        {
            pending_[e.link] += borrow(e.link, M);
            ++pending_n_[e.link];
            ++totals_.n_debris_flows;
        }
    }
}

void EventFillModel::receive_failure(std::int32_t link, std::int64_t /*head*/, const Flux& wedge, double /*t*/)
{
    if (link < 0 || static_cast<std::size_t>(link) >= reaches_.size() || !reaches_[link])
        throw std::invalid_argument("EventFillModel: a hollow failure on a link outside the network");
    pending_[link] += wedge;
    ++pending_n_[link];
    totals_.hollow_debris_flow_g += wedge.bulk;
    ++totals_.n_debris_flows;
}

void EventFillModel::deposit_flux(std::int32_t link, const Flux& d, double t, bool landslide)
{
    if (!(d.bulk > 0.0)) return;
    const double q = d.weight > 0.0 ? std::clamp(d.weight * weight_to_grams_ / d.bulk, 0.0, 1.0) : 0.0;
    std::array<double, kNuclides> conc{};
    if (d.weight > 0.0)
        for (int n = 0; n < kNuclides; ++n) conc[n] = d.atoms[n] / d.weight;
    // A sheet over the whole floor; the material is well mixed and its age
    // starts again.
    reaches_[link]->deposit(t, d.bulk / floor_cm2_[link], {q, 1.0 - q}, {conc, {0.0, 0.0, 0.0}});
    class_deposited_[0] += q * d.bulk;
    class_deposited_[1] += (1.0 - q) * d.bulk;
    totals_.deposited_g += d.bulk;
    (landslide ? link_totals_[link].deposited_landslide_g : link_totals_[link].deposited_debris_flow_g) += d.bulk;
}

void EventFillModel::count_release(const FloorRelease& r)
{
    for (int c = 0; c < kEventFillClasses; ++c) class_released_[c] += r.mass_g[c];
}

void EventFillModel::record(std::int32_t link, const FloorRelease& r, double t)
{
    if (t < p_.record_from_yr) return;
    for (const auto& piece : r.pieces) transit_.push_back({link, piece.first, piece.second});
}

void EventFillModel::exchange(std::int32_t link, Flux& f, double t)
{
    EventFillReach& reach = *reaches_[link];
    // Nothing stored, pending, due or owed: the flux is not touched.
    if (pending_n_[link] == 0 && due_n_[link] == 0 && !(debt_[link] > 0.0) && !(reach.floor().stored_g() > 0.0))
        return;
    EventFillLinkTotals& lt = link_totals_[link];

    // 1. Repay borrowed supply by withholding part of the outflow.
    if (debt_[link] > 0.0 && f.bulk > 0.0)
    {
        const double w = std::min(debt_[link], p_.withhold_fraction * f.bulk);
        const double share = w / f.bulk;
        for (int n = 0; n < kNuclides; ++n) totals_.withheld_atoms[n] += f.atoms[n] * share;
        f.scale(1.0 - share);
        debt_[link] -= w;
        totals_.withheld_g += w;
    }

    // 2. This year's prescribed landslide fills: a sheet, no scour.
    if (due_n_[link] > 0)
    {
        deposit_flux(link, due_[link], t, true);
        due_[link] = Flux{};
        due_n_[link] = 0;
    }

    // 3. Debris flows arriving at this link.
    if (pending_n_[link] > 0)
    {
        Flux flow = pending_[link];
        const long nf = pending_n_[link];
        pending_[link] = Flux{};
        pending_n_[link] = 0;
        lt.flows_in += nf;
        if (gradient_[link] >= p_.deposition_gradient)
        {
            // Benda & Dunne (1997a): scour along the path (to bedrock with
            // d_s = 0); the scoured material joins the flow.
            lt.flows_scouring += nf;
            const FloorRelease sc = reach.debris_flow_scour(t, path_fraction_[link]);
            const double sg = sc.bulk_g();
            if (sg > 0.0)
            {
                add_release(flow, sc, weight_to_grams_);
                count_release(sc);
                record(link, sc, t);
                totals_.scoured_g += sg;
                lt.scoured_g += sg;
            }
            if (p_.geometry == EventFillGeometry::wedge)
            {
                // PLACEHOLDER e-folding length: a share 1 - exp(-L / l_w) of
                // the flow stays in this link.
                const double share = -std::expm1(-length_m_[link] / p_.wedge_length_m);
                Flux dep = flow;
                dep.scale(share);
                flow.replace_part(dep, Flux{});
                deposit_flux(link, dep, t, false);
                lt.flows_depositing += nf;
            }
            const std::int32_t r = net_->link_receiver(link);
            if (r >= 0)
            {
                pending_[r] += flow;
                pending_n_[r] += nf;
            }
            else
            {
                f += flow;
                totals_.debris_flow_exported_g += flow.bulk;
                lt.exported_g += flow.bulk;
            }
        }
        else
        {
            // Below the deposition gradient the whole flow stops here, with
            // no scour (PLACEHOLDER rule: a debris flow does not scour the
            // link it stops in).
            deposit_flux(link, flow, t, false);
            lt.flows_depositing += nf;
        }
    }

    FloorRelease out;
    // 4. Flood flush, in years whose flood reaches the flush return period.
    const double y = p_.basin_wide_floods ? basin_y_ : forcing_.variate(year_, link);
    if (reach.params().flood_scour_depth > 0.0 && reach.flood_flushes(y) && reach.floor().stored_g() > 0.0)
    {
        const FloorRelease fl = reach.flood_flush(t);
        const double g = fl.bulk_g();
        totals_.flushed_g += g;
        lt.flushed_g += g;
        ++totals_.n_flush_link_years;
        ++lt.flush_years;
        out += fl;
    }
    // 5-6. Croissant et al. (2017): slot incision, then riser retreat once
    // the slot is at bedrock.
    if (reach.floor().stored_g() > 0.0)
    {
        double inc = 0.0;
        const FloorRelease ev = reach.evolve_year(t, &inc);
        const double g = ev.bulk_g();
        totals_.incised_g += inc;
        totals_.riser_g += g - inc;
        lt.incised_g += inc;
        lt.riser_g += g - inc;
        out += ev;
    }
    // 7. Released material joins the flux, marked as stored.
    if (out.bulk_g() > 0.0)
    {
        add_release(f, out, weight_to_grams_);
        count_release(out);
        record(link, out, t);
    }
}

void EventFillModel::end_year(double t)
{
    if (t < p_.record_from_yr) return;
    const std::int64_t interval = std::llround(p_.inventory_interval_yr);
    if ((std::llround(t - p_.record_from_yr) + 1) % interval != 0) return;
    std::vector<std::pair<double, double>> pieces;
    for (std::int32_t l : net_->links())
    {
        const EventFillFloor& fl = reaches_[l]->floor();
        if (!(fl.stored_g() > 0.0)) continue;
        pieces.clear();
        fl.inventory(t, pieces);
        for (const auto& pc : pieces) inventory_.push_back({l, pc.first, pc.second});
    }
}

double EventFillModel::total_stored_g() const
{
    double s = 0.0;
    for (std::int32_t l : net_->links()) s += reaches_[l]->floor().stored_g() + pending_[l].bulk;
    return s;
}

double EventFillModel::total_atoms(int n) const
{
    double a = 0.0;
    for (std::int32_t l : net_->links())
        a += reaches_[l]->floor().atoms(0, n) / weight_to_grams_ + pending_[l].atoms[n];
    return a;
}

double EventFillModel::total_debt_g() const
{
    double d = 0.0;
    for (std::int32_t l : net_->links()) d += debt_[l];
    return d;
}

double EventFillModel::class_stored_g(int c) const
{
    double m = 0.0;
    for (std::int32_t l : net_->links()) m += reaches_[l]->floor().class_mass_g(c);
    return m;
}

std::vector<double> link_mean_gradient(const StorageNetwork& net,
                                       const std::vector<double>& elevation_m,
                                       const std::vector<double>& flow_length_m)
{
    if (static_cast<std::int64_t>(elevation_m.size()) != net.n_pixels()
        || static_cast<std::int64_t>(flow_length_m.size()) != net.n_pixels())
        throw std::invalid_argument("link_mean_gradient: per-pixel inputs differ in size");
    const std::int32_t max_link = net.links().empty() ? -1 : net.links().back();
    std::vector<double> g(static_cast<std::size_t>(max_link + 1), 0.0);
    for (std::int32_t l : net.links())
    {
        const std::vector<std::int64_t>& px = net.link_pixels(l);
        const std::int64_t last = px.back();
        const std::int64_t r = net.receiver(last);
        double len = 0.0;
        for (std::int64_t k : px)
            if (r >= 0 || k != last) len += flow_length_m[k];
        const std::int64_t end = r >= 0 ? r : last;
        g[l] = len > 0.0 ? (elevation_m[px.front()] - elevation_m[end]) / len : 0.0;
    }
    return g;
}

// ---- Residence statistics ----------------------------------------------------

std::vector<double> residence_tail_grid(double tmin, double tmax, int n)
{
    std::vector<double> g(static_cast<std::size_t>(std::max(n, 0)));
    for (int j = 0; j < n; ++j)
        g[j] = (j == n - 1) ? tmax : tmin * std::pow(tmax / tmin, double(j) / double(n - 1));
    return g;
}

ResidenceStatistics residence_statistics(const std::vector<std::pair<double, double>>& pieces,
                                         double tail_min_yr)
{
    const double nan = std::numeric_limits<double>::quiet_NaN();
    ResidenceStatistics r;
    r.mean_yr = r.sd_yr = r.cv = r.median_yr = r.p90_yr = r.p90_over_median = r.tail_slope = nan;
    r.tail_min_yr = tail_min_yr;
    r.n_pieces = pieces.size();
    std::vector<double> t, w;
    t.reserve(pieces.size()); w.reserve(pieces.size());
    double W = 0.0, Wt = 0.0;
    for (const auto& p : pieces)
    {
        t.push_back(p.second); w.push_back(p.first);
        W += p.first; Wt += p.first * p.second;
    }
    r.mass_g = W;
    if (!(W > 0.0)) return r;
    r.mean_yr = Wt / W;
    double v = 0.0;
    for (std::size_t k = 0; k < t.size(); ++k) v += w[k] * (t[k] - r.mean_yr) * (t[k] - r.mean_yr);
    r.sd_yr = std::sqrt(v / W);
    r.cv = r.sd_yr / r.mean_yr;
    r.median_yr = compute_weighted_quantile(t, w, 0.5);
    r.p90_yr = compute_weighted_quantile(t, w, 0.9);
    r.p90_over_median = r.p90_yr / r.median_yr;

    // Exceedance P(T >= t) on the log grid, from suffix sums in time order.
    double tmax = -std::numeric_limits<double>::infinity();
    for (std::size_t k = 0; k < t.size(); ++k)
        if (w[k] > 0.0) tmax = std::max(tmax, t[k]);
    if (!(tail_min_yr > 0.0) || !(tmax > tail_min_yr)) return r;
    std::vector<std::size_t> order(t.size());
    std::iota(order.begin(), order.end(), std::size_t(0));
    std::stable_sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) { return t[a] > t[b]; });
    const std::vector<double> grid = residence_tail_grid(tail_min_yr, tmax);
    std::vector<double> lx, ly;
    double suffix = 0.0;
    std::size_t k = 0;
    for (auto it = grid.rbegin(); it != grid.rend(); ++it)
    {
        while (k < order.size() && t[order[k]] >= *it) suffix += w[order[k++]];
        if (suffix > 0.0)
        {
            lx.push_back(std::log10(*it));
            ly.push_back(std::log10(suffix / W));
        }
    }
    if (lx.size() >= 2)
    {
        const lsdtt_linear_regression_result reg = compute_linear_regression(lx, ly);
        if (reg.has_finite_slope) r.tail_slope = reg.slope;
    }
    return r;
}

}  // namespace cosmo_storage
}  // namespace lsdtt
