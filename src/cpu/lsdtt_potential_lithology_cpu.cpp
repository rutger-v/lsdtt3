// lsdtt_potential_lithology_cpu.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Rutger Vervoordeldonk
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html
//
// Stratigraphic potential field: see lsdtt_potential_lithology_cpu.hpp.

#include "lsdtt_potential_lithology_cpu.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <limits>
#include <random>
#include <set>
#include <sstream>
#include <stdexcept>

#ifdef _OPENMP
#include <omp.h>
#endif

#include "lsdtt_csv_table.hpp"

namespace lsdtt
{

namespace
{

constexpr double k_pi = 3.14159265358979323846;

double radians(double degrees) { return degrees * k_pi / 180.0; }
double degrees(double radians) { return radians * 180.0 / k_pi; }

std::string fmt(double v)
{
    std::ostringstream s;
    s << v;
    return s.str();
}

void require_finite(double v, const char* step, const char* name)
{
    if (!std::isfinite(v))
        throw std::invalid_argument(std::string(step) + ": " + name +
                                    " must be finite, got " + fmt(v));
}

// Rotation about a horizontal axis s = (sx, sy, 0) through p0 by angle theta
// (right-handed). Applied with sign = +1, or undone with sign = -1.
void rotate_about_horizontal_axis(double sx, double sy, double theta, double sign,
                                  double x0, double y0, double z0,
                                  double& x, double& y, double& z)
{
    const double c = std::cos(theta);
    const double s = sign * std::sin(theta);
    const double vx = x - x0, vy = y - y0, vz = z - z0;
    // s x v, with s_z = 0
    const double cx = sy * vz;
    const double cy = -sx * vz;
    const double cz = sx * vy - sy * vx;
    const double sv = sx * vx + sy * vy;
    x = x0 + vx * c + cx * s + sx * sv * (1.0 - c);
    y = y0 + vy * c + cy * s + sy * sv * (1.0 - c);
    z = z0 + vz * c + cz * s;
}

// The rotation axis and angle of a planar step. A rotation by theta about
// s = (-cos a, sin a, 0) carries the vertical (0, 0, 1) to
// cos(theta) (0, 0, 1) + sin(theta) (sin a, cos a, 0): the normal of a plane
// dipping theta towards azimuth a. Overturned beds use azimuth a + 180 and
// angle 180 - dip, which carries the vertical to minus that normal.
void planar_rotation(const lsdtt_phi_planar& p, double& sx, double& sy, double& theta)
{
    double a = radians(p.dip_direction);
    theta = radians(p.dip);
    if (p.overturned)
    {
        a += k_pi;
        theta = k_pi - theta;
    }
    sx = -std::cos(a);
    sy = std::sin(a);
}

int resolve_threads(int n_threads)
{
#ifdef _OPENMP
    return n_threads > 0 ? n_threads : omp_get_max_threads();
#else
    (void)n_threads;
    return 1;
#endif
}

// Periodic shifts of a grid: (name, shift_x, shift_y) per periodic axis.
struct periodic_shift
{
    std::string name;
    double sx, sy;
};

std::vector<periodic_shift> periodic_shifts(const std::string& bc,
                                            const lsdtt_raster_meta& meta)
{
    auto is_p = [&](std::size_t i) { return bc.size() > i && (bc[i] == 'p' || bc[i] == 'P'); };
    std::vector<periodic_shift> out;
    const double dx = meta.cell_size;
    if (is_p(1) || is_p(3))
        out.push_back({"west-east", meta.n_cols * dx, 0.0});
    if (is_p(0) || is_p(2))
        out.push_back({"north-south", 0.0, meta.n_rows * dx});
    return out;
}

// Why one step on its own does not repeat across a shift; empty if it does.
std::string periodic_hint(const lsdtt_phi_planar& p, const periodic_shift& sh)
{
    const auto n = p.normal();
    const double length = sh.sx + sh.sy;
    const double change = n[0] * sh.sx + n[1] * sh.sy;
    if (std::fabs(change) > 1e-9 * length)
        return "planar beds change phi by " + fmt(change) + " m over the domain; they fit a "
               "periodic axis only if they are flat or strike parallel to it";
    return "";
}

std::string periodic_hint(const lsdtt_phi_folded& f, const periodic_shift& sh)
{
    const double length = sh.sx + sh.sy;
    const double t = radians(f.trend);
    const double across = sh.sx * std::cos(t) - sh.sy * std::sin(t);
    const double along  = sh.sx * std::sin(t) + sh.sy * std::cos(t);
    const double drop = along * std::tan(radians(f.plunge));
    if (std::fabs(drop) > 1e-9 * length)
        return "with plunge " + fmt(f.plunge) + " the horizons drop " + fmt(std::fabs(drop)) +
               " m over the domain; use plunge 0 or a fold axis perpendicular to the periodic axis";
    if (f.amplitude == 0.0) return "";
    const double n_folds = std::fabs(across) / f.wavelength;
    if (std::fabs(n_folds - std::round(n_folds)) > 1e-9 * std::max(1.0, n_folds))
    {
        std::string hint;
        std::set<double> fits;
        for (double k : {std::floor(n_folds), std::ceil(n_folds)})
            if (k >= 1.0) fits.insert(std::fabs(across) / k);
        for (double w : fits) hint += (hint.empty() ? "" : " or ") + fmt(w) + " m";
        return "the domain is " + fmt(n_folds) + " wavelengths across the fold axis, not a "
               "whole number; wavelength must divide " + fmt(std::fabs(across)) + " m" +
               (hint.empty() ? std::string() : ", e.g. " + hint);
    }
    return "";
}

std::string lower(std::string s)
{
    for (char& c : s) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    return s;
}

} // namespace

// =============================================================================
// lsdtt_phi_planar
// =============================================================================
void lsdtt_phi_planar::validate() const
{
    require_finite(dip, "planar", "dip");
    require_finite(dip_direction, "planar", "dip_direction");
    require_finite(x0, "planar", "x0");
    require_finite(y0, "planar", "y0");
    require_finite(z0, "planar", "z0");
    if (dip < 0.0 || dip > 90.0)
        throw std::invalid_argument("planar: dip must be between 0 and 90 degrees, got " +
                                    fmt(dip) + "; use overturned for beds that young downwards");
}

std::array<double, 3> lsdtt_phi_planar::normal() const
{
    const double d = radians(dip), a = radians(dip_direction);
    std::array<double, 3> n{std::sin(d) * std::sin(a), std::sin(d) * std::cos(a), std::cos(d)};
    if (overturned)
        for (double& v : n) v = -v;
    return n;
}

void lsdtt_phi_planar::restore(double& x, double& y, double& z) const
{
    double sx, sy, theta;
    planar_rotation(*this, sx, sy, theta);
    rotate_about_horizontal_axis(sx, sy, theta, -1.0, x0, y0, z0, x, y, z);
}

void lsdtt_phi_planar::deform(double& x, double& y, double& z) const
{
    double sx, sy, theta;
    planar_rotation(*this, sx, sy, theta);
    rotate_about_horizontal_axis(sx, sy, theta, +1.0, x0, y0, z0, x, y, z);
}

// =============================================================================
// lsdtt_phi_folded
//
// With k = 2 pi / wavelength, c = cot(axial_dip), and across/along measured
// from (x0, y0), the fold carries a point of the flat layers (across_f, along,
// z_f) to
//
//     u      = across_f + (z_f - z0 - amplitude) c
//     D      = amplitude cos(k u)
//     across = across_f - D c
//     z      = z_f + D - along tan(plunge)
//
// u is the same before and after (it is constant along the shear direction),
// and from the deformed point it is u = across + (w - amplitude) c with
// w = z - z0 + along tan(plunge). So the fold is undone exactly, with no
// iteration.
// =============================================================================
void lsdtt_phi_folded::validate() const
{
    require_finite(amplitude, "folded", "amplitude");
    require_finite(wavelength, "folded", "wavelength");
    require_finite(trend, "folded", "trend");
    require_finite(plunge, "folded", "plunge");
    require_finite(axial_dip, "folded", "axial_dip");
    require_finite(x0, "folded", "x0");
    require_finite(y0, "folded", "y0");
    require_finite(z0, "folded", "z0");
    if (amplitude < 0.0)
        throw std::invalid_argument("folded: amplitude must be >= 0, got " + fmt(amplitude) +
                                    "; move the crest with x0, y0 to get a syncline instead");
    if (wavelength <= 0.0)
        throw std::invalid_argument("folded: wavelength must be > 0, got " + fmt(wavelength));
    if (!(plunge > -90.0 && plunge < 90.0))
        throw std::invalid_argument("folded: plunge must be between -90 and 90 degrees "
                                    "(exclusive), got " + fmt(plunge));
    if (!(axial_dip > 0.0 && axial_dip <= 90.0))
        throw std::invalid_argument("folded: axial_dip must be in (0, 90] degrees, got " +
                                    fmt(axial_dip) + "; to make the axial surface dip the "
                                    "other way, add 180 to trend (and flip the sign of plunge)");
}

std::pair<double, double> lsdtt_phi_folded::limb_dips() const
{
    const double a = 2.0 * k_pi * amplitude / wavelength;
    const double c = upright() ? 0.0 : 1.0 / std::tan(radians(axial_dip));
    return {degrees(std::atan2(a, 1.0 + a * c)), degrees(std::atan2(a, 1.0 - a * c))};
}

void lsdtt_phi_folded::axis_coordinates(double x, double y, double& across, double& along) const
{
    const double t = radians(trend);
    const double dx = x - x0, dy = y - y0;
    across = dx * std::cos(t) - dy * std::sin(t);
    along  = dx * std::sin(t) + dy * std::cos(t);
}

void lsdtt_phi_folded::restore(double& x, double& y, double& z) const
{
    const double t = radians(trend);
    const double k = 2.0 * k_pi / wavelength;
    const double c = upright() ? 0.0 : 1.0 / std::tan(radians(axial_dip));
    double across, along;
    axis_coordinates(x, y, across, along);
    const double drop = along * std::tan(radians(plunge));
    const double w = z - z0 + drop;
    const double u = across + (w - amplitude) * c;
    const double D = amplitude * std::cos(k * u);
    z = z + drop - D;
    if (c != 0.0)
    {
        const double shift = D * c;     // across_f = across + shift
        x += shift * std::cos(t);
        y -= shift * std::sin(t);
    }
}

void lsdtt_phi_folded::deform(double& x, double& y, double& z) const
{
    const double t = radians(trend);
    const double k = 2.0 * k_pi / wavelength;
    const double c = upright() ? 0.0 : 1.0 / std::tan(radians(axial_dip));
    double across, along;
    axis_coordinates(x, y, across, along);
    const double u = across + (z - z0 - amplitude) * c;
    const double D = amplitude * std::cos(k * u);
    z = z + D - along * std::tan(radians(plunge));
    if (c != 0.0)
    {
        const double shift = D * c;     // across = across_f - shift
        x -= shift * std::cos(t);
        y += shift * std::sin(t);
    }
}

// =============================================================================
// Shared helpers
// =============================================================================
std::string describe_phi_step(const lsdtt_phi_step& step)
{
    std::ostringstream s;
    if (const auto* p = std::get_if<lsdtt_phi_planar>(&step))
    {
        s << "planar: dip " << p->dip << " towards " << p->dip_direction
          << (p->overturned ? " (overturned)" : "") << ", axis through (" << p->x0 << ", "
          << p->y0 << ", " << p->z0 << ")";
    }
    else
    {
        const auto& f = std::get<lsdtt_phi_folded>(step);
        const auto limbs = f.limb_dips();
        s << "folded: amplitude " << f.amplitude << " m, wavelength " << f.wavelength
          << " m, trend " << f.trend << ", plunge " << f.plunge << ", axial_dip "
          << f.axial_dip << ", crest through (" << f.x0 << ", " << f.y0 << "), z0 " << f.z0
          << "; limb dips " << limbs.first << " / "
          << (limbs.second > 90.0 ? 180.0 - limbs.second : limbs.second)
          << (limbs.second > 90.0 ? " (forelimb overturned)" : "");
    }
    return s.str();
}

double lsdtt_cell_centre_x(const lsdtt_raster_meta& meta, int c)
{
    return meta.x_min + (static_cast<double>(c) + 0.5) * meta.cell_size;
}

double lsdtt_cell_centre_y(const lsdtt_raster_meta& meta, int r)
{
    return meta.y_min + (static_cast<double>(meta.n_rows - r) - 0.5) * meta.cell_size;
}

// =============================================================================
// lsdtt_potential_field
// =============================================================================
lsdtt_potential_field::lsdtt_potential_field(std::vector<lsdtt_phi_step> steps)
{
    for (const auto& step : steps) add_step(step);
}

void lsdtt_potential_field::add_step(const lsdtt_phi_step& step)
{
    try
    {
        std::visit([](const auto& s) { s.validate(); }, step);
    }
    catch (const std::invalid_argument& e)
    {
        throw std::invalid_argument("step " + std::to_string(steps_.size() + 1) + ": " +
                                    e.what());
    }
    steps_.push_back(step);
}

void lsdtt_potential_field::restore(double& x, double& y, double& z) const
{
    for (auto it = steps_.rbegin(); it != steps_.rend(); ++it)
        std::visit([&](const auto& s) { s.restore(x, y, z); }, *it);
}

void lsdtt_potential_field::deform(double& x, double& y, double& z) const
{
    for (const auto& step : steps_)
        std::visit([&](const auto& s) { s.deform(x, y, z); }, step);
}

double lsdtt_potential_field::evaluate(double x, double y, double z) const
{
    restore(x, y, z);
    return z;
}

std::vector<double> lsdtt_potential_field::evaluate_on_grid(
    const lsdtt_raster_meta&         meta,
    const std::vector<double>&       z,
    const std::vector<std::uint8_t>& mask,
    int                              n_threads) const
{
    const long long n_rows = meta.n_rows, n_cols = meta.n_cols;
    const std::size_t n = static_cast<std::size_t>(n_rows * n_cols);
    if (z.size() != n)
        throw std::invalid_argument("evaluate_on_grid: " + std::to_string(z.size()) +
                                    " elevations for a grid of " + std::to_string(n) + " cells");
    if (!mask.empty() && mask.size() != n)
        throw std::invalid_argument("evaluate_on_grid: mask has " + std::to_string(mask.size()) +
                                    " cells for a grid of " + std::to_string(n));

    std::vector<double> phi(n, std::numeric_limits<double>::quiet_NaN());
    const int threads = resolve_threads(n_threads);
    (void)threads;
#pragma omp parallel for schedule(static) num_threads(threads)
    for (long long r = 0; r < n_rows; ++r)
    {
        const double y = lsdtt_cell_centre_y(meta, static_cast<int>(r));
        for (long long c = 0; c < n_cols; ++c)
        {
            const std::size_t i = static_cast<std::size_t>(r * n_cols + c);
            if (!mask.empty() && mask[i] == 0) continue;
            phi[i] = evaluate(lsdtt_cell_centre_x(meta, static_cast<int>(c)), y, z[i]);
        }
    }
    return phi;
}

void lsdtt_potential_field::check_periodic(const std::string&       boundary_conditions,
                                           const lsdtt_raster_meta& meta,
                                           double                   z_low,
                                           double                   z_high) const
{
    const auto shifts = periodic_shifts(boundary_conditions, meta);
    if (shifts.empty() || steps_.empty()) return;
    if (!(z_high >= z_low)) std::swap(z_low, z_high);

    const double width  = meta.n_cols * meta.cell_size;
    const double height = meta.n_rows * meta.cell_size;
    std::mt19937_64 rng(0);
    std::uniform_real_distribution<double> ux(meta.x_min, meta.x_min + width);
    std::uniform_real_distribution<double> uy(meta.y_min, meta.y_min + height);
    std::uniform_real_distribution<double> uz(z_low, z_high);
    constexpr int n_samples = 256;

    for (const auto& sh : shifts)
    {
        double worst = 0.0, scale = std::max(1.0, sh.sx + sh.sy);
        std::mt19937_64 local = rng;
        for (int k = 0; k < n_samples; ++k)
        {
            const double x = ux(local), y = uy(local), z = uz(local);
            const double here = evaluate(x, y, z);
            const double there = evaluate(x + sh.sx, y + sh.sy, z);
            const double err = std::fabs(there - here);
            if (!(err <= worst)) worst = err;          // also catches NaN
            scale = std::max(scale, std::fabs(here));
        }
        if (!(worst <= 1e-7 * scale))
        {
            std::ostringstream msg;
            msg << "phi is not periodic across the " << sh.name
                << " boundaries: moving one domain length (" << (sh.sx + sh.sy)
                << " m) changes phi by up to " << worst << " m.";
            for (std::size_t s = 0; s < steps_.size(); ++s)
            {
                const std::string hint =
                    std::visit([&](const auto& st) { return periodic_hint(st, sh); }, steps_[s]);
                if (!hint.empty()) msg << " Step " << (s + 1) << ": " << hint << ".";
            }
            throw std::invalid_argument(msg.str());
        }
    }
}

// =============================================================================
// Structure CSV
// =============================================================================
lsdtt_potential_field load_potential_field_csv(const std::string& path,
                                               double x_offset, double y_offset)
{
    const lsdtt_csv_table table = load_csv_table(path);

    static const std::set<std::string> known = {
        "step", "type", "name", "dip", "dip_direction", "overturned", "amplitude",
        "wavelength", "trend", "plunge", "axial_dip", "x0", "y0", "z0"};
    static const std::set<std::string> planar_only = {"dip", "dip_direction", "overturned"};
    static const std::set<std::string> folded_only = {"amplitude", "wavelength", "trend",
                                                      "plunge", "axial_dip"};
    for (const auto& h : table.headers)
    {
        if (h.empty()) continue;     // a trailing comma on the header line
        if (!known.count(h))
            throw std::runtime_error(path + ": unknown column '" + h + "'. Columns are: step, "
                                     "type, name, dip, dip_direction, overturned, amplitude, "
                                     "wavelength, trend, plunge, axial_dip, x0, y0, z0.");
    }
    if (!csv_has_column(table, "type"))
        throw std::runtime_error(path + ": the column 'type' (planar or folded) is required.");

    lsdtt_potential_field field;
    long long previous_step = std::numeric_limits<long long>::min();
    for (std::size_t r = 0; r < table.rows.size(); ++r)
    {
        const auto& row = table.rows[r];
        const int row_no = static_cast<int>(r + 1);
        const std::string where = path + ": data row " + std::to_string(row_no);
        const std::string type = lower(csv_row_string(row, "type"));

        if (csv_has_column(table, "step"))
        {
            const std::string text = csv_row_string(row, "step");
            if (text.empty()) throw std::runtime_error(where + ": step is blank.");
            const long long step = csv_parse_int_field(text, path, row_no + 1);
            if (step <= previous_step)
                throw std::runtime_error(where + ": step " + text + " does not follow step " +
                                         std::to_string(previous_step) +
                                         "; list the steps oldest first.");
            previous_step = step;
        }

        const std::set<std::string>* forbidden = nullptr;
        if (type == "planar") forbidden = &folded_only;
        else if (type == "folded") forbidden = &planar_only;
        else
            throw std::runtime_error(where + ": type must be planar or folded, got '" +
                                     csv_row_string(row, "type") + "'.");
        for (const auto& key : *forbidden)
            if (!csv_row_string(row, key).empty())
                throw std::runtime_error(where + ": " + key + " does not apply to a " + type +
                                         " step; leave it blank.");

        auto opt = [&](const char* key, double fallback)
        { return csv_row_double_optional(row, key, fallback, path, row_no); };
        auto req = [&](const char* key)
        { return csv_row_double_required(row, key, path, row_no); };

        try
        {
            if (type == "planar")
            {
                lsdtt_phi_planar p;
                p.dip = req("dip");
                p.dip_direction = opt("dip_direction", 0.0);
                const std::string ov = lower(csv_row_string(row, "overturned", "false"));
                if (ov == "true" || ov == "yes" || ov == "1") p.overturned = true;
                else if (ov == "false" || ov == "no" || ov == "0") p.overturned = false;
                else
                    throw std::runtime_error("overturned must be true or false, got '" +
                                             csv_row_string(row, "overturned") + "'");
                p.x0 = opt("x0", 0.0) + x_offset;
                p.y0 = opt("y0", 0.0) + y_offset;
                p.z0 = opt("z0", 0.0);
                field.add_step(p);
            }
            else
            {
                lsdtt_phi_folded f;
                f.amplitude  = req("amplitude");
                f.wavelength = req("wavelength");
                f.trend      = opt("trend", 0.0);
                f.plunge     = opt("plunge", 0.0);
                f.axial_dip  = opt("axial_dip", 90.0);
                f.x0 = opt("x0", 0.0) + x_offset;
                f.y0 = opt("y0", 0.0) + y_offset;
                f.z0 = opt("z0", 0.0);
                field.add_step(f);
            }
        }
        catch (const std::invalid_argument& e)
        {
            throw std::runtime_error(where + ": " + e.what());
        }
        catch (const std::runtime_error& e)
        {
            const std::string what = e.what();
            if (what.rfind(path, 0) == 0) throw;      // already names the file
            throw std::runtime_error(where + ": " + what);
        }
    }
    return field;
}

} // namespace lsdtt
