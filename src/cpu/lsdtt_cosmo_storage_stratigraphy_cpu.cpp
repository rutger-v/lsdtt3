// lsdtt_cosmo_storage_stratigraphy_cpu.cpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html
//
// See the header for the exact representation and its update rules.

#include "lsdtt_cosmo_storage_stratigraphy_cpu.hpp"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <limits>
#include <stdexcept>

namespace lsdtt
{
namespace cosmo_storage
{

namespace
{

// Gamma * (1 - e^{-h/Gamma}), stable for small h.
double slab_integral(double h, double Gamma)
{
    return -Gamma * std::expm1(-h / Gamma);
}

// (1 - e^{-lambda dt}) / lambda, stable for small lambda dt.
double decay_integral(double lambda, double dt)
{
    return lambda > 0.0 ? -std::expm1(-lambda * dt) / lambda : dt;
}

}  // namespace

double profile_atoms(const NuclideProfile& p, const PathwayProduction& prod, double h)
{
    double s = p.a * h;
    for (int i = 0; i < 4; ++i)
        s += p.b[i] * slab_integral(h, prod.Gamma[i]);
    return s;
}

namespace
{

bool same_bits(double a, double b) { return std::memcmp(&a, &b, sizeof(double)) == 0; }

}  // namespace

bool same_column(const StratigraphicStack& a, const StratigraphicStack& b)
{
    if (!same_bits(a.now(), b.now()) || a.n_classes() != b.n_classes()
        || a.deposits().size() != b.deposits().size())
        return false;
    for (std::size_t k = 0; k < a.deposits().size(); ++k)
    {
        const Deposit& da = a.deposits()[k];
        const Deposit& db = b.deposits()[k];
        if (!same_bits(da.thickness, db.thickness) || !same_bits(da.t_deposited, db.t_deposited)
            || da.classes.size() != db.classes.size())
            return false;
        for (std::size_t c = 0; c < da.classes.size(); ++c)
        {
            const ClassComponent& ca = da.classes[c];
            const ClassComponent& cb = db.classes[c];
            if (!same_bits(ca.mass_fraction, cb.mass_fraction)) return false;
            for (int n = 0; n < kNuclides; ++n)
            {
                if (!same_bits(ca.nuclide[n].a, cb.nuclide[n].a)) return false;
                for (int i = 0; i < 4; ++i)
                    if (!same_bits(ca.nuclide[n].b[i], cb.nuclide[n].b[i])) return false;
            }
        }
    }
    return true;
}

double Released::concentration(int c, int n) const
{
    if (!(mass[c] > 0.0)) return std::numeric_limits<double>::quiet_NaN();
    return atoms[c][n] / mass[c];
}

StratigraphicStack::StratigraphicStack(const std::array<PathwayProduction, kNuclides>& production,
                                       int n_classes, double t_start)
    : prod_(production), n_classes_(n_classes), t_now_(t_start)
{
    if (n_classes < 1) throw std::invalid_argument("StratigraphicStack: n_classes < 1");
}

void StratigraphicStack::advance_to(double t)
{
    if (t < t_now_)
        throw std::invalid_argument("StratigraphicStack::advance_to: time runs backwards");
    const double dt = t - t_now_;
    if (dt == 0.0) return;
    double overburden = 0.0;   // walk top -> bottom
    for (auto it = deposits_.rbegin(); it != deposits_.rend(); ++it)
    {
        for (auto& cls : it->classes)
            for (int n = 0; n < kNuclides; ++n)
            {
                const PathwayProduction& p = prod_[n];
                const double decay = std::exp(-p.lambda * dt);
                const double grow = decay_integral(p.lambda, dt);
                NuclideProfile& prof = cls.nuclide[n];
                prof.a *= decay;
                for (int i = 0; i < 4; ++i)
                    prof.b[i] = prof.b[i] * decay
                              + p.P[i] * std::exp(-overburden / p.Gamma[i]) * grow;
            }
        overburden += it->thickness;
    }
    t_now_ = t;
}

void StratigraphicStack::deposit(double t, double thickness,
                                 const std::vector<double>& fractions,
                                 const std::vector<std::array<double, kNuclides>>& conc)
{
    if (!(thickness >= 0.0)) throw std::invalid_argument("deposit: negative thickness");
    if ((int)fractions.size() != n_classes_ || (int)conc.size() != n_classes_)
        throw std::invalid_argument("deposit: one fraction and one concentration per class");
    double sum = 0.0;
    for (double f : fractions)
    {
        if (f < 0.0) throw std::invalid_argument("deposit: negative class fraction");
        sum += f;
    }
    if (std::fabs(sum - 1.0) > 1e-9)
        throw std::invalid_argument("deposit: class fractions must sum to 1");
    advance_to(t);
    if (thickness == 0.0) return;
    Deposit d;
    d.thickness = thickness;
    d.t_deposited = t;
    d.classes.resize(n_classes_);
    for (int c = 0; c < n_classes_; ++c)
    {
        d.classes[c].mass_fraction = fractions[c];
        for (int n = 0; n < kNuclides; ++n) d.classes[c].nuclide[n].a = conc[c][n];
    }
    deposits_.push_back(std::move(d));
}

Released StratigraphicStack::remove_top(double t, double thickness)
{
    if (!(thickness >= 0.0)) throw std::invalid_argument("remove_top: negative thickness");
    advance_to(t);
    Released out;
    out.mass.assign(n_classes_, 0.0);
    out.atoms.assign(n_classes_, {0.0, 0.0, 0.0});
    double left = thickness;
    while (left > 0.0 && !deposits_.empty())
    {
        Deposit& top = deposits_.back();
        const double r = std::min(left, top.thickness);
        for (int c = 0; c < n_classes_; ++c)
        {
            ClassComponent& cls = top.classes[c];
            out.mass[c] += cls.mass_fraction * r;
            for (int n = 0; n < kNuclides; ++n)
            {
                NuclideProfile& prof = cls.nuclide[n];
                out.atoms[c][n] += cls.mass_fraction * profile_atoms(prof, prod_[n], r);
                for (int i = 0; i < 4; ++i)
                    prof.b[i] *= std::exp(-r / prod_[n].Gamma[i]);
            }
        }
        out.residence.emplace_back(r, t - top.t_deposited);
        out.thickness += r;
        left -= r;
        top.thickness -= r;
        if (top.thickness <= 0.0) deposits_.pop_back();   // r took the whole deposit
    }
    return out;
}

Released StratigraphicStack::column(double t)
{
    advance_to(t);
    Released out;
    out.mass.assign(n_classes_, 0.0);
    out.atoms.assign(n_classes_, {0.0, 0.0, 0.0});
    // remove_top's loop with thickness = total_thickness(), reading the
    // deposits top -> bottom instead of popping them. remove_top's in-place
    // attenuation of b only affects the deposit just taken, never read again.
    double left = total_thickness();
    for (auto it = deposits_.rbegin(); left > 0.0 && it != deposits_.rend(); ++it)
    {
        const Deposit& top = *it;
        const double r = std::min(left, top.thickness);
        for (int c = 0; c < n_classes_; ++c)
        {
            const ClassComponent& cls = top.classes[c];
            out.mass[c] += cls.mass_fraction * r;
            for (int n = 0; n < kNuclides; ++n)
                out.atoms[c][n] += cls.mass_fraction * profile_atoms(cls.nuclide[n], prod_[n], r);
        }
        out.residence.emplace_back(r, t - top.t_deposited);
        out.thickness += r;
        left -= r;
        if (top.thickness - r > 0.0) break;   // remove_top stops inside this deposit
    }
    return out;
}

double StratigraphicStack::total_thickness() const
{
    double s = 0.0;
    for (const auto& d : deposits_) s += d.thickness;
    return s;
}

double StratigraphicStack::atoms(int c, int n) const
{
    double s = 0.0;
    for (const auto& d : deposits_)
        s += d.classes[c].mass_fraction * profile_atoms(d.classes[c].nuclide[n], prod_[n], d.thickness);
    return s;
}

double StratigraphicStack::concentration_at_depth(double z, int c, int n) const
{
    double top = 0.0;
    for (auto it = deposits_.rbegin(); it != deposits_.rend(); ++it)
    {
        if (z <= top + it->thickness)
        {
            const double zeta = z - top;
            const NuclideProfile& p = it->classes[c].nuclide[n];
            double v = p.a;
            for (int i = 0; i < 4; ++i) v += p.b[i] * std::exp(-zeta / prod_[n].Gamma[i]);
            return v;
        }
        top += it->thickness;
    }
    return std::numeric_limits<double>::quiet_NaN();
}

}  // namespace cosmo_storage
}  // namespace lsdtt
