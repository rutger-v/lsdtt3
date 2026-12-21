// lsdtt_cosmo_storage_stratigraphy_cpu.hpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html
//
// -----------------------------------------------------------------------------
// Atom-carrying stratigraphic stack for the cosmogenic storage tracer.
//
// A stack is a pile of deposits on one store (a link's valley floor). Deposits
// are laid on top and removed from the top (most recent first). A removal
// takes a thickness, which may cut part way into one deposit or take several.
//
// EXACT REPRESENTATION. Inside one deposit, at mass depth zeta below the
// deposit's own top, the concentration of each nuclide in each grain-size
// class is
//
//     N(zeta) = a + sum_i b_i * exp(-zeta / Gamma_i),   i = 0..3 pathways
//
// a is the uniform inherited part (sand arrives well mixed); b_i is what the
// deposit has produced through pathway i. This form is closed under:
//   * time at fixed overburden D:  a <- a e^{-lambda dt},
//       b_i <- b_i e^{-lambda dt} + P_i e^{-D/Gamma_i} (1 - e^{-lambda dt})/lambda;
//   * new deposits on top (only D changes);
//   * removal of a thickness r from the deposit's top: b_i <- b_i e^{-r/Gamma_i},
//     and the removed slab carries a + sum_i b_i Gamma_i (1 - e^{-r/Gamma_i}) / r.
// So burial, exposure, partial removal and release conserve atoms exactly and
// agree with the particle closed forms (the Stage 0 functions) to rounding.
//
// The stack only changes at events, so it is updated lazily: advance_to(t)
// applies the closed form for the elapsed time. Stepping it every year gives
// the same answer (unit_cosmo_storage_stratigraphy checks this).
//
// Units: mass depth and thickness g cm^-2; time yr; concentration atoms g^-1.
// -----------------------------------------------------------------------------

#ifndef LSDTT_COSMO_STORAGE_STRATIGRAPHY_CPU_HPP
#define LSDTT_COSMO_STORAGE_STRATIGRAPHY_CPU_HPP

#include <array>
#include <vector>

#include "lsdtt_cosmo_storage_detectability_cpu.hpp"

namespace lsdtt
{
namespace cosmo_storage
{

constexpr int kNuclides = 3;   // Be10, Al26, C14 (the Nuclide enum order)

// Concentration profile of one nuclide inside one deposit.
struct NuclideProfile
{
    double a = 0.0;
    std::array<double, 4> b{{0.0, 0.0, 0.0, 0.0}};
};

// One grain-size class inside one deposit. Every class in a deposit shares the
// deposit's thickness; mass_fraction is its share of the deposit's mass.
struct ClassComponent
{
    double mass_fraction = 0.0;
    std::array<NuclideProfile, kNuclides> nuclide;
};

struct Deposit
{
    double thickness = 0.0;      // g cm^-2
    double t_deposited = 0.0;    // yr
    std::vector<ClassComponent> classes;
};

// Material leaving the stack in one removal, per unit area of valley floor.
struct Released
{
    std::vector<double> mass;                              // per class, g cm^-2
    std::vector<std::array<double, kNuclides>> atoms;      // per class, atoms cm^-2
    // Residence: (mass g cm^-2, time stored yr) for every piece removed.
    std::vector<std::pair<double, double>> residence;
    double thickness = 0.0;                                // actually removed

    // Concentration of class c, nuclide n (atoms g^-1); NaN if no mass.
    double concentration(int c, int n) const;
};

class StratigraphicStack
{
public:
    // production[n]: surface production of nuclide n at the store site, per
    // pathway (shielding of the store included). n_classes >= 1.
    StratigraphicStack(const std::array<PathwayProduction, kNuclides>& production,
                       int n_classes, double t_start = 0.0);

    // Exact update of every deposit from the current time to t (t >= now).
    void advance_to(double t);

    // Lay a deposit on top at time t (advances first). class_mass_fractions
    // must sum to 1; class_conc[c][n] is the uniform inherited concentration.
    void deposit(double t, double thickness,
                 const std::vector<double>& class_mass_fractions,
                 const std::vector<std::array<double, kNuclides>>& class_conc);

    // Remove up to `thickness` from the top at time t (advances first).
    // Returns what was removed; removes less if the stack is thinner.
    Released remove_top(double t, double thickness);

    // Advances to t, then returns everything remove_top(t, total_thickness())
    // would return (same loop, same arithmetic, so bitwise the same), without
    // removing anything: the depth-integrated content of the whole column.
    Released column(double t);

    double total_thickness() const;
    double now() const { return t_now_; }
    int n_classes() const { return n_classes_; }
    const std::vector<Deposit>& deposits() const { return deposits_; }  // bottom -> top

    // Total atoms of class c, nuclide n per unit area (atoms cm^-2).
    double atoms(int c, int n) const;

    // Concentration at mass depth z below the stack surface, class c,
    // nuclide n (atoms g^-1). NaN below the stack.
    double concentration_at_depth(double z, int c, int n) const;

private:
    std::array<PathwayProduction, kNuclides> prod_;
    int n_classes_;
    double t_now_;
    std::vector<Deposit> deposits_;
};

// Atoms per unit area held in [0, h] of a profile (atoms cm^-2).
double profile_atoms(const NuclideProfile& p, const PathwayProduction& prod, double h);

// True if the two stacks have the same now(), the same number of classes and
// the same deposits with every field bitwise equal. Production is not
// compared: it is meant for stacks of one store, which share it.
bool same_column(const StratigraphicStack& a, const StratigraphicStack& b);

}  // namespace cosmo_storage
}  // namespace lsdtt

#endif  // LSDTT_COSMO_STORAGE_STRATIGRAPHY_CPU_HPP
