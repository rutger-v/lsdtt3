// perron_qimp_fast.hpp
//
// Part of lsdtt3 -- https://github.com/LSDtopotools/lsdtt3
//
// Copyright (C) 2026 Simon M. Mudd
// SPDX-License-Identifier: AGPL-3.0-or-later
// Released under the GNU Affero General Public Licence v3 or later (AGPL-3.0-or-later)
// See LICENSE file or https://www.gnu.org/licenses/agpl-3.0.html

// =============================================================================
// Q-imp (Perron 2011) written for speed, as the opponent in the hillslope
// benchmark. Same equations as src/cpu/lsdtt_perron_qimp_cpu (the benchmark checks
// that one step agrees), but:
//
//   - only the evolving cells are unknowns;
//   - the sparsity pattern, and where each entry goes in it, are found once;
//   - the matrix rows are computed inline, and in parallel;
//   - the linear solver can be chosen: direct (SparseLU, with its symbolic analysis
//     kept between steps), or BiCGSTAB with a Jacobi or an incomplete-LU
//     preconditioner. Which is fastest depends on the timestep. BiCGSTAB is written
//     out here so that it behaves the same with every version of Eigen.
// =============================================================================

#ifndef LSDTT_TESTS_PERRON_QIMP_FAST_HPP
#define LSDTT_TESTS_PERRON_QIMP_FAST_HPP

#include <Eigen/IterativeLinearSolvers>
#include <Eigen/Sparse>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <iomanip>
#include <sstream>
#include <string>
#include <vector>

namespace perron
{

enum class qimp_solver { direct, jacobi, ilut };

class qimp_fast
{
public:
    // fixed: non-zero for a cell that does not evolve. Every neighbour of an evolving
    // cell must exist; rows wrap when periodic_rows is set.
    qimp_fast(int nr, int nc, double h, double K, double Sc,
              const std::vector<std::uint8_t>& fixed, bool periodic_rows, int n_threads)
        : nr_(nr), nc_(nc), h_(h), K_(K), Sc_(Sc), periodic_(periodic_rows), threads_(n_threads)
    {
        id_.assign(fixed.size(), -1);
        for (std::size_t i = 0; i < fixed.size(); ++i)
            if (!fixed[i]) { id_[i] = static_cast<int>(cell_.size()); cell_.push_back(static_cast<int>(i)); }
        n_ = static_cast<int>(cell_.size());
        nb_.resize(9 * static_cast<std::size_t>(n_));
        std::vector<Eigen::Triplet<double>> t;
        t.reserve(nb_.size());
        for (int k = 0; k < n_; ++k)
            for (int q = 0; q < 9; ++q)
            {
                const int j = neighbour(cell_[static_cast<std::size_t>(k)], q);
                nb_[9 * static_cast<std::size_t>(k) + q] = j;
                if (id_[static_cast<std::size_t>(j)] >= 0) t.emplace_back(k, id_[static_cast<std::size_t>(j)], 1.0);
            }
        A_.resize(n_, n_);
        A_.setFromTriplets(t.begin(), t.end());
        A_.makeCompressed();
        at_.assign(nb_.size(), -1);
        for (int k = 0; k < n_; ++k)
            for (int q = 0; q < 9; ++q)
            {
                const int j = id_[static_cast<std::size_t>(nb_[9 * static_cast<std::size_t>(k) + q])];
                if (j < 0) continue;
                const int* const b = A_.innerIndexPtr() + A_.outerIndexPtr()[k];
                const int* const e = A_.innerIndexPtr() + A_.outerIndexPtr()[k + 1];
                at_[9 * static_cast<std::size_t>(k) + q] =
                    static_cast<int>(std::lower_bound(b, e, j) - A_.innerIndexPtr());
            }
        b_.resize(n_);
    }

    int unknowns() const { return n_; }
    long long linear_iterations() const { return iterations_; }
    long long direct_fallbacks() const { return fallbacks_; }
    // Why the last step failed; empty after a successful one.
    const std::string& failure() const { return failure_; }

    // One step with the iterative solver, falling back to the direct one if the
    // iterative solve fails. For the converged reference only: timing it means nothing.
    bool step_reference(std::vector<double>& z, double U, double dt, double tol)
    {
        const std::vector<double> z0 = z;
        if (step(z, U, dt, qimp_solver::jacobi, tol)) return true;
        if (failure_.rfind("a slope", 0) == 0) return false;
        z = z0;
        ++fallbacks_;
        return step(z, U, dt, qimp_solver::direct, 0.0);
    }

    // One step. False if a slope is at or beyond Sc, or the linear solve fails.
    bool step(std::vector<double>& z, double U, double dt, qimp_solver solver, double tol,
              const std::vector<double>* fixed_new = nullptr)
    {
        const double c = 1.0 / (Sc_ * Sc_), i2 = 0.5 / h_, ih2 = 1.0 / (h_ * h_), i4 = 0.25 * ih2, K = K_;
        double* const v = A_.valuePtr();
        bool ok = true;
#ifdef _OPENMP
        #pragma omp parallel for schedule(static) num_threads(threads_) reduction(&&:ok)
#endif
        for (int k = 0; k < n_; ++k)
        {
            const int i = cell_[static_cast<std::size_t>(k)];
            const int* const nb = &nb_[9 * static_cast<std::size_t>(k)];
            double e[9];
            if (periodic_) for (int q = 0; q < 9; ++q) e[q] = z[static_cast<std::size_t>(nb[q])];
            else
            {
                const double* const p = &z[static_cast<std::size_t>(i)];
                e[0] = p[0]; e[1] = p[-1]; e[2] = p[1]; e[3] = p[-nc_]; e[4] = p[nc_];
                e[5] = p[-nc_ - 1]; e[6] = p[-nc_ + 1]; e[7] = p[nc_ - 1]; e[8] = p[nc_ + 1];
            }
            const double p = (e[2] - e[1]) * i2, q = (e[4] - e[3]) * i2;
            const double r = (e[2] - 2.0 * e[0] + e[1]) * ih2, s = (e[4] - 2.0 * e[0] + e[3]) * ih2;
            const double t = (e[8] - e[7] - e[6] + e[5]) * i4;
            const double den = 1.0 - c * (p * p + q * q);
            if (!(den > 0.0)) { ok = false; continue; }   // a slope at or beyond Sc
            const double H = 1.0 / den, H2 = H * H, L = r + s;
            const double M = p * p * r + q * q * s + 2.0 * p * q * t;
            const double P = K * (2.0 * c * p * L * H2 + 4.0 * c * (p * r + q * t) * H2 + 8.0 * c * c * p * M * H2 * H);
            const double Q = K * (2.0 * c * q * L * H2 + 4.0 * c * (q * s + p * t) * H2 + 8.0 * c * c * q * M * H2 * H);
            const double R = K * (H + 2.0 * c * p * p * H2), S = K * (H + 2.0 * c * q * q * H2);
            const double T = 4.0 * K * c * p * q * H2;
            const double J[9] = {-2.0 * (R + S) * ih2, -P * i2 + R * ih2, P * i2 + R * ih2,
                                 -Q * i2 + S * ih2, Q * i2 + S * ih2, T * i4, -T * i4, -T * i4, T * i4};
            b_[k] = dt * (U + K * (L * H + 2.0 * c * M * H2));
            const int* const at = &at_[9 * static_cast<std::size_t>(k)];
            for (int a = A_.outerIndexPtr()[k]; a < A_.outerIndexPtr()[k + 1]; ++a) v[a] = 0.0;
            for (int m = 0; m < 9; ++m)
            {
                if (at[m] >= 0) v[at[m]] += (m == 0 ? 1.0 : 0.0) - dt * J[m];
                else if (fixed_new)
                    b_[k] += dt * J[m] * ((*fixed_new)[static_cast<std::size_t>(nb[m])] - z[static_cast<std::size_t>(nb[m])]);
            }
        }
        failure_.clear();
        if (!ok) { failure_ = "a slope is at or beyond Sc"; return false; }

        // Iterative solves use the BiCGSTAB below, not Eigen's: Eigen's reports a
        // breakdown after one iteration on some machines and versions, which made
        // results depend on where the benchmark ran.
        Eigen::VectorXd y;
        if (solver == qimp_solver::direct)
        {
            const Eigen::SparseMatrix<double> C = A_;
            if (!analysed_) { lu_.analyzePattern(C); analysed_ = true; }
            lu_.factorize(C);
            if (lu_.info() != Eigen::Success) { failure_ = "sparse LU factorisation failed"; return false; }
            y = lu_.solve(b_);
        }
        else if (solver == qimp_solver::jacobi)
        {
            jacobi_.resize(n_);
            for (int k = 0; k < n_; ++k) jacobi_[k] = 1.0 / A_.coeff(k, k);
            if (!bicgstab([&](const Eigen::VectorXd& r, Eigen::VectorXd& out) { out = jacobi_.cwiseProduct(r); },
                          tol, "BiCGSTAB (Jacobi)", y)) return false;
        }
        else
        {
            Eigen::IncompleteLUT<double> ilu;
            ilu.setDroptol(1e-3);
            ilu.setFillfactor(5);
            ilu.compute(A_);
            if (ilu.info() != Eigen::Success) { failure_ = "incomplete LU failed"; return false; }
            if (!bicgstab([&](const Eigen::VectorXd& r, Eigen::VectorXd& out) { out = ilu.solve(r); },
                          tol, "BiCGSTAB (ILUT)", y)) return false;
        }
        if (!y.allFinite()) { failure_ = "the solution is not finite"; return false; }
        if (fixed_new)
            for (std::size_t i = 0; i < z.size(); ++i) if (id_[i] < 0) z[i] = (*fixed_new)[i];
        for (int k = 0; k < n_; ++k) z[static_cast<std::size_t>(cell_[static_cast<std::size_t>(k)])] += y[k];
        return true;
    }

private:
    // Right-preconditioned BiCGSTAB (van der Vorst 1992) for A_ y = b_, from y = 0. Stops
    // when the TRUE relative residual |b - A y| / |b| is at most tol. On a breakdown
    // (rho or omega vanishing) it restarts from the current iterate, which Eigen's
    // does not always do.
    template <class Precondition>
    bool bicgstab(Precondition&& M, double tol, const char* name, Eigen::VectorXd& y)
    {
        const double bn = b_.norm();
        y = Eigen::VectorXd::Zero(n_);
        if (bn == 0.0) return true;
        Eigen::VectorXd r = b_, r0, p, v, s, t, ph, sh;
        long its = 0;
        const long max_its = 5000;
        int restarts = 0;
        while (its < max_its)
        {
            r0 = r;
            double rho = 1.0, alpha = 1.0, omega = 1.0;
            v = Eigen::VectorXd::Zero(n_);
            p = Eigen::VectorXd::Zero(n_);
            bool breakdown = false;
            while (its < max_its)
            {
                const double rho_new = r0.dot(r);
                if (std::fabs(rho_new) <= 1e-300 || omega == 0.0) { breakdown = true; break; }
                p = r + (rho_new / rho) * (alpha / omega) * (p - omega * v);
                rho = rho_new;
                M(p, ph);
                v = A_ * ph;
                const double r0v = r0.dot(v);
                if (r0v == 0.0) { breakdown = true; break; }
                alpha = rho / r0v;
                s = r - alpha * v;
                y += alpha * ph;
                ++its;
                if (s.norm() <= tol * bn) { r = s; break; }
                M(s, sh);
                t = A_ * sh;
                const double tt = t.squaredNorm();
                if (tt == 0.0) { r = s; breakdown = true; break; }
                omega = t.dot(s) / tt;
                y += omega * sh;
                r = s - omega * t;
                if (r.norm() <= tol * bn) break;
            }
            r = b_ - A_ * y;                       // the true residual, not the recursive one
            if (r.norm() <= tol * bn) { iterations_ += its; return true; }
            if (!breakdown && its >= max_its) break;
            if (++restarts > 20) break;
        }
        iterations_ += its;
        std::ostringstream m;
        m << name << ": relative residual " << std::scientific << std::setprecision(3) << r.norm() / bn
          << " (wanted " << tol << ") after " << its << " iterations and " << restarts << " restarts";
        failure_ = m.str();
        return false;
    }

    using matrix = Eigen::SparseMatrix<double, Eigen::RowMajor>;
    // 0 itself; 1, 2 x-, x+; 3, 4 y-, y+; 5 to 8 x-y-, x+y-, x-y+, x+y+.
    int neighbour(int i, int q) const
    {
        static const int dr[9] = {0, 0, 0, -1, 1, -1, -1, 1, 1}, dc[9] = {0, -1, 1, 0, 0, -1, 1, -1, 1};
        int r = i / nc_ + dr[q];
        if (periodic_) r = (r + nr_) % nr_;
        return r * nc_ + i % nc_ + dc[q];
    }

    int nr_, nc_, n_ = 0;
    double h_, K_, Sc_;
    bool periodic_;
    int threads_;
    std::vector<int> id_, cell_, nb_, at_;
    matrix A_;
    Eigen::VectorXd b_;
    Eigen::SparseLU<Eigen::SparseMatrix<double>> lu_;
    bool analysed_ = false;
    long long iterations_ = 0;
    std::string failure_;
    Eigen::VectorXd jacobi_;
    long long fallbacks_ = 0;
};

} // namespace perron

#endif
