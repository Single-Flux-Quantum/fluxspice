// Copyright (c) 2026 FluxSPICE Authors
// Licensed under Apache License 2.0
#pragma once

#include <vector>
#include <algorithm>
#include <numeric>
#include <cmath>
#include <cstdint>
#include <string_view>

#if defined(FLUXSPICE_HAS_CHOLMOD)
#include <cholmod.h>
#elif defined(FLUXSPICE_HAS_EIGEN)
#include <Eigen/Sparse>
#include <Eigen/SparseCholesky>
#endif

namespace fluxspice {

/**
 * @brief Sparse Symmetric Positive-Definite Cholesky/LDL^T Solver.
 *
 * Backend selection at CMake configure time:
 *   1) SuiteSparse / CHOLMOD when FLUXSPICE_HAS_CHOLMOD is defined
 *   2) Eigen::SimplicialLLT when FLUXSPICE_HAS_EIGEN is defined
 *   3) Built-in zero-dependency CSC Sparse LDL^T with minimum-degree ordering
 */
template <typename T = double>
class SparseCholesky {
public:
    struct Triplet {
        int32_t row;
        int32_t col;
        T val;
    };

private:
    size_t n_ = 0;
    size_t nnz_ = 0;
    bool factorized_ = false;
    mutable std::vector<T> work_;

#if defined(FLUXSPICE_HAS_CHOLMOD)
    cholmod_common cm_{};
    cholmod_factor* L_chol_ = nullptr;
    cholmod_dense* b_chol_ = nullptr;
    bool cm_initialized_ = false;
#elif defined(FLUXSPICE_HAS_EIGEN)
    Eigen::SimplicialLLT<Eigen::SparseMatrix<T>> eigen_llt_;
    mutable Eigen::Matrix<T, Eigen::Dynamic, 1> eigen_b_;
    mutable Eigen::Matrix<T, Eigen::Dynamic, 1> eigen_x_;
#else
    // Native CSC LDL^T storage (permuted coordinates)
    std::vector<int32_t> perm_;
    std::vector<int32_t> inv_perm_;
    std::vector<int32_t> lp_;
    std::vector<int32_t> li_;
    std::vector<T> lx_;
    std::vector<T> d_;
#endif

public:
    SparseCholesky() = default;

#if defined(FLUXSPICE_HAS_CHOLMOD)
    ~SparseCholesky() { cleanup_cholmod(); }
    SparseCholesky(const SparseCholesky&) = delete;
    SparseCholesky& operator=(const SparseCholesky&) = delete;
    SparseCholesky(SparseCholesky&& other) noexcept { *this = std::move(other); }
    SparseCholesky& operator=(SparseCholesky&& other) noexcept {
        if (this != &other) {
            cleanup_cholmod();
            n_ = other.n_;
            factorized_ = other.factorized_;
            work_ = std::move(other.work_);
            cm_ = other.cm_;
            L_chol_ = other.L_chol_;
            b_chol_ = other.b_chol_;
            cm_initialized_ = other.cm_initialized_;
            other.L_chol_ = nullptr;
            other.b_chol_ = nullptr;
            other.cm_initialized_ = false;
            other.factorized_ = false;
        }
        return *this;
    }
#endif

    [[nodiscard]] static constexpr std::string_view backend_name() noexcept {
#if defined(FLUXSPICE_HAS_CHOLMOD)
        return "SuiteSparse/CHOLMOD";
#elif defined(FLUXSPICE_HAS_EIGEN)
        return "Eigen::SimplicialLLT";
#else
        return "Native-Sparse-LDLT";
#endif
    }

    [[nodiscard]] size_t dimension() const noexcept { return n_; }
    [[nodiscard]] bool is_factorized() const noexcept { return factorized_; }

    [[nodiscard]] size_t nnz_factor() const noexcept {
#if defined(FLUXSPICE_HAS_CHOLMOD)
        return L_chol_ ? static_cast<size_t>(L_chol_->nzmax) : 0;
#elif defined(FLUXSPICE_HAS_EIGEN)
        return factorized_ ? nnz_ : 0;
#else
        return li_.size() + d_.size();
#endif
    }

    bool factorize(size_t n, const std::vector<Triplet>& triplets) {
        n_ = n;
        factorized_ = false;
        if (n_ == 0) {
            factorized_ = true;
            return true;
        }
        work_.assign(n_, T(0));

#if defined(FLUXSPICE_HAS_CHOLMOD)
        cleanup_cholmod();
        cholmod_start(&cm_);
        cm_initialized_ = true;

        std::vector<Triplet> merged = merge_symmetric_triplets(n_, triplets);
        cholmod_triplet* T_mat = cholmod_allocate_triplet(n_, n_, merged.size(), 1, CHOLMOD_REAL, &cm_);
        int* Ti = static_cast<int*>(T_mat->i);
        int* Tj = static_cast<int*>(T_mat->j);
        double* Tx = static_cast<double*>(T_mat->x);
        size_t idx = 0;
        for (const auto& t : merged) {
            if (t.row <= t.col) {
                Ti[idx] = t.row;
                Tj[idx] = t.col;
                Tx[idx] = static_cast<double>(t.val);
                ++idx;
            }
        }
        T_mat->nnz = idx;
        cholmod_sparse* A_mat = cholmod_triplet_to_sparse(T_mat, idx, &cm_);
        cholmod_free_triplet(&T_mat, &cm_);

        L_chol_ = cholmod_analyze(A_mat, &cm_);
        cholmod_factorize(A_mat, L_chol_, &cm_);
        cholmod_free_sparse(&A_mat, &cm_);

        b_chol_ = cholmod_zeros(n_, 1, CHOLMOD_REAL, &cm_);
        factorized_ = (L_chol_ != nullptr && L_chol_->minor == n_);
        return factorized_;

#elif defined(FLUXSPICE_HAS_EIGEN)
        std::vector<Eigen::Triplet<T>> eig_triplets;
        eig_triplets.reserve(triplets.size());
        for (const auto& t : triplets) {
            eig_triplets.emplace_back(t.row, t.col, t.val);
        }
        Eigen::SparseMatrix<T> mat(static_cast<Eigen::Index>(n_), static_cast<Eigen::Index>(n_));
        mat.setFromTriplets(eig_triplets.begin(), eig_triplets.end());
        eigen_llt_.compute(mat);
        eigen_b_.resize(static_cast<Eigen::Index>(n_));
        eigen_x_.resize(static_cast<Eigen::Index>(n_));
        factorized_ = (eigen_llt_.info() == Eigen::Success);
        nnz_ = factorized_ ? static_cast<size_t>(eigen_llt_.matrixL().nestedExpression().nonZeros()) : 0;
        return factorized_;

#else
        return factorize_native_ldlt(n_, triplets);
#endif
    }

    void solve(const T* rhs, T* x) const noexcept {
        if (n_ == 0 || !factorized_) return;

#if defined(FLUXSPICE_HAS_CHOLMOD)
        double* bx = static_cast<double*>(b_chol_->x);
        for (size_t i = 0; i < n_; ++i) bx[i] = static_cast<double>(rhs[i]);
        cholmod_dense* sol = cholmod_solve(CHOLMOD_A, L_chol_, b_chol_, const_cast<cholmod_common*>(&cm_));
        const double* sx = static_cast<const double*>(sol->x);
        for (size_t i = 0; i < n_; ++i) x[i] = static_cast<T>(sx[i]);
        cholmod_free_dense(&sol, const_cast<cholmod_common*>(&cm_));

#elif defined(FLUXSPICE_HAS_EIGEN)
        for (size_t i = 0; i < n_; ++i) eigen_b_(static_cast<Eigen::Index>(i)) = rhs[i];
        eigen_x_ = eigen_llt_.solve(eigen_b_);
        for (size_t i = 0; i < n_; ++i) x[i] = eigen_x_(static_cast<Eigen::Index>(i));

#else
        for (size_t i = 0; i < n_; ++i) {
            work_[i] = rhs[perm_[i]];
        }
        // Forward solve L * y = work
        for (size_t j = 0; j < n_; ++j) {
            T wj = work_[j];
            for (int32_t p = lp_[j]; p < lp_[j + 1]; ++p) {
                work_[li_[p]] -= lx_[p] * wj;
            }
        }
        // Diagonal divide
        for (size_t j = 0; j < n_; ++j) {
            work_[j] /= d_[j];
        }
        // Backward solve L^T * z = work
        for (size_t j = n_; j-- > 0;) {
            T wj = work_[j];
            for (int32_t p = lp_[j]; p < lp_[j + 1]; ++p) {
                wj -= lx_[p] * work_[li_[p]];
            }
            work_[j] = wj;
        }
        for (size_t i = 0; i < n_; ++i) {
            x[perm_[i]] = work_[i];
        }
#endif
    }

private:
#if defined(FLUXSPICE_HAS_CHOLMOD)
    void cleanup_cholmod() {
        if (cm_initialized_) {
            if (L_chol_) cholmod_free_factor(&L_chol_, &cm_);
            if (b_chol_) cholmod_free_dense(&b_chol_, &cm_);
            cholmod_finish(&cm_);
            L_chol_ = nullptr;
            b_chol_ = nullptr;
            cm_initialized_ = false;
        }
    }
#endif

    static std::vector<Triplet> merge_symmetric_triplets(size_t n, const std::vector<Triplet>& triplets) {
        std::vector<Triplet> tmp;
        tmp.reserve(triplets.size());
        for (const auto& t : triplets) {
            if (t.row < 0 || t.col < 0 || static_cast<size_t>(t.row) >= n || static_cast<size_t>(t.col) >= n) {
                continue;
            }
            tmp.push_back(t);
        }
        std::sort(tmp.begin(), tmp.end(), [](const Triplet& a, const Triplet& b) {
            if (a.col != b.col) return a.col < b.col;
            return a.row < b.row;
        });
        std::vector<Triplet> merged;
        merged.reserve(tmp.size());
        for (const auto& t : tmp) {
            if (!merged.empty() && merged.back().col == t.col && merged.back().row == t.row) {
                merged.back().val += t.val;
            } else {
                merged.push_back(t);
            }
        }
        return merged;
    }

#if !defined(FLUXSPICE_HAS_CHOLMOD) && !defined(FLUXSPICE_HAS_EIGEN)
    bool factorize_native_ldlt(size_t n, const std::vector<Triplet>& triplets) {
        std::vector<Triplet> merged = merge_symmetric_triplets(n, triplets);

        // Build symmetric adjacency list for degree-based fill-reducing ordering
        std::vector<std::vector<int32_t>> adj(n);
        for (const auto& t : merged) {
            if (t.row != t.col && t.val != T(0)) {
                adj[t.row].push_back(t.col);
                adj[t.col].push_back(t.row);
            }
        }
        for (size_t i = 0; i < n; ++i) {
            std::sort(adj[i].begin(), adj[i].end());
            adj[i].erase(std::unique(adj[i].begin(), adj[i].end()), adj[i].end());
        }

        perm_.resize(n);
        std::iota(perm_.begin(), perm_.end(), 0);
        std::sort(perm_.begin(), perm_.end(), [&](int32_t a, int32_t b) {
            if (adj[a].size() != adj[b].size()) return adj[a].size() < adj[b].size();
            return a < b;
        });
        inv_perm_.resize(n);
        for (size_t i = 0; i < n; ++i) inv_perm_[perm_[i]] = static_cast<int32_t>(i);

        // Assemble upper triangle of permuted A = P * A_orig * P^T in CSC
        std::vector<std::vector<std::pair<int32_t, T>>> upper_cols(n);
        for (const auto& t : merged) {
            int32_t r = inv_perm_[t.row];
            int32_t c = inv_perm_[t.col];
            if (r <= c) {
                upper_cols[c].push_back({r, t.val});
            }
        }
        std::vector<int32_t> ap(n + 1, 0);
        std::vector<int32_t> ai;
        std::vector<T> ax;
        for (size_t c = 0; c < n; ++c) {
            auto& col = upper_cols[c];
            std::sort(col.begin(), col.end(), [](const auto& a, const auto& b) {
                return a.first < b.first;
            });
            // Merge any duplicate (r, c)
            size_t w = 0;
            for (size_t r = 0; r < col.size(); ++r) {
                if (w > 0 && col[w - 1].first == col[r].first) {
                    col[w - 1].second += col[r].second;
                } else {
                    col[w++] = col[r];
                }
            }
            col.resize(w);
            for (const auto& kv : col) {
                ai.push_back(kv.first);
                ax.push_back(kv.second);
            }
            ap[c + 1] = static_cast<int32_t>(ai.size());
        }

        // Symbolic analysis (Timothy Davis LDL)
        std::vector<int32_t> parent(n, -1);
        std::vector<int32_t> flag(n, -1);
        std::vector<int32_t> lnz(n, 0);

        for (size_t k = 0; k < n; ++k) {
            int32_t ik = static_cast<int32_t>(k);
            parent[k] = -1;
            flag[k] = ik;
            lnz[k] = 0;
            for (int32_t p = ap[k]; p < ap[k + 1]; ++p) {
                int32_t i = ai[p];
                if (i < ik) {
                    while (flag[i] != ik) {
                        if (parent[i] == -1) parent[i] = ik;
                        ++lnz[i];
                        flag[i] = ik;
                        i = parent[i];
                    }
                }
            }
        }

        lp_.assign(n + 1, 0);
        for (size_t k = 0; k < n; ++k) lp_[k + 1] = lp_[k] + lnz[k];
        li_.assign(static_cast<size_t>(lp_[n]), 0);
        lx_.assign(static_cast<size_t>(lp_[n]), T(0));
        d_.assign(n, T(0));

        // Numeric factorization
        std::vector<T> y(n, T(0));
        std::vector<int32_t> pattern(n, 0);
        std::vector<int32_t> l_curr(lp_.begin(), lp_.begin() + static_cast<ptrdiff_t>(n));
        std::fill(flag.begin(), flag.end(), -1);

        for (size_t k = 0; k < n; ++k) {
            int32_t ik = static_cast<int32_t>(k);
            y[k] = T(0);
            int32_t top = static_cast<int32_t>(n);
            flag[k] = ik;

            for (int32_t p = ap[k]; p < ap[k + 1]; ++p) {
                int32_t i = ai[p];
                if (i <= ik) {
                    y[i] += ax[p];
                    int32_t len = 0;
                    for (; flag[i] != ik; i = parent[i]) {
                        pattern[len++] = i;
                        flag[i] = ik;
                    }
                    while (len > 0) {
                        pattern[--top] = pattern[--len];
                    }
                }
            }

            T dk = y[k];
            y[k] = T(0);
            for (; top < static_cast<int32_t>(n); ++top) {
                int32_t i = pattern[top];
                T yi = y[i];
                y[i] = T(0);
                int32_t p = lp_[i];
                for (; p < l_curr[i]; ++p) {
                    y[li_[p]] -= lx_[p] * yi;
                }
                T l_ki = yi / d_[i];
                dk -= l_ki * yi;
                li_[p] = ik;
                lx_[p] = l_ki;
                ++l_curr[i];
            }

            if (std::abs(dk) < T(1e-30)) {
                return false;
            }
            d_[k] = dk;
        }

        factorized_ = true;
        return true;
    }
#endif
};

} // namespace fluxspice
