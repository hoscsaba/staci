#pragma once
// Shared sparse stationary-balance factorization for scalar and multispecies quality.
#ifdef STACI_USE_EIGEN_SPARSE
#include <Eigen/SparseLU>
#else
#include "umfpack.h"
#endif
#include <array>
#include <cmath>
#include <map>
#include <memory>
#include <stdexcept>
#include <vector>
namespace staci_stationary {
#ifndef STACI_USE_EIGEN_SPARSE
struct SymbolicDeleter {
    void operator()(void *pointer) const noexcept {
        if (pointer != nullptr)
            umfpack_di_free_symbolic(&pointer);
    }
};

struct NumericDeleter {
    void operator()(void *pointer) const noexcept {
        if (pointer != nullptr)
            umfpack_di_free_numeric(&pointer);
    }
};

class SparseFactorization {
public:
    explicit SparseFactorization(const std::vector<std::map<int, double> > &rows) {
        const int n = static_cast<int>(rows.size());
        columns_.resize(rows.size());
        for (int row = 0; row < n; ++row)
            for (const auto &entry : rows[static_cast<std::size_t>(row)])
                if (std::abs(entry.second) > 0.0)
                    columns_[static_cast<std::size_t>(entry.first)].push_back(
                        std::make_pair(row, entry.second));

        ap_.reserve(static_cast<std::size_t>(n) + 1);
        ap_.push_back(0);
        for (const auto &column : columns_) {
            for (const auto &entry : column) {
                ai_.push_back(entry.first);
                ax_.push_back(entry.second);
            }
            ap_.push_back(static_cast<int>(ai_.size()));
        }

        std::array<double, UMFPACK_CONTROL> control;
        std::array<double, UMFPACK_INFO> info;
        umfpack_di_defaults(control.data());
        void *symbolic = nullptr;
        int status = umfpack_di_symbolic(
            n, n, ap_.data(), ai_.data(), ax_.data(), &symbolic,
            control.data(), info.data());
        if (status != UMFPACK_OK || symbolic == nullptr)
            throw std::runtime_error("Steady-quality UMFPACK symbolic factorization failed.");
        symbolic_.reset(symbolic);

        void *numeric = nullptr;
        status = umfpack_di_numeric(
            ap_.data(), ai_.data(), ax_.data(), symbolic_.get(), &numeric,
            control.data(), info.data());
        if (status != UMFPACK_OK || numeric == nullptr)
            throw std::runtime_error("Steady-quality matrix is singular or numerically invalid.");
        numeric_.reset(numeric);
    }

    std::vector<double> solve(const std::vector<double> &rhs) const {
        const int n = static_cast<int>(columns_.size());
        if (static_cast<int>(rhs.size()) != n)
            throw std::invalid_argument("Steady-quality right-hand side has invalid size.");
        std::vector<double> solution(rhs.size(), 0.0);
        std::array<double, UMFPACK_CONTROL> control;
        std::array<double, UMFPACK_INFO> info;
        umfpack_di_defaults(control.data());
        const int status = umfpack_di_solve(
            UMFPACK_A, ap_.data(), ai_.data(), ax_.data(), solution.data(),
            rhs.data(), numeric_.get(), control.data(), info.data());
        if (status != UMFPACK_OK)
            throw std::runtime_error("Steady-quality UMFPACK solve failed.");
        return solution;
    }

private:
    std::vector<std::vector<std::pair<int, double> > > columns_;
    std::vector<int> ap_;
    std::vector<int> ai_;
    std::vector<double> ax_;
    std::unique_ptr<void, SymbolicDeleter> symbolic_;
    std::unique_ptr<void, NumericDeleter> numeric_;
};
#else
class SparseFactorization {
public:
    explicit SparseFactorization(const std::vector<std::map<int, double> > &rows) {
        const int n = static_cast<int>(rows.size());
        std::vector<Eigen::Triplet<double> > entries;
        for (int row = 0; row < n; ++row)
            for (const auto &entry : rows[static_cast<std::size_t>(row)])
                if (entry.second != 0.0)
                    entries.emplace_back(row, entry.first, entry.second);
        matrix_.resize(n, n);
        matrix_.setFromTriplets(entries.begin(), entries.end());
        matrix_.makeCompressed();
        solver_.analyzePattern(matrix_);
        solver_.factorize(matrix_);
        if (solver_.info() != Eigen::Success)
            throw std::runtime_error(
                "Steady-quality matrix is singular or numerically invalid.");
    }

    std::vector<double> solve(const std::vector<double> &rhs) const {
        if (rhs.size() != static_cast<std::size_t>(matrix_.rows()))
            throw std::invalid_argument(
                "Steady-quality right-hand side has invalid size.");
        const Eigen::Map<const Eigen::VectorXd> right_hand_side(
            rhs.data(), static_cast<Eigen::Index>(rhs.size()));
        const Eigen::VectorXd solution = solver_.solve(right_hand_side);
        if (solver_.info() != Eigen::Success || !solution.allFinite())
            throw std::runtime_error("Steady-quality Eigen solve failed.");
        return std::vector<double>(solution.data(),
                                   solution.data() + solution.size());
    }

private:
    Eigen::SparseMatrix<double> matrix_;
    Eigen::SparseLU<Eigen::SparseMatrix<double> > solver_;
};
#endif

} // namespace staci_stationary
