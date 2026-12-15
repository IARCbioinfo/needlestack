// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
#include <cmath>
#include <cstddef>
#include <utility>
#include <vector>

namespace ns {
enum class Solver { Compat, Profile, Legacy };
enum class PAdjust { None, BH };

struct ModelOptions {
    int min_dp = 30, min_ao = 3;
    double min_af = 0;
    Solver solver = Solver::Compat;
    PAdjust p_adjust = PAdjust::None;
    bool extra = true;
    double extra_af = 0.2, extra_min = 0.0, extra_max = 0.5;
};

struct Observation {
    int dp, ao, ro;
};

struct Model {
    double error = 0, sigma = 0;
    std::vector<double> p, q; // inclusive upper tail and Phred score, in input order
    explicit operator bool() const { return sigma > 0; }
};

enum class FitStatus { Skipped, Interior, Lower, Upper, NoBackground, Unresolved, Compat, Legacy };

struct Fit : Model {
    bool inverted = false, extra = false, limited = false;
    bool zero_background = false, single_support = false, flat = false;
    double slope_residual = 0, dispersion_residual = 0;
    static constexpr double tolerance = 1e-6;
    bool slope_warning() const { return std::abs(slope_residual) > tolerance; }
    bool dispersion_warning() const { return std::abs(dispersion_residual) > tolerance; }
    FitStatus status = FitStatus::Skipped;
    std::vector<Model> alternatives;
    std::pair<double, double> range(std::size_t sample) const;
    bool failed() const { return status == FitStatus::Unresolved || status == FitStatus::NoBackground; }
};

Fit fit(const std::vector<Observation>& observations, const ModelOptions& options);

double fisher_phred(int ref_fwd, int ref_rev, int alt_fwd, int alt_rev);

// Compute the Phred power score (raw or Holm-adjusted) for one hypothetical count.
class Power {
    const Model& model;
    PAdjust adjust_;
    std::vector<double> sorted, prefix;

  public:
    explicit Power(const Model& fit, PAdjust adjust = PAdjust::None);
    double score(int depth, double af, double sigma_normal) const;
};
} // namespace ns
