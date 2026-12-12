// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
#include <cstddef>
#include <utility>
#include <vector>

namespace ns {
struct ModelOptions {
    int min_dp = 30, min_ao = 3;
    double min_af = 0;
    bool extra = false, legacy = false;
    double extra_af = 0.2, extra_min = 0.1, extra_max = 0.5;
};

struct Observation {
    int dp, ao, ro;
};

struct Model {
    double error = 0, sigma = 0;
    std::vector<double> p, q; // inclusive upper tail and Phred BH, in input order
    explicit operator bool() const { return sigma > 0; }
};

enum class FitStatus { Skipped, Interior, Lower, Upper, NoBackground, Unresolved, Legacy };

struct Fit : Model {
    bool inverted = false, extra = false, limited = false;
    FitStatus status = FitStatus::Skipped;
    std::vector<Model> alternatives;
    std::pair<double, double> range(std::size_t sample) const;
    bool failed() const { return status == FitStatus::Unresolved || status == FitStatus::NoBackground; }
};

Fit fit(const std::vector<Observation>& observations, const ModelOptions& options);

double fisher_phred(int ref_fwd, int ref_rev, int alt_fwd, int alt_rev);

// Compute the Holm correction for one hypothetical count appended to the cohort.
class Power {
    const Model& model;
    std::vector<double> sorted, prefix;

  public:
    explicit Power(const Model& fit);
    double score(int depth, double af, double sigma_normal) const;
};
} // namespace ns
