// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
#include <vector>

namespace ns {
struct ModelOptions {
    int min_dp = 30, min_ao = 3;
    double min_af = 0;
    bool extra = false;
    double extra_af = 0.2, extra_min = 0.1, extra_max = 0.5;
};

struct Observation {
    int dp, ao, ro;
};

struct Fit {
    double error = 0, sigma = 0;
    bool inverted = false, extra = false, limited = false;
    std::vector<double> p, q; // inclusive upper tail and Phred BH, in input order
    explicit operator bool() const { return sigma > 0; }
};

Fit fit(const std::vector<Observation>& observations, const ModelOptions& options);

// Compute the Holm correction for one hypothetical count appended to the cohort.
double fisher_phred(int ref_fwd, int ref_rev, int alt_fwd, int alt_rev);

class Power {
    const Fit& model;
    std::vector<double> sorted, prefix;

  public:
    explicit Power(const Fit& fit);
    double score(int depth, double af, double sigma_normal) const;
};
} // namespace ns
