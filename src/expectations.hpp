// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
#include <cmath>

namespace ns::detail {
inline double square(double x) {
    return x * x;
}
inline double weight(double r) {
    return std::abs(r) < 1 ? square(1 - r * r) : 0;
}
double log_gamma(double x);

// Expectations under the negative binomial distribution for the two
// centered Tukey estimating equations. The slope also needs its second moment.
struct Moments {
    double first = 0, second = 0;
};
Moments slope_moments(double mu, double sigma, bool legacy = false);
double dispersion_mean(double mu, double sigma, bool legacy = false);
} // namespace ns::detail
