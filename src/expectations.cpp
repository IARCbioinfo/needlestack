// SPDX-License-Identifier: GPL-3.0-or-later
#include "expectations.hpp"
#include <algorithm>
#include <array>
#include <boost/math/quadrature/gauss.hpp>
#include <boost/math/special_functions/beta.hpp>
#include <boost/math/special_functions/digamma.hpp>
#include <boost/math/special_functions/gamma.hpp>

namespace ns::detail {
// The standard lgamma can write a process-global signgam.
double log_gamma(double x) {
    return boost::math::lgamma(x);
}

namespace {
constexpr int knots = 100;
using Grid = std::array<double, knots>;

// Integral of the natural cubic interpolant, including R's one-unit linear
// extrapolation at the right boundary. Solve for the second derivatives.
double integral(const Grid& x, const Grid& y) {
    Grid d{}, z{};
    for (int i = 1; i < knots - 1; ++i) {
        double l = x[i] - x[i - 1], h = x[i + 1] - x[i];
        double den = 2 * (l + h) - l * d[i - 1];
        d[i] = h / den;
        z[i] = (6 * ((y[i + 1] - y[i]) / h - (y[i] - y[i - 1]) / l) - l * z[i - 1]) / den;
    }
    double sum = 0;
    for (int i = knots - 2; i >= 0; --i) {
        z[i] -= d[i] * z[i + 1];
        double h = x[i + 1] - x[i];
        sum += h * ((y[i] + y[i + 1]) / 2 - h * h * (z[i] + z[i + 1]) / 24);
    }
    constexpr int k = knots - 1;
    double h = x[k] - x[k - 1];
    return sum + y[k] + 0.5 * ((y[k] - y[k - 1]) / h + h * z[k - 1] / 6);
}

// Store common factors once, especially in the wide dispersion integral.
struct Distribution {
    double mu, r, sd, width, lo, hi, logp, frac;
    Distribution(double mu, double sigma, double cutoff)
        : mu(mu), r(1 / sigma), sd(std::sqrt(mu * (1 + sigma * mu))), width(cutoff * sd),
          lo(std::max(0., std::ceil(mu - width))), hi(std::floor(mu + width)),
          logp(-std::log1p(mu * sigma)), frac(mu / (mu + r)) {}

    double mass(double j) const {
        return std::exp(log_gamma(j + r) - log_gamma(r) - log_gamma(j + 1) + r * logp +
                        j * std::log(frac));
    }

    template <bool dispersion> Moments spline() const {
        Moments m;
        Grid x, a, b;
        double psi = dispersion ? boost::math::digamma(r) : 0;
        for (int i = 0; i < knots; ++i) {
            double j = x[i] = std::nearbyint(lo + i * (hi - lo) / (knots - 1));
            double delta = j - mu, v = weight(delta / width) * mass(j);
            if constexpr (dispersion)
                a[i] = v * (boost::math::digamma(j + r) - psi + logp - delta / (mu + r));
            else {
                a[i] = v * delta;
                b[i] = a[i] * delta;
            }
        }
        m.first = integral(x, a);
        if constexpr (!dispersion) m.second = integral(x, b);
        return m;
    }
    // At very high counts, subtracting two log-gamma values loses precision.
    // Expand log Gamma(j+r) - log Gamma(j+1) jointly for j >= 64.
    double stable_mass(double j) const {
        if (j < 64) return mass(j);
        auto correction = [](double x) {
            double u = 1 / (x * x);
            return (1. / 12 + u * (-1. / 360 + u / 1260)) / x;
        };
        double ratio = (r - 1) * std::log(j) + (j + r - .5) * std::log1p(r / j) - r +
                       correction(j + r) - correction(j);
        return std::exp(ratio - log_gamma(r) + r * logp - j * std::log1p(r / mu));
    }
    Moments wide_slope() const {
        // For wide supports sum the Tukey polynomial by parts. With z =
        // (j-mu)/sd the NB mass satisfies p(j) (mu + sigma*mu*j) =
        // p(j+1) (1+sigma*mu) (j+1). This gives truncated central moments
        // through order six using just the CDF and the two boundary masses.
        double s = mu / r, h = 1 / sd, p = 1 / (1 + s);
        double moments[7]{};
        moments[0] = boost::math::ibeta(r, hi + 1, p) - (lo ? boost::math::ibeta(r, lo, p) : 0);
        double lower = lo ? stable_mass(lo) * lo * (1 + s) * h : 0;
        double upper = stable_mass(hi) * (mu + s * hi) * h;
        for (int k = 0; k <= 5; ++k) {
            double v = lower - upper, coeff = 1;
            for (int j = k - 1; j >= 0; --j) {
                coeff *= h * (j + 1) / (k - j);
                v += coeff * (sd * moments[j] + s * moments[j + 1]);
            }
            moments[k + 1] = v;
            lower *= (lo - mu) * h;
            upper *= (hi + 1 - mu) * h;
        }
        return {sd * (moments[1] - .08 * moments[3] + moments[5] / 625),
                sd * sd * (moments[2] - .08 * moments[4] + moments[6] / 625)};
    }

    double dispersion_tail(double first) const {
        // For r < 1 the first few counts may dominate. Sum those exactly
        // before this call, integrate the smooth remainder in panels, then
        // recover the discrete sum using Gregory's endpoint correction.
        using Gauss = boost::math::quadrature::gauss<double, 20>;
        double psi0 = boost::math::digamma(r), result = 0;
        auto add = [&](double j, double coefficient) {
            double delta = j - mu, v = coefficient * weight(delta / width) * stable_mass(j);
            result += v * (boost::math::digamma(j + r) - psi0 + logp - delta / (mu + r));
        };
        for (double a = first; a < hi;) {
            double b = std::min({hi, 2 * a, a + 4 * sd}), h = (b - a) * .5;
            for (size_t i = 0; i < Gauss::abscissa().size(); ++i) {
                double x = h * Gauss::abscissa()[i], w = h * Gauss::weights()[i];
                add(a + h - x, w);
                add(a + h + x, w);
            }
            a = b;
        }
        constexpr int coeff[] = {41393, -23719, 22742, -14762, 5449, -863};
        for (int i = 0; i < 6; ++i) {
            add(first + i, coeff[i] / 60480.);
            add(hi - i, coeff[i] / 60480.);
        }

        return result;
    }

    // Advance the mass and digamma difference by recurrence on short supports.
    template <bool dispersion> Moments sum(double end, bool legacy) const {
        Moments m;
        double prob = lo ? (legacy ? mass(lo) : stable_mass(lo)) : std::exp(r * logp);
        double psi = dispersion && lo ? boost::math::digamma(lo + r) - boost::math::digamma(r) : 0;
        for (double j = lo; j <= end; ++j) {
            double delta = j - mu, v = weight(delta / width) * prob;
            if constexpr (dispersion) {
                m.first += v * (psi + logp - delta / (mu + r));
                psi += 1 / (j + r);
            } else {
                m.first += v * delta;
                m.second += v * delta * delta;
            }
            prob *= (j + r) * frac / (j + 1);
        }

        return m;
    }
};
} // namespace

Moments slope_moments(double mu, double sigma, bool legacy) {
    Distribution d(mu, sigma, 5);
    if (legacy && d.hi - d.lo + 1 > 2 * knots) return d.spline<false>();
    if (!legacy && d.hi - d.lo >= 512) return d.wide_slope();
    return d.sum<false>(d.hi, legacy);
}

double dispersion_mean(double mu, double sigma, bool legacy) {
    Distribution d(mu, sigma, 3);
    if (legacy && d.hi - d.lo + 1 > 2 * knots) return d.spline<true>().first;
    if (d.hi - d.lo < 1024) return d.sum<true>(d.hi, legacy).first;
    double first = std::max(d.lo, 128.);
    return d.sum<true>(first - 1, false).first + d.dispersion_tail(first);
}
} // namespace ns::detail
