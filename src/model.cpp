// SPDX-License-Identifier: GPL-3.0-or-later
// Native implementation of bin/glm_rob_nb.r (Aeberhard, Foll & Delhomme).
#include "model.hpp"

#include <algorithm>
#include <array>
#include <boost/math/special_functions/beta.hpp>
#include <boost/math/special_functions/digamma.hpp>
#include <boost/math/tools/toms748_solve.hpp>
#include <cmath>
#include <cstdint>
#include <numeric>
#include <stdexcept>

namespace ns {
namespace {
constexpr double min_sigma = 1e-3, max_sigma = 10, tol = 1e-6;
constexpr int iterations = 30, knots = 100;
using Grid = std::array<double, knots>;

// The standard lgamma can write a process-global signgam.
double log_gamma(double x) {
    int sign;
    return ::lgamma_r(x, &sign);
}

double square(double x) {
    return x * x;
}
double weight(double r) {
    return std::abs(r) < 1 ? square(1 - r * r) : 0;
}
double phred(double p) {
    return p >= 1 ? 0 : -10 * std::log10(std::max(p, 1e-100));
}

double tail(int y, double mu, double sigma) {
    if (!y) return 1;
    return boost::math::ibeta(double(y), 1 / sigma, mu / (mu + 1 / sigma));
}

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

struct Moments {
    double first = 0, second = 0;
};

// E[w psi_sigma] or the two slope moments E[w(Y-mu)] and E[w(Y-mu)^2].
// One pass, shared mass and weights. For short support advance the NB mass
// and digamma difference by recurrence instead of evaluating special functions.
template <bool dispersion> Moments expected(double mu, double sigma) {
    const double r = 1 / sigma, sd = std::sqrt(mu * (1 + sigma * mu));
    const double width = (dispersion ? 3 : 5) * sd;
    const double lo = std::max(0., std::ceil(mu - width)), hi = std::floor(mu + width);
    const double logp = -std::log1p(mu * sigma), frac = mu / (mu + r);
    Moments m;
    auto mass = [&](double j) {
        return std::exp(log_gamma(j + r) - log_gamma(r) - log_gamma(j + 1) + r * logp +
                        j * std::log(frac));
    };
    if (hi - lo + 1 > 2 * knots) {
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
    double prob = lo ? mass(lo) : std::exp(r * logp);
    double psi = dispersion && lo ? boost::math::digamma(lo + r) - boost::math::digamma(r) : 0;
    for (double j = lo; j <= hi; ++j) {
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

struct Group {
    int dp;
    size_t start, end;
    double mu;
};

double dispersion_score(const std::vector<Group>& groups, const std::vector<Observation>& data,
                        double sigma) {
    const double r = 1 / sigma;
    double score = 0;
    for (auto g : groups) {
        double mu = g.mu, width = 3 * std::sqrt(mu * (1 + sigma * mu));
        double logp = -std::log1p(mu * sigma);
        score -= (g.end - g.start) * expected<true>(mu, sigma).first;
        for (size_t i = g.start; i < g.end; ++i) {
            int y = data[i].ao;
            double delta = y - mu, w = weight(delta / width);
            if (!w) continue;
            double psi = 0;
            if (y < 16) {
                for (int j = 0; j < y; ++j) psi += 1 / (j + r);
            } else
                psi = boost::math::digamma(y + r) - boost::math::digamma(r);
            score += w * (psi + logp - delta / (mu + r));
        }
    }
    return score;
}

double dispersion(const std::vector<Group>& groups, const std::vector<Observation>& data) {
    auto f = [&](double s) { return dispersion_score(groups, data, s); };
    double a = f(min_sigma), b = f(max_sigma);
    if (!std::isfinite(a) || !std::isfinite(b)) throw std::runtime_error("non-finite dispersion score");
    if (a * b > 0 || a == 0) return min_sigma;
    if (b == 0) return max_sigma;
    boost::uintmax_t n = 50;
    auto root = boost::math::tools::toms748_solve(
        f, min_sigma, max_sigma, a, b, [](double l, double h) { return h - l < 1e-8; }, n);
    return (root.first + root.second) * 0.5;
}

void estimate(std::vector<Observation>& data, int max_dp, Fit& result) {
    std::vector<double> af;
    double sum_dp = 0;
    for (auto o : data) {
        af.push_back(double(o.ao) / o.dp);
        sum_dp += o.dp;
    }
    std::sort(af.begin(), af.end());
    auto quantile = [&](double p) {
        double x = p * (af.size() - 1);
        size_t i = size_t(x);
        return af[i] + (x - i) * (af[i + 1] - af[i]);
    };
    double upper = quantile(.75) + 1.5 * (quantile(.75) - quantile(.25));
    auto last = std::upper_bound(af.begin(), af.end(), upper);
    double initial =
        std::max(std::accumulate(af.begin(), last, 0.) / (last - af.begin()), .1 * af.size() / sum_dp);

    // Repeated depths share both expectation calculations in every iteration.
    std::vector<Group> groups;
    double sigma = 0;
    for (size_t i = 0; i < data.size(); ++i) {
        int dp = data[i].dp;
        double mu = initial * dp;
        if (groups.empty() || dp != groups.back().dp) groups.push_back({dp, i, i, mu});
        ++groups.back().end;
        sigma += square(data[i].ao / mu - 1);
    }
    sigma = std::clamp(sigma / data.size(), min_sigma, max_sigma);
    double beta = std::log(initial);
    for (int outer = 0; outer < iterations; ++outer) {
        double prev_sigma = sigma, prev_beta = beta;
        sigma = dispersion(groups, data);
        for (int inner = 0; inner < iterations; ++inner) {
            double old = beta, numer = 0, denom = 0;
            for (auto g : groups) {
                double mu = g.mu, v = mu * (1 + sigma * mu), width = 5 * std::sqrt(v);
                auto m = expected<false>(mu, sigma);
                double observed = 0;
                for (size_t i = g.start; i < g.end; ++i) {
                    double delta = data[i].ao - mu;
                    observed += weight(delta / width) * delta;
                }
                // Weighted offset-only regression reduces to a scalar quotient.
                double count = g.end - g.start, w = count * m.second * square(mu / v);
                numer += w * std::log(mu / g.dp) + (observed - count * m.first) * mu / v;
                denom += w;
            }
            if (!(denom > 0)) throw std::runtime_error("singular negative binomial fit");
            beta = numer / denom;
            if (!std::isfinite(beta)) throw std::runtime_error("non-finite negative binomial fit");
            double slope = std::exp(beta);
            for (auto& g : groups) g.mu = std::clamp(slope * g.dp, 1e-10, double(max_dp));
            // R uses abs(max(c(beta,1)-previous)), a one-sided change
            // after its first scalar-to-vector update. Keep this stopping rule.
            if (inner > 0 && beta - old <= tol) break;
            if (inner + 1 == iterations) result.limited = true;
        }
        if (outer > 0 && std::abs(sigma - prev_sigma) <= tol && beta - prev_beta <= tol) break;
        if (outer + 1 == iterations) result.limited = true;
    }
    result.sigma = sigma;
    result.error = std::min(1., std::exp(beta));
}
} // namespace

Fit fit(const std::vector<Observation>& obs, const ModelOptions& opt) {
    Fit result;
    size_t n = obs.size(), high = 0;
    int max_dp = 0;
    for (auto o : obs) {
        if (o.dp < 0 || o.ao < 0 || o.ro < 0 || o.ao > o.dp || o.ro > o.dp)
            throw std::runtime_error("invalid depth or allele count");
        high += o.ao > .8 * o.dp;
        max_dp = std::max(max_dp, o.dp);
    }
    result.inverted = high > n / 2;
    auto count = [&](Observation o) { return result.inverted ? o.ro : o.ao; };
    if (opt.extra) {
        size_t excluded = 0;
        for (auto o : obs) excluded += o.dp && double(count(o)) / o.dp > opt.extra_af;
        result.extra =
            excluded > opt.extra_min * n && excluded < opt.extra_max * n && n - excluded > 10;
    }
    std::vector<Observation> data;
    data.reserve(n);
    int max_ao = 0, enough = 0;
    double max_af = 0;
    for (auto o : obs) {
        o.ao = count(o);
        double af = o.dp ? double(o.ao) / o.dp : 0;
        if (result.extra && af > opt.extra_af) continue;
        max_af = std::max(max_af, af);
        max_ao = std::max(max_ao, o.ao);
        enough += o.dp > opt.min_dp;
        data.push_back(o);
    }
    if (enough < 10 || (!result.extra && (!max_ao || max_ao < opt.min_ao || max_af < opt.min_af)))
        return result;
    std::sort(data.begin(), data.end(), [](auto a, auto b) { return a.dp < b.dp; });
    size_t k = data.size();
    if (0.5 * (double(data[(k - 1) / 2].dp) + data[k / 2].dp) < opt.min_dp) return result;
    data.erase(data.begin(), std::find_if(data.begin(), data.end(), [](auto o) { return o.dp > 0; }));
    estimate(data, max_dp, result);

    result.p.reserve(n);
    for (auto o : obs) result.p.push_back(tail(count(o), result.error * o.dp, result.sigma));
    std::vector<size_t> order(n);
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(),
              [&](size_t a, size_t b) { return result.p[a] < result.p[b]; });
    double adjusted = 1;
    result.q.resize(n);
    for (size_t i = n; i > 0; --i) {
        size_t j = order[i - 1];
        adjusted = std::min(adjusted, result.p[j] * n / i);
        result.q[j] = phred(adjusted);
    }
    return result;
}

// Two-sided Fisher test as in fisher.test. X counts forward ALT reads.
// Reflect the table so the observation lies on the left of the mode.
// Find the equally unlikely opposite tail by binary search, then sum
// outward by recurrence, avoiding a scan across large cohort depths.
double fisher_phred(int a, int b, int c, int d) {
    int n = a + b + c + d, m = c + d, f = a + c, x = c;
    if (m == 0 || m == n || f == 0 || f == n) return 0;
    if (int64_t(x) * n > int64_t(f) * m) {
        x = d;
        f = n - f;
    }
    const int mode = int((int64_t(f) + 1) * (int64_t(m) + 1) / (int64_t(n) + 2));
    if (x == mode) return 0;

    auto lf = [](int v) { return log_gamma(double(v) + 1); };
    auto denominator = [&](int j) { return lf(j) + lf(f - j) + lf(m - j) + lf(n - f - m + j); };
    double cutoff = denominator(x) - std::log1p(1e-7);
    if (denominator(mode) >= cutoff) return 0;
    while (x + 1 < mode && denominator(x + 1) >= cutoff) ++x;
    int left = mode, right = std::min(f, m) + 1;
    while (right - left > 1) {
        int mid = left + (right - left) / 2;
        if (denominator(mid) >= cutoff)
            right = mid;
        else
            left = mid;
    }

    double normalizer = lf(f) + lf(n - f) + lf(m) + lf(n - m) - lf(n);
    auto lower = [&](int j, int forward, double den) {
        double term = std::exp(normalizer - den), sum = term;
        while (j > 0 && n - forward - m + j > 0 && term > 1e-16 * sum) {
            term *= double(j) * (n - forward - m + j) / ((forward - j + 1.) * (m - j + 1.));
            sum += term;
            --j;
        }
        return sum;
    };
    double p = lower(x, f, denominator(x));
    if (right <= std::min(f, m)) p += lower(m - right, n - f, denominator(right));
    return phred(p);
}

Power::Power(const Fit& fit) : model(fit), sorted(fit.p), prefix(sorted.size() + 1) {
    std::sort(sorted.begin(), sorted.end());
    for (size_t i = 0; i < sorted.size(); ++i)
        prefix[i + 1] = std::max(prefix[i], sorted[i] * (sorted.size() + 1 - i));
}

// The first percentile is the lower bound used in bin/needlestack.r.
// Find the smallest count whose CDF is >= .01 (discrete quantiles).
double Power::score(int dp, double af, double sigma) const {
    if (!dp || !model) return 0;
    int lower = 0, upper = dp;
    while (lower < upper) {
        int mid = lower + (upper - lower) / 2;
        double cdf = af < 0 ? boost::math::ibeta(1 / sigma, double(mid + 1), 1 / (1 + sigma * .5 * dp))
                            : boost::math::ibetac(double(mid + 1), double(dp - mid), af);
        if (cdf < 0.01)
            lower = mid + 1;
        else
            upper = mid;
    }
    double mu = dp * model.error;
    double p = tail(lower, mu, model.sigma);
    if (p < 1e-300) {
        // First Holm rank. Start from the log PMF and sum the remaining
        // tail relative to it, retaining finite scores when R returns Inf.
        double r = 1 / model.sigma, y = lower;
        double logmass = log_gamma(y + r) - log_gamma(y + 1) - log_gamma(r) - r * std::log1p(mu / r) -
                         y * std::log1p(r / mu);
        double sum = 1, term = 1, ratio = mu / (mu + r);
        while (term > 1e-15 * sum) {
            term *= ratio * (y + r) / (y + 1);
            sum += term;
            ++y;
        }
        return -10 / std::log(10.) * (logmass + std::log(sum * (sorted.size() + 1)));
    }
    size_t rank = std::lower_bound(sorted.begin(), sorted.end(), p) - sorted.begin();
    double adjusted = std::min(1., std::max(prefix[rank], p * (sorted.size() + 1 - rank)));
    return adjusted == 1 ? 0 : -10 * std::log10(adjusted);
}
} // namespace ns
