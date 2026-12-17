// SPDX-License-Identifier: GPL-3.0-or-later
// Native implementation of bin/glm_rob_nb.r (Aeberhard, Foll & Delhomme).
#include "model.hpp"
#include "expectations.hpp"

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
constexpr double min_sigma = 1e-3, max_sigma = 10, tol = Fit::tolerance;
constexpr int iterations = 30;
struct Unresolved {};
using detail::log_gamma;
using detail::square;
using detail::weight;

double phred(double p) {
    return p >= 1 ? 0 : -10 * std::log10(std::max(p, 1e-100));
}

double tail(int y, double mu, double sigma) {
    if (!y) return 1;
    double r = 1 / sigma;
    return mu > r ? boost::math::ibetac(r, double(y), r / (mu + r))
                  : boost::math::ibeta(double(y), r, mu / (mu + r));
}

struct Group {
    int dp;
    size_t start, end;
    double mu;
};

template <bool legacy = true>
double dispersion_score(const std::vector<Group>& groups, const std::vector<Observation>& data,
                        double sigma, double* scale = nullptr) {
    const double r = 1 / sigma;
    double score = 0;
    for (auto g : groups) {
        double mu = g.mu, width = 3 * std::sqrt(mu * (1 + sigma * mu));
        double logp = -std::log1p(mu * sigma);
        double mean = (g.end - g.start) * detail::dispersion_mean(mu, sigma, legacy);
        score -= mean;
        if (scale) *scale += std::abs(mean);
        for (size_t i = g.start; i < g.end; ++i) {
            int y = data[i].ao;
            double delta = y - mu, w = weight(delta / width);
            if (!w) continue;
            double psi = 0;
            if (y < 16) {
                for (int j = 0; j < y; ++j) psi += 1 / (j + r);
            } else
                psi = boost::math::digamma(y + r) - boost::math::digamma(r);
            double contribution = w * (psi + logp - delta / (mu + r));
            score += contribution;
            if (scale) *scale += std::abs(contribution);
        }
    }
    return score;
}

double dispersion(const std::vector<Group>& groups, const std::vector<Observation>& data,
                  bool legacy) {
    auto f = [&](double s) {
        double score = dispersion_score(groups, data, s);
        if (!std::isfinite(score)) throw Unresolved{};
        return score;
    };
    double a = f(min_sigma), b = f(max_sigma);
    if (a == 0) return min_sigma;
    if (b == 0) return max_sigma;
    if ((a > 0) == (b > 0)) {
        if (legacy || a > 0) return min_sigma;
        static constexpr double grid[] = {
            0.0018, 0.0032, 0.0056, 0.01, 0.018, 0.032, 0.056, 0.1, 0.18, 0.32, 0.56, 1.0,
            1.33,   1.78,   2.37,   3.16, 4.22,  5.62,  6.81,  7.8, 8.5,  9.0,  9.4,  9.75};
        double prev_s = min_sigma, prev_f = a;
        for (double gs : grid) {
            double gf = f(gs);
            if (prev_f < 0 && gf >= 0) {
                if (gf == 0) return gs;
                boost::uintmax_t n = 50;
                auto r2 = boost::math::tools::toms748_solve(
                    f, prev_s, gs, prev_f, gf, [](double l, double h) { return h - l < 1e-8; }, n);
                return (r2.first + r2.second) * 0.5;
            }
            prev_s = gs;
            prev_f = gf;
        }
        return max_sigma;
    }
    boost::uintmax_t n = 50;
    auto root = boost::math::tools::toms748_solve(
        f, min_sigma, max_sigma, a, b, [](double l, double h) { return h - l < 1e-8; }, n);
    return (root.first + root.second) * 0.5;
}

// Solve for the log error rate at a fixed dispersion. The ratio is one
// weighted regression step, also a dimensionless measure of the residual.
double slope_step(std::vector<Group>& groups, const std::vector<Observation>& data, double beta,
                  double sigma) {
    double numer = 0, denom = 0, error = std::exp(beta);
    for (auto& g : groups) {
        double mu = g.mu = error * g.dp;
        double scale = 1 + sigma * mu, width = 5 * std::sqrt(mu * scale);
        auto m = detail::slope_moments(mu, sigma);
        double observed = 0;
        for (size_t i = g.start; i < g.end; ++i) {
            double delta = data[i].ao - mu;
            observed += weight(delta / width) * delta;
        }
        double n = g.end - g.start;
        numer += (observed - n * m.first) / scale;
        denom += n * m.second / (scale * scale);
    }
    return numer / denom;
}

template <class F> double root(F f, double a, double b, double x, double y) {
    boost::uintmax_t n = 64;
    auto interval = boost::math::tools::toms748_solve(
        f, a, b, x, y, [](double l, double h) { return h - l < 1e-10; }, n);
    return (interval.first + interval.second) * .5;
}

// Evaluate the discrete equations at the reported parameters. A positive
// score in 1/sigma at the lower sigma bound satisfies the constraint, as
// does a negative score at the upper bound. Only the excess is a residual.
void check_equations(std::vector<Group>& groups, const std::vector<Observation>& data, Fit& m) {
    double step = slope_step(groups, data, std::log(m.error), m.sigma);
    double scale = 0;
    double score = dispersion_score<false>(groups, data, m.sigma, &scale);
    if (!std::isfinite(step) || !std::isfinite(score) || !std::isfinite(scale) || !(scale > 0))
        throw Unresolved{};
    if (m.sigma == min_sigma) score = std::min(score, 0.);
    if (m.sigma == max_sigma) score = std::max(score, 0.);
    m.slope_residual = step;
    m.dispersion_residual = score / scale;
}

// Search from the robust initializer in the direction of the score. Accept
// a positive-to-negative crossing, or an outward step at the upper rate bound.
double slope(std::vector<Group>& groups, const std::vector<Observation>& data, double initial,
             double sigma, double known) {
    auto f = [&](double beta) {
        double step = slope_step(groups, data, beta, sigma);
        if (!std::isfinite(step)) throw Unresolved{};
        return step;
    };
    double a = initial, x = f(a);
    if (std::abs(x) < 1e-10) return a;
    double step = std::clamp(std::abs(x) * 1.25, .02, .5);
    for (int i = 0; i < 64; ++i) {
        if (a == 0 && x > 0) return a;
        double b = std::min(0., a + std::copysign(step, x));
        if (b == a || b < -60) throw Unresolved{};
        double y = f(b);
        if (std::abs(y) < 1e-10) return b;
        if ((x > 0) != (y > 0)) {
            // The second start often brackets the same root as the first.
            if (known >= std::min(a, b) && known <= std::max(a, b)) return known;
            double beta = x > 0 ? root(f, a, b, x, y) : root(f, b, a, y, x);
            if (std::abs(f(beta)) > 1e-7) throw Unresolved{};
            return beta;
        }
        step = std::min(.5, step * 2);
        a = b;
        x = y;
    }
    throw Unresolved{};
}

// With tied depths and only zero inside the slope window, both equations
// reduce to P(Y=0) = fraction of zeros. The dispersion is unidentified on
// this interval. Retain its two ends instead of treating roundoff as a root.
std::vector<Model> flat_interval(const std::vector<Observation>& data) {
    size_t zeros = std::count_if(data.begin(), data.end(), [](auto o) { return !o.ao; });
    if (!zeros || zeros == data.size()) return {};
    double log_rate = std::log1p(double(data.size() - zeros) / zeros);
    auto mean = [&](double s) { return std::expm1(log_rate * s) / s; };
    auto edge = [&](double s) {
        double mu = mean(s);
        return mu + 5 * std::sqrt(mu * (1 + s * mu)) - 1;
    };
    if (edge(min_sigma) >= 0) return {};
    double end = max_sigma;
    if (edge(end) > 0) end = root(edge, min_sigma, end, edge(min_sigma), edge(end));
    return {{mean(min_sigma) / data[0].dp, min_sigma, {}, {}}, {mean(end) / data[0].dp, end, {}, {}}};
}

struct ProfilePoint {
    double beta = 1; // outside the log-rate domain
    double score = 0;
};
constexpr int steps = 24;
using ProfileGrid = std::array<ProfilePoint, steps + 1>;

// Follow the dispersion score after solving the conditional slope. A positive
// score in r = 1/sigma points toward smaller sigma. Both endpoints may be
// admissible, even with no interior negative-to-positive crossing.
std::vector<Model> solve(std::vector<Group>& groups, const std::vector<Observation>& data,
                         double initial, std::vector<Model> found, bool& flat_profile,
                         ProfileGrid& grid) {
    double beta = 0;
    auto profile = [&](double sigma, ProfilePoint* point = nullptr) {
        beta = slope(groups, data, initial, sigma, point ? point->beta : 1.);
        if (point && beta == point->beta) {
            double rate = std::exp(beta);
            for (auto& g : groups) g.mu = rate * g.dp;
            return point->score;
        }
        double scale = 0;
        double score = dispersion_score<false>(groups, data, sigma, &scale);
        if (!(scale > 0) || !std::isfinite(score)) throw Unresolved{};
        if (point) *point = {beta, score / scale};
        return score / scale;
    };
    double flat = found.empty() ? 0 : found.back().sigma;
    if (flat == max_sigma) return found;
    auto accept = [&](double sigma) {
        // A redescending score can fit an isolated cluster. A background
        // solution must give positive slope weight to most observations.
        size_t active = 0;
        for (auto g : groups) {
            double width = 5 * std::sqrt(g.mu * (1 + sigma * g.mu));
            for (size_t j = g.start; j < g.end; ++j) active += std::abs(data[j].ao - g.mu) < width;
        }
        if (2 * active > data.size()) found.push_back({std::exp(beta), sigma, {}, {}});
    };
    // Six log-spaced intervals per decade. This is a bounded search, not
    // proof that an arbitrary redescending score has a unique solution.
    constexpr double eps = 1e-10;
    double prev = 0, lo = 0;
    bool near_flat = groups.size() > 1;
    if (flat > 0) {
        try {
            lo = profile(flat);
            prev = flat;
        } catch (const Unresolved&) {
            // Keep the analytical endpoints and resume at the next grid point.
        }
    }
    for (int i = 0; i <= steps; ++i) {
        double sigma = i == 0 ? min_sigma : (i == steps ? max_sigma : std::pow(10., i / 6. - 3));
        if (sigma <= flat) continue;
        double hi;
        try {
            hi = profile(sigma, &grid[i]);
        } catch (const Unresolved&) {
            near_flat = false;
            prev = 0;
            continue;
        }
        // Track the initial run of weakly identified dispersions. Keep its
        // endpoints as soon as two grid points qualify, then scan beyond it.
        if (near_flat) {
            double mu = groups.back().mu;
            near_flat = std::abs(hi) <= tol && mu + 5 * std::sqrt(mu * (1 + sigma * mu)) <= 1;
            if (near_flat && i == 1) {
                size_t zeros = std::count_if(data.begin(), data.end(), [](auto o) { return !o.ao; });
                near_flat = 2 * zeros > data.size();
            }
        }
        if (near_flat && i > 0) {
            flat_profile = true;
            found = {{std::exp(grid[0].beta), min_sigma, {}, {}}, {std::exp(beta), sigma, {}, {}}};
        } else if ((i == 0 && hi >= -eps) || (i == steps && hi <= eps)) {
            accept(sigma);
        } else if (prev && lo < -eps && hi >= 0) {
            try {
                auto f = [&](double t) { return profile(std::exp(t)); };
                double s = std::exp(root(f, std::log(prev), std::log(sigma), lo, hi));
                // Redescending weights can cause jumps between modes. A narrow
                // bracket alone is insufficient to identify a solution.
                if (std::abs(profile(s)) < 1e-7) accept(s);
            } catch (const Unresolved&) {
                // A failed bracket does not invalidate a separate verified root.
            }
        }
        lo = hi;
        prev = sigma;
    }
    return found;
}

void estimate(const std::vector<Observation>& data, int max_dp, Fit& result, Solver solver) {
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
    std::vector<Model> interval;
    if (solver != Solver::Legacy && groups.size() == 1) interval = flat_interval(data);
    result.flat = !interval.empty();
    if (solver == Solver::Profile) {
        ProfileGrid grid;
        auto models = solve(groups, data, std::log(initial), interval, result.flat, grid);
        double median = std::max(quantile(.5), .1 * af.size() / sum_dp);
        // Distinct conditional slope roots can coexist at the same dispersion.
        if (initial != median) {
            auto second = solve(groups, data, std::log(median), std::move(interval), result.flat, grid);
            for (auto& m : second) {
                auto same = [&](const Model& a) {
                    return std::abs(a.sigma - m.sigma) <= 1e-7 * m.sigma &&
                           std::abs(a.error - m.error) <= 1e-7 * m.error;
                };
                if (std::none_of(models.begin(), models.end(), same)) models.push_back(std::move(m));
            }
            std::sort(models.begin(), models.end(), [](const Model& a, const Model& b) {
                return a.sigma == b.sigma ? a.error < b.error : a.sigma < b.sigma;
            });
        }
        if (models.empty()) {
            result.status = FitStatus::Unresolved;
            return;
        }
        result.error = models.front().error;
        result.sigma = models.front().sigma;
        result.status = result.sigma == min_sigma   ? FitStatus::Lower
                        : result.sigma == max_sigma ? FitStatus::Upper
                                                    : FitStatus::Interior;
        result.alternatives.assign(models.begin() + 1, models.end());
        return;
    }
    sigma = std::clamp(sigma / data.size(), min_sigma, max_sigma);
    double beta = std::log(initial);
    for (int outer = 0; outer < iterations; ++outer) {
        double prev_sigma = sigma, prev_beta = beta;
        sigma = dispersion(groups, data, solver == Solver::Legacy);
        for (int inner = 0; inner < iterations; ++inner) {
            double old = beta, numer = 0, denom = 0;
            for (auto g : groups) {
                double mu = g.mu, v = mu * (1 + sigma * mu), width = 5 * std::sqrt(v);
                auto m = detail::slope_moments(mu, sigma, true);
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
            if (!(denom > 0) || !std::isfinite(denom)) throw Unresolved{};
            beta = numer / denom;
            if (!std::isfinite(beta)) throw Unresolved{};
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
    result.error = std::exp(std::min(0., beta));
    if (!(result.error > 0)) throw Unresolved{};
    result.status = solver == Solver::Compat ? FitStatus::Compat : FitStatus::Legacy;
    if (solver == Solver::Compat) check_equations(groups, data, result);
}
} // namespace

Fit fit(const std::vector<Observation>& obs, const ModelOptions& opt) {
    Fit result;
    size_t n = obs.size(), high = 0;
    int max_dp = 0, peak_ao = 0;
    double peak_af = 0;
    for (auto o : obs) {
        if (o.dp < 0 || o.ao < 0 || o.ro < 0 || o.ao > o.dp || o.ro > o.dp)
            throw std::runtime_error("invalid depth or allele count");
        peak_ao = std::max(peak_ao, o.ao);
        if (o.dp) peak_af = std::max(peak_af, double(o.ao) / o.dp);
        high += o.ao > .8 * o.dp;
        max_dp = std::max(max_dp, o.dp);
    }
    // Gate on the original ALT before inversion or excluding high-AF carriers.
    if (peak_ao < opt.min_ao || peak_af < opt.min_af) return result;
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
    int max_ao = 0, enough = 0, support = 0;
    double max_af = 0;
    for (auto o : obs) {
        o.ao = count(o);
        double af = o.dp ? double(o.ao) / o.dp : 0;
        if (result.extra && af > opt.extra_af) continue;
        support += o.ao > 0;
        max_af = std::max(max_af, af);
        max_ao = std::max(max_ao, o.ao);
        enough += o.dp > opt.min_dp;
        data.push_back(o);
    }
    if (enough < 10 || (!result.extra && (!max_ao || max_ao < opt.min_ao || max_af < opt.min_af)))
        return result;
    std::sort(data.begin(), data.end(), [&](auto a, auto b) {
        return a.dp == b.dp && opt.solver == Solver::Profile ? a.ao < b.ao : a.dp < b.dp;
    });
    size_t k = data.size();
    if (0.5 * (double(data[(k - 1) / 2].dp) + data[k / 2].dp) < opt.min_dp) return result;
    data.erase(data.begin(), std::find_if(data.begin(), data.end(), [](auto o) { return o.dp > 0; }));
    if (opt.solver == Solver::Profile && !max_ao) {
        result.status = FitStatus::NoBackground;
        return result;
    }
    result.zero_background = !max_ao && opt.solver == Solver::Compat;
    result.single_support = support == 1 && opt.solver != Solver::Legacy;
    try {
        estimate(data, max_dp, result, opt.solver);
    } catch (const Unresolved&) {
        // A numerical failure belongs to this allele. Input errors still fail the run.
        result.error = result.sigma = 0;
        result.status = FitStatus::Unresolved;
    }
    if (!result) return result;

    auto score = [&](Model& model) {
        model.p.reserve(n);
        for (auto o : obs) model.p.push_back(tail(count(o), model.error * o.dp, model.sigma));
        model.q.resize(n);
        if (opt.p_adjust == PAdjust::None) {
            for (size_t i = 0; i < n; ++i) model.q[i] = phred(model.p[i]);
            return;
        }
        std::vector<size_t> order(n);
        std::iota(order.begin(), order.end(), 0);
        std::sort(order.begin(), order.end(),
                  [&](size_t a, size_t b) { return model.p[a] < model.p[b]; });
        double adjusted = 1;
        for (size_t i = n; i > 0; --i) {
            size_t j = order[i - 1];
            adjusted = std::min(adjusted, model.p[j] * n / i);
            model.q[j] = phred(adjusted);
        }
    };
    score(result);
    for (auto& m : result.alternatives) score(m);
    return result;
}

std::pair<double, double> Fit::range(std::size_t sample) const {
    double lo = q[sample], hi = lo;
    for (auto& m : alternatives) {
        lo = std::min(lo, m.q[sample]);
        hi = std::max(hi, m.q[sample]);
    }
    return {lo, hi};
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

Power::Power(const Model& fit, PAdjust adjust) : model(fit), adjust_(adjust) {
    if (adjust_ != PAdjust::BH) return;
    sorted = fit.p;
    prefix.resize(sorted.size() + 1);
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
        double factor = adjust_ == PAdjust::BH ? sum * (sorted.size() + 1) : sum;
        return -10 / std::log(10.) * (logmass + std::log(factor));
    }
    if (adjust_ == PAdjust::None) return p >= 1 ? 0 : -10 * std::log10(p);
    size_t rank = std::lower_bound(sorted.begin(), sorted.end(), p) - sorted.begin();
    double adjusted = std::min(1., std::max(prefix[rank], p * (sorted.size() + 1 - rank)));
    return adjusted == 1 ? 0 : -10 * std::log10(adjusted);
}
} // namespace ns
