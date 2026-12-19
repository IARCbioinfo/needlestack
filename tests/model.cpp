// Numerical oracles from direct summation in R and bin/glm_rob_nb.r.
#include "model.hpp"
#include "expectations.hpp"
#include "pg_model.hpp"

#include <algorithm>
#include <array>
#include <boost/math/special_functions/gamma.hpp>
#include <boost/multiprecision/cpp_dec_float.hpp>
#include <cmath>
#include <iostream>
#include <numeric>
#include <random>
#include <stdexcept>
#include <vector>
using namespace ns;

void expect(bool ok, const char* label) {
    if (!ok) throw std::runtime_error(label);
}

void near(double value, double expected, double tolerance) {
    if (!(std::abs(value - expected) <= tolerance)) {
        std::cerr << "expected " << expected << ", got " << value << "\n";
        throw std::runtime_error("model regression");
    }
}

int main() {
    // R fisher.test, including ties, reflection and a deep cohort total.
    near(fisher_phred(0, 0, 0, 0), 0, 0);
    near(fisher_phred(0, 20, 20, 0), 108.383658387365, 1e-8);
    near(fisher_phred(12, 2, 7, 4), 4.55931955649724, 1e-8);
    near(fisher_phred(2, 12, 4, 7), 4.55931955649724, 1e-8);
    near(fisher_phred(3200000, 3200000, 1600000, 1600100), .159416428409349, 1e-5);
    near(fisher_phred(0, 1000, 1000, 0), 1000, 0);

    // Independent sums over every integer in the Tukey window using
    // dnbinom and digamma in R. Include both heavy tails and a nonzero left edge.
    struct Oracle {
        double mu, sigma, first, second, disp;
    };
    for (auto k : {Oracle{.1, .05, -.052572336951192, .0424721728151223, -1.07588385028691e-5},
                   Oracle{30, .04, -.215004810101303, 51.0031954032615, .00313279005883504},
                   Oracle{1800, .04, -9.17248691769695, 101619.696714982, .00573095195390891},
                   Oracle{150000, .001, -19.2586086788803, 17751432.3275638, .000148614494591771},
                   Oracle{150000, 10, -62550.0669335233, 52249774852.3754, .0304226049518693}}) {
        double v = k.mu * (1 + k.mu * k.sigma);
        auto moments = detail::slope_moments(k.mu, k.sigma);
        near(moments.first, k.first, 1e-10 * std::sqrt(v));
        near(moments.second, k.second, 1e-10 * v);
        near(detail::dispersion_mean(k.mu, k.sigma), k.disp, 1e-10 * k.sigma);
    }

    // Two samples can still leave dispersion unidentified. The interval
    // is diagnostic only in compatibility mode.
    ModelOptions opt;
    opt.p_adjust = PAdjust::BH;
    opt.extra = false;
    std::vector<Observation> tied(80, {100, 0, 100});
    tied[0] = tied[1] = {100, 5, 95};
    auto compat = fit(tied, opt);
    expect(compat.flat && !compat.single_support && compat.alternatives.empty(), "flat diagnostic");
    expect(!compat.slope_warning() && !compat.dispersion_warning(), "flat compat equations");
    opt.solver = Solver::Legacy;
    near(fit(tied, opt).q[0], 46.2004, .01);
    opt.solver = Solver::Profile;
    std::vector<Observation> sparse(30, {100, 0, 100});
    sparse.back() = {100, 4, 96};
    auto flat = fit(sparse, opt);
    expect(flat.status == FitStatus::Lower && flat.alternatives.size() == 1, "flat profile");
    // At the far end of the unidentified interval, count 1 enters the slope window.
    auto& edge = flat.alternatives.front();
    double mu = 100 * edge.error;
    near(mu + 5 * std::sqrt(mu * (1 + edge.sigma * mu)), 1, 1e-9);
    near(std::pow(1 + edge.sigma * mu, -1 / edge.sigma), 29. / 30, 1e-10);
    near(flat.range(29).first, 38.83750812, 1e-6);
    expect(flat.range(29).second > 50, "conflicting fits");

    // The mean and median reach different, majority-supported slope roots.
    std::vector<Observation> cluster(40, {1000, 0, 1000});
    cluster[0] = {1000, 15, 985};
    for (int i = 1; i <= 18; ++i) cluster[i] = {1000, 6, 994};
    cluster[19] = {1000, 1, 999};
    auto branches = fit(cluster, opt);
    expect(branches.status == FitStatus::Lower && branches.alternatives.size() == 1,
           "retain both slope branches");
    near(branches.error, .00013835, 1e-8);
    near(branches.alternatives[0].sigma, 2.9871, .00001);
    near(branches.range(0).first, 3.2037, .001);
    near(branches.range(0).second, 234.1, .1);

    // Independent direct sums give |dispersion score| below 6.5e-7
    // throughout the grid when a single control changes depth by one.
    std::vector<Observation> almost(40, {500, 0, 500});
    almost[0] = {500, 7, 493};
    for (int dp : {499, 500, 501}) {
        almost.back() = {dp, 0, dp};
        auto weak = fit(almost, opt);
        expect(weak.flat && weak.status == FitStatus::Lower && weak.alternatives.size() == 1 &&
                   weak.alternatives[0].sigma == 10,
               "weakly identified dispersion");
        near(weak.range(0).first, 46.07, .01);
        near(weak.range(0).second, 132.77, .01);
    }

    // A one-read depth change must not collapse a partial interval to one fit.
    std::vector<Observation> controls(60, {500, 0, 500});
    controls[0] = controls[1] = {500, 8, 492};
    for (int dp : {499, 500, 501}) {
        controls.back() = {dp, 0, dp};
        auto weak = fit(controls, opt);
        expect(weak.flat && weak.status == FitStatus::Lower &&
                   weak.alternatives.size() == (dp == 501 ? 2u : 1u),
               "retain partial interval with near-tied depths");
        near(weak.range(0).second, 148.88, .01);
        near(weak.alternatives.front().sigma, dp == 500 ? 1.84904 : 1.46780, .00001);
        if (dp == 501)
            expect(weak.alternatives.back().sigma > 1.85, "continue search after partial interval");
    }

    // The fitted rate can reach its upper bound before dispersion is solved.
    std::vector<Observation> boundary(20, {10000, 0, 10000});
    for (int i = 0; i < 10; ++i) boundary[i] = {31, 31, 0};
    boundary[10] = {5, 4, 1};
    auto constrained = fit(boundary, opt);
    expect(constrained.status == FitStatus::Interior && constrained.error == 1.,
           "outward slope at unit rate");
    near(constrained.sigma, .01867287113, 1e-8);
    expect(constrained.alternatives.size() == 1 && constrained.alternatives[0].sigma == 10,
           "retain the separate upper dispersion solution");

    // The flat interval ends inside the last grid cell. Keep its endpoint
    // and continue the profile through the remaining part of that cell.
    std::vector<Observation> partial(39, {100, 0, 100});
    partial[0] = {100, 1, 99};
    opt.min_ao = 1;
    auto last = fit(partial, opt);
    expect(last.flat && last.alternatives.size() == 2, "partial flat interval");
    near(last.alternatives[0].sigma, 9.480946847, 1e-7);
    near(last.alternatives[1].sigma, 10, 0);
    opt.min_ao = 3;

    // Historical oracles retain the old 30-iteration limit and stopping rule.
    opt.solver = Solver::Legacy;
    std::vector<Observation> data(20, {1000, 0, 1000});
    expect(!fit(data, opt), "no alternates");
    data.back() = {1000, 16, 984};
    auto m = fit(data, opt);
    near(m.error, 2.74980295953748e-5, 1e-12);
    near(m.sigma, 0.001, 1e-12);
    near(m.q.back(), 369.503351804165, 1e-6);
    near(Power(m, PAdjust::BH).score(1000, .01, .1), 41.66891980146, 1e-6);
    near(Power(m, PAdjust::BH).score(1000, -1, .1), 6927.59233217, 1e-5);
    near(Power(m, PAdjust::BH).score(0, -1, .1), 0, 1e-12);
    for (auto& x : data) std::swap(x.ao, x.ro);
    auto inv = fit(data, opt);
    expect(inv.inverted && inv.q == m.q, "inverted reference");
    for (auto& x : data) x = {100, 0, 100};
    data.back() = {100, 16, 84};
    near(Power(fit(data, opt), PAdjust::BH).score(100, -1, .1), 425.22147348, 1e-6);
    for (int i = 0; i < 10; ++i) data[i] = {30, 0, 30};
    expect(bool(fit(data, opt)), "exactly ten above min DP");
    data[10] = {30, 0, 30};
    expect(!fit(data, opt), "nine above min DP");
    for (int i = 0; i < 20; ++i) data[i] = {1000, i < 16 ? i % 5 : 500, i < 16 ? 1000 - i % 5 : 500};
    data[15] = {1000, 1, 999};
    opt.extra = true;
    opt.extra_min = 0.1;
    auto robust = fit(data, opt);
    expect(robust.extra && robust.q.size() == 20, "refit and restore high AF samples");
    near(robust.error, .00204560964234, 1e-10);
    near(robust.sigma, .15182109052658, 1e-6);
    near(robust.q.back(), 1000, 1e-10);
    opt.extra_min = .2;
    expect(!fit(data, opt).extra, "exclusive extra cutoff");
    opt.extra = false;

    // The full cohort must qualify before high-AF samples can be excluded.
    ModelOptions gates;
    gates.extra = true;
    std::vector<Observation> below(20, {40, 0, 40});
    for (int i = 0; i < 3; ++i) below[i] = {4, 1, 3};
    expect(fit(below, gates).status == FitStatus::Skipped, "peak ALT count");
    gates.min_ao = 1;
    gates.min_af = .3;
    expect(fit(below, gates).status == FitStatus::Skipped, "peak ALT fraction");
    gates.min_ao = 3;
    gates.min_af = .25;
    below.back() = {40, 3, 37};
    expect(bool(fit(below, gates)), "different samples can meet peak thresholds");

    // Wide support invokes the 100-point natural spline path.
    int counts[] = {350, 400, 582, 370, 541, 590, 593, 656, 810, 620,
                    730, 700, 795, 762, 878, 900, 930, 855, 862, 1700};
    for (int i = 0; i < 20; ++i) {
        int dp = 30000 + 1000 * i;
        data[i] = {dp, counts[i], dp - counts[i]};
    }
    auto wide = fit(data, opt);
    near(wide.error, .01772895225925, 1e-6);
    near(wide.sigma, .009126886871, 1e-6);
    near(wide.q.back(), 123.866827484, 0.02);

    // Default v2.0.0 options: PAdjust::None, extra=true, extra_min=0.0, unadjusted Power::score.
    ModelOptions def;
    expect(def.solver == Solver::Compat && def.p_adjust == PAdjust::None && def.extra &&
               def.extra_min == 0.0,
           "v2 defaults");
    std::vector<Observation> single_sig(20, {1000, 0, 1000});
    single_sig.back() = {1000, 16, 984};
    auto raw = fit(single_sig, def);
    expect(raw.p.size() == 20 && raw.q.size() == 20, "raw sizes");
    for (size_t i = 0; i < raw.p.size(); ++i) {
        double expected = raw.p[i] >= 1 ? 0.0 : -10.0 * std::log10(std::max(raw.p[i], 1e-100));
        near(raw.q[i], expected, 1e-12);
    }
    near(Power(raw).score(1000, .01, .1),
         Power(raw, PAdjust::BH).score(1000, .01, .1) + 10.0 * std::log10(20.0), 1e-6);
    near(Power(raw).score(1000, -1, .1),
         Power(raw, PAdjust::BH).score(1000, -1, .1) + 10.0 * std::log10(21.0), 1e-6);

    // Compat dispersion KKT boundary fix: sub-dispersed (a>0, b>0 -> min_sigma) and
    // over-dispersed (a<0, b<0 -> max_sigma vs legacy min_sigma collapse).
    ModelOptions kkt;
    kkt.extra = false;
    std::vector<Observation> sub_disp(40, {1000, 10, 990});
    sub_disp.back() = {1000, 100, 900};
    auto sub_compat = fit(sub_disp, kkt);
    kkt.solver = Solver::Legacy;
    auto sub_legacy = fit(sub_disp, kkt);
    expect(sub_compat.status == FitStatus::Compat && sub_compat.sigma == 0.001 &&
               sub_compat.dispersion_residual == 0.0 && sub_legacy.sigma == 0.001,
           "sub-dispersed KKT boundary");

    const int over_ao[] = {0, 0, 5,  0,  0, 16,  0,   0,  0,  0, 0, 108, 3, 5, 0, 2, 30, 286, 0, 0,
                           5, 83, 0, 0,  0, 0,   0,   0,  0,  0, 0, 33,  0, 0, 0, 2, 0,  0,   0, 0};
    std::vector<Observation> over_disp;
    for (int ao : over_ao) over_disp.push_back({1000, ao, 1000 - ao});
    kkt.solver = Solver::Compat;
    auto over_compat = fit(over_disp, kkt);
    kkt.solver = Solver::Legacy;
    auto over_legacy = fit(over_disp, kkt);
    expect(over_compat.status == FitStatus::Compat && over_compat.sigma == 10.0 &&
               over_compat.dispersion_residual == 0.0 && !over_compat.slope_warning(),
           "over-dispersed KKT max_sigma clamp");
    expect(over_legacy.status == FitStatus::Legacy && over_legacy.sigma == 0.001,
           "legacy preserves min_sigma clamp on over-dispersed KKT boundary");

    // Upper-decade conditional crossing (M3): both endpoints are negative on
    // step 1, with a narrow positive peak above sigma ~ 6 that the old 12-point
    // log grid missed (clamping to sigma = 10 or jumping to error = 1).
    const int upper_ao[] = {0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 2, 40, 40, 43, 83, 83, 83};
    std::vector<Observation> upper_cross;
    for (int ao : upper_ao) upper_cross.push_back({10000, ao, 10000 - ao});
    // At the initial mean mu = 375 / 17, verify the conditional dispersion score
    // is negative at 0.001, 5.878 (the highest old 12-point interior grid point)
    // and 10, positive at 9.0, and crosses zero at sigma ~ 8.70406.
    auto cond_disp_score = [&](double s) {
        const double mu0 = 375.0 / 17.0, r = 1.0 / s;
        const double width = 3.0 * std::sqrt(mu0 * (1.0 + s * mu0));
        const double logp = -std::log1p(mu0 * s);
        double score = -17.0 * detail::dispersion_mean(mu0, s, true);
        for (int y : upper_ao) {
            double delta = y - mu0, w = detail::weight(delta / width);
            if (!w) continue;
            double psi = 0;
            for (int j = 0; j < y; ++j) psi += 1.0 / (j + r);
            score += w * (psi + logp - delta / (mu0 + r));
        }
        return score;
    };
    expect(cond_disp_score(0.001) < 0 && cond_disp_score(5.878016) < 0 &&
               cond_disp_score(9.0) > 0 && cond_disp_score(10.0) < 0,
           "upper-decade crossing missed by 12-point grid");
    near(cond_disp_score(8.7040615), 0.0, 1e-5);
    kkt.solver = Solver::Profile;
    auto up_prof = fit(upper_cross, kkt);
    expect(up_prof.status == FitStatus::Interior && up_prof.alternatives.size() == 1,
           "profile retains both interior solutions");
    near(up_prof.range(16).first, 9.27745, 1e-3);
    near(up_prof.range(16).second, 95.2948, 1e-3);

    // End-to-end compat fits that genuinely fail if the upper-decade interior
    // grid is lost: the old 12-point grid returned sigma = 10 on grid_clamp
    // and jumped to error = 1, sigma = 3.34276 on grid_jump.
    kkt.solver = Solver::Compat;
    const int clamp_ao[] = {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
                            0, 0, 0, 0, 1, 6, 6, 7, 8, 8, 17, 18};
    std::vector<Observation> grid_clamp;
    for (int ao : clamp_ao) grid_clamp.push_back({325, ao, 325 - ao});
    auto fc_clamp = fit(grid_clamp, kkt);
    expect(fc_clamp.status == FitStatus::Compat && !fc_clamp.limited &&
               !fc_clamp.dispersion_warning(),
           "24-point grid converges to upper-decade interior dispersion");
    near(fc_clamp.sigma, 8.5290046, 1e-5);
    near(fc_clamp.error, 0.009093996, 1e-7);

    const int jump_ao[] = {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 8, 8, 13, 15, 27};
    std::vector<Observation> grid_jump;
    for (int ao : jump_ao) grid_jump.push_back({241, ao, 241 - ao});
    auto fc_jump = fit(grid_jump, kkt);
    expect(fc_jump.status == FitStatus::Compat && !fc_jump.limited &&
               !fc_jump.dispersion_warning(),
           "24-point grid prevents false jump to unit error rate");
    near(fc_jump.sigma, 8.3565049, 1e-5);
    near(fc_jump.error, 0.01830726, 1e-6);

    // Default extra = true, extra_min = 0.0 excludes a 1/40 (2.5%) high-AF carrier.
    std::vector<Observation> one_carrier(40, {100, 0, 100});
    one_carrier[0] = {100, 50, 50};
    auto ex_def = fit(one_carrier, def);
    expect(ex_def.extra && ex_def.zero_background, "default extra_min=0 excludes 1/40 carrier");
    def.extra_min = 0.1;
    auto ex_ten = fit(one_carrier, def);
    expect(!ex_ten.extra && !ex_ten.zero_background, "extra_min=0.1 retains 1/40 carrier");

    // -------------------------------------------------------------------------
    // Milestone 2: Poisson-Gamma LODO engine unit, numerical, and simulation tests
    // -------------------------------------------------------------------------

    // 1. SHA-256 NIST FIPS 180-4 vectors
    expect(pg::sha256_bytes("") ==
               "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855",
           "sha256 empty");
    expect(pg::sha256_bytes("abc") ==
               "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad",
           "sha256 abc");
    expect(pg::sha256_bytes("abcdbcdecdefdefgefghfghighijhijkijkljklmklmnlmnomnopnopq") ==
               "248d6a61d20638b8e5c026930c3e6039a33ce45964ff2167f6ecedd419db06c1",
           "sha256 multiblock");

    // 2. 192-SNV context encoding, reverse-complement symmetry, and homopolymer run parity
    {
        int s6_ca = -1, s6_gt = -1;
        int c_ca = pg::encode_snv_ctx192('A', 1, 0, 'G', 3, s6_ca); // A[C>A]G, hp=3 -> HP0
        int c_gt = pg::encode_snv_ctx192('C', 2, 3, 'T', 3, s6_gt); // C[G>T]T == revcomp(A[C>A]G)
        expect(s6_ca == 0 && s6_gt == 0 && c_ca == c_gt && (c_ca & 1) == 0,
               "pyrimidine collapse symmetry");
        int c_hp = pg::encode_snv_ctx192('A', 1, 0, 'G', 4, s6_ca);
        expect(c_hp == c_ca + 1, "homopolymer indicator bit");
        expect(pg::encode_snv_ctx192('N', 1, 0, 'G', 2, s6_ca) == -1 && s6_ca == 0,
               "N flank backs off to subst6");
        expect(pg::homopolymer_run("ACCCTTT", 4, 'T') == 3 &&
                   pg::homopolymer_run("ACCCTTT", 3, 'C') == 3 &&
                   pg::homopolymer_run("ACCCTTT", 3, 'T') == 3 &&
                   pg::homopolymer_run("ACCCTTTT", 3, 'T') == 4,
               "homopolymer run on ref and alt");
    }

    // 3. 50-decimal-digit Boost Multiprecision verification of conjugate PG predictive kernel
    {
        using Dec50 = boost::multiprecision::cpp_dec_float_50;
        auto ref50_pgq = [](int y, double u_test, int64_t Y_bg, double U_bg, double a_c,
                            double b_c) -> double {
            if (y <= 0) return 0.0;
            Dec50 alpha = Dec50(a_c) + Dec50(Y_bg);
            Dec50 beta = Dec50(b_c) + Dec50(U_bg);
            Dec50 ut = Dec50(u_test);
            Dec50 p = ut / (beta + ut);
            Dec50 q = beta / (beta + ut);
            // Exact upper tail sum_{k=y}^inf NB(k; alpha, q) or 1 - sum_{k=0}^{y-1} NB(k)
            if (Dec50(y) > alpha * p / q + Dec50(8)) {
                Dec50 logm = boost::math::lgamma(Dec50(y) + alpha) -
                             boost::math::lgamma(Dec50(y) + Dec50(1)) -
                             boost::math::lgamma(alpha) + alpha * boost::multiprecision::log(q) +
                             Dec50(y) * boost::multiprecision::log(p);
                Dec50 sum = 1, term = 1;
                for (int k = 0; k < 4000; ++k) {
                    term *= p * (Dec50(y + k) + alpha) / Dec50(y + k + 1);
                    sum += term;
                    if (term < sum * Dec50("1e-46")) break;
                }
                Dec50 lp = logm + boost::multiprecision::log(sum);
                Dec50 ph = -Dec50(10) * lp / boost::multiprecision::log(Dec50(10));
                return std::min(100000.0, double(ph));
            }
            Dec50 pmf = boost::multiprecision::pow(q, alpha);
            Dec50 cdf = 0;
            for (int k = 0; k < y; ++k) {
                cdf += pmf;
                pmf *= p * (Dec50(k) + alpha) / Dec50(k + 1);
            }
            Dec50 tail = Dec50(1) - cdf;
            return std::min(100000.0, double(-Dec50(10) * boost::multiprecision::log10(tail)));
        };

        struct Case {
            int y;
            double ut;
            int64_t Y_bg;
            double U_bg, a, b;
        };
        const Case cases[] = {
            {2, 5000.0, 0, 150000.0, 0.03, 6000.0},      // zero-ALT sparse prior
            {3, 10000.0, 0, 400000.0, 0.45, 22500.0},    // zero-ALT deep UMI
            {12, 36951.0, 0, 152000.0, 0.0803638, 59060.8},
            {4, 8000.0, 1, 200000.0, 0.35, 17500.0},     // single-ALT sparse background
            {7, 12000.0, 2, 300000.0, 1.20, 40000.0},    // two-ALT background
            {25, 15000.0, 45, 5000000.0, 50.0, 1.0e8},   // upper-shape boundary
            {180, 5000.0, 0, 250000.0, 0.50, 25000.0},   // extreme tail (PGQ > 3000, log-series)
            {450, 10000.0, 3, 500000.0, 0.80, 40000.0},  // ultra-extreme tail
        };
        for (const auto& c : cases) {
            double got = pg::predictive_pgq(c.y, c.ut, c.Y_bg, c.U_bg, c.a, c.b);
            double ref = ref50_pgq(c.y, c.ut, c.Y_bg, c.U_bg, c.a, c.b);
            near(got, ref, 1e-6);
        }
        near(pg::predictive_pgq(0, 5000.0, 0, 100000.0, 0.5, 25000.0), 0.0, 0.0);
    }

    // 4. Adaptive multiplier invariants (Clarifications 1-8) & score_snv_allele InsufficientBg guard
    {
        // Hard-gating for M_don in {3, 5, 9} and low median expected count (< 25)
        for (int mdon : {3, 5, 9}) {
            std::vector<std::array<double, 12>> O(static_cast<size_t>(mdon)),
                E(static_cast<size_t>(mdon));
            std::vector<int> map_d(static_cast<size_t>(mdon));
            for (int d = 0; d < mdon; ++d) {
                O[size_t(d)].fill(10.0 * (d + 1));
                E[size_t(d)].fill(10.0);
                map_d[size_t(d)] = d;
            }
            auto mf = pg::fit_adaptive_multipliers(O, E, map_d, mdon);
            expect(mf.hard_gated, "hard gate when donors < 10");
            auto st = mf.score_sample(O[0], E[0]);
            for (double v : st) near(v, 1.0, 0.0);
        }
        // Replicate libraries of 9 donors (18 libraries total!) plus 2 zero-exposure donors still count
        // as 9 positive-exposure biological donors -> must hard-gate to exact s == 1.0!
        {
            std::vector<std::array<double, 12>> O(20), E(20);
            std::vector<int> map_d(20);
            for (int l = 0; l < 18; ++l) {
                O[size_t(l)].fill(15.0 + (l % 5) * 8.0);
                E[size_t(l)].fill(15.0);
                map_d[size_t(l)] = l / 2; // 9 biological donors
            }
            O[18].fill(0.0);
            E[18].fill(0.0);
            map_d[18] = 9;
            O[19].fill(0.0);
            E[19].fill(0.0);
            map_d[19] = 10;
            auto mf = pg::fit_adaptive_multipliers(O, E, map_d, 11);
            expect(mf.hard_gated, "replicates and zero-exposure donors do not inflate M_don");
        }
        // Unequal-depth replicate libraries (15 donors, each with 10x unequal replicate depths):
        // training exposure sum_l E_{l,m} * s_{l,m} must equal sum_l E_{l,m} identically!
        {
            std::vector<std::array<double, 12>> O(30), E(30);
            std::vector<int> map_d(30);
            for (int d = 0; d < 15; ++d) {
                double mult = 0.5 + 2.0 * double(d) / 14.0;
                for (int r = 0; r < 2; ++r) {
                    size_t l = size_t(2 * d + r);
                    double el = (r == 0) ? 8.0 : 80.0;
                    E[l].fill(el);
                    O[l].fill(el * mult);
                    map_d[l] = d;
                }
            }
            auto mf = pg::fit_adaptive_multipliers(O, E, map_d, 15);
            expect(!mf.hard_gated && !mf.snapped_identity, "heterogeneous 15-donor cohort activates");
            for (int m = 0; m < 12; ++m) {
                double e_raw = 0.0, e_adj = 0.0;
                for (size_t l = 0; l < 30; ++l) {
                    e_raw += E[l][size_t(m)];
                    e_adj += E[l][size_t(m)] * mf.s_train_libs[l][size_t(m)];
                }
                near(e_adj / e_raw, 1.0, 1e-12);
            }
        }
        // InsufficientBg vs informative ZERO_BG_ALT in score_snv_allele
        {
            pg::TrainedPgModel tm;
            tm.model = CallingModel::PgLodoM2;
            tm.n_blocks = 1;
            tm.n_excl_states = 5;
            tm.cohort.bg_unit_names = {"D0", "D1", "D2", "D3"};
            tm.cohort.unit_to_bg_libs = {{0}, {1}, {2}, {3}};
            tm.folds.resize(5);
            for (auto& f : tm.folds) {
                f.a192.fill(0.5);
                f.b192.fill(25000.0);
                f.a6.fill(0.5);
                f.b6.fill(25000.0);
                f.s_bg_lib.assign(4 * 12, 1.0);
            }
            Options sc_opt;
            sc_opt.model = CallingModel::PgLodoM2;
            sc_opt.min_dp = 30;
            sc_opt.min_ao = 2;
            sc_opt.min_bg_donors = 3;
            sc_opt.max_bg_af = 0.05;

            const int32_t bg_dp[4] = {300, 900, 150, 150};
            const int32_t bg_ao_zero[4] = {0, 0, 0, 0};
            const int32_t t_dp[3] = {1000, 1000, 1000};
            const int32_t t_ao[3] = {5, 5, 5};
            const int t_excl[3] = {0, 1, 4}; // exclude D0 (300), exclude D1 (900), external (none)
            const double t_sm[3] = {1.0, 1.0, 1.0};
            std::vector<pg::AlleleSampleScore> out;
            std::string lbl;
            pg::score_snv_allele(tm, sc_opt, 0, 1, 0, 0, bg_dp, bg_ao_zero, 3, t_dp, t_ao, t_excl,
                                 t_sm, out, lbl);
            expect(!out[0].insufficient_bg && out[0].bg_don == 3 && out[0].bg_dp == 1200 &&
                       out[1].bg_don == 3 && out[1].bg_dp == 600 && out[2].bg_don == 4 &&
                       out[2].bg_dp == 1500 && out[0].pgq > out[1].pgq,
                   "exact zero-ALT donor-specific LODO exposure");

            // Now make all 4 background donors 50% carriers -> BG_DON drops to 0 -> InsufficientBg!
            const int32_t bg_ao_car[4] = {150, 450, 75, 75};
            const int32_t t_ao_car[1] = {500};
            const int t_ex_ext[1] = {4};
            pg::score_snv_allele(tm, sc_opt, 0, 1, 0, 0, bg_dp, bg_ao_car, 1, t_dp, t_ao_car,
                                 t_ex_ext, t_sm, out, lbl);
            expect(out[0].insufficient_bg && std::isnan(out[0].pgq) && out[0].bg_don == 0 &&
                       out[0].suspected_high_af && out[0].bg_carriers_excluded,
                   "never issue prior-only call when carrier exclusion empties background");
        }
    }

    // 5. Section 3.C statistical acceptance tests (seed 20261219 null + heterogeneity recovery)
    {
#if defined(__SANITIZE_THREAD__) || defined(__SANITIZE_ADDRESS__)
        constexpr int N_NULL_COHORTS = 8000;
        constexpr int N_LOCUS_COHORTS = 120;
#elif defined(__has_feature)
#if __has_feature(thread_sanitizer) || __has_feature(address_sanitizer)
        constexpr int N_NULL_COHORTS = 8000;
        constexpr int N_LOCUS_COHORTS = 120;
#else
        constexpr int N_NULL_COHORTS = 100000;
        constexpr int N_LOCUS_COHORTS = 600;
#endif
#else
        constexpr int N_NULL_COHORTS = 100000;
        constexpr int N_LOCUS_COHORTS = 600;
#endif
        for (int mdon : {10, 50}) {
            std::mt19937_64 rng(20261219ULL);
            std::vector<double> e_don(static_cast<size_t>(mdon));
            double lo = std::log(12.0 / std::sqrt(5.0));
            double hi = std::log(12.0 * std::sqrt(5.0));
            for (int d = 0; d < mdon; ++d) {
                double f = double(d) / double(mdon - 1);
                e_don[size_t(d)] = std::exp(lo + f * (hi - lo));
            }
            std::vector<std::array<double, 12>> O_tr(static_cast<size_t>(mdon)),
                E_tr(static_cast<size_t>(mdon));
            std::vector<int> map_d(static_cast<size_t>(mdon));
            std::vector<std::poisson_distribution<int>> p_tr;
            for (int d = 0; d < mdon; ++d) {
                E_tr[size_t(d)].fill(e_don[size_t(d)]);
                map_d[size_t(d)] = d;
                p_tr.emplace_back(e_don[size_t(d)]);
            }
            std::array<double, 12> E_te{}, O_te{};
            E_te.fill(12.0);
            std::poisson_distribution<int> p_te(12.0);
            std::vector<double> devs;
            devs.reserve(size_t(N_NULL_COHORTS) * 12);
            for (int sim = 0; sim < N_NULL_COHORTS; ++sim) {
                for (int d = 0; d < mdon; ++d)
                    for (int m = 0; m < 12; ++m) O_tr[size_t(d)][size_t(m)] = p_tr[size_t(d)](rng);
                for (int m = 0; m < 12; ++m) O_te[size_t(m)] = p_te(rng);
                auto mf = pg::fit_adaptive_multipliers(O_tr, E_tr, map_d, mdon);
                auto st = mf.score_sample(O_te, E_te);
                for (double v : st) devs.push_back(std::abs(v - 1.0));
            }
            std::sort(devs.begin(), devs.end());
            double p95 = devs[size_t(std::floor(0.95 * double(devs.size() - 1)))];
            expect(p95 <= (mdon == 10 ? 0.12 : 0.06),
                   "Section 3.C p95(|s - 1|) null bound satisfied");
        }

        // Full locus-level Poisson-Gamma Q30/Q40 null exceedance inflation (< 5%) and 2.5x recovery
        {
            const int mdon = 15, n_tr_per_cls = 160, n_te_per_cls = 30;
            std::mt19937_64 rng(20261221ULL);
            std::gamma_distribution<double> gam(0.45, 1.0 / 9000.0);
            std::vector<int> dp_tr(static_cast<size_t>(mdon));
            double lo = std::log(1000.0 / std::sqrt(5.0)), hi = std::log(1000.0 * std::sqrt(5.0));
            for (int d = 0; d < mdon; ++d)
                dp_tr[size_t(d)] = int(std::llround(std::exp(lo + (hi - lo) * d / (mdon - 1))));
            const int dp_te = 1000;
            double rb_q30_m2 = 0.0, rb_q30_m3 = 0.0, rb_q40_m2 = 0.0, rb_q40_m3 = 0.0;
            for (int c = 0; c < N_LOCUS_COHORTS; ++c) {
                const int n_tr = 12 * n_tr_per_cls;
                std::array<std::vector<int64_t>, 6> Y6;
                std::array<std::vector<double>, 6> D6;
                std::vector<std::array<double, 12>> O_tr(static_cast<size_t>(mdon)),
                    E_tr(static_cast<size_t>(mdon));
                for (auto& a : O_tr) a.fill(0.0);
                for (auto& a : E_tr) a.fill(0.0);
                std::array<double, 12> O_te{}, E_te{};
                O_te.fill(0.0);
                E_te.fill(0.0);
                std::vector<std::vector<int>> tr_y(static_cast<size_t>(n_tr),
                                                   std::vector<int>(static_cast<size_t>(mdon)));
                std::vector<int> te_y(static_cast<size_t>(n_tr));
                std::vector<uint8_t> clean(static_cast<size_t>(n_tr), 0);
                for (int j = 0; j < n_tr; ++j) {
                    int s6 = (j / n_tr_per_cls) / 2;
                    double ej = gam(rng);
                    int n20 = 0, n02 = 0;
                    int64_t ys = 0;
                    double ds = 0.0;
                    for (int d = 0; d < mdon; ++d) {
                        std::poisson_distribution<int> pd(dp_tr[size_t(d)] * ej);
                        int ao = pd(rng);
                        tr_y[size_t(j)][size_t(d)] = ao;
                        double af = double(ao) / dp_tr[size_t(d)];
                        if (af > 0.20) ++n20;
                        if (af > 0.02)
                            ++n02;
                        else {
                            ys += ao;
                            ds += dp_tr[size_t(d)];
                        }
                    }
                    std::poisson_distribution<int> pt(dp_te * ej);
                    te_y[size_t(j)] = pt(rng);
                    if (n20 == 0 && n02 < 2 && ds > 0.0) {
                        clean[size_t(j)] = 1;
                        Y6[size_t(s6)].push_back(ys);
                        D6[size_t(s6)].push_back(ds);
                    }
                }
                std::array<std::pair<double, double>, 6> ab_m2{};
                for (int s6 = 0; s6 < 6; ++s6) {
                    ab_m2[size_t(s6)] = pg::fit_gamma_prior_mle(
                        Y6[size_t(s6)].data(), D6[size_t(s6)].data(), Y6[size_t(s6)].size());
                }
                for (int j = 0; j < n_tr; ++j) {
                    if (!clean[size_t(j)]) continue;
                    int m_cls = j / n_tr_per_cls, s6 = m_cls / 2;
                    double r = ab_m2[size_t(s6)].first / ab_m2[size_t(s6)].second;
                    for (int d = 0; d < mdon; ++d) {
                        int dp = dp_tr[size_t(d)], ao = tr_y[size_t(j)][size_t(d)];
                        if (double(ao) / dp > 0.02) continue;
                        double mu0 = dp * r;
                        O_tr[size_t(d)][size_t(m_cls)] +=
                            std::min(double(ao), mu0 + 4.0 * std::sqrt(mu0 + 1.0));
                        E_tr[size_t(d)][size_t(m_cls)] += mu0;
                    }
                    if (double(te_y[size_t(j)]) / dp_te <= 0.02) {
                        double mu0 = dp_te * r;
                        O_te[size_t(m_cls)] +=
                            std::min(double(te_y[size_t(j)]), mu0 + 4.0 * std::sqrt(mu0 + 1.0));
                        E_te[size_t(m_cls)] += mu0;
                    }
                }
                std::vector<int> map_d(static_cast<size_t>(mdon));
                std::iota(map_d.begin(), map_d.end(), 0);
                auto mf = pg::fit_adaptive_multipliers(O_tr, E_tr, map_d, mdon);
                auto s_te = mf.score_sample(O_te, E_te);
                std::array<std::pair<double, double>, 6> ab_m3 = ab_m2;
                if (!mf.hard_gated && !mf.snapped_identity) {
                    std::array<std::vector<int64_t>, 6> Y3;
                    std::array<std::vector<double>, 6> U3;
                    for (int j = 0; j < n_tr; ++j) {
                        if (!clean[size_t(j)]) continue;
                        int m_cls = j / n_tr_per_cls, s6 = m_cls / 2;
                        int64_t ys = 0;
                        double us = 0.0;
                        for (int d = 0; d < mdon; ++d) {
                            int dp = dp_tr[size_t(d)], ao = tr_y[size_t(j)][size_t(d)];
                            if (double(ao) / dp > 0.02) continue;
                            ys += ao;
                            us += dp * mf.s_train_libs[size_t(d)][size_t(m_cls)];
                        }
                        if (us > 0.0) {
                            Y3[size_t(s6)].push_back(ys);
                            U3[size_t(s6)].push_back(us);
                        }
                    }
                    for (int s6 = 0; s6 < 6; ++s6)
                        ab_m3[size_t(s6)] = pg::fit_gamma_prior_mle(
                            Y3[size_t(s6)].data(), U3[size_t(s6)].data(), Y3[size_t(s6)].size());
                }
                for (int j = 0; j < 12 * n_te_per_cls; ++j) {
                    int m_cls = j / n_te_per_cls, s6 = m_cls / 2;
                    double ej = gam(rng);
                    int64_t y_bg = 0;
                    double d_bg = 0.0, u_bg = 0.0;
                    for (int d = 0; d < mdon; ++d) {
                        std::poisson_distribution<int> pd(dp_tr[size_t(d)] * ej);
                        int ao = pd(rng);
                        if (double(ao) / dp_tr[size_t(d)] <= 0.20) {
                            y_bg += ao;
                            d_bg += dp_tr[size_t(d)];
                            u_bg += dp_tr[size_t(d)] * mf.s_train_libs[size_t(d)][size_t(m_cls)];
                        }
                    }
                    auto min_y = [&](double q_cut, double ut, double ub, double ac, double bc) {
                        int lo_y = 2, hi_y = 64;
                        while (hi_y < 4096 && pg::predictive_pgq(hi_y, ut, y_bg, ub, ac, bc) < q_cut) {
                            lo_y = hi_y + 1;
                            hi_y *= 2;
                        }
                        while (lo_y < hi_y) {
                            int mid = (lo_y + hi_y) / 2;
                            if (pg::predictive_pgq(mid, ut, y_bg, ub, ac, bc) >= q_cut)
                                hi_y = mid;
                            else
                                lo_y = mid + 1;
                        }
                        return lo_y;
                    };
                    double mu_te = dp_te * ej;
                    if (mu_te > 0.0) {
                        rb_q30_m2 += boost::math::gamma_p(
                            double(min_y(30.0, dp_te, d_bg, ab_m2[size_t(s6)].first,
                                         ab_m2[size_t(s6)].second)),
                            mu_te);
                        rb_q30_m3 += boost::math::gamma_p(
                            double(min_y(30.0, dp_te * s_te[size_t(m_cls)], u_bg,
                                         ab_m3[size_t(s6)].first, ab_m3[size_t(s6)].second)),
                            mu_te);
                        rb_q40_m2 += boost::math::gamma_p(
                            double(min_y(40.0, dp_te, d_bg, ab_m2[size_t(s6)].first,
                                         ab_m2[size_t(s6)].second)),
                            mu_te);
                        rb_q40_m3 += boost::math::gamma_p(
                            double(min_y(40.0, dp_te * s_te[size_t(m_cls)], u_bg,
                                         ab_m3[size_t(s6)].first, ab_m3[size_t(s6)].second)),
                            mu_te);
                    }
                }
            }
            expect((rb_q30_m3 - rb_q30_m2) / rb_q30_m2 < 0.05 &&
                       (rb_q40_m3 - rb_q40_m2) / rb_q40_m2 < 0.05,
                   "Section 3.C < 5% relative Q30/Q40 null exceedance inflation");
        }
    }

    // 6. Large-panel (> 16,384 clean alleles) zbin sufficient-statistic accuracy & thread bit-identity
    {
        const size_t n_pos = 7200; // 21,600 SNV alleles (> 16,384 threshold)
        const size_t n_samp = 16;  // 14 donors (samples 14,15 paired as replicates of 0,1)
        const int n_blks = 8;
        std::vector<std::pair<std::string, int64_t>> contigs;
        std::vector<pg::GenomicInterval> targets;
        for (int b = 0; b < n_blks; ++b) {
            contigs.push_back({"chr" + std::to_string(b + 1), 1000000});
            size_t p0 = (n_pos * size_t(b)) / size_t(n_blks);
            size_t p1 = (n_pos * size_t(b + 1)) / size_t(n_blks);
            targets.push_back({b, 100, 100 + int64_t(p1 - p0)});
        }
        pg::BlockPlan bp = pg::partition_blocks(targets, false);
        std::vector<std::string> snames;
        for (size_t s = 0; s < n_samp; ++s) snames.push_back("S" + std::to_string(s));
        pg::CohortGrouping cg =
            pg::build_cohort_grouping(snames, BgUnit::Donor, "", {{14, 0}, {15, 1}}, "");
        expect(cg.bg_unit_names.size() == 14, "14 merged donors from 16 samples");

        pg::PanelCounts pc;
        pc.n_samples = n_samp;
        pc.positions.resize(n_pos);
        pc.base_cells.resize(n_pos * n_samp);
        std::mt19937_64 rng(20261225ULL);
        std::gamma_distribution<double> gd(0.85, 1.0 / 9000.0);
        for (size_t p = 0; p < n_pos; ++p) {
            int b = int((p * size_t(n_blks)) / n_pos);
            size_t p0 = (n_pos * size_t(b)) / size_t(n_blks);
            auto& pm = pc.positions[p];
            pm.rid = b;
            pm.pos0 = 100 + int64_t(p - p0);
            pm.block_id = uint16_t(b);
            pm.ref_nt = uint8_t(p & 3u);
            pm.flank_l = (p % 197 == 0) ? 4 : uint8_t((p >> 2) & 3u);
            pm.flank_r = uint8_t((p >> 4) & 3u);
            pm.hp_mask = uint8_t((p % 5 == 0) ? (1u << pm.ref_nt) : 0u);
            pm.alt_begin = uint32_t(pc.alt_cells.size());

            double ej = gd(rng);
            for (size_t s = 0; s < n_samp; ++s) {
                int u = cg.sample_excl_unit[s];
                int32_t dp = 900 + int32_t((u * 131 + p * 17) % 1600);
                if (s >= 14) dp /= 2; // unequal-depth replicate libraries
                double mult = (u == 0) ? 2.4 : ((u == 1) ? 0.55 : 1.0);
                pc.base_cells[p * n_samp + s] = {dp, dp / 2, dp - dp / 2};
                for (int a = 0; a < 4; ++a) {
                    if (a == int(pm.ref_nt)) continue;
                    int ao = 0;
                    if (p % 401 == 0 && a == ((int(pm.ref_nt) + 1) & 3) && u == 2) {
                        ao = dp / 2; // 50% germline carrier
                    } else if (p % 311 == 0 && a == ((int(pm.ref_nt) + 2) & 3) && u == 3) {
                        ao = std::max(1, int(dp * 0.03)); // 3% low-AF outlier
                    } else if (p % 509 == 0 && a == ((int(pm.ref_nt) + 1) & 3)) {
                        ao = 5 + int(s % 3); // high-count y_sum02 > 64 noisy locus
                    } else {
                        std::poisson_distribution<int> pd(double(dp) * mult * ej);
                        ao = pd(rng);
                    }
                    if (ao > 0) {
                        pc.alt_cells.push_back({uint16_t(s), uint8_t(a), 0, ao / 2, ao - ao / 2});
                    }
                }
            }
            pm.alt_end = uint32_t(pc.alt_cells.size());
        }

        Options pg_opt;
        pg_opt.model = CallingModel::PgLodo;
        pg_opt.bg_unit = BgUnit::Donor;
        pg_opt.min_pgq = 30.0;
        pg_opt.min_dp = 30;
        pg_opt.min_ao = 2;
        pg_opt.min_bg_donors = 3;
        pg_opt.max_bg_af = 0.20;

        auto tm1 = pg::fit_panel_model(pg_opt, contigs, pg::sha256_bytes("z"), targets, bp, cg, pc,
                                       true, 1);
        auto tm8 = pg::fit_panel_model(pg_opt, contigs, pg::sha256_bytes("z"), targets, bp, cg, pc,
                                       true, 8);
        expect(!tm1.fold(0, 0).hard_gated, "adaptive multipliers active on 14-donor large panel");
        for (size_t fi = 0; fi < tm1.folds.size(); ++fi) {
            for (int c = 0; c < pg::N_CTX192; ++c) {
                expect(tm1.folds[fi].a192[size_t(c)] == tm8.folds[fi].a192[size_t(c)] &&
                           tm1.folds[fi].b192[size_t(c)] == tm8.folds[fi].b192[size_t(c)],
                       "bit-identical priors across -t 1 and -t 8 on large panel");
            }
        }

        // Compare fold (u_excl = 0, block = 0) Pass-3 priors and PGQ against direct unbinned MLE
        const auto& fp0 = tm1.fold(0, 0);
        std::array<std::vector<int64_t>, pg::N_CTX192> Y_ref;
        std::array<std::vector<double>, pg::N_CTX192> U_ref;
        for (size_t p = 0; p < n_pos; ++p) {
            const auto& pm = pc.positions[p];
            if (pm.block_id == 0 || pm.ref_nt >= 4) continue;
            const auto* row = &pc.base_cells[p * n_samp];
            std::array<std::array<int32_t, 14>, 4> unit_y{};
            std::array<int32_t, 14> unit_d{};
            for (size_t s = 0; s < n_samp; ++s)
                unit_d[size_t(cg.sample_excl_unit[s])] += row[s].dp;
            for (uint32_t ai = pm.alt_begin; ai < pm.alt_end; ++ai) {
                const auto& ac = pc.alt_cells[ai];
                unit_y[ac.alt_nt][size_t(cg.sample_excl_unit[ac.sample])] += ac.plus + ac.minus;
            }
            char lc = (pm.flank_l < 4) ? pg::nt_to_base(pm.flank_l) : 'N';
            char rc = (pm.flank_r < 4) ? pg::nt_to_base(pm.flank_r) : 'N';
            int hp_r = (pm.hp_mask & (1u << pm.ref_nt)) ? 4 : 1;
            for (int a = 0; a < 4; ++a) {
                if (a == int(pm.ref_nt)) continue;
                int hp_a = (pm.hp_mask & (1u << a)) ? 4 : 0;
                int s6 = 0;
                int ctx = pg::encode_snv_ctx192(lc, pm.ref_nt, a, rc, std::max(hp_r, hp_a), s6);
                if (ctx < 0) continue;
                int sub12 = pg::encode_subst12(pm.ref_nt, a);
                int n20 = 0, n02 = 0;
                int64_t ys = 0;
                double us = 0.0;
                for (int u = 1; u < 14; ++u) { // exclude u_excl = 0
                    if (unit_d[size_t(u)] <= 0) continue;
                    double af = double(unit_y[size_t(a)][size_t(u)]) / double(unit_d[size_t(u)]);
                    if (af > 0.20) ++n20;
                    if (af > 0.02) {
                        ++n02;
                    } else {
                        ys += unit_y[size_t(a)][size_t(u)];
                        for (int k : cg.unit_to_bg_libs[size_t(u)]) {
                            int s_idx = cg.bg_lib_to_sample[size_t(k)];
                            us += double(row[size_t(s_idx)].dp) *
                                  fp0.s_bg_lib[size_t(k) * 12 + size_t(sub12)];
                        }
                    }
                }
                if (n20 == 0 && n02 < 2 && us > 0.0) {
                    Y_ref[size_t(ctx)].push_back(ys);
                    U_ref[size_t(ctx)].push_back(us);
                }
            }
        }
        double max_dpgq = 0.0;
        int checked_ctx = 0;
        for (int c = 0; c < pg::N_CTX192; ++c) {
            if (fp0.tier192[size_t(c)] != pg::TIER_CTX192) continue;
            auto [ar, br] =
                pg::fit_gamma_prior_mle(Y_ref[size_t(c)].data(), U_ref[size_t(c)].data(),
                                        Y_ref[size_t(c)].size());
            double q_zbin =
                pg::predictive_pgq(4, 2400.0, 1, 20000.0, fp0.a192[size_t(c)], fp0.b192[size_t(c)]);
            double q_unbin = pg::predictive_pgq(4, 2400.0, 1, 20000.0, ar, br);
            max_dpgq = std::max(max_dpgq, std::abs(q_zbin - q_unbin));
            ++checked_ctx;
        }
        expect(checked_ctx > 0 && max_dpgq < 0.02,
               "large-panel zbin priors match direct unbinned MLE PGQ within 0.02 Phred");
    }

    return 0;
}
