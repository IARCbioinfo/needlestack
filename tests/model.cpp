// Numerical oracles from direct summation in R and bin/glm_rob_nb.r.
#include "model.hpp"
#include "expectations.hpp"
#include "pg_model.hpp"

#include <algorithm>
#include <array>
#include <boost/math/special_functions/beta.hpp>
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

    // 2. 192-SNV context encoding, reverse-complement symmetry, and symmetric homopolymer runs
    {
        int s6_ca = -1, s6_gt = -1;
        int c_ca = pg::encode_snv_ctx192('A', 1, 0, 'G', 3, s6_ca); // A[C>A]G, hp=3 -> HP0
        int c_gt = pg::encode_snv_ctx192('C', 2, 3, 'T', 3, s6_gt); // C[G>T]T == revcomp(A[C>A]G)
        expect(s6_ca == 0 && s6_gt == 0 && c_ca == c_gt && (c_ca & 1) == 0,
               "pyrimidine collapse symmetry");
        int c_hp = pg::encode_snv_ctx192('A', 1, 0, 'G', 4, s6_ca);
        expect(c_hp == c_ca + 1, "homopolymer indicator bit");
        expect(pg::encode_snv_ctx192('N', 1, 0, 'G', 2, s6_ca) == -1 && s6_ca == 0 &&
                   pg::encode_snv_ctx192('A', 1, 0, 'R', 5, s6_ca) == -1 && s6_ca == 0,
               "N and IUPAC ambiguous flanks back off to subst6");
        // Left-sided, right-sided, and two-sided alternate homopolymers + contig ends + case
        expect(pg::homopolymer_run("ACCCTTT", 4, 'T') == 3 &&
                   pg::homopolymer_run("ACCCTTT", 3, 'C') == 3 &&
                   pg::homopolymer_run("ACCCTTT", 3, 'T') == 4 &&
                   pg::homopolymer_run("AAAGGGT", 3, 'A') == 4 &&
                   pg::homopolymer_run("AACAA", 2, 'A') == 5 &&
                   pg::homopolymer_run("TTGTT", 2, 'T') == 5 &&
                   pg::homopolymer_run("aacaa", 2, 'A') == 5 &&
                   pg::homopolymer_run("AACA", 0, 'A') == 2 &&
                   pg::homopolymer_run("ACAA", 3, 'A') == 2 &&
                   pg::homopolymer_run("ANANA", 2, 'A') == 1 &&
                   pg::homopolymer_run("AACAA", 2, 'N') == 0,
               "symmetric homopolymer run on ref, alt, two-sided joins, N flanks, and contig ends");
        // Exhaustive reverse-complement invariance across left/right/two-sided 7-mer motifs
        auto comp = [](char b) -> char {
            switch (b) {
            case 'A': return 'T';
            case 'C': return 'G';
            case 'G': return 'C';
            case 'T': return 'A';
            default: return 'N';
            }
        };
        const char* motifs[] = {"AAACGTA", "TACTTTG", "GAACAAG", "CTTGTTC",
                                "NACGTAC", "GTACGTN", "CCCCGGG", "AAACAAA"};
        for (const char* m7 : motifs) {
            std::string s(m7), rc(7, 'N');
            for (int i = 0; i < 7; ++i) rc[size_t(i)] = comp(s[size_t(6 - i)]);
            int r_nt = pg::base_to_nt(s[3]);
            if (r_nt < 0) continue;
            for (int a_nt = 0; a_nt < 4; ++a_nt) {
                if (a_nt == r_nt) continue;
                int hp_f = std::max(pg::homopolymer_run(s, 3, pg::nt_to_base(r_nt)),
                                    pg::homopolymer_run(s, 3, pg::nt_to_base(a_nt)));
                int hp_r = std::max(pg::homopolymer_run(rc, 3, pg::nt_to_base(3 - r_nt)),
                                    pg::homopolymer_run(rc, 3, pg::nt_to_base(3 - a_nt)));
                int s6_f = -1, s6_r = -1;
                int cf = pg::encode_snv_ctx192(s[2], r_nt, a_nt, s[4], hp_f, s6_f);
                int cr = pg::encode_snv_ctx192(rc[2], 3 - r_nt, 3 - a_nt, rc[4], hp_r, s6_r);
                expect(hp_f == hp_r && s6_f == s6_r && cf == cr,
                       "exact reverse-complement invariance of homopolymer and ctx192");
            }
        }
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

        // Extreme predictive tail checks where fixed 5000-term summation previously truncated early
        for (double u : {1.0e5, 1.0e6, 1.0e7, 1.0e8}) {
            int y_ext = int(u * 0.75);
            double got_a1 = pg::predictive_pgq(y_ext, u, 0, 900.0, 1.0, 100.0);
            double exact_a1 = 10.0 * double(y_ext) * std::log1p(1000.0 / u) / std::log(10.0);
            near(got_a1, exact_a1, 1e-9);
        }
        // Non-unit alpha near and away from 1 in the deep continued-fraction regime (p -> 1)
        for (double a_cf : {0.03, 0.5, 0.999999, 1.000001, 2.5, 25.0}) {
            double got_cf = pg::predictive_pgq(75000, 1.0e5, 0, 900.0, a_cf, 100.0);
            // Reference via 50-digit continued-fraction / geometric-tail integration
            Dec50 alpha = Dec50(a_cf), beta = Dec50(1000), ut = Dec50(100000);
            Dec50 p = ut / (beta + ut), q = beta / (beta + ut);
            Dec50 yy = Dec50(75000);
            Dec50 logm = boost::math::lgamma(yy + alpha) - boost::math::lgamma(yy + Dec50(1)) -
                         boost::math::lgamma(alpha) + alpha * boost::multiprecision::log(q) +
                         yy * boost::multiprecision::log(p);
            Dec50 sum = 1, term = 1;
            for (int k = 0; k < 200000; ++k) {
                term *= p * (yy + Dec50(k) + alpha) / (yy + Dec50(k + 1));
                sum += term;
                if (term < sum * Dec50("1e-44")) break;
            }
            Dec50 ref_cf = -Dec50(10) * (logm + boost::multiprecision::log(sum)) /
                           boost::multiprecision::log(Dec50(10));
            near(got_cf, double(ref_cf), 1e-7);
        }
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

    // 6. Block partitioning invariants (1 Mb + 24 x 100 bp counterexample and small-panel rules)
    {
        std::vector<pg::GenomicInterval> skew_ivs;
        for (int i = 0; i < 25; ++i) skew_ivs.push_back({i, 0, i == 0 ? 1000000 : 100});
        auto skew_plan = pg::partition_blocks(skew_ivs, false);
        expect(skew_plan.blocks.size() == 24, "24 blocks for 25-contig >50kb panel");
        for (const auto& blk : skew_plan.blocks)
            expect(!blk.empty(), "every partitioned block is non-empty under extreme contig skew");

        // Small single-interval 3 kb panel splits into 6 populated 500 bp blocks
        auto single_3kb = pg::partition_blocks({{0, 1000, 4000}}, false);
        expect(single_3kb.blocks.size() == 6, "3 kb single interval splits into 6 blocks");
        for (const auto& blk : single_3kb.blocks) expect(!blk.empty(), "non-empty split block");

        // Below 500 bp or < 5 intervals with < 2.5 kb span must reject live fitting without --bg-model
        bool threw_400 = false, threw_1500 = false;
        try {
            (void)pg::partition_blocks({{0, 0, 400}}, false);
        } catch (const std::exception&) {
            threw_400 = true;
        }
        try {
            (void)pg::partition_blocks({{0, 0, 700}, {0, 1000, 1700}}, false);
        } catch (const std::exception&) {
            threw_1500 = true;
        }
        expect(threw_400 && threw_1500, "small under-partitioned panels rejected without --bg-model");
    }

    // 7. Global and class-specific multiplier recovery across sparse (E~12) and rich (E~60) regimes
    {
        auto eval_median_recovery = [](int mdon, bool class_only, double base_e, double H) {
            std::mt19937_64 rng(20261230ULL);
            std::vector<double> e_scale(static_cast<size_t>(mdon));
            double lo = std::log(1.0 / std::sqrt(5.0)), hi = std::log(std::sqrt(5.0));
            for (int d = 0; d < mdon; ++d)
                e_scale[size_t(d)] = std::exp(lo + (hi - lo) * double(d) / double(mdon - 1));
            std::vector<double> f_tr(static_cast<size_t>(mdon));
            double num = 0.0, den = 0.0;
            for (int d = 0; d < mdon; ++d) {
                f_tr[size_t(d)] = (d % 5 == 2) ? H : 1.0;
                num += f_tr[size_t(d)] * e_scale[size_t(d)];
                den += e_scale[size_t(d)];
            }
            for (int d = 0; d < mdon; ++d) f_tr[size_t(d)] *= (den / num);

            std::vector<int> map_d(static_cast<size_t>(mdon));
            std::iota(map_d.begin(), map_d.end(), 0);
            std::vector<double> rec;
            rec.reserve(120);
            for (int rep = 0; rep < 120; ++rep) {
                std::vector<std::array<double, 12>> O_tr(static_cast<size_t>(mdon)),
                    E_tr(static_cast<size_t>(mdon));
                for (int d = 0; d < mdon; ++d) {
                    for (int m = 0; m < 12; ++m) {
                        double em = base_e * e_scale[size_t(d)];
                        double mult = (!class_only || m == 0) ? f_tr[size_t(d)] : 1.0;
                        E_tr[size_t(d)][size_t(m)] = em;
                        std::poisson_distribution<int> pd(em * mult);
                        O_tr[size_t(d)][size_t(m)] = double(pd(rng));
                    }
                }
                auto mf = pg::fit_adaptive_multipliers(O_tr, E_tr, map_d, mdon);
                std::array<double, 12> O_te{}, E_te{};
                for (int m = 0; m < 12; ++m) {
                    E_te[size_t(m)] = base_e;
                    double mult = (!class_only || m == 0) ? H : 1.0;
                    std::poisson_distribution<int> pd(base_e * mult);
                    O_te[size_t(m)] = double(pd(rng));
                }
                auto st = mf.score_sample(O_te, E_te);
                rec.push_back(st[0]);
            }
            std::sort(rec.begin(), rec.end());
            return rec[rec.size() / 2];
        };

        // Global recovery: strong even at E~12/class (E_tot~144) and tighter at E~60/class
        double g12_15 = eval_median_recovery(50, false, 12.0, 1.5);
        double g12_25 = eval_median_recovery(50, false, 12.0, 2.5);
        double g60_25 = eval_median_recovery(50, false, 60.0, 2.5);
        expect(g12_15 > 1.30 && g12_15 < 1.55 && g12_25 > 2.20 && g12_25 < 2.55 &&
                   g60_25 > g12_25 && g60_25 < 2.55,
               "global multiplier recovery constrained across sparse and well-informed regimes");

        // Class-specific recovery: conservative shrinkage at E~12/class, substantially stronger at E~60/class
        double c12_25 = eval_median_recovery(50, true, 12.0, 2.5);
        double c60_25 = eval_median_recovery(50, true, 60.0, 2.5);
        double c12_40 = eval_median_recovery(50, true, 12.0, 4.0);
        double c60_40 = eval_median_recovery(50, true, 60.0, 4.0);
        expect(c12_25 > 1.40 && c12_25 < 1.95 && c60_25 > 2.05 && c60_25 > c12_25 + 0.35 &&
                   c12_40 > 2.00 && c60_40 > 3.10 && c60_40 > c12_40 + 0.70,
               "class-specific multiplier recovery improves monotonically from sparse to rich exposure");
    }

    // 8. Adversarial >16,384-allele panel: 0-ULP exclusion invariance & exact-vs-accelerated parity
    {
        const int n_pos = 7200; // 21,600 candidate SNVs (> 16,384)
        const int n_blks = 6;
        const int n_samp = 14; // S0..S10 + replicate pair (S11,S12)=12 bg donors, S13 non-bg target
        std::vector<std::pair<std::string, int64_t>> contigs = {{"chr1", 50000}};
        std::vector<pg::GenomicInterval> targets;
        for (int b = 0; b < n_blks; ++b)
            targets.push_back({0, 2000 * b, 2000 * b + n_pos / n_blks});
        pg::BlockPlan bp = pg::partition_blocks(targets, false);
        std::vector<std::string> snames;
        for (int s = 0; s < n_samp; ++s) snames.push_back("S" + std::to_string(s));

        // Construct CohortGrouping directly with S0..S12 as background (S11 & S12 merged) and S13 non-bg
        pg::CohortGrouping cg;
        cg.sample_names = snames;
        cg.donor_names = snames;
        cg.donor_names[12] = "S11";
        cg.unit_names = cg.donor_names;
        cg.is_bg.assign(size_t(n_samp), 1);
        cg.is_bg[13] = 0;
        cg.sample_to_bg_lib.assign(size_t(n_samp), -1);
        cg.unit_to_bg_libs.resize(12);
        for (int s = 0; s < 13; ++s) {
            int k = int(cg.bg_lib_to_sample.size());
            int u = (s == 12) ? 11 : s;
            cg.sample_to_bg_lib[size_t(s)] = k;
            cg.bg_lib_to_sample.push_back(s);
            cg.bg_lib_to_unit.push_back(u);
            if (s < 12) cg.bg_unit_names.push_back(cg.unit_names[size_t(s)]);
            cg.unit_to_bg_libs[size_t(u)].push_back(k);
        }
        cg.sample_excl_unit = {0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 11, 12};

        auto make_panel = [&](int scenario) {
            pg::PanelCounts pc;
            pc.n_samples = size_t(n_samp);
            pc.positions.reserve(size_t(n_pos));
            pc.base_cells.reserve(size_t(n_pos * n_samp));
            std::mt19937_64 rng(1489ULL);
            std::gamma_distribution<double> gd(0.9, 0.00015);
            for (int p = 0; p < n_pos; ++p) {
                int b = p / (n_pos / n_blks);
                pg::PosMeta pm;
                pm.rid = 0;
                pm.pos0 = 2000 * b + p % (n_pos / n_blks);
                pm.block_id = uint16_t(b);
                pm.ref_nt = uint8_t(p & 3);
                pm.flank_l = (p % 17 == 0) ? 4 : uint8_t((p >> 2) & 3);
                pm.flank_r = uint8_t((p >> 4) & 3);
                pm.hp_mask = uint8_t(p % 7 == 0 ? 15 : 0);
                pm.alt_begin = uint32_t(pc.alt_cells.size());
                double rate = gd(rng);
                for (int s = 0; s < n_samp; ++s) {
                    int dp = ((p & 1) ? 150 : 14000) + (s * 137 + p * 193) % 190;
                    if (s >= 11) dp /= 2;
                    if ((s + p) % 11 == 0) dp = 0;
                    if (p % 137 == 0 && s != 1) dp = 0;
                    if (p % 221 == 0 && s == 4) dp = 150000;
                    if (s == 0 && b > 0) {
                        if (scenario == 1) dp = (p & 1) ? 100 : 10000; // negatively-correlated S0 depth
                        if (scenario == 2) dp = 0;                      // S0 dropout
                    }
                    if (b == 0 && scenario == 3) dp = 100000;           // held-out block perturbation
                    if (s == 13 && scenario == 4) dp = 230000;          // non-bg sample perturbation
                    int ref_rem = dp;
                    for (int a = 0; a < 4; ++a) {
                        if (a == int(pm.ref_nt)) continue;
                        std::mt19937_64 draw(uint64_t(p * 1000 + s * 4 + a + 20261219));
                        int ao = dp ? std::poisson_distribution<int>(dp * rate * (s == 5 ? 2.5 : 1.0))(draw)
                                    : 0;
                        if (a == 0 && dp && s == 2 && p % 13 == 0) ao = dp / 50 + (p & 1); // ~2% boundary
                        if (a == 0 && dp && s == 3 && p % 29 == 0) ao = dp / 5 + (p & 1);  // ~20% carrier
                        if (a == 0 && dp >= 400 && p % 37 == 0) ao = 7;                    // y_tot > 64
                        if (scenario == 5 && s == 0 && b != 0 && dp)
                            ao = (a == ((int(pm.ref_nt) + 1) & 3)) ? (dp / 4) : 0;         // S0 carrier
                        if (ao > 0) {
                            pc.alt_cells.push_back({uint16_t(s), uint8_t(a), 0, ao / 2, ao - ao / 2});
                            ref_rem = std::max(0, ref_rem - ao);
                        }
                    }
                    pc.base_cells.push_back({dp, ref_rem / 2, ref_rem - ref_rem / 2});
                }
                pm.alt_end = uint32_t(pc.alt_cells.size());
                pc.positions.push_back(pm);
            }
            return pc;
        };

        Options pg_opt;
        pg_opt.model = CallingModel::PgLodo;
        pg_opt.bg_unit = BgUnit::Donor;
        pg_opt.min_pgq = 30.0;
        pg_opt.min_dp = 30;
        pg_opt.min_ao = 3;
        pg_opt.min_bg_donors = 3;
        pg_opt.max_bg_af = 0.20;

        auto pc_base = make_panel(0);
        auto tm_fast_t1 = pg::fit_panel_model(pg_opt, contigs, pg::sha256_bytes("z"), targets, bp,
                                              cg, pc_base, true, 1, nullptr, false);
        auto tm_fast_t6 = pg::fit_panel_model(pg_opt, contigs, pg::sha256_bytes("z"), targets, bp,
                                              cg, pc_base, true, 6, nullptr, false);
        auto tm_exact = pg::fit_panel_model(pg_opt, contigs, pg::sha256_bytes("z"), targets, bp, cg,
                                            pc_base, true, 6, nullptr, true);

        expect(!tm_fast_t1.fold(0, 0).hard_gated, "adaptive multipliers active on adversarial panel");
        // Bit-identity across -t 1 and -t 6
        for (size_t fi = 0; fi < tm_fast_t1.folds.size(); ++fi) {
            expect(tm_fast_t1.folds[fi].a192 == tm_fast_t6.folds[fi].a192 &&
                       tm_fast_t1.folds[fi].b192 == tm_fast_t6.folds[fi].b192 &&
                       tm_fast_t1.folds[fi].a6 == tm_fast_t6.folds[fi].a6 &&
                       tm_fast_t1.folds[fi].b6 == tm_fast_t6.folds[fi].b6 &&
                       tm_fast_t1.folds[fi].s_bg_lib == tm_fast_t6.folds[fi].s_bg_lib,
                   "bit-identical folds across -t 1 and -t 6");
        }

        // Compare accelerated vs exact per-locus across all 13 * 6 folds and 198 context/sub6 slots
        double max_rel_a = 0.0, max_rel_b = 0.0, max_dpgq = 0.0, max_ds = 0.0;
        int q30_flips = 0;
        std::array<int, 4> tier_counts{};
        for (int u = 0; u <= 12; ++u) {
            for (int b = 0; b < n_blks; ++b) {
                const auto& ff = tm_fast_t6.fold(u, b);
                const auto& fe = tm_exact.fold(u, b);
                expect(ff.tier192 == fe.tier192 && ff.tier6 == fe.tier6 &&
                           ff.s_bg_lib.size() == fe.s_bg_lib.size(),
                       "exact tier agreement");
                for (size_t k = 0; k < ff.s_bg_lib.size(); ++k) {
                    max_ds = std::max(max_ds, std::abs(ff.s_bg_lib[k] - fe.s_bg_lib[k]));
                }
                for (int c = 0; c < 192; ++c) {
                    ++tier_counts[ff.tier192[size_t(c)]];
                    max_rel_a = std::max(max_rel_a,
                                         std::abs(ff.a192[size_t(c)] - fe.a192[size_t(c)]) /
                                             fe.a192[size_t(c)]);
                    max_rel_b = std::max(max_rel_b,
                                         std::abs(ff.b192[size_t(c)] - fe.b192[size_t(c)]) /
                                             fe.b192[size_t(c)]);
                    double qf = pg::predictive_pgq(6, 5000.0, 0, 11000.0, ff.a192[size_t(c)],
                                                   ff.b192[size_t(c)]);
                    double qe = pg::predictive_pgq(6, 5000.0, 0, 11000.0, fe.a192[size_t(c)],
                                                   fe.b192[size_t(c)]);
                    max_dpgq = std::max(max_dpgq, std::abs(qf - qe));
                    if ((qf >= 30.0) != (qe >= 30.0)) ++q30_flips;
                }
            }
        }
        expect(tier_counts[pg::TIER_CTX192] > 0 && tier_counts[pg::TIER_TRI96] > 0,
               "both CTX192 and TRINUC96 backoff exercised");
        expect(max_rel_a < 1e-4 && max_rel_b < 1e-4 && max_dpgq < 1e-3 && max_ds < 1e-5 &&
                   q30_flips == 0,
               "accelerated post-exclusion moments match exact per-locus MLE within 1e-4");

        // Strict 0-ULP invariance of fold (u_excl = 0, b = 0) under perturbations of held-out donor 0
        // (depth flip, dropout, 25% AF carrier), held-out block 0, and non-background sample 13
        const auto& base_f00 = tm_fast_t6.fold(0, 0);
        for (int scen : {1, 2, 3, 4, 5}) {
            auto pc_s = make_panel(scen);
            auto tm_s = pg::fit_panel_model(pg_opt, contigs, pg::sha256_bytes("z"), targets, bp, cg,
                                            pc_s, false, 6, nullptr, false);
            const auto& f00 = tm_s.fold(0, 0);
            expect(f00.a_glob == base_f00.a_glob && f00.b_glob == base_f00.b_glob &&
                       f00.a6 == base_f00.a6 && f00.b6 == base_f00.b6 &&
                       f00.a192 == base_f00.a192 && f00.b192 == base_f00.b192 &&
                       f00.kappa0 == base_f00.kappa0 && f00.c0 == base_f00.c0 &&
                       f00.kappa_m == base_f00.kappa_m && f00.c_m == base_f00.c_m &&
                       f00.s_bg_lib == base_f00.s_bg_lib,
                   "0-ULP invariance of trained fold (0, 0) to held-out donor/block/non-bg changes");
        }
    }

    // 9. Milestone 3 discrete first-percentile detection power (FORMAT/QVAL_minAF)
    {
        // Exact discrete Binomial CDF crossing at 0.01 (no continuous approximation)
        const int dp = 1000;
        expect(pg::discrete_alt_p01_count(dp, 0.01, 0.1) == 3,
               "Binomial(1000, 0.01) discrete 1st percentile is y=3");
        // Solve exact af* where P(Y <= 3 | Binomial(1000, af*)) == 0.01 via bisection
        double lo_af = 0.009, hi_af = 0.012;
        for (int it = 0; it < 64; ++it) {
            double mid_af = 0.5 * (lo_af + hi_af);
            double cdf3 = boost::math::ibetac(4.0, double(dp - 3), mid_af);
            if (cdf3 >= 0.01)
                lo_af = mid_af;
            else
                hi_af = mid_af;
        }
        expect(pg::discrete_alt_p01_count(dp, lo_af * (1.0 - 1e-9), 0.1) == 3 &&
                   pg::discrete_alt_p01_count(dp, hi_af * (1.0 + 1e-9), 0.1) == 4,
               "exact discrete Binomial 0.01 quantile boundary step");

        // Independent exact reference values for heterozygous Negative-Binomial normal power
        // (af < 0, mean = 0.5 * dp, dispersion = sigma, matching v2.0.0 germline power)
        for (auto [ndp, expected_y01] :
             std::vector<std::pair<int, int>>{{32, 4}, {100, 18}, {200, 38}, {500, 100}, {5000, 1030}}) {
            expect(pg::discrete_alt_p01_count(ndp, -1.0, 0.1) == expected_y01,
                   "independent Negative-Binomial(0.5*dp, sigma=0.1) 0.01 quantile matches reference");
        }
        // Direct long-double Negative-Binomial PMF recurrence (independent of boost::math::ibeta)
        for (int ndp : {32, 50, 100, 200, 500}) {
            for (double nsig : {0.05, 0.1, 0.25}) {
                int y01 = pg::discrete_alt_p01_count(ndp, -1.0, nsig);
                long double r = 1.0L / static_cast<long double>(nsig);
                long double mu = 0.5L * static_cast<long double>(ndp);
                long double q = r / (r + mu);
                long double pmf = std::exp(r * std::log(q));
                long double cdf_prev = 0.0L;
                long double cdf_at = pmf;
                for (int y = 1; y <= y01; ++y) {
                    cdf_prev = cdf_at;
                    pmf *= (r + static_cast<long double>(y - 1)) / static_cast<long double>(y) *
                           (1.0L - q);
                    cdf_at += pmf;
                }
                expect(cdf_prev < 0.01L && cdf_at >= 0.01L,
                       "direct Negative-Binomial PMF summation brackets 0.01 quantile for normal");
            }
        }

        // Eligibility gates: dp == 0, dp < min_dp, y01 < min_ao (including at threshold 0),
        // y01/dp < min_af, and insufficient_bg
        Options popt;
        popt.min_dp = 30;
        popt.min_ao = 3;
        popt.min_af = 0.0;
        popt.min_pgq = 0.0;
        pg::AlleleSampleScore sc_ok;
        sc_ok.s_mult = 1.25;
        sc_ok.bg_don = 12;
        sc_ok.bg_dp = 60000;
        sc_ok.bg_ao = 1;
        sc_ok.insufficient_bg = false;
        sc_ok.post_alpha = 0.35 + 1.0;
        sc_ok.post_beta = 15000.0 + 60000.0;

        expect(!pg::sample_pg_power_eligible(0, 0.01, 0.1, popt, sc_ok) &&
                   pg::sample_pg_power(0, 0.01, 0.1, popt, sc_ok) == 0.0,
               "zero depth is ineligible and gives zero power");
        expect(!pg::sample_pg_power_eligible(29, 0.5, 0.1, popt, sc_ok) &&
                   pg::sample_pg_power(29, 0.5, 0.1, popt, sc_ok) == 0.0,
               "dp < min_dp is ineligible and gives zero power");
        expect(!pg::sample_pg_power_eligible(500, 0.01, 0.1, popt, sc_ok) &&
                   pg::sample_pg_power(500, 0.01, 0.1, popt, sc_ok) == 0.0,
               "y01=1 < min_ao=3 is ineligible and gives zero power");
        expect(pg::sample_pg_power_eligible(1000, 0.01, 0.1, popt, sc_ok) &&
                   pg::sample_pg_power(1000, 0.01, 0.1, popt, sc_ok) > 0.0,
               "y01=3 >= min_ao=3 is eligible and gives positive power");

        Options popt_ao10 = popt;
        popt_ao10.min_ao = 10;
        expect(!pg::sample_pg_power_eligible(32, -1.0, 0.1, popt_ao10, sc_ok) &&
                   pg::sample_pg_power(32, -1.0, 0.1, popt_ao10, sc_ok) == 0.0,
               "DP=32 normal (y01=4 < min_ao=10) remains ineligible even when min_pgq=0");
        expect(pg::sample_pg_power_eligible(200, -1.0, 0.1, popt_ao10, sc_ok) &&
                   pg::sample_pg_power(200, -1.0, 0.1, popt_ao10, sc_ok) > 0.0,
               "DP=200 normal (y01=38 >= min_ao=10) is eligible");

        Options popt_af = popt;
        popt_af.min_af = 0.004;
        expect(!pg::sample_pg_power_eligible(1000, 0.01, 0.1, popt_af, sc_ok) &&
                   pg::sample_pg_power(1000, 0.01, 0.1, popt_af, sc_ok) == 0.0,
               "y01/dp = 0.003 < min_af = 0.004 is ineligible and gives zero power");

        pg::AlleleSampleScore sc_insuff = sc_ok;
        sc_insuff.insufficient_bg = true;
        expect(!pg::sample_pg_power_eligible(5000, 0.05, 0.1, popt, sc_insuff) &&
                   pg::sample_pg_power(5000, 0.05, 0.1, popt, sc_insuff) == 0.0,
               "insufficient background is ineligible and gives zero power");

        // Small VAFs and extreme depths (200k @ 0.05%, 500k @ 0.025%, 1M @ 1%) stay finite and exact
        for (auto [edp, eaf] : std::vector<std::pair<int, double>>{
                 {200000, 0.0005}, {500000, 0.00025}, {1000000, 0.01}}) {
            int y01 = pg::discrete_alt_p01_count(edp, eaf, 0.1);
            double pw = pg::sample_pg_power(edp, eaf, 0.1, popt, sc_ok);
            double ref_pw =
                pg::predictive_pgq(y01, double(edp) * sc_ok.s_mult, 0, sc_ok.post_beta,
                                   sc_ok.post_alpha, 0.0);
            expect(std::isfinite(pw) && pw > 40.0 && pw == ref_pw,
                   "extreme-depth small-VAF power is finite and exact");
        }

        // Conservative minimum across multiple tested ALT alleles (Number=1 contract)
        pg::AlleleSampleScore sc_noisy = sc_ok;
        sc_noisy.post_alpha = 0.35 + 18.0;
        double pw_clean = pg::sample_pg_power(5000, 0.01, 0.1, popt, sc_ok);
        double pw_noisy = pg::sample_pg_power(5000, 0.01, 0.1, popt, sc_noisy);
        expect(pw_clean > pw_noisy && pw_noisy > 0.0, "noisy ALT has lower power than clean ALT");
        std::array<pg::AlleleSampleScore, 2> two_alts = {sc_ok, sc_noisy};
        expect(pg::sample_pg_power(5000, 0.01, 0.1, popt, two_alts.data(), two_alts.size()) ==
                   pw_noisy,
               "multi-ALT power takes conservative minimum across tested ALTs");
        std::array<pg::AlleleSampleScore, 3> three_alts = {sc_ok, sc_noisy, sc_insuff};
        expect(pg::sample_pg_power(5000, 0.01, 0.1, popt, three_alts.data(), three_alts.size()) ==
                   0.0,
               "multi-ALT power drops to zero if any tested ALT lacks usable background");
    }

    // 10. 32-bit CSR sparse-offset and panel-position overflow guards (without 4B allocations)
    {
        constexpr size_t u32_max = size_t(std::numeric_limits<uint32_t>::max());
        expect(pg::checked_csr_offset(0, 0) == 0u, "zero CSR offset");
        expect(pg::checked_csr_offset(u32_max, 0) == std::numeric_limits<uint32_t>::max(),
               "exact UINT32_MAX CSR offset allowed");
        expect(pg::checked_csr_offset(u32_max - 2, 2) ==
                   std::numeric_limits<uint32_t>::max() - 2u,
               "exact UINT32_MAX reserved CSR offset returns current begin offset");
        for (auto [cur, extra] : std::vector<std::pair<size_t, size_t>>{
                 {u32_max + 1, 0},
                 {u32_max, 1},
                 {u32_max - 1, 2},
                 {std::numeric_limits<size_t>::max(), 1},
             }) {
            bool threw = false;
            try {
                (void)pg::checked_csr_offset(cur, extra, "test sparse table");
            } catch (const std::runtime_error&) {
                threw = true;
            }
            expect(threw, "CSR offset overflow throws runtime_error");
        }
        pg::checked_panel_positions(u32_max / 4);
        bool pos_threw = false;
        try {
            pg::checked_panel_positions(u32_max / 4 + 1);
        } catch (const std::runtime_error&) {
            pos_threw = true;
        }
        expect(pos_threw, "panel position count above UINT32_MAX/4 throws runtime_error");
    }

    return 0;
}
