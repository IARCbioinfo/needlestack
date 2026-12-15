// Numerical oracles from direct summation in R and bin/glm_rob_nb.r.
#include "model.hpp"
#include "expectations.hpp"

#include <cmath>
#include <iostream>
#include <stdexcept>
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
    return 0;
}
