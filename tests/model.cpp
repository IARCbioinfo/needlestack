// Fixed numerical oracles from bin/glm_rob_nb.r, R 4.5.2.
#include "model.hpp"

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

    ModelOptions opt;
    std::vector<Observation> data(20, {1000, 0, 1000});
    expect(!fit(data, opt), "no alternates");
    data.back() = {1000, 16, 984};
    auto m = fit(data, opt);
    near(m.error, 2.74980295953748e-5, 1e-12);
    near(m.sigma, 0.001, 1e-12);
    near(m.q.back(), 369.503351804165, 1e-6);
    near(Power(m).score(1000, .01, .1), 41.66891980146, 1e-6);
    near(Power(m).score(1000, -1, .1), 6927.59233217, 1e-5);
    near(Power(m).score(0, -1, .1), 0, 1e-12);
    for (auto& x : data) std::swap(x.ao, x.ro);
    auto inv = fit(data, opt);
    expect(inv.inverted && inv.q == m.q, "inverted reference");
    for (auto& x : data) x = {100, 0, 100};
    data.back() = {100, 16, 84};
    near(Power(fit(data, opt)).score(100, -1, .1), 425.22147348, 1e-6);
    for (int i = 0; i < 10; ++i) data[i] = {30, 0, 30};
    expect(bool(fit(data, opt)), "exactly ten above min DP");
    data[10] = {30, 0, 30};
    expect(!fit(data, opt), "nine above min DP");
    for (int i = 0; i < 20; ++i) data[i] = {1000, i < 16 ? i % 5 : 500, i < 16 ? 1000 - i % 5 : 500};
    data[15] = {1000, 1, 999};
    opt.extra = true;
    auto robust = fit(data, opt);
    expect(robust.extra && robust.q.size() == 20, "refit and restore high AF samples");
    near(robust.error, .00204560964234, 1e-10);
    near(robust.sigma, .15182109052658, 1e-6);
    near(robust.q.back(), 1000, 1e-10);
    opt.extra_min = .2;
    expect(!fit(data, opt).extra, "exclusive extra cutoff");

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
    return 0;
}
