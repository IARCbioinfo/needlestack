// SPDX-License-Identifier: GPL-3.0-or-later
#include "variants.hpp"

#include <algorithm>
#include <climits>
#include <cstdlib>
#include <string>

namespace ns {
namespace {
using std::runtime_error;
using std::string;
using std::vector;

// HTSlib may grow the buffers via realloc.
struct Integers {
    int32_t* data = nullptr;
    int capacity = 0;
    ~Integers() { std::free(data); }
    int get(const bcf_hdr_t* h, bcf1_t* r, const char* tag) {
        return bcf_get_format_int32(h, r, tag, &data, &capacity);
    }
};
void annotate_site(const Options& o, const bcf_hdr_t* h, bcf1_t* r, Stats& stats) {
    ++stats.positions;
    int n = bcf_hdr_nsamples(h), k = r->n_allele - 1;
    if (k <= 0) return;
    if (int(r->n_sample) != n || n > INT_MAX / (k + 1))
        throw runtime_error("invalid sample or allele count");
    Integers dp, ad;
    int nad = ad.get(h, r, "AD");
    // When every AD is '.', HTSlib returns a single missing value per
    // sample even for Number=R. Accept that compact form only at zero depth.
    bool compact = nad == n;
    if (dp.get(h, r, "DP") != n || (!compact && nad != n * (k + 1)))
        throw runtime_error("expected integer FORMAT/DP and one FORMAT/AD count per allele");
    vector<Observation> obs(n);
    for (int i = 0; i < n; ++i) {
        int depth = dp.data[i] == bcf_int32_missing ? 0 : dp.data[i];
        if (depth < 0) throw runtime_error("negative DP");
        if (compact) {
            if (depth || ad.data[i] != bcf_int32_missing)
                throw runtime_error("expected one FORMAT/AD count per allele");
            continue;
        }
        auto* counts = ad.data + i * (k + 1);
        int64_t sum = 0;
        bool missing_ad = false;
        for (int j = 0; j <= k; ++j) {
            if (!depth && (counts[j] == bcf_int32_missing || counts[j] == bcf_int32_vector_end)) {
                missing_ad = true;
                counts[j] = 0;
            }
            if (counts[j] < 0) throw runtime_error("negative or missing AD with nonzero depth");
            sum += counts[j];
        }
        if (sum > INT_MAX) throw runtime_error("sum of AD exceeds integer range");
        if (missing_ad && sum) throw runtime_error("incomplete AD with informative reads");
        // Keep the numerator and denominator on the same set of allele-assigned reads.
        if (dp.data[i] != bcf_int32_missing) {
            stats.ad_above += sum > depth;
            stats.ad_below += sum < depth;
        }
        obs[i] = {int(sum), 0, counts[0]};
    }
    vector<float> err(k, missing()), sigma(k, missing()), q(n * k, missing()), inv(n * k, missing());
    vector<float> lo, hi;
    vector<float> slope, dispersion;
    if (o.solver == Solver::Compat) {
        slope.assign(k, missing());
        dispersion.assign(k, missing());
    }
    string warnings, statuses, others;
    for (int j = 0; j < k; ++j) {
        if (!compact)
            for (int i = 0; i < n; ++i) obs[i].ao = ad.data[i * (k + 1) + j + 1];
        auto m = fit(obs, o);
        stats.observe(m);
        if (j) {
            warnings += ',';
            statuses += ',';
            others += ',';
        }
        warnings += warning(m);
        statuses += fit_status(m);
        others += other_fits(m);
        if (!m) continue;
        err[j] = m.error;
        sigma[j] = m.sigma;
        if (m.status == FitStatus::Compat) {
            slope[j] = m.slope_residual;
            dispersion[j] = m.dispersion_residual;
        }
        auto& dst = m.inverted ? inv : q;
        for (int i = 0; i < n; ++i) dst[i * k + j] = m.q[i];
        if (!m.alternatives.empty()) {
            if (lo.empty()) {
                lo.assign(n * k, missing());
                hi.assign(n * k, missing());
            }
            for (int i = 0; i < n; ++i) {
                auto range = m.range(i);
                lo[i * k + j] = range.first;
                hi[i * k + j] = range.second;
            }
        }
    }
    check(bcf_update_info_float(h, r, "ERR", err.data(), k), "ERR");
    check(bcf_update_info_float(h, r, "SIG", sigma.data(), k), "SIG");
    check(bcf_update_info_string(h, r, "FIT", statuses.c_str()), "FIT");
    if (!slope.empty()) {
        check(bcf_update_info_float(h, r, "SLOPE_RES", slope.data(), k), "SLOPE_RES");
        check(bcf_update_info_float(h, r, "DISP_RES", dispersion.data(), k), "DISP_RES");
    }
    if (warnings.find_first_not_of(".,") != string::npos)
        check(bcf_update_info_string(h, r, "WARN", warnings.c_str()), "WARN");
    check(bcf_update_format_float(h, r, "QVAL", q.data(), n * k), "QVAL");
    check(bcf_update_format_float(h, r, "QVAL_INV", inv.data(), n * k), "QVAL_INV");
    if (!lo.empty()) {
        check(bcf_update_info_string(h, r, "OTHER_FITS", others.c_str()), "OTHER_FITS");
        check(bcf_update_format_float(h, r, "QVAL_LO", lo.data(), n * k), "QVAL_LO");
        check(bcf_update_format_float(h, r, "QVAL_HI", hi.data(), n * k), "QVAL_HI");
    }
}
} // namespace
Stats annotate(const Options& opt) {
    BgzfPool io;
    File input(bcf_open(opt.files.front().c_str(), "r"), hts_close);
    if (!input) throw runtime_error("cannot open " + opt.files.front());
    if (hts_check_EOF(input.get()) < 1) throw runtime_error("missing BGZF EOF marker");
    Workers workers(io.configure(opt, input.get()));
    Header h(bcf_hdr_read(input.get()), bcf_hdr_destroy);
    if (!h) throw runtime_error("cannot read VCF/BCF header");
    int n = bcf_hdr_nsamples(h.get());
    check_samples(n, opt.quiet);
    for (auto tag : {"DP", "AD"}) {
        int id = bcf_hdr_id2int(h.get(), BCF_DT_ID, tag);
        if (!bcf_hdr_idinfo_exists(h.get(), BCF_HL_FMT, id) ||
            bcf_hdr_id2type(h.get(), BCF_HL_FMT, id) != BCF_HT_INT)
            throw runtime_error("missing integer FORMAT/" + string(tag));
    }
    for (auto tag : {"ERR", "SIG", "WARN", "FIT", "OTHER_FITS", "SLOPE_RES", "DISP_RES", "QVAL",
                     "QVAL_INV", "QVAL_LO", "QVAL_HI"}) {
        int id = bcf_hdr_id2int(h.get(), BCF_DT_ID, tag);
        if (bcf_hdr_idinfo_exists(h.get(), tag[0] == 'Q' ? BCF_HL_FMT : BCF_HL_INFO, id))
            throw runtime_error("annotation field already defined: " + string(tag));
    }
    model_header(h.get(), opt);
    check(bcf_hdr_append(h.get(), "##needlestackAnnotation=<depth=SUM_AD,reference=AD0>"),
          "cannot add annotation settings");
    check(bcf_hdr_sync(h.get()), "cannot finalize VCF header");
    Writer out(opt, h.get(), io);
    Stats total;
    const int batch = std::clamp(65536 / n, 1, 1024);
    vector<Record> records;
    for (int i = 0; i < batch; ++i) records.push_back(record());
    vector<Stats> stats(batch);
    for (;;) {
        int count = 0;
        for (; count < batch; ++count) {
            auto r = records[count].get();
            int rc = bcf_read(input.get(), h.get(), r);
            if (rc == -1) break;
            if (rc < 0 || r->errcode) throw runtime_error("invalid record or undeclared VCF tag");
        }
        if (!count) break;
        workers.each(count, [&](size_t i) {
            auto r = records[i].get();
            try {
                annotate_site(opt, h.get(), r, stats[i]);
            } catch (const std::exception& e) {
                throw runtime_error(string(bcf_hdr_id2name(h.get(), r->rid)) + ":" +
                                    std::to_string(r->pos + 1) + ": " + e.what());
            }
        });
        for (int i = 0; i < count; ++i) {
            out.write(records[i].get());
            ++total.written;
        }
        if (count < batch) break;
    }
    for (auto& s : stats) total.add(s);
    check(hts_close(input.release()), "error closing VCF/BCF input");
    out.finish();
    return total;
}
} // namespace ns
