// SPDX-License-Identifier: GPL-3.0-or-later
#include "variants.hpp"

#include <htslib/faidx.h>

#include <algorithm>
#include <array>
#include <cctype>
#include <charconv>
#include <climits>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <limits>
#include <map>
#include <mutex>
#include <string>
#include <string_view>
#include <unordered_map>
#include <utility>
#include <vector>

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

struct FaiReference {
    std::unique_ptr<faidx_t, decltype(&fai_destroy)> fai;
    vector<std::pair<string, int64_t>> contigs;
    std::unordered_map<string, int32_t> ids;
    std::mutex mutex;

    explicit FaiReference(const string& path)
        : fai(fai_load3(path.c_str(), nullptr, nullptr, 0), fai_destroy) {
        if (!fai) throw runtime_error("cannot read indexed reference " + path);
        constexpr auto allowed = "0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz"
                                 "!#$%&*+./:;=?@^_|~-";
        for (int i = 0; i < faidx_nseq(fai.get()); ++i) {
            string name = faidx_iseq(fai.get(), i);
            hts_pos_t size = faidx_seq_len64(fai.get(), name.c_str());
            if (size <= 0 || name.empty() || name.front() == '*' || name.front() == '=' ||
                name.find_first_not_of(allowed) != string::npos) {
                throw runtime_error("invalid reference contig " + name);
            }
            ids.emplace(name, int32_t(contigs.size()));
            contigs.emplace_back(std::move(name), int64_t(size));
        }
        if (contigs.empty()) throw runtime_error("empty FASTA index");
    }

    int32_t id(const string& name) const {
        auto it = ids.find(name);
        if (it == ids.end()) throw runtime_error("unknown contig in reference: " + name);
        return it->second;
    }

    string get(int32_t rid, int64_t begin, int64_t end) {
        const auto& [name, size] = contigs[size_t(rid)];
        if (begin < 0 || end > size || end <= begin)
            throw runtime_error("out of range reference request on " + name);
        hts_pos_t len = 0;
        std::lock_guard<std::mutex> lk(mutex);
        std::unique_ptr<char, decltype(&std::free)> raw(
            faidx_fetch_seq64(fai.get(), name.c_str(), begin, end - 1, &len), std::free);
        if (!raw || len != end - begin)
            throw runtime_error("cannot read reference sequence: " + name);
        string s(raw.get(), size_t(len));
        for (char& c : s) c = char(std::toupper(static_cast<unsigned char>(c)));
        return s;
    }
};

string hash_pg_target_sequence(FaiReference& ref, const vector<pg::GenomicInterval>& ivs) {
    pg::Sha256 h;
    for (const auto& iv : ivs) {
        int64_t clen = ref.contigs[size_t(iv.rid)].second;
        int64_t pad_beg = std::max<int64_t>(0, iv.begin - 3);
        int64_t pad_end = std::min<int64_t>(clen, iv.end + 3);
        string seq = ref.get(iv.rid, pad_beg, pad_end);
        h.update_str(ref.contigs[size_t(iv.rid)].first);
        h.update_str(":");
        h.update_str(std::to_string(iv.begin));
        h.update_str("-");
        h.update_str(std::to_string(iv.end));
        h.update_str("@");
        h.update_str(std::to_string(pad_beg));
        h.update_str("-");
        h.update_str(std::to_string(pad_end));
        h.update_str("=");
        h.update_str(seq);
        h.update_str("\n");
    }
    return h.hex();
}

enum class AltKind { Symbolic, Snv, Compat };

struct ClassifiedAlt {
    AltKind kind = AltKind::Compat;
    int64_t snv_pos0 = 0;
    int ref_nt = -1;
    int alt_nt = -1;
};

ClassifiedAlt classify_alt_allele(std::string_view ref_s, std::string_view alt_s, int64_t pos0) {
    if (alt_s.empty() || alt_s == "." || alt_s == "*" || alt_s.front() == '<') {
        return {AltKind::Symbolic, pos0, -1, -1};
    }
    size_t r_end = ref_s.size(), a_end = alt_s.size();
    while (r_end > 1 && a_end > 1 &&
           std::toupper(static_cast<unsigned char>(ref_s[r_end - 1])) ==
               std::toupper(static_cast<unsigned char>(alt_s[a_end - 1]))) {
        --r_end;
        --a_end;
    }
    size_t lead = 0;
    while (r_end - lead > 1 && a_end - lead > 1 &&
           std::toupper(static_cast<unsigned char>(ref_s[lead])) ==
               std::toupper(static_cast<unsigned char>(alt_s[lead]))) {
        ++lead;
    }
    if (r_end - lead == 1 && a_end - lead == 1) {
        int rnt = pg::base_to_nt(ref_s[lead]);
        int ant = pg::base_to_nt(alt_s[lead]);
        if (rnt >= 0 && ant >= 0 && rnt != ant) {
            return {AltKind::Snv, pos0 + int64_t(lead), rnt, ant};
        }
    }
    return {AltKind::Compat, pos0, -1, -1};
}

void extract_record_observations(const Options& o, const bcf_hdr_t* h, bcf1_t* r, Integers& dp,
                                 Integers& ad, int& out_width, vector<Observation>& obs,
                                 Stats& stats) {
    int n = bcf_hdr_nsamples(h), k = r->n_allele - 1;
    if (int(r->n_sample) != n || n > INT_MAX / std::max(1, k + 1))
        throw runtime_error("invalid sample or allele count");
    int nad = bcf_get_fmt(h, r, "AD") ? ad.get(h, r, "AD") : 0;
    int ndp = bcf_get_fmt(h, r, "DP") ? dp.get(h, r, "DP") : 0;
    int req_alleles = std::max(1, k + 1);
    if (k == 0 && nad <= 0) {
        if (ndp && ndp != n) throw runtime_error("expected scalar DP");
        out_width = 0;
        obs.assign(static_cast<size_t>(n), {});
        if (ndp == n) {
            for (int i = 0; i < n; ++i) {
                if (dp.data[i] == bcf_int32_missing) continue;
                if (dp.data[i] < 0) throw runtime_error("negative DP");
                obs[static_cast<size_t>(i)] = {o.ad_depth ? 0 : dp.data[i], 0, dp.data[i]};
            }
        }
        return;
    }
    if ((ndp && ndp != n) || nad <= 0 || nad % n || nad > n * req_alleles)
        throw runtime_error("expected scalar DP and one AD count per allele");
    int width = nad / n;
    out_width = width;
    obs.assign(size_t(n), {});
    for (int i = 0; i < n; ++i) {
        bool has_dp = ndp && dp.data[i] != bcf_int32_missing;
        int depth = has_dp ? dp.data[i] : 0;
        if (depth < 0) throw runtime_error("negative DP");
        auto* counts = ad.data + i * width;
        int64_t sum = 0;
        int present = 0;
        for (int j = 0; j < width; ++j) {
            if (counts[j] == bcf_int32_missing || counts[j] == bcf_int32_vector_end) continue;
            if (counts[j] < 0) throw runtime_error("negative AD");
            ++present;
            sum += counts[j];
        }
        if (!present) continue;
        if (present != req_alleles) throw runtime_error("incomplete AD");
        if (sum > INT_MAX) throw runtime_error("sum of AD exceeds integer range");
        if (has_dp) {
            stats.ad_above += sum > depth;
            stats.ad_below += sum < depth;
        }
        obs[size_t(i)] = {o.ad_depth ? int(sum) : std::max(depth, int(sum)), 0, counts[0]};
    }
}

void annotate_site(const Options& o, const bcf_hdr_t* h, bcf1_t* r, Stats& stats) {
    ++stats.positions;
    int n = bcf_hdr_nsamples(h), k = r->n_allele - 1;
    if (k <= 0) return;
    Integers dp, ad;
    int width = 0;
    vector<Observation> obs;
    extract_record_observations(o, h, r, dp, ad, width, obs, stats);

    vector<float> err(k, missing()), sigma(k, missing()), q(n * k, missing()), inv(n * k, missing());
    vector<float> lo, hi;
    vector<float> slope, dispersion;
    if (o.solver == Solver::Compat) {
        slope.assign(k, missing());
        dispersion.assign(k, missing());
    }
    string warnings, statuses, others;
    for (int j = 0; j < k; ++j) {
        for (int i = 0; i < n; ++i)
            if (obs[i].dp) obs[i].ao = ad.data[i * width + j + 1];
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

uint64_t locus_key(int32_t rid, int64_t pos0) {
    return (uint64_t(uint32_t(rid)) << 40) | (uint64_t(pos0) & ((1ULL << 40) - 1));
}

struct PreparedSnvLocus {
    int block_id = 0;
    uint8_t ref_nt = 0;
    uint8_t flank_l = 4;
    uint8_t flank_r = 4;
    uint8_t hp_mask = 0;
    vector<int32_t> bg_dp;
    std::array<vector<int32_t>, 4> bg_ao;
};

pg::PosMeta fetch_verified_pos_meta(FaiReference& ref, int32_t fai_rid, int64_t pos0,
                                    char expected_ref_base) {
    int64_t clen = ref.contigs[size_t(fai_rid)].second;
    if (pos0 < 0 || pos0 >= clen) {
        throw runtime_error("coordinate out of reference bounds on " +
                            ref.contigs[size_t(fai_rid)].first + ":" + std::to_string(pos0 + 1));
    }
    int64_t pad_beg = std::max<int64_t>(0, pos0 - 3);
    int64_t pad_end = std::min<int64_t>(clen, pos0 + 4);
    string seq = ref.get(fai_rid, pad_beg, pad_end);
    int64_t s_idx = pos0 - pad_beg;
    char ref_ch = seq[size_t(s_idx)];
    if (expected_ref_base != '\0') {
        char exp_u = char(std::toupper(static_cast<unsigned char>(expected_ref_base)));
        if (exp_u != ref_ch) {
            throw runtime_error("VCF REF base '" + string(1, exp_u) +
                                "' does not match reference FASTA base '" + string(1, ref_ch) +
                                "' at " + ref.contigs[size_t(fai_rid)].first + ":" +
                                std::to_string(pos0 + 1));
        }
    }
    int rnt = pg::base_to_nt(ref_ch);
    pg::PosMeta pm;
    pm.rid = fai_rid;
    pm.pos0 = pos0;
    pm.ref_nt = rnt >= 0 ? uint8_t(rnt) : 4;
    int fl = (pos0 >= 1) ? pg::base_to_nt(seq[size_t(s_idx - 1)]) : -1;
    int fr = (pos0 + 1 < clen) ? pg::base_to_nt(seq[size_t(s_idx + 1)]) : -1;
    pm.flank_l = fl >= 0 ? uint8_t(fl) : 4;
    pm.flank_r = fr >= 0 ? uint8_t(fr) : 4;
    uint8_t hpm = 0;
    for (int b = 0; b < 4; ++b) {
        if (pg::homopolymer_run(seq, s_idx, "ACGT"[b]) >= 4) hpm |= uint8_t(1u << b);
    }
    pm.hp_mask = hpm;
    return pm;
}

void verify_record_ref_bases(FaiReference& ref, int32_t fai_rid, int64_t pos0,
                             std::string_view ref_allele) {
    int64_t clen = ref.contigs[size_t(fai_rid)].second;
    if (ref_allele.empty() || pos0 < 0 || pos0 + int64_t(ref_allele.size()) > clen) {
        throw runtime_error("VCF REF span exceeds reference contig bounds at " +
                            ref.contigs[size_t(fai_rid)].first + ":" + std::to_string(pos0 + 1));
    }
    string seq = ref.get(fai_rid, pos0, pos0 + int64_t(ref_allele.size()));
    for (size_t i = 0; i < ref_allele.size(); ++i) {
        char vc = char(std::toupper(static_cast<unsigned char>(ref_allele[i])));
        char fc = seq[i];
        if (vc != fc) {
            throw runtime_error("VCF REF allele '" + string(ref_allele) +
                                "' does not match reference FASTA '" + seq + "' at " +
                                ref.contigs[size_t(fai_rid)].first + ":" +
                                std::to_string(pos0 + 1));
        }
    }
}

void annotate_pg_site(const Options& o, const bcf_hdr_t* h, bcf1_t* r, int32_t fai_rid,
                      const pg::TrainedPgModel& trained, const vector<int>& target_excl_unit,
                      const vector<double>& target_mult_bm,
                      const std::unordered_map<uint64_t, PreparedSnvLocus>& locus_map,
                      Stats& stats) {
    ++stats.positions;
    bcf_unpack(r, BCF_UN_ALL);
    int n = bcf_hdr_nsamples(h), k = r->n_allele - 1;
    if (k <= 0) return;

    Integers dp, ad;
    int width = 0;
    vector<Observation> obs;
    extract_record_observations(o, h, r, dp, ad, width, obs, stats);

    std::string_view ref_s(r->d.allele[0]);
    bool any_pg = false, any_compat = false;

    string models_str, fits_str, pg_ctx_str, pg_prior_str, warnings_str, others_str;

    vector<float> err(k, missing()), sigma(k, missing()), q(size_t(n * k), missing()),
        inv(size_t(n * k), missing());
    vector<float> lo, hi, slope, dispersion;
    if (o.solver == Solver::Compat) {
        slope.assign(size_t(k), missing());
        dispersion.assign(size_t(k), missing());
    }

    vector<float> pgq(size_t(n * k), missing()), s_mult(size_t(n * k), missing());
    vector<int32_t> bg_don(size_t(n * k), bcf_int32_missing),
        bg_dp(size_t(n * k), bcf_int32_missing), bg_ao(size_t(n * k), bcf_int32_missing);
    vector<vector<string>> bg_stat_parts(size_t(n), vector<string>(size_t(k), "."));

    vector<int32_t> t_dp(static_cast<size_t>(n)), t_ao(static_cast<size_t>(n));
    vector<double> t_smult(static_cast<size_t>(n), 1.0);
    for (int i = 0; i < n; ++i) t_dp[size_t(i)] = obs[size_t(i)].dp;

    const char* pg_model_lbl = (o.model == CallingModel::PgLodo) ? "PG_LODO" : "PG_LODO_M2";

    for (int j = 0; j < k; ++j) {
        if (j > 0) {
            models_str += ',';
            fits_str += ',';
            pg_ctx_str += ',';
            pg_prior_str += ',';
            warnings_str += ',';
            others_str += ',';
        }
        ClassifiedAlt ca = classify_alt_allele(ref_s, r->d.allele[j + 1], r->pos);
        if (ca.kind == AltKind::Symbolic) {
            models_str += '.';
            fits_str += '.';
            pg_ctx_str += '.';
            pg_prior_str += '.';
            warnings_str += '.';
            others_str += '.';
            continue;
        }
        if (ca.kind == AltKind::Snv) {
            any_pg = true;
            auto lit = locus_map.find(locus_key(fai_rid, ca.snv_pos0));
            if (lit == locus_map.end()) {
                throw runtime_error("SNV coordinate is missing from prepared background panel");
            }
            const auto& loc = lit->second;
            for (int i = 0; i < n; ++i) {
                t_ao[size_t(i)] = obs[size_t(i)].dp ? ad.data[i * width + j + 1] : 0;
            }
            char left_ch = (loc.flank_l < 4) ? "ACGT"[loc.flank_l] : 'N';
            char right_ch = (loc.flank_r < 4) ? "ACGT"[loc.flank_r] : 'N';
            int hp_ref = (loc.hp_mask & (1u << loc.ref_nt)) ? 4 : 1;
            int hp_alt = (loc.hp_mask & (1u << ca.alt_nt)) ? 4 : 0;
            int sub6 = 0;
            int ctx = pg::encode_snv_ctx192(left_ch, loc.ref_nt, ca.alt_nt, right_ch,
                                            std::max(hp_ref, hp_alt), sub6);
            int sub12 = pg::encode_subst12(loc.ref_nt, ca.alt_nt);
            for (int i = 0; i < n; ++i) {
                t_smult[size_t(i)] = target_mult_bm[(size_t(i) * size_t(trained.n_blocks) +
                                                     size_t(loc.block_id)) *
                                                        pg::N_SUB12 +
                                                    size_t(sub12)];
            }
            vector<pg::AlleleSampleScore> sc_vec;
            string ctx_lbl, prior_lbl;
            pg::score_snv_allele(trained, o, loc.block_id, loc.ref_nt, ca.alt_nt, ctx,
                                 loc.bg_dp.data(), loc.bg_ao[size_t(ca.alt_nt)].data(), size_t(n),
                                 t_dp.data(), t_ao.data(), target_excl_unit.data(), t_smult.data(),
                                 sc_vec, ctx_lbl, &prior_lbl);
            ++stats.fitted;
            bool any_insuff = false;
            for (int i = 0; i < n; ++i) {
                const auto& sc = sc_vec[size_t(i)];
                if (sc.insufficient_bg) any_insuff = true;
                size_t slot = size_t(i * k + j);
                pgq[slot] = std::isfinite(sc.pgq) ? float(sc.pgq) : missing();
                s_mult[slot] = t_dp[size_t(i)] > 0 ? float(sc.s_mult) : missing();
                bg_don[slot] = sc.bg_don;
                bg_dp[slot] = sc.bg_dp;
                bg_ao[slot] = sc.bg_ao;
                bg_stat_parts[size_t(i)][size_t(j)] = sc.bg_stat_str();
            }
            if (any_insuff) ++stats.insufficient_bg;

            models_str += pg_model_lbl;
            fits_str += '.';
            pg_ctx_str += ctx_lbl;
            pg_prior_str += prior_lbl;
            warnings_str += '.';
            others_str += '.';
        } else {
            any_compat = true;
            for (int i = 0; i < n; ++i)
                if (obs[size_t(i)].dp) obs[size_t(i)].ao = ad.data[i * width + j + 1];
            auto m = fit(obs, o);
            stats.observe(m);
            models_str += "COMPAT";
            fits_str += fit_status(m);
            pg_ctx_str += '.';
            pg_prior_str += '.';
            warnings_str += warning(m);
            others_str += other_fits(m);
            if (m) {
                err[size_t(j)] = float(m.error);
                sigma[size_t(j)] = float(m.sigma);
                if (m.status == FitStatus::Compat && !slope.empty()) {
                    slope[size_t(j)] = float(m.slope_residual);
                    dispersion[size_t(j)] = float(m.dispersion_residual);
                }
                auto& dst = m.inverted ? inv : q;
                for (int i = 0; i < n; ++i) dst[size_t(i * k + j)] = float(m.q[size_t(i)]);
                if (!m.alternatives.empty()) {
                    if (lo.empty()) {
                        lo.assign(size_t(n * k), missing());
                        hi.assign(size_t(n * k), missing());
                    }
                    for (int i = 0; i < n; ++i) {
                        auto range = m.range(size_t(i));
                        lo[size_t(i * k + j)] = float(range.first);
                        hi[size_t(i * k + j)] = float(range.second);
                    }
                }
            }
        }
    }

    if (!any_pg && !any_compat) return;

    check(bcf_update_info_string(h, r, "MODEL", models_str.c_str()), "MODEL");
    if (any_pg) {
        check(bcf_update_info_string(h, r, "PG_CTX", pg_ctx_str.c_str()), "PG_CTX");
        check(bcf_update_info_string(h, r, "PG_PRIOR", pg_prior_str.c_str()), "PG_PRIOR");
        check(bcf_update_format_float(h, r, "PGQ", pgq.data(), n * k), "PGQ");
        check(bcf_update_format_float(h, r, "S_MULT", s_mult.data(), n * k), "S_MULT");
        check(bcf_update_format_int32(h, r, "BG_DON", bg_don.data(), n * k), "BG_DON");
        check(bcf_update_format_int32(h, r, "BG_DP", bg_dp.data(), n * k), "BG_DP");
        check(bcf_update_format_int32(h, r, "BG_AO", bg_ao.data(), n * k), "BG_AO");
        vector<string> joined_bg_stat(static_cast<size_t>(n));
        vector<const char*> bg_stat_ptrs(static_cast<size_t>(n));
        for (int i = 0; i < n; ++i) {
            string& js = joined_bg_stat[size_t(i)];
            for (int j = 0; j < k; ++j) {
                if (j > 0) js += ',';
                js += bg_stat_parts[size_t(i)][size_t(j)];
            }
            bg_stat_ptrs[size_t(i)] = js.c_str();
        }
        check(bcf_update_format_string(h, r, "BG_STAT", bg_stat_ptrs.data(), n), "BG_STAT");
    }
    if (any_compat) {
        check(bcf_update_info_float(h, r, "ERR", err.data(), k), "ERR");
        check(bcf_update_info_float(h, r, "SIG", sigma.data(), k), "SIG");
        check(bcf_update_info_string(h, r, "FIT", fits_str.c_str()), "FIT");
        if (!slope.empty()) {
            check(bcf_update_info_float(h, r, "SLOPE_RES", slope.data(), k), "SLOPE_RES");
            check(bcf_update_info_float(h, r, "DISP_RES", dispersion.data(), k), "DISP_RES");
        }
        if (warnings_str.find_first_not_of(".,") != string::npos)
            check(bcf_update_info_string(h, r, "WARN", warnings_str.c_str()), "WARN");
        check(bcf_update_format_float(h, r, "QVAL", q.data(), n * k), "QVAL");
        check(bcf_update_format_float(h, r, "QVAL_INV", inv.data(), n * k), "QVAL_INV");
        if (!lo.empty()) {
            check(bcf_update_info_string(h, r, "OTHER_FITS", others_str.c_str()), "OTHER_FITS");
            check(bcf_update_format_float(h, r, "QVAL_LO", lo.data(), n * k), "QVAL_LO");
            check(bcf_update_format_float(h, r, "QVAL_HI", hi.data(), n * k), "QVAL_HI");
        }
    }
}

void verify_header_contigs_against_fasta(const bcf_hdr_t* h, const FaiReference& ref) {
    for (int i = 0; i < h->nhrec; ++i) {
        const bcf_hrec_t* hr = h->hrec[i];
        if (!hr || hr->type != BCF_HL_CTG) continue;
        int id_idx = bcf_hrec_find_key(const_cast<bcf_hrec_t*>(hr), "ID");
        int len_idx = bcf_hrec_find_key(const_cast<bcf_hrec_t*>(hr), "length");
        if (id_idx < 0 || !hr->vals[id_idx]) continue;
        string cname = hr->vals[id_idx];
        auto it = ref.ids.find(cname);
        if (it == ref.ids.end()) continue;
        if (len_idx >= 0 && hr->vals[len_idx]) {
            int64_t vlen = 0;
            std::string_view ls = hr->vals[len_idx];
            auto r = std::from_chars(ls.data(), ls.data() + ls.size(), vlen);
            if (r.ec == std::errc{} && r.ptr == ls.end() &&
                vlen != ref.contigs[size_t(it->second)].second) {
                throw runtime_error("VCF header contig '" + cname + "' length (" +
                                    std::to_string(vlen) + ") does not match reference FASTA (" +
                                    std::to_string(ref.contigs[size_t(it->second)].second) + ")");
            }
        }
    }
}

Stats annotate_pg(const Options& opt) {
    pg::validate_output_destinations(opt);
    FaiReference ref(opt.reference);

    BgzfPool io;
    File input(bcf_open(opt.files.front().c_str(), "r"), hts_close);
    if (!input) throw runtime_error("cannot open " + opt.files.front());
    if (hts_check_EOF(input.get()) < 1) throw runtime_error("missing BGZF EOF marker");
    int compute_threads = io.configure(opt, input.get());
    Workers workers(compute_threads);

    Header h(bcf_hdr_read(input.get()), bcf_hdr_destroy);
    if (!h) throw runtime_error("cannot read VCF/BCF header");
    int n = bcf_hdr_nsamples(h.get());
    if (n < 1) throw runtime_error("annotate requires at least one sample column");
    if (n > 32767) throw runtime_error("PG model supports at most 32767 samples");

    verify_header_contigs_against_fasta(h.get(), ref);

    int ad_id = bcf_hdr_id2int(h.get(), BCF_DT_ID, "AD");
    int dp_id = bcf_hdr_id2int(h.get(), BCF_DT_ID, "DP");
    if (!bcf_hdr_idinfo_exists(h.get(), BCF_HL_FMT, ad_id) ||
        bcf_hdr_id2type(h.get(), BCF_HL_FMT, ad_id) != BCF_HT_INT)
        throw runtime_error("missing integer FORMAT/AD");
    if (bcf_hdr_idinfo_exists(h.get(), BCF_HL_FMT, dp_id) &&
        bcf_hdr_id2type(h.get(), BCF_HL_FMT, dp_id) != BCF_HT_INT)
        throw runtime_error("expected integer FORMAT/DP");

    for (auto tag : {"ERR", "SIG", "WARN", "FIT", "OTHER_FITS", "SLOPE_RES", "DISP_RES", "MODEL",
                     "PG_CTX", "PG_PRIOR"}) {
        int id = bcf_hdr_id2int(h.get(), BCF_DT_ID, tag);
        if (bcf_hdr_idinfo_exists(h.get(), BCF_HL_INFO, id))
            throw runtime_error("annotation field already defined: " + string(tag));
    }
    for (auto tag : {"QVAL", "QVAL_INV", "QVAL_LO", "QVAL_HI", "PGQ", "S_MULT", "BG_DON", "BG_DP",
                     "BG_AO", "BG_STAT"}) {
        int id = bcf_hdr_id2int(h.get(), BCF_DT_ID, tag);
        if (bcf_hdr_idinfo_exists(h.get(), BCF_HL_FMT, id))
            throw runtime_error("annotation field already defined: " + string(tag));
    }
    for (auto key : {"needlestackModel", "needlestackPGModel", "needlestackAnnotation"})
        if (bcf_hdr_get_hrec(h.get(), BCF_HL_STR, "ID", "needlestack", key))
            throw runtime_error("annotation settings already defined: " + string(key));

    vector<string> names;
    names.reserve(size_t(n));
    for (int i = 0; i < n; ++i) names.emplace_back(h->samples[i]);
    auto pairs = read_pairs(opt.pairs, names);
    vector<std::pair<int, int>> raw_pairs;
    raw_pairs.reserve(pairs.size());
    for (auto p : pairs) raw_pairs.push_back({p.tumor, p.normal});

    struct StagedSampleObs {
        bool has_dp = false;
        int32_t dp = 0;
        int32_t max_nonref = 0;
        int32_t max_unassigned = 0;
        std::array<uint8_t, 4> has_alt{};
        std::array<int32_t, 4> ao{};
    };
    struct StagedLocus {
        pg::PosMeta pm;
        vector<StagedSampleObs> samp;
    };

    struct SpanOffsetSnvs {
        char ref_base = 'N';
        // samp_ao[i][ant] >= 0 when observed for sample i and alternate nucleotide ant in 0..3.
        vector<std::array<int32_t, 4>> samp_ao;
    };
    struct SpanAccum {
        char anchor_ref_base = 'N';
        bool stage_anchor = false;
        bool has_sym_unass = false;
        vector<int32_t> dp;
        vector<int32_t> min_ro;
        vector<int32_t> max_sym_unass;
        std::map<int64_t, SpanOffsetSnvs> snv_offsets;
        std::map<string, vector<int32_t>> other_alts;
    };

    // Shared normalized-locus reconciliation for --all-sites panel building and bounded-memory
    // streaming --bg-model annotation.
    struct LocusReconciler {
        const Options& opt;
        const bcf_hdr_t* h;
        FaiReference& ref;
        int n;
        bool require_sorted;
        bool all_sites_mode;
        bool streaming_evict;

        Integers dp_buf, ad_buf, ao_buf;
        // Keyed by (first-seen contig stream order ord_rid, 0-based coordinate pos0) so valid
        // VCF/BCF files whose header contig order differs from the FASTA evict in bounded memory.
        std::map<std::pair<int32_t, int64_t>, StagedLocus> staged_loci;
        vector<int32_t> frid_to_ord;
        int32_t next_ord_rid = 0;
        int32_t cur_ord_rid = -1;
        int64_t prev_pos0 = -1;
        std::pair<int32_t, int64_t> frontier_key{-1, -1};
        bool has_evicted = false;
        std::pair<int32_t, int64_t> max_evicted_key{-1, -1};
        vector<ClassifiedAlt> rec_alts;

        // Consecutive same-anchor sibling span accumulator (used in all_sites_mode to reconcile
        // split padded multiallelic SNVs such as REF=AA ALT=CA,AG across normalized offsets).
        std::pair<int32_t, int64_t> active_span_anchor{-1, -1};
        int32_t active_span_frid = -1;
        std::map<size_t, SpanAccum> active_spans_by_reflen;

        LocusReconciler(const Options& o, const bcf_hdr_t* hdr, FaiReference& r, int n_samp,
                        bool req_sorted, bool all_sites, bool evict)
            : opt(o), h(hdr), ref(r), n(n_samp), require_sorted(req_sorted),
              all_sites_mode(all_sites), streaming_evict(evict),
              frid_to_ord(r.contigs.size(), -1) {}

        int32_t ord_for_frid(int32_t frid) const {
            return (frid >= 0 && size_t(frid) < frid_to_ord.size()) ? frid_to_ord[size_t(frid)]
                                                                    : -1;
        }

        int64_t max_active_pos0_on_ord(int32_t ord_rid) const {
            if (ord_rid < 0) return -1;
            auto it = staged_loci.upper_bound(
                std::make_pair(ord_rid, std::numeric_limits<int64_t>::max()));
            if (it == staged_loci.begin()) return -1;
            --it;
            return it->first.first == ord_rid ? it->first.second : -1;
        }

        StagedLocus& get_staged(int32_t ord_rid, int32_t l_frid, int64_t l_pos0, char exp_ref) {
            auto key = std::make_pair(ord_rid, l_pos0);
            if (has_evicted && key <= max_evicted_key) {
                throw runtime_error("unsorted VCF/BCF exceeds streaming consistency window; "
                                    "sort input with bcftools sort");
            }
            auto it = staged_loci.find(key);
            if (it != staged_loci.end()) return it->second;
            StagedLocus sl;
            sl.pm = fetch_verified_pos_meta(ref, l_frid, l_pos0, exp_ref);
            sl.samp.resize(static_cast<size_t>(n));
            return staged_loci.emplace(key, std::move(sl)).first->second;
        }

        void evict_if_needed() {
            if (!streaming_evict) return;
            const size_t max_loci =
                std::max<size_t>(64, 262144 / std::max<size_t>(1, static_cast<size_t>(n)));
            if (staged_loci.size() <= max_loci) return;
            const size_t keep_loci = max_loci / 2;
            const size_t target_erase = staged_loci.size() - keep_loci;
            auto cut = staged_loci.begin();
            size_t erased = 0;
            while (erased < target_erase && cut != staged_loci.end() &&
                   cut->first < frontier_key) {
                ++cut;
                ++erased;
            }
            if (cut != staged_loci.begin()) {
                has_evicted = true;
                max_evicted_key = std::prev(cut)->first;
                staged_loci.erase(staged_loci.begin(), cut);
            }
        }

        void flush_active_spans() {
            if (active_spans_by_reflen.empty()) return;
            const int32_t ord_rid = active_span_anchor.first;
            const int64_t anc_pos0 = active_span_anchor.second;
            const int32_t frid = active_span_frid;
            vector<int64_t> total_snv(static_cast<size_t>(n), 0);
            vector<int64_t> total_other(static_cast<size_t>(n), 0);
            for (const auto& [ref_len, sp] : active_spans_by_reflen) {
                (void)ref_len;
                std::fill(total_snv.begin(), total_snv.end(), 0);
                std::fill(total_other.begin(), total_other.end(), 0);
                for (const auto& [off, osnv] : sp.snv_offsets) {
                    (void)off;
                    for (int i = 0; i < n; ++i) {
                        for (int a = 0; a < 4; ++a) {
                            int32_t v = osnv.samp_ao[static_cast<size_t>(i)][static_cast<size_t>(a)];
                            if (v > 0) total_snv[static_cast<size_t>(i)] += int64_t(v);
                        }
                    }
                }
                for (const auto& [alt_str, ovec] : sp.other_alts) {
                    (void)alt_str;
                    for (int i = 0; i < n; ++i) {
                        int32_t v = ovec[static_cast<size_t>(i)];
                        if (v > 0) total_other[static_cast<size_t>(i)] += int64_t(v);
                    }
                }
                if (sp.stage_anchor) {
                    auto& sl_anc = get_staged(ord_rid, frid, anc_pos0, sp.anchor_ref_base);
                    auto it0 = sp.snv_offsets.find(0);
                    for (int i = 0; i < n; ++i) {
                        int32_t d = sp.dp[static_cast<size_t>(i)];
                        int32_t mro = sp.min_ro[static_cast<size_t>(i)];
                        if (d <= 0 || mro == std::numeric_limits<int32_t>::max()) continue;
                        int64_t snv_here = 0;
                        if (it0 != sp.snv_offsets.end()) {
                            for (int a = 0; a < 4; ++a) {
                                int32_t v = it0->second.samp_ao[static_cast<size_t>(i)]
                                                               [static_cast<size_t>(a)];
                                if (v > 0) snv_here += int64_t(v);
                            }
                        }
                        int64_t other_snv = total_snv[static_cast<size_t>(i)] - snv_here;
                        int64_t ref_here = int64_t(mro) + other_snv;
                        int32_t nr_here =
                            int32_t(std::clamp<int64_t>(int64_t(d) - ref_here, 0, d));
                        auto& so = sl_anc.samp[static_cast<size_t>(i)];
                        so.max_nonref = std::max(so.max_nonref, nr_here);
                        if (sp.has_sym_unass) {
                            int64_t explained_elsewhere =
                                other_snv + total_other[static_cast<size_t>(i)];
                            int32_t rem_anc_unass = int32_t(std::max<int64_t>(
                                0, int64_t(sp.max_sym_unass[static_cast<size_t>(i)]) -
                                       explained_elsewhere));
                            so.max_unassigned = std::max(so.max_unassigned, rem_anc_unass);
                        }
                    }
                }
                for (const auto& [off, osnv] : sp.snv_offsets) {
                    if (off == 0 && sp.stage_anchor) continue;
                    auto& sl_off = get_staged(ord_rid, frid, anc_pos0 + off, osnv.ref_base);
                    for (int i = 0; i < n; ++i) {
                        int32_t d = sp.dp[static_cast<size_t>(i)];
                        int32_t mro = sp.min_ro[static_cast<size_t>(i)];
                        if (d <= 0 || mro == std::numeric_limits<int32_t>::max()) continue;
                        int64_t snv_here = 0;
                        for (int a = 0; a < 4; ++a) {
                            int32_t v =
                                osnv.samp_ao[static_cast<size_t>(i)][static_cast<size_t>(a)];
                            if (v > 0) snv_here += int64_t(v);
                        }
                        int64_t other_snv = total_snv[static_cast<size_t>(i)] - snv_here;
                        int64_t ref_here = int64_t(mro) + other_snv;
                        int32_t nr_here =
                            int32_t(std::clamp<int64_t>(int64_t(d) - ref_here, 0, d));
                        auto& so = sl_off.samp[static_cast<size_t>(i)];
                        so.max_nonref = std::max(so.max_nonref, nr_here);
                    }
                }
            }
            active_spans_by_reflen.clear();
        }

        void reconcile_dp(StagedLocus& sl, int32_t l_frid, int64_t l_pos0,
                          const vector<Observation>& obs) {
            for (int i = 0; i < n; ++i) {
                auto& so = sl.samp[static_cast<size_t>(i)];
                int32_t d = obs[static_cast<size_t>(i)].dp;
                if (!so.has_dp) {
                    so.has_dp = true;
                    so.dp = d;
                } else if (so.dp != d) {
                    throw runtime_error("conflicting sample DP across records covering " +
                                        ref.contigs[static_cast<size_t>(l_frid)].first + ":" +
                                        std::to_string(l_pos0 + 1) + " (" + std::to_string(so.dp) +
                                        " vs " + std::to_string(d) + ")");
                }
            }
        }

        int32_t ingest_record(bcf1_t* rec) {
            bcf_unpack(rec, BCF_UN_ALL);
            const char* cname = bcf_hdr_id2name(h, rec->rid);
            if (!cname) throw runtime_error("invalid VCF contig ID");
            int32_t frid = ref.id(cname);
            int32_t& ord_slot = frid_to_ord[static_cast<size_t>(frid)];
            if (ord_slot < 0) ord_slot = next_ord_rid++;
            const int32_t ord_rid = ord_slot;
            const int64_t pos0 = rec->pos;
            const auto rec_key = std::make_pair(ord_rid, pos0);

            const bool backward_jump =
                (ord_rid < cur_ord_rid || (ord_rid == cur_ord_rid && pos0 < prev_pos0));
            if (backward_jump && require_sorted) {
                throw runtime_error("--all-sites input must be sorted by coordinate within "
                                    "contiguous contigs; sort input with bcftools sort");
            }
            if (!backward_jump) {
                cur_ord_rid = ord_rid;
                prev_pos0 = pos0;
            }
            if (rec_key > frontier_key) frontier_key = rec_key;

            if (all_sites_mode && !streaming_evict && !active_spans_by_reflen.empty() &&
                rec_key != active_span_anchor) {
                flush_active_spans();
            }

            evict_if_needed();
            if (has_evicted && rec_key <= max_evicted_key) {
                throw runtime_error("unsorted VCF/BCF exceeds streaming consistency window; "
                                    "sort input with bcftools sort");
            }

            std::string_view ref_sv(rec->d.allele[0]);
            verify_record_ref_bases(ref, frid, pos0, ref_sv);

            int width = 0;
            vector<Observation> obs;
            Stats dummy_stats;
            extract_record_observations(opt, h, rec, dp_buf, ad_buf, width, obs, dummy_stats);

            int k = rec->n_allele - 1;
            bool has_ao_fmt = bcf_get_fmt(h, rec, "AO") != nullptr;
            int ao_w = 0;
            if (has_ao_fmt) {
                int ao_id = bcf_hdr_id2int(h, BCF_DT_ID, "AO");
                if (!bcf_hdr_idinfo_exists(h, BCF_HL_FMT, ao_id) ||
                    bcf_hdr_id2type(h, BCF_HL_FMT, ao_id) != BCF_HT_INT) {
                    throw runtime_error("expected integer FORMAT/AO");
                }
                int nao = ao_buf.get(h, rec, "AO");
                if (nao <= 0 || nao % n != 0)
                    throw runtime_error("expected one FORMAT/AO vector per sample");
                ao_w = nao / n;
                if (k == 0) {
                    for (int i = 0; i < n; ++i) {
                        for (int t = 0; t < ao_w; ++t) {
                            int32_t v = ao_buf.data[i * ao_w + t];
                            if (v == bcf_int32_missing || v == bcf_int32_vector_end) continue;
                            if (v < 0) throw runtime_error("negative FORMAT/AO");
                            if (v > 0) {
                                throw runtime_error(
                                    "positive FORMAT/AO on reference-only record at " +
                                    ref.contigs[static_cast<size_t>(frid)].first + ":" +
                                    std::to_string(pos0 + 1));
                            }
                        }
                    }
                } else {
                    for (int i = 0; i < n; ++i) {
                        int vec_len = 0;
                        bool any_ao_present = false;
                        for (int t = 0; t < ao_w; ++t) {
                            int32_t v = ao_buf.data[i * ao_w + t];
                            if (v == bcf_int32_vector_end) break;
                            ++vec_len;
                            if (v != bcf_int32_missing) any_ao_present = true;
                        }
                        if (vec_len > k)
                            throw runtime_error("FORMAT/AO has more entries than ALT alleles");
                        if (any_ao_present && vec_len < k)
                            throw runtime_error("incomplete FORMAT/AO vector at " +
                                                ref.contigs[static_cast<size_t>(frid)].first + ":" +
                                                std::to_string(pos0 + 1));
                    }
                }
            }

            rec_alts.resize(static_cast<size_t>(std::max(0, k)));
            bool all_sym = (k > 0);
            bool any_padded_snv = false;
            for (int j = 0; j < k; ++j) {
                std::string_view alt_sv(rec->d.allele[j + 1]);
                const auto ca = classify_alt_allele(ref_sv, alt_sv, pos0);
                rec_alts[static_cast<size_t>(j)] = ca;
                if (ca.kind != AltKind::Symbolic) all_sym = false;
                if (ca.kind == AltKind::Snv && ca.snv_pos0 > pos0) any_padded_snv = true;

                bool is_angle_sym = (!alt_sv.empty() && alt_sv.front() == '<');
                for (int i = 0; i < n; ++i) {
                    int32_t raw_ad = (width > j + 1 &&
                                      ad_buf.data[i * width + j + 1] != bcf_int32_missing &&
                                      ad_buf.data[i * width + j + 1] != bcf_int32_vector_end)
                                         ? ad_buf.data[i * width + j + 1]
                                         : -1;
                    int32_t raw_ao = -1;
                    if (has_ao_fmt && j < ao_w) {
                        int32_t v = ao_buf.data[i * ao_w + j];
                        if (v != bcf_int32_missing && v != bcf_int32_vector_end) {
                            if (v < 0) throw runtime_error("negative FORMAT/AO");
                            raw_ao = v;
                        }
                    }
                    if (raw_ad < 0 && raw_ao >= 0) {
                        throw runtime_error("contradictory FORMAT/AD and FORMAT/AO counts "
                                            "(missing AD with present AO) at " +
                                            ref.contigs[static_cast<size_t>(frid)].first + ":" +
                                            std::to_string(pos0 + 1));
                    }
                    if (is_angle_sym && all_sites_mode && (raw_ad > 0 || raw_ao > 0)) {
                        throw runtime_error(
                            "--all-sites input contains positive symbolic alternate counts (" +
                            string(alt_sv) + ") at " +
                            ref.contigs[static_cast<size_t>(frid)].first + ":" +
                            std::to_string(pos0 + 1) +
                            "; unidentified alternate support cannot train reference background");
                    }
                    if ((all_sites_mode || is_angle_sym || ca.kind == AltKind::Snv) &&
                        raw_ad >= 0 && raw_ao >= 0 && raw_ad != raw_ao) {
                        throw runtime_error("contradictory FORMAT/AD and FORMAT/AO counts (" +
                                            std::to_string(raw_ad) + " vs " +
                                            std::to_string(raw_ao) + ") at " +
                                            ref.contigs[static_cast<size_t>(frid)].first + ":" +
                                            std::to_string(pos0 + 1));
                    }
                }
            }

            const bool use_span_accum = (all_sites_mode && !streaming_evict);
            const bool stage_anc =
                pg::base_to_nt(ref_sv[0]) >= 0 &&
                (all_sites_mode || k == 0 || all_sym || any_padded_snv);
            if (stage_anc) {
                auto& sl_anc = get_staged(ord_rid, frid, pos0, ref_sv[0]);
                reconcile_dp(sl_anc, frid, pos0, obs);
                if (!use_span_accum && width > 0 && (k == 0 || all_sym)) {
                    for (int i = 0; i < n; ++i) {
                        int32_t d = obs[static_cast<size_t>(i)].dp;
                        if (d <= 0) continue;
                        int64_t sum_ad = 0;
                        for (int j = 0; j < k + 1; ++j) sum_ad += ad_buf.data[i * width + j];
                        int32_t unass =
                            int32_t(std::clamp<int64_t>(int64_t(d) - sum_ad, 0, d));
                        auto& so = sl_anc.samp[static_cast<size_t>(i)];
                        so.max_unassigned = std::max(so.max_unassigned, unass);
                    }
                }
            }

            for (int j = 0; j < k; ++j) {
                const auto& ca = rec_alts[static_cast<size_t>(j)];
                if (ca.kind != AltKind::Snv) continue;
                auto& sl_snv = get_staged(ord_rid, frid, ca.snv_pos0, pg::nt_to_base(ca.ref_nt));
                reconcile_dp(sl_snv, frid, ca.snv_pos0, obs);
                if (width > 0) {
                    uint8_t ant = uint8_t(ca.alt_nt);
                    for (int i = 0; i < n; ++i) {
                        auto& so = sl_snv.samp[static_cast<size_t>(i)];
                        int32_t d = obs[static_cast<size_t>(i)].dp;
                        int32_t ao = d > 0 ? ad_buf.data[i * width + j + 1] : 0;
                        if (so.has_alt[ant] && so.ao[ant] != ao) {
                            throw runtime_error(
                                "conflicting alternate allele count across records covering " +
                                ref.contigs[static_cast<size_t>(frid)].first + ":" +
                                std::to_string(ca.snv_pos0 + 1));
                        }
                        so.has_alt[ant] = 1;
                        so.ao[ant] = ao;
                        int64_t sum_snv_ao = 0;
                        for (int a = 0; a < 4; ++a) {
                            if (a != int(sl_snv.pm.ref_nt))
                                sum_snv_ao += so.ao[static_cast<size_t>(a)];
                        }
                        if (sum_snv_ao > int64_t(d)) {
                            throw runtime_error(
                                "sum of alternate allele counts exceeds sample DP at " +
                                ref.contigs[static_cast<size_t>(frid)].first + ":" +
                                std::to_string(ca.snv_pos0 + 1));
                        }
                    }
                }
            }

            if (use_span_accum && width > 0) {
                active_span_anchor = rec_key;
                active_span_frid = frid;
                auto& sp = active_spans_by_reflen[ref_sv.size()];
                if (sp.dp.empty()) {
                    sp.anchor_ref_base = ref_sv[0];
                    sp.dp.assign(static_cast<size_t>(n), 0);
                    sp.min_ro.assign(static_cast<size_t>(n), std::numeric_limits<int32_t>::max());
                    sp.max_sym_unass.assign(static_cast<size_t>(n), 0);
                }
                if (stage_anc) sp.stage_anchor = true;
                for (int i = 0; i < n; ++i) {
                    int32_t d = obs[static_cast<size_t>(i)].dp;
                    if (d <= 0) continue;
                    sp.dp[static_cast<size_t>(i)] = d;
                    sp.min_ro[static_cast<size_t>(i)] =
                        std::min(sp.min_ro[static_cast<size_t>(i)], obs[static_cast<size_t>(i)].ro);
                }
                if (k == 0 || all_sym) {
                    sp.has_sym_unass = true;
                    for (int i = 0; i < n; ++i) {
                        int32_t d = obs[static_cast<size_t>(i)].dp;
                        if (d <= 0) continue;
                        int64_t sum_ad = 0;
                        for (int j = 0; j < k + 1; ++j) sum_ad += ad_buf.data[i * width + j];
                        int32_t unass =
                            int32_t(std::clamp<int64_t>(int64_t(d) - sum_ad, 0, d));
                        sp.max_sym_unass[static_cast<size_t>(i)] =
                            std::max(sp.max_sym_unass[static_cast<size_t>(i)], unass);
                    }
                }
                for (int j = 0; j < k; ++j) {
                    const auto& ca = rec_alts[static_cast<size_t>(j)];
                    if (ca.kind == AltKind::Snv) {
                        int64_t off = ca.snv_pos0 - pos0;
                        auto& osnv = sp.snv_offsets[off];
                        if (osnv.samp_ao.empty()) {
                            osnv.ref_base = pg::nt_to_base(ca.ref_nt);
                            osnv.samp_ao.assign(static_cast<size_t>(n), {-1, -1, -1, -1});
                        }
                        uint8_t ant = uint8_t(ca.alt_nt);
                        for (int i = 0; i < n; ++i) {
                            int32_t d = obs[static_cast<size_t>(i)].dp;
                            if (d > 0) {
                                osnv.samp_ao[static_cast<size_t>(i)][ant] =
                                    ad_buf.data[i * width + j + 1];
                            }
                        }
                    } else if (ca.kind != AltKind::Symbolic) {
                        auto& ovec = sp.other_alts[string(rec->d.allele[j + 1])];
                        if (ovec.empty()) ovec.assign(static_cast<size_t>(n), 0);
                        for (int i = 0; i < n; ++i) {
                            int32_t d = obs[static_cast<size_t>(i)].dp;
                            if (d > 0) {
                                ovec[static_cast<size_t>(i)] = std::max(
                                    ovec[static_cast<size_t>(i)], ad_buf.data[i * width + j + 1]);
                            }
                        }
                    }
                }
            }
            evict_if_needed();
            return frid;
        }
    };

    // Merge adjacent covered canonical sites, bridging gaps only when every skipped FASTA base
    // is non-canonical (N). Skipped canonical A/C/G/T coordinates break interval contiguity.
    auto build_merged_target_intervals = [&](const vector<pg::PosMeta>& positions,
                                             vector<pg::GenomicInterval>& merged_targets,
                                             vector<size_t>& pos_target_iv) {
        const size_t n_pos = positions.size();
        merged_targets.clear();
        pos_target_iv.assign(n_pos, 0);
        for (size_t p = 0; p < n_pos; ++p) {
            const auto& pm = positions[p];
            bool can_extend = false;
            if (!merged_targets.empty() && merged_targets.back().rid == pm.rid) {
                int64_t prev_end = merged_targets.back().end;
                if (pm.pos0 == prev_end) {
                    can_extend = true;
                } else if (pm.pos0 > prev_end && (pm.pos0 - prev_end) <= 64) {
                    string gap = ref.get(pm.rid, prev_end, pm.pos0);
                    can_extend = true;
                    for (char c : gap) {
                        if (pg::base_to_nt(c) >= 0) {
                            can_extend = false;
                            break;
                        }
                    }
                }
            }
            if (!can_extend) {
                merged_targets.push_back({pm.rid, pm.pos0, pm.pos0 + 1});
            } else {
                merged_targets.back().end = std::max(merged_targets.back().end, pm.pos0 + 1);
            }
            pos_target_iv[p] = merged_targets.size() - 1;
        }
    };

    // Validate an individual background unit (after replicate aggregation) or adaptive external
    // sample in --all-sites mode. Returns false for wholly inactive samples (DP == 0 everywhere),
    // true for valid active units/samples, and throws a descriptive error on sparse, low-depth or
    // zero-truncated inputs.
    auto validate_individual_all_sites_exposure =
        [&](const string& entity_desc, const vector<int>& member_samples,
            const pg::PanelCounts& panel, const vector<int32_t>& cell_nonref,
            const vector<int32_t>& cell_rem_unass, const vector<size_t>& pos_target_iv,
            size_t denom_target_pos) -> bool {
        const size_t n_pos = panel.positions.size();
        const double noncarrier_cut = std::max(0.02, opt.max_bg_af);
        const double clean_cut = std::min(0.02, opt.max_bg_af);

        size_t u_present = 0, u_callable = 0;
        size_t pres_run = 0, pres_iv = 0, u_pres_in_20bp = 0;
        size_t call_run = 0, call_iv = 0, u_call_in_20bp = 0;
        uint64_t u_noncarrier = 0, u_clean = 0;
        uint64_t u_sum_clean_nr = 0, u_sum_clean_dp = 0;
        uint64_t u_obs_zero_cells = 0, u_obs_zero_alleles = 0;

        for (size_t p = 0; p < n_pos; ++p) {
            const auto& pm = panel.positions[p];
            int64_t present_dp = 0, usable_dp = 0, usable_nr = 0, usable_unass = 0;
            for (int s_idx : member_samples) {
                size_t cidx = p * static_cast<size_t>(n) + static_cast<size_t>(s_idx);
                int32_t dp = panel.base_cells[cidx].dp;
                if (dp > 0) present_dp += int64_t(dp);
                if (dp >= opt.min_dp) {
                    usable_dp += int64_t(dp);
                    usable_nr += int64_t(cell_nonref[cidx]);
                    usable_unass += int64_t(cell_rem_unass[cidx]);
                }
            }
            if (present_dp > 0) {
                ++u_present;
                if (pres_run > 0 && pos_target_iv[p] == pres_iv) {
                    ++pres_run;
                } else {
                    if (pres_run >= 20) u_pres_in_20bp += pres_run;
                    pres_run = 1;
                    pres_iv = pos_target_iv[p];
                }
            } else {
                if (pres_run >= 20) u_pres_in_20bp += pres_run;
                pres_run = 0;
            }

            if (usable_dp >= opt.min_dp) {
                ++u_callable;
                if (call_run > 0 && pos_target_iv[p] == call_iv) {
                    ++call_run;
                } else {
                    if (call_run >= 20) u_call_in_20bp += call_run;
                    call_run = 1;
                    call_iv = pos_target_iv[p];
                }
                if (usable_nr == 0) ++u_obs_zero_cells;
                double af = double(usable_nr) / double(usable_dp);
                if (af <= noncarrier_cut) ++u_noncarrier;
                if (af <= clean_cut) {
                    ++u_clean;
                    u_sum_clean_nr += uint64_t(usable_nr);
                    u_sum_clean_dp += uint64_t(usable_dp);
                    std::array<uint8_t, 4> alt_nz{};
                    for (uint32_t ai = pm.alt_begin; ai < pm.alt_end; ++ai) {
                        const auto& ac = panel.alt_cells[ai];
                        if (ac.alt_nt >= 4 || ac.plus + ac.minus <= 0) continue;
                        for (int s_idx : member_samples) {
                            if (int(ac.sample) == s_idx &&
                                panel.base_cells[p * static_cast<size_t>(n) + size_t(s_idx)].dp >=
                                    opt.min_dp) {
                                alt_nz[ac.alt_nt] = 1;
                                break;
                            }
                        }
                    }
                    int nz_snv = 0;
                    for (int a = 0; a < 4; ++a) {
                        if (a != int(pm.ref_nt)) nz_snv += int(alt_nz[size_t(a)]);
                    }
                    int z_al = std::max<int>(
                        0, (3 - nz_snv) -
                               int(std::min<int64_t>(3 - nz_snv, std::max<int64_t>(0, usable_unass))));
                    u_obs_zero_alleles += uint64_t(z_al);
                }
            } else {
                if (call_run >= 20) u_call_in_20bp += call_run;
                call_run = 0;
            }
        }
        if (pres_run >= 20) u_pres_in_20bp += pres_run;
        if (call_run >= 20) u_call_in_20bp += call_run;

        if (u_present == 0) return false;

        const size_t u_low_dp = u_present - u_callable;
        if (u_callable == 0) {
            throw runtime_error("--all-sites " + entity_desc + " has insufficient depth: 0/" +
                                std::to_string(denom_target_pos) +
                                " target positions reach --min-dp " + std::to_string(opt.min_dp) +
                                " (" + std::to_string(u_low_dp) + " positions have 0 < DP < " +
                                std::to_string(opt.min_dp) +
                                "); provide callable all-sites coverage or exclude low-depth samples");
        }
        if (u_callable * 2 < denom_target_pos) {
            throw runtime_error(
                "--all-sites " + entity_desc + " covers only " + std::to_string(u_callable) + "/" +
                std::to_string(denom_target_pos) + " target positions at DP >= --min-dp " +
                std::to_string(opt.min_dp) +
                (u_low_dp > 0 ? " (" + std::to_string(u_low_dp) +
                                    " additional positions have 0 < DP < " +
                                    std::to_string(opt.min_dp) + ")"
                              : "") +
                "; need at least 50% callable target coverage (variant-only or sparse VCFs require "
                "--bg-model with --model pg-lodo-m2)");
        }
        if (u_call_in_20bp * 5 < u_callable * 4 || u_pres_in_20bp * 5 < u_present * 4) {
            throw runtime_error(
                "--all-sites " + entity_desc + " has discontinuous or sparse observations (" +
                std::to_string(u_call_in_20bp) + "/" + std::to_string(u_callable) +
                " callable sites lie in >= 20 bp contiguous target runs; need at least 80%; "
                "variant-only VCFs require --bg-model)");
        }

        bool valid_zeros = (u_noncarrier * 5 >= u_callable * 4 && u_clean * 2 >= u_callable &&
                            u_sum_clean_dp > 0 &&
                            double(u_sum_clean_nr) / double(u_sum_clean_dp) <= 0.015);
        if (valid_zeros) {
            const double m_cell = double(u_clean);
            const double heur_zero_cells = m_cell * std::exp(-double(u_sum_clean_nr) / m_cell);
            const double m_allele = 3.0 * m_cell;
            const double heur_zero_alleles =
                m_allele * std::exp(-double(u_sum_clean_nr) / m_allele);
            if ((heur_zero_cells >= 20.0 && double(u_obs_zero_cells) < 0.25 * heur_zero_cells) ||
                (heur_zero_alleles >= 20.0 &&
                 double(u_obs_zero_alleles) < 0.25 * heur_zero_alleles)) {
                valid_zeros = false;
            }
        }
        if (!valid_zeros) {
            throw runtime_error(
                "--all-sites " + entity_desc +
                " lacks expected callable zero-ALT reference observations (variant-only or "
                "zero-truncated sample counts cannot estimate unbiased Poisson-Gamma priors or "
                "multipliers; provide --bg-model)");
        }
        return true;
    };

    // Helper to collect all records & build a verified all-sites PanelCounts when opt.all_sites is set
    auto read_all_sites_panel = [&](vector<Record>& out_recs, pg::PanelCounts& out_panel,
                                    vector<int32_t>& out_fai_rids,
                                    vector<int32_t>& out_cell_nonref,
                                    vector<int32_t>& out_cell_rem_unass,
                                    vector<uint8_t>& out_cell_zero_alleles) {
        out_panel.n_samples = size_t(n);
        LocusReconciler reconciler(opt, h.get(), ref, n, /*req_sorted=*/true,
                                   /*all_sites=*/true, /*evict=*/false);

        for (;;) {
            Record rec = record();
            int rc = bcf_read(input.get(), h.get(), rec.get());
            if (rc == -1) break;
            if (rc < 0 || rec->errcode) throw runtime_error("invalid record or undeclared VCF tag");
            int32_t frid = reconciler.ingest_record(rec.get());
            out_fai_rids.push_back(frid);
            out_recs.push_back(std::move(rec));
        }
        reconciler.flush_active_spans();

        pg::checked_panel_positions(reconciler.staged_loci.size());
        vector<const StagedLocus*> ordered_loci;
        ordered_loci.reserve(reconciler.staged_loci.size());
        for (const auto& [key, sl] : reconciler.staged_loci) {
            (void)key;
            ordered_loci.push_back(&sl);
        }
        std::sort(ordered_loci.begin(), ordered_loci.end(),
                  [](const StagedLocus* a, const StagedLocus* b) {
                      return std::tie(a->pm.rid, a->pm.pos0) < std::tie(b->pm.rid, b->pm.pos0);
                  });

        out_panel.positions.clear();
        out_panel.alt_cells.clear();
        out_panel.positions.reserve(ordered_loci.size());
        out_panel.base_cells.resize(ordered_loci.size() * static_cast<size_t>(n));
        out_cell_nonref.assign(ordered_loci.size() * static_cast<size_t>(n), 0);
        out_cell_rem_unass.assign(ordered_loci.size() * static_cast<size_t>(n), 0);
        out_cell_zero_alleles.assign(ordered_loci.size() * static_cast<size_t>(n), 3);

        size_t pidx = 0;
        for (const StagedLocus* sl_ptr : ordered_loci) {
            const auto& sl = *sl_ptr;
            pg::PosMeta pm = sl.pm;
            pm.alt_begin = pg::checked_csr_offset(out_panel.alt_cells.size(), 0,
                                                  "all-sites panel alternate cell count");
            for (int i = 0; i < n; ++i) {
                const auto& so = sl.samp[static_cast<size_t>(i)];
                int32_t d = so.dp;
                int64_t sum_snv_ao = 0;
                int nz_snv = 0;
                for (int ant = 0; ant < 4; ++ant) {
                    if (ant == int(pm.ref_nt)) continue;
                    int32_t ao = so.ao[static_cast<size_t>(ant)];
                    if (ao > 0) {
                        sum_snv_ao += ao;
                        ++nz_snv;
                        out_panel.alt_cells.push_back({uint16_t(i), uint8_t(ant), 0, ao, 0});
                    }
                }
                if (sum_snv_ao > int64_t(d)) {
                    throw runtime_error("sum of alternate allele counts exceeds sample DP at " +
                                        ref.contigs[static_cast<size_t>(pm.rid)].first + ":" +
                                        std::to_string(pm.pos0 + 1));
                }
                int32_t tot_nr =
                    int32_t(std::min<int64_t>(d, std::max<int64_t>(sum_snv_ao, so.max_nonref)));
                int32_t ro = std::max<int32_t>(0, d - tot_nr);
                size_t cell_idx = pidx * static_cast<size_t>(n) + static_cast<size_t>(i);
                out_panel.base_cells[cell_idx] = {d, ro, 0};
                out_cell_nonref[cell_idx] = tot_nr;
                // Unassigned reference-only discrepancy (e.g. ALT=. with AD < DP) reduces guaranteed zero alleles
                int32_t rem_unass =
                    int32_t(std::max<int64_t>(0, int64_t(so.max_unassigned) - sum_snv_ao));
                out_cell_rem_unass[cell_idx] = rem_unass;
                int z_al = std::max(0, (3 - nz_snv) - std::min(3 - nz_snv, rem_unass));
                out_cell_zero_alleles[cell_idx] = uint8_t(z_al);
            }
            pm.alt_end = pg::checked_csr_offset(out_panel.alt_cells.size(), 0,
                                                "all-sites panel alternate cell count");
            out_panel.positions.push_back(pm);
            ++pidx;
        }
    };

    // Subpath B: Live multi-donor --all-sites VCF/BCF without --bg-model
    if (opt.bg_model.empty()) {
        vector<Record> all_recs;
        pg::PanelCounts panel;
        vector<int32_t> rec_fai_rids;
        vector<int32_t> cell_nonref;
        vector<int32_t> cell_rem_unass;
        vector<uint8_t> cell_zero_alleles;
        read_all_sites_panel(all_recs, panel, rec_fai_rids, cell_nonref, cell_rem_unass,
                             cell_zero_alleles);

        const size_t n_pos = panel.positions.size();
        if (n_pos < 500) {
            throw runtime_error("--all-sites input has only " + std::to_string(n_pos) +
                                " callable A/C/G/T sites (need at least 500 callable positions "
                                "including zero-ALT sites; variant-only VCFs require --bg-model)");
        }
        vector<pg::GenomicInterval> merged_targets;
        vector<size_t> pos_target_iv;
        build_merged_target_intervals(panel.positions, merged_targets, pos_target_iv);

        auto bplan = pg::partition_blocks(merged_targets, false);
        for (auto& pm : panel.positions) {
            int blk = bplan.block_of(pm.rid, pm.pos0);
            if (blk < 0) throw runtime_error("all-sites position outside partitioned PG blocks");
            pm.block_id = uint16_t(blk);
        }

        auto cohort = pg::build_cohort_grouping(names, opt.bg_unit, opt.donor_map, raw_pairs,
                                                opt.bg_samples, nullptr);
        const int n_bg_units = int(cohort.bg_unit_names.size());
        if (n_bg_units < opt.min_bg_donors) {
            throw runtime_error("need at least " + std::to_string(opt.min_bg_donors) +
                                " distinct background " +
                                (opt.bg_unit == BgUnit::Donor ? "donors" : "libraries") +
                                ", found " + std::to_string(n_bg_units));
        }

        size_t n_in_20bp_iv = 0;
        for (size_t p = 0; p < n_pos; ++p) {
            const auto& iv = merged_targets[pos_target_iv[p]];
            if ((iv.end - iv.begin) >= 20) ++n_in_20bp_iv;
        }
        if (n_in_20bp_iv * 5 < n_pos * 4) {
            throw runtime_error(
                "--all-sites input consists of sparse or isolated positions rather than contiguous "
                "covered targets; variant-only VCFs require --bg-model");
        }

        // Verify cohort-wide callable background coverage, sub-outlier background dominance, and
        // non-truncated zero-ALT observations using unit-matched empirical plug-in Jensen heuristics
        // (evaluating |U| * exp(-mean(Y_u)) on empirical clean-unit means rather than a guaranteed
        // distribution-free lower bound on observed zero counts).
        const size_t n_bg_libs_chk = cohort.bg_lib_to_sample.size();
        const double noncarrier_cut = std::max(0.02, opt.max_bg_af);
        const double clean_cut = std::min(0.02, opt.max_bg_af);
        size_t n_cov_bg = 0;
        uint64_t n_callable_cells = 0, n_noncarrier_cells = 0, n_clean_cells = 0;
        uint64_t n_clean_pos = 0;
        uint64_t obs_zero_cells = 0, obs_zero_pos = 0, obs_zero_alleles = 0;
        uint64_t sum_clean_nr = 0, sum_clean_dp = 0, sum_clean_pos_nr = 0;

        for (size_t p = 0; p < n_pos; ++p) {
            size_t cov_libs_here = 0;
            bool pos_all_zero = true;
            bool pos_all_clean = true;
            uint64_t pos_nr_sum = 0;
            for (int k_bg : cohort.bg_lib_to_sample) {
                size_t cidx = p * static_cast<size_t>(n) + static_cast<size_t>(k_bg);
                int32_t dp = panel.base_cells[cidx].dp;
                if (dp < opt.min_dp) continue;
                ++cov_libs_here;
                ++n_callable_cells;
                int32_t nr = cell_nonref[cidx];
                pos_nr_sum += uint64_t(nr);
                if (nr == 0)
                    ++obs_zero_cells;
                else
                    pos_all_zero = false;
                double af = double(nr) / double(dp);
                if (af <= noncarrier_cut) ++n_noncarrier_cells;
                if (af <= clean_cut) {
                    ++n_clean_cells;
                    sum_clean_nr += uint64_t(nr);
                    sum_clean_dp += uint64_t(dp);
                    obs_zero_alleles += uint64_t(cell_zero_alleles[cidx]);
                } else {
                    pos_all_clean = false;
                }
            }
            if (cov_libs_here > 0) {
                ++n_cov_bg;
                if (pos_all_zero) ++obs_zero_pos;
                if (pos_all_clean) {
                    ++n_clean_pos;
                    sum_clean_pos_nr += pos_nr_sum;
                }
            }
        }
        if (n_cov_bg < 500) {
            throw runtime_error("fewer than 500 callable A/C/G/T positions have background "
                                "coverage >= --min-dp (" +
                                std::to_string(n_cov_bg) +
                                "); cannot cross-fit PG model (provide --bg-model)");
        }

        // Validate each active background unit individually after aggregating its replicate
        // libraries against the complete canonical target denominator (n_pos) so complete donors
        // cannot mask a sparse donor and live/frozen --all-sites coverage rules agree.
        const string bg_role_noun =
            (opt.bg_unit == BgUnit::Donor) ? "background donor '" : "background library '";
        size_t n_active_bg_units = 0;
        vector<uint8_t> bg_unit_is_active(size_t(n_bg_units), 0);
        vector<int> unit_member_samples;
        for (int u = 0; u < n_bg_units; ++u) {
            unit_member_samples.clear();
            for (int bl : cohort.unit_to_bg_libs[size_t(u)]) {
                unit_member_samples.push_back(cohort.bg_lib_to_sample[size_t(bl)]);
            }
            if (validate_individual_all_sites_exposure(
                    bg_role_noun + cohort.bg_unit_names[size_t(u)] + "'", unit_member_samples,
                    panel, cell_nonref, cell_rem_unass, pos_target_iv, n_pos)) {
                bg_unit_is_active[size_t(u)] = 1;
                ++n_active_bg_units;
            }
        }
        if (n_active_bg_units < size_t(opt.min_bg_donors)) {
            throw runtime_error("need at least " + std::to_string(opt.min_bg_donors) +
                                " distinct background " +
                                (opt.bg_unit == BgUnit::Donor ? "donors" : "libraries") +
                                " with callable coverage >= --min-dp, found " +
                                std::to_string(n_active_bg_units));
        }

        // When adaptive pg-lodo multipliers can be estimated for a non-background target sample
        // (>= 10 active positive-exposure training background units in its LODO fold), verify
        // exposure integrity on that sample using the same canonical target denominator (n_pos).
        if (opt.model == CallingModel::PgLodo) {
            for (int s = 0; s < n; ++s) {
                if (cohort.is_bg[size_t(s)]) continue;
                int u_ex = cohort.sample_excl_unit[size_t(s)];
                size_t n_train_active_for_s =
                    n_active_bg_units -
                    ((u_ex >= 0 && u_ex < n_bg_units && bg_unit_is_active[size_t(u_ex)]) ? 1 : 0);
                if (n_train_active_for_s < 10) continue;
                unit_member_samples.assign(1, s);
                validate_individual_all_sites_exposure("sample '" + names[size_t(s)] + "'",
                                                       unit_member_samples, panel, cell_nonref,
                                                       cell_rem_unass, pos_target_iv, n_pos);
            }
        }

        bool valid_all_sites = (n_bg_libs_chk > 0 && n_cov_bg >= 500 && n_callable_cells > 0 &&
                                n_noncarrier_cells * 5 >= n_callable_cells * 4 &&
                                n_clean_cells * 2 >= n_callable_cells &&
                                n_clean_pos * 2 >= n_cov_bg && sum_clean_dp > 0);
        if (valid_all_sites) {
            double clean_rate = double(sum_clean_nr) / double(sum_clean_dp);
            if (clean_rate > 0.015) {
                valid_all_sites = false;
            } else {
                const double m_cell = double(n_clean_cells);
                const double heur_zero_cells = m_cell * std::exp(-double(sum_clean_nr) / m_cell);

                const double m_allele = 3.0 * m_cell;
                const double heur_zero_alleles =
                    m_allele * std::exp(-double(sum_clean_nr) / m_allele);

                const double m_pos = double(n_clean_pos);
                const double heur_zero_pos = m_pos * std::exp(-double(sum_clean_pos_nr) / m_pos);

                if ((heur_zero_cells >= 20.0 && double(obs_zero_cells) < 0.25 * heur_zero_cells) ||
                    (heur_zero_pos >= 15.0 && double(obs_zero_pos) < 0.25 * heur_zero_pos) ||
                    (heur_zero_alleles >= 20.0 &&
                     double(obs_zero_alleles) < 0.25 * heur_zero_alleles)) {
                    valid_all_sites = false;
                }
            }
        }
        if (!valid_all_sites) {
            throw runtime_error(
                "--all-sites input lacks expected callable zero-ALT reference observations "
                "(variant-only or zero-truncated VCF cannot train Poisson-Gamma priors or "
                "multipliers; provide --bg-model)");
        }

        if (opt.model == CallingModel::PgLodo && n_active_bg_units < 10 && !opt.quiet) {
            std::cerr << "needlestack: warning: fewer than 10 background units ("
                      << n_active_bg_units << "); hard-gating PG multipliers to s=1\n";
        }
        string tseq_sha = hash_pg_target_sequence(ref, merged_targets);
        auto trained = pg::fit_panel_model(opt, ref.contigs, tseq_sha, merged_targets, bplan,
                                           cohort, panel, !opt.export_bg_model.empty(),
                                           compute_threads);
        if (!opt.export_bg_model.empty()) pg::export_bg_model(opt, trained, panel);

        // Build lookup map of PreparedSnvLocus across all panel positions
        const size_t n_bg_libs = trained.cohort.bg_lib_to_sample.size();
        std::unordered_map<uint64_t, PreparedSnvLocus> locus_map;
        locus_map.reserve(n_pos);
        for (size_t p = 0; p < n_pos; ++p) {
            const auto& pm = panel.positions[p];
            PreparedSnvLocus pl;
            pl.block_id = pm.block_id;
            pl.ref_nt = pm.ref_nt;
            pl.flank_l = pm.flank_l;
            pl.flank_r = pm.flank_r;
            pl.hp_mask = pm.hp_mask;
            pl.bg_dp.resize(n_bg_libs, 0);
            for (int a = 0; a < 4; ++a) pl.bg_ao[size_t(a)].assign(n_bg_libs, 0);
            for (size_t bl = 0; bl < n_bg_libs; ++bl) {
                int s_idx = trained.cohort.bg_lib_to_sample[bl];
                pl.bg_dp[bl] = panel.base_cells[p * size_t(n) + size_t(s_idx)].dp;
            }
            for (uint32_t ai = pm.alt_begin; ai < pm.alt_end; ++ai) {
                const auto& ac = panel.alt_cells[ai];
                int bl = trained.cohort.sample_to_bg_lib[ac.sample];
                if (bl >= 0 && ac.alt_nt < 4)
                    pl.bg_ao[ac.alt_nt][size_t(bl)] = ac.plus + ac.minus;
            }
            locus_map.emplace(locus_key(pm.rid, pm.pos0), std::move(pl));
        }

        model_header(h.get(), opt);
        pg_model_header(h.get(), opt, true);
        check(bcf_hdr_printf(h.get(),
                             "##needlestackAnnotation=<ID=needlestack,depth=\"%s\",reference=\"AD0\">",
                             opt.ad_depth ? "SUM_AD" : "MAX_DP_AD"),
              "cannot add annotation settings");
        check(bcf_hdr_sync(h.get()), "cannot finalize VCF header");
        Writer out(opt, h.get(), io);

        Stats total;
        const size_t batch = std::clamp<size_t>(65536 / std::max(1, n), 1, 1024);
        vector<Stats> batch_stats(batch);
        for (size_t start = 0; start < all_recs.size(); start += batch) {
            size_t cnt = std::min(batch, all_recs.size() - start);
            for (size_t i = 0; i < cnt; ++i) batch_stats[i] = {};
            workers.each(cnt, [&](size_t i) {
                auto* r = all_recs[start + i].get();
                try {
                    annotate_pg_site(opt, h.get(), r, rec_fai_rids[start + i], trained,
                                     trained.cohort.sample_excl_unit, trained.cohort_sample_mult,
                                     locus_map, batch_stats[i]);
                } catch (const std::exception& e) {
                    throw runtime_error(string(bcf_hdr_id2name(h.get(), r->rid)) + ":" +
                                        std::to_string(r->pos + 1) + ": " + e.what());
                }
            });
            for (size_t i = 0; i < cnt; ++i) {
                total.add(batch_stats[i]);
                out.write(all_recs[start + i].get());
                ++total.written;
            }
        }
        check(hts_close(input.release()), "error closing VCF/BCF input");
        out.finish();
        return total;
    }

    // Subpath A: Frozen --bg-model (requires .bg.counts.gz verified by load_bg_model_metadata)
    auto art = pg::load_bg_model_metadata(opt, ref.contigs, nullptr, false);
    const auto& trained = art.model;
    const int n_blocks = trained.n_blocks;

    int64_t total_trained_span = 0;
    for (const auto& iv : trained.targets) total_trained_span += (iv.end - iv.begin);
    if (total_trained_span <= 16000000LL) {
        if (hash_pg_target_sequence(ref, trained.targets) != trained.target_seq_sha256) {
            throw runtime_error(
                "reference target or flanking sequence bases do not match --bg-model");
        }
    }

    auto fplan = pg::resolve_frozen_targets(trained, opt, names, raw_pairs);
    std::unordered_map<string, size_t> cohort_sample_to_idx;
    for (size_t c = 0; c < trained.cohort.sample_names.size(); ++c)
        cohort_sample_to_idx[trained.cohort.sample_names[c]] = c;

    vector<double> target_mult(size_t(n) * size_t(n_blocks) * pg::N_SUB12, 1.0);
    if (opt.model == CallingModel::PgLodo) {
        for (int s = 0; s < n; ++s) {
            auto cs_it = cohort_sample_to_idx.find(names[size_t(s)]);
            if (cs_it != cohort_sample_to_idx.end()) {
                size_t cidx = cs_it->second;
                for (int b = 0; b < n_blocks; ++b)
                    for (int m = 0; m < pg::N_SUB12; ++m)
                        target_mult[(size_t(s) * size_t(n_blocks) + size_t(b)) * pg::N_SUB12 +
                                    size_t(m)] = trained.cohort_mult(cidx, b, m);
            }
        }
    }

    auto prepare_bg_loci_for_records =
        [&](bcf1_t* const* recs_ptr, const int32_t* rids_ptr, size_t cnt,
            std::unordered_map<uint64_t, PreparedSnvLocus>& locus_map) {
            locus_map.clear();
            std::map<int32_t, std::pair<int64_t, int64_t>> rid_bounds;
            struct NeededSnv {
                int32_t rid = 0;
                int64_t pos0 = 0;
                char ref_ch = 'N';
            };
            vector<NeededSnv> needed;
            for (size_t i = 0; i < cnt; ++i) {
                bcf1_t* r = recs_ptr[i];
                bcf_unpack(r, BCF_UN_STR);
                int32_t frid = rids_ptr[i];
                std::string_view ref_sv(r->d.allele[0]);
                verify_record_ref_bases(ref, frid, r->pos, ref_sv);
                int k = r->n_allele - 1;
                for (int j = 0; j < k; ++j) {
                    ClassifiedAlt ca = classify_alt_allele(ref_sv, r->d.allele[j + 1], r->pos);
                    if (ca.kind == AltKind::Snv) {
                        needed.push_back({frid, ca.snv_pos0, pg::nt_to_base(ca.ref_nt)});
                        auto it = rid_bounds.find(frid);
                        if (it == rid_bounds.end())
                            rid_bounds[frid] = {ca.snv_pos0, ca.snv_pos0 + 1};
                        else {
                            it->second.first = std::min(it->second.first, ca.snv_pos0);
                            it->second.second = std::max(it->second.second, ca.snv_pos0 + 1);
                        }
                    }
                }
            }
            if (needed.empty()) return;

            std::unordered_map<uint64_t, pg::BgLocusRecord> raw_bg;
            for (const auto& [frid, bnd] : rid_bounds) {
                auto slice = pg::read_bg_locus_slice(art, frid, bnd.first, bnd.second);
                for (auto& br : slice) raw_bg.emplace(locus_key(br.rid, br.pos0), std::move(br));
            }
            const size_t n_bg_libs = trained.cohort.bg_lib_to_sample.size();
            for (const auto& ns_item : needed) {
                uint64_t key = locus_key(ns_item.rid, ns_item.pos0);
                if (locus_map.count(key)) continue;
                auto bit = raw_bg.find(key);
                if (bit == raw_bg.end()) {
                    throw runtime_error("SNV coordinate " +
                                        ref.contigs[size_t(ns_item.rid)].first + ":" +
                                        std::to_string(ns_item.pos0 + 1) +
                                        " is not covered by --bg-model");
                }
                const auto& br = bit->second;
                pg::PosMeta pm =
                    fetch_verified_pos_meta(ref, ns_item.rid, ns_item.pos0, ns_item.ref_ch);
                if (br.ref_nt != pm.ref_nt || br.flank_l != pm.flank_l ||
                    br.flank_r != pm.flank_r || br.hp_mask != pm.hp_mask) {
                    throw runtime_error("reference sequence or flanking context at " +
                                        ref.contigs[size_t(ns_item.rid)].first + ":" +
                                        std::to_string(ns_item.pos0 + 1) +
                                        " does not match --bg-model");
                }
                PreparedSnvLocus pl;
                pl.block_id = br.block_id;
                pl.ref_nt = br.ref_nt;
                pl.flank_l = br.flank_l;
                pl.flank_r = br.flank_r;
                pl.hp_mask = br.hp_mask;
                pl.bg_dp = br.bg_dp;
                for (int a = 0; a < 4; ++a) {
                    pl.bg_ao[size_t(a)].assign(n_bg_libs, 0);
                    for (auto [k_idx, ao_val] : br.bg_alt[size_t(a)])
                        pl.bg_ao[size_t(a)][k_idx] = ao_val;
                }
                locus_map.emplace(key, std::move(pl));
            }
        };

    if (opt.model == CallingModel::PgLodo && !fplan.unlisted_samples.empty()) {
        if (!opt.all_sites) {
            throw runtime_error(
                "cannot estimate adaptive pg-lodo multipliers for external samples not in "
                "--bg-model from a variant-only VCF; use --model pg-lodo-m2, provide a verified "
                "full-panel --all-sites VCF, or export a combined cohort model");
        }
        vector<Record> all_recs;
        pg::PanelCounts panel;
        vector<int32_t> rec_fai_rids;
        vector<int32_t> cell_nonref;
        vector<int32_t> cell_rem_unass;
        vector<uint8_t> cell_zero_alleles;
        read_all_sites_panel(all_recs, panel, rec_fai_rids, cell_nonref, cell_rem_unass,
                             cell_zero_alleles);

        // Verify complete callable coverage of trained.targets and assign block_ids
        size_t p_cur = 0;
        for (const auto& iv : trained.targets) {
            string seq = ref.get(iv.rid, iv.begin, iv.end);
            for (int64_t pos = iv.begin; pos < iv.end; ++pos) {
                int rnt = pg::base_to_nt(seq[size_t(pos - iv.begin)]);
                if (rnt < 0) continue;
                if (p_cur >= panel.positions.size() || panel.positions[p_cur].rid != iv.rid ||
                    panel.positions[p_cur].pos0 != pos) {
                    throw runtime_error("--all-sites input does not cover full --bg-model target " +
                                        ref.contigs[size_t(iv.rid)].first + ":" +
                                        std::to_string(pos + 1));
                }
                int blk = trained.block_plan.block_of(iv.rid, pos);
                if (blk < 0) throw runtime_error("target outside --bg-model block plan");
                panel.positions[p_cur].block_id = uint16_t(blk);
                ++p_cur;
            }
        }
        if (p_cur != panel.positions.size()) {
            throw runtime_error("--all-sites input contains positions outside --bg-model targets");
        }

        const int n_art_units = int(trained.cohort.bg_unit_names.size());
        vector<uint8_t> art_unit_active(size_t(n_art_units), 0);
        size_t n_art_active_units = 0;
        for (const auto& iv : trained.targets) {
            if (n_art_active_units == size_t(n_art_units)) break;
            auto slice = pg::read_bg_locus_slice(art, iv.rid, iv.begin, iv.end);
            for (const auto& br : slice) {
                for (size_t bl = 0; bl < br.bg_dp.size(); ++bl) {
                    if (br.bg_dp[bl] >= trained.min_dp) {
                        int u = trained.cohort.bg_lib_to_unit[bl];
                        if (u >= 0 && u < n_art_units && !art_unit_active[size_t(u)]) {
                            art_unit_active[size_t(u)] = 1;
                            ++n_art_active_units;
                        }
                    }
                }
                if (n_art_active_units == size_t(n_art_units)) break;
            }
        }

        vector<pg::GenomicInterval> ext_merged_targets;
        vector<size_t> ext_pos_target_iv;
        build_merged_target_intervals(panel.positions, ext_merged_targets, ext_pos_target_iv);
        size_t n_checked_unlisted = 0;
        size_t n_active_unlisted = 0;
        vector<int> ext_member_sample(1, 0);
        for (size_t s : fplan.unlisted_samples) {
            int u_ex = fplan.target_excl_unit[s];
            size_t n_train_active_for_s =
                n_art_active_units -
                ((u_ex >= 0 && u_ex < n_art_units && art_unit_active[size_t(u_ex)]) ? 1 : 0);
            if (n_train_active_for_s < 10) continue;
            ++n_checked_unlisted;
            ext_member_sample[0] = int(s);
            if (validate_individual_all_sites_exposure(
                    "external sample '" + names[s] + "'", ext_member_sample, panel, cell_nonref,
                    cell_rem_unass, ext_pos_target_iv, panel.positions.size())) {
                ++n_active_unlisted;
            }
        }
        if (n_checked_unlisted > 0 && n_active_unlisted == 0 &&
            fplan.unlisted_samples.size() == size_t(n)) {
            throw runtime_error("--all-sites input has no external samples with callable "
                                "coverage >= --min-dp " +
                                std::to_string(opt.min_dp));
        }

        pg::fit_frozen_external_multipliers(art, panel, fplan, target_mult, compute_threads);

        model_header(h.get(), opt);
        pg_model_header(h.get(), opt, true);
        check(bcf_hdr_printf(h.get(),
                             "##needlestackAnnotation=<ID=needlestack,depth=\"%s\",reference=\"AD0\">",
                             opt.ad_depth ? "SUM_AD" : "MAX_DP_AD"),
              "cannot add annotation settings");
        check(bcf_hdr_sync(h.get()), "cannot finalize VCF header");
        Writer out(opt, h.get(), io);

        Stats total;
        const size_t batch = std::clamp<size_t>(65536 / std::max(1, n), 1, 1024);
        vector<Stats> batch_stats(batch);
        vector<bcf1_t*> raw_ptrs(batch);
        std::unordered_map<uint64_t, PreparedSnvLocus> locus_map;
        for (size_t start = 0; start < all_recs.size(); start += batch) {
            size_t cnt = std::min(batch, all_recs.size() - start);
            for (size_t i = 0; i < cnt; ++i) {
                raw_ptrs[i] = all_recs[start + i].get();
                batch_stats[i] = {};
            }
            prepare_bg_loci_for_records(raw_ptrs.data(), rec_fai_rids.data() + start, cnt,
                                        locus_map);
            workers.each(cnt, [&](size_t i) {
                auto* r = raw_ptrs[i];
                try {
                    annotate_pg_site(opt, h.get(), r, rec_fai_rids[start + i], trained,
                                     fplan.target_excl_unit, target_mult, locus_map,
                                     batch_stats[i]);
                } catch (const std::exception& e) {
                    throw runtime_error(string(bcf_hdr_id2name(h.get(), r->rid)) + ":" +
                                        std::to_string(r->pos + 1) + ": " + e.what());
                }
            });
            for (size_t i = 0; i < cnt; ++i) {
                total.add(batch_stats[i]);
                out.write(raw_ptrs[i]);
                ++total.written;
            }
        }
        check(hts_close(input.release()), "error closing VCF/BCF input");
        out.finish();
        return total;
    }

    // Streaming batch annotation against frozen --bg-model (pg-lodo-m2 or known panel samples).
    // Share normalized-locus consistency validation across streaming batches while keeping memory
    // bounded on genome-scale VCFs, and pre-verify the first batch (plus any trailing records
    // touching its active coordinate frontier) BEFORE opening Writer.
    const size_t batch = std::clamp<size_t>(65536 / std::max(1, n), 1, 1024);
    LocusReconciler stream_reconciler(opt, h.get(), ref, n, /*req_sorted=*/opt.all_sites,
                                      /*all_sites=*/opt.all_sites, /*evict=*/true);
    vector<Record> batch_recs;
    batch_recs.reserve(batch + 8);
    vector<bcf1_t*> raw_ptrs;
    vector<int32_t> batch_rids;
    vector<Stats> stats;
    std::unordered_map<uint64_t, PreparedSnvLocus> locus_map;
    Record lookahead = record();
    bool has_lookahead = false;
    bool eof_reached = false;

    auto pull_next_raw = [&](Record& dst) -> bool {
        if (has_lookahead) {
            std::swap(dst, lookahead);
            has_lookahead = false;
            return true;
        }
        if (eof_reached) return false;
        int rc = bcf_read(input.get(), h.get(), dst.get());
        if (rc == -1) {
            eof_reached = true;
            return false;
        }
        if (rc < 0 || dst->errcode) throw runtime_error("invalid record or undeclared VCF tag");
        return true;
    };

    auto read_one_batch = [&]() -> size_t {
        batch_recs.clear();
        batch_rids.clear();
        int32_t last_frid = -1;
        for (;;) {
            if (batch_recs.size() >= batch) {
                if (!has_lookahead && !eof_reached) {
                    int rc = bcf_read(input.get(), h.get(), lookahead.get());
                    if (rc == -1) {
                        eof_reached = true;
                    } else if (rc < 0 || lookahead->errcode) {
                        throw runtime_error("invalid record or undeclared VCF tag");
                    } else {
                        has_lookahead = true;
                    }
                }
                if (!has_lookahead) break;
                const char* lcname = bcf_hdr_id2name(h.get(), lookahead->rid);
                if (!lcname) throw runtime_error("invalid VCF contig ID");
                int32_t lfrid = ref.id(lcname);
                int32_t last_ord = stream_reconciler.ord_for_frid(last_frid);
                int64_t max_act = stream_reconciler.max_active_pos0_on_ord(last_ord);
                if (lfrid != last_frid || lookahead->pos > max_act ||
                    batch_recs.size() >= batch + 4096) {
                    break;
                }
            }
            Record rec = record();
            if (!pull_next_raw(rec)) break;
            last_frid = stream_reconciler.ingest_record(rec.get());
            batch_rids.push_back(last_frid);
            batch_recs.push_back(std::move(rec));
        }
        const size_t cnt = batch_recs.size();
        if (cnt > 0) {
            raw_ptrs.resize(cnt);
            stats.assign(cnt, {});
            for (size_t i = 0; i < cnt; ++i) raw_ptrs[i] = batch_recs[i].get();
            prepare_bg_loci_for_records(raw_ptrs.data(), batch_rids.data(), cnt, locus_map);
        }
        return cnt;
    };

    size_t first_count = read_one_batch();

    model_header(h.get(), opt);
    pg_model_header(h.get(), opt, true);
    check(bcf_hdr_printf(h.get(),
                         "##needlestackAnnotation=<ID=needlestack,depth=\"%s\",reference=\"AD0\">",
                         opt.ad_depth ? "SUM_AD" : "MAX_DP_AD"),
          "cannot add annotation settings");
    check(bcf_hdr_sync(h.get()), "cannot finalize VCF header");
    Writer out(opt, h.get(), io);

    Stats total;
    for (size_t count = first_count; count > 0; count = read_one_batch()) {
        workers.each(count, [&](size_t i) {
            auto* r = raw_ptrs[i];
            try {
                annotate_pg_site(opt, h.get(), r, batch_rids[i], trained, fplan.target_excl_unit,
                                 target_mult, locus_map, stats[i]);
            } catch (const std::exception& e) {
                throw runtime_error(string(bcf_hdr_id2name(h.get(), r->rid)) + ":" +
                                    std::to_string(r->pos + 1) + ": " + e.what());
            }
        });
        for (size_t i = 0; i < count; ++i) {
            total.add(stats[i]);
            out.write(raw_ptrs[i]);
            ++total.written;
        }
        if (eof_reached && !has_lookahead) break;
    }
    check(hts_close(input.release()), "error closing VCF/BCF input");
    out.finish();
    return total;
}

} // namespace

Stats annotate(const Options& opt) {
    if (opt.model != CallingModel::Compat) return annotate_pg(opt);
    pg::validate_output_destinations(opt);
    BgzfPool io;
    File input(bcf_open(opt.files.front().c_str(), "r"), hts_close);
    if (!input) throw runtime_error("cannot open " + opt.files.front());
    if (hts_check_EOF(input.get()) < 1) throw runtime_error("missing BGZF EOF marker");
    Workers workers(io.configure(opt, input.get()));
    Header h(bcf_hdr_read(input.get()), bcf_hdr_destroy);
    if (!h) throw runtime_error("cannot read VCF/BCF header");
    int n = bcf_hdr_nsamples(h.get());
    check_samples(n, opt.quiet);
    int ad = bcf_hdr_id2int(h.get(), BCF_DT_ID, "AD");
    int dp = bcf_hdr_id2int(h.get(), BCF_DT_ID, "DP");
    if (!bcf_hdr_idinfo_exists(h.get(), BCF_HL_FMT, ad) ||
        bcf_hdr_id2type(h.get(), BCF_HL_FMT, ad) != BCF_HT_INT)
        throw runtime_error("missing integer FORMAT/AD");
    if (bcf_hdr_idinfo_exists(h.get(), BCF_HL_FMT, dp) &&
        bcf_hdr_id2type(h.get(), BCF_HL_FMT, dp) != BCF_HT_INT)
        throw runtime_error("expected integer FORMAT/DP");
    for (auto tag : {"ERR", "SIG", "WARN", "FIT", "OTHER_FITS", "SLOPE_RES", "DISP_RES", "QVAL",
                     "QVAL_INV", "QVAL_LO", "QVAL_HI"}) {
        int id = bcf_hdr_id2int(h.get(), BCF_DT_ID, tag);
        if (bcf_hdr_idinfo_exists(h.get(), tag[0] == 'Q' ? BCF_HL_FMT : BCF_HL_INFO, id))
            throw runtime_error("annotation field already defined: " + string(tag));
    }
    // HTSlib silently keeps the first settings line with a given ID.
    for (auto key : {"needlestackModel", "needlestackAnnotation"})
        if (bcf_hdr_get_hrec(h.get(), BCF_HL_STR, "ID", "needlestack", key))
            throw runtime_error("annotation settings already defined: " + string(key));
    model_header(h.get(), opt);
    check(bcf_hdr_printf(h.get(),
                         "##needlestackAnnotation=<ID=needlestack,depth=\"%s\",reference=\"AD0\">",
                         opt.ad_depth ? "SUM_AD" : "MAX_DP_AD"),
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
