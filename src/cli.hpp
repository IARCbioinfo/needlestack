// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
#include "model.hpp"
#include "parallel.hpp"
#include <cstdint>
#include <string>
#include <vector>

namespace ns {
constexpr double MIN_MAX_BG_AF = 1e-300;
constexpr double MAX_MAX_BG_AF = 0.5;
enum class Overlap { Htslib, DiscardDiscordant, Independent };
enum class CallingModel { Compat, PgLodo, PgLodoM2 };
enum class BgUnit { Donor, Library };
struct Options : ModelOptions {
    std::vector<std::string> files, lists;
    std::string reference, region, bed, pairs;
    std::string donor_map, bg_samples, export_bg_model, bg_model;
    std::string output = "-", bias = "SOR";
    char format = 0;
    unsigned output_mode = 0600;
    int threads = 1, io_threads = 0, mapq = 0, baseq = 13, max_depth = 0;
    int shard = 1, shards = 1, min_bg_donors = 3;
    double threshold = 65, min_pgq = -1, max_bg_af = 0.20;
    double snv_bias = -1, indel_bias = -1, power_af = -1, normal_sigma = .1;
    Overlap overlap = Overlap::Htslib;
    CallingModel model = CallingModel::Compat;
    BgUnit bg_unit = BgUnit::Donor;
    bool filenames = false, baq = true, redo_baq = false, indels = true, all = false, quiet = false,
         force = false, ad_depth = false, legacy_gt = false, amplicon_single_end = false,
         all_sites = false;
};
struct Stats {
    uint64_t positions = 0, fitted = 0, limited = 0, capped = 0, written = 0;
    uint64_t ambiguous_overlaps = 0, insufficient_bg = 0;
    uint64_t ad_above = 0, ad_below = 0;
    uint64_t zero_background = 0, multiple = 0, failed = 0, residual = 0, single = 0, flat = 0;
    void observe(const Fit& m) {
        fitted += bool(m);
        limited += m.limited;
        failed += m.failed();
        multiple += !m.alternatives.empty();
        residual += m.slope_warning() || m.dispersion_warning();
        zero_background += m.zero_background;
        single += m.single_support;
        flat += m.flat;
    }
    void add(const Stats& s) {
        positions += s.positions;
        fitted += s.fitted;
        limited += s.limited;
        failed += s.failed;
        multiple += s.multiple;
        residual += s.residual;
        ad_above += s.ad_above;
        ad_below += s.ad_below;
        zero_background += s.zero_background;
        single += s.single;
        flat += s.flat;
        capped += s.capped;
        ambiguous_overlaps += s.ambiguous_overlaps;
        insufficient_bg += s.insufficient_bg;
        written += s.written;
    }
};
Stats call(const Options&);
Stats annotate(const Options&);
void check_samples(int n, bool quiet);
} // namespace ns
