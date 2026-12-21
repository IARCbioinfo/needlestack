// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include "cli.hpp"

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace ns::pg {

inline uint32_t checked_csr_offset(size_t cur_size, size_t reserve_extra = 0,
                                   const char* what = "PG panel sparse table") {
    constexpr size_t lim = size_t(std::numeric_limits<uint32_t>::max());
    if (cur_size > lim || reserve_extra > lim - cur_size)
        throw std::runtime_error(std::string(what) + " exceeds 32-bit index limit");
    return static_cast<uint32_t>(cur_size);
}

inline void checked_panel_positions(size_t n_pos) {
    if (n_pos > size_t(std::numeric_limits<uint32_t>::max() / 4))
        throw std::runtime_error("PG panel position count exceeds 32-bit index limit");
}

constexpr int N_CTX192 = 192;
constexpr int N_TRI96 = 96;
constexpr int N_SUB6 = 6;
constexpr int N_SUB12 = 12;

enum PriorTier : uint8_t {
    TIER_CTX192 = 0,
    TIER_TRI96 = 1,
    TIER_SUB6 = 2,
    TIER_GLOBAL = 3,
};

struct GenomicInterval {
    int32_t rid = 0;
    int64_t begin = 0;
    int64_t end = 0;
    bool operator==(const GenomicInterval& o) const {
        return rid == o.rid && begin == o.begin && end == o.end;
    }
};

struct BlockPlan {
    std::vector<std::vector<GenomicInterval>> blocks;
    // Fast lookup of deterministic block index for (rid, pos0), or -1 if outside blocks.
    int block_of(int32_t rid, int64_t pos0) const;
};

// FIPS 180-4 SHA-256 for deterministic artifact integrity and input verification.
class Sha256 {
    uint32_t state_[8];
    uint64_t bit_len_ = 0;
    uint8_t buf_[64];
    size_t buf_len_ = 0;
    void transform(const uint8_t block[64]);

  public:
    Sha256();
    void update(const void* data, size_t len);
    void update_str(std::string_view s) { update(s.data(), s.size()); }
    std::string hex();
};

std::string sha256_bytes(std::string_view s);
std::string sha256_file(const std::string& path);

int base_to_nt(char c);
char nt_to_base(int nt);
int encode_subst12(int ref_nt, int alt_nt);
int encode_subst6(int ref_nt, int alt_nt);
const char* subst6_name(int s6);
const char* subst12_name(int s12);
const char* tier_name(uint8_t tier);

// Reverse-complement-symmetric homopolymer length when nucleotide `base` (A/C/G/T) occupies
// `seq[idx]`: 1 + contiguous matching bases immediately left and right of `idx` (0 if non-ACGT).
int homopolymer_run(std::string_view seq, int64_t idx, char base);

// Returns ctx192 in [0, 191] when left/right flanking bases are A/C/G/T, or -1 if N-flanked
// (which deterministically backs off to 6-class substitution prior).
int encode_snv_ctx192(char left_base, int ref_nt, int alt_nt, char right_base, int hp_max,
                      int& out_sub6);

std::string format_ctx_key(int ref_nt, int alt_nt, int ctx192, uint8_t tier);
std::string format_prior_pair(double a, double b);

// Exact conjugate Poisson-Gamma / Negative-Binomial upper-tail log P(Y >= y_obs) and Phred PGQ.
double phred_from_logp(double log_p);
double predictive_logp(int y_obs, double u_test, int64_t Y_bg, double U_bg, double a_c, double b_c);
double predictive_pgq(int y_obs, double u_test, int64_t Y_bg, double U_bg, double a_c, double b_c);

// Exact discrete 1st-percentile alternative count y_0.01 = min { y in [0, dp] : F_alt(y) >= 0.01 },
// using Negative-Binomial(mean = 0.5 * dp, dispersion = normal_sigma) when af < 0 (matching
// v2.0.0 germline power) and Binomial(dp, af) when af > 0.
int discrete_alt_p01_count(int dp, double af, double normal_sigma);

// Empirical-Bayes marginal Poisson-Gamma MLE of Gamma(a_c, b_c) over locus totals (Y_j, U_j).
std::pair<double, double> fit_gamma_prior_mle(
    const int64_t* Y_tot, const double* U_tot, size_t n, double fallback_mu = 2e-5,
    double fallback_a = 0.5,
    double hint_log_a = std::numeric_limits<double>::quiet_NaN(),
    bool exact_oracle = false);

// Exposure-weighted donor-level Poisson excess-variance estimator with chi-square noise guard.
// Default chi2_sd_guard = 1.0 subtracts (df + 1.0 * sqrt(2 * df)) so spurious positive-part
// triggers under pure Poisson noise satisfy Section 3.C bounds while preserving >= 1.5x signal.
double excess_variance_weighted(const double* O_don, const double* E_don, size_t n_donors,
                                double chi2_sd_guard = 1.0);

struct AdaptiveMultiplierParams {
    double chi2_sd_guard = 1.0;
    double kappa_min = 15.0;
    double kappa_max = 1e6;
    int min_donors = 10;
    double min_median_total_exp = 25.0;
    double min_median_class_exp = 10.0;
    double snap_tol = 1e-3;
};

struct MultiplierFoldFit {
    bool hard_gated = true;
    bool snapped_identity = true;
    double kappa0 = 1e6;
    double c0 = 1.0;
    std::array<double, N_SUB12> kappa_m{};
    std::array<double, N_SUB12> c_m{};
    std::array<double, N_SUB12> q05_m{};
    std::array<double, N_SUB12> q95_m{};
    // Multiplier per training background library [n_train_libs][12]
    std::vector<std::array<double, N_SUB12>> s_train_libs;

    // Evaluate a held-out sample's 12 class multipliers using frozen training (kappa, c) parameters.
    std::array<double, N_SUB12> score_sample(const std::array<double, N_SUB12>& O_sample,
                                             const std::array<double, N_SUB12>& E_sample) const;
};

// Estimate cross-fitted adaptive multipliers from training background libraries grouped by donor.
// train_lib_donor[l] maps training library l in [0, n_train_libs) to donor index in [0, n_donors).
MultiplierFoldFit fit_adaptive_multipliers(
    const std::vector<std::array<double, N_SUB12>>& O_train_libs,
    const std::vector<std::array<double, N_SUB12>>& E_train_libs,
    const std::vector<int>& train_lib_donor, int n_train_donors,
    const AdaptiveMultiplierParams& params = {});

struct CohortGrouping {
    std::vector<std::string> sample_names;
    std::vector<std::string> donor_names;
    std::vector<std::string> unit_names;
    std::vector<uint8_t> is_bg;
    // For sample i: index in bg_libs [0, n_bg_libs) if is_bg[i], else -1
    std::vector<int> sample_to_bg_lib;
    // For bg_lib k in [0, n_bg_libs): sample index in [0, n_samples) and bg_unit in [0, n_bg_units)
    std::vector<int> bg_lib_to_sample;
    std::vector<int> bg_lib_to_unit;
    std::vector<std::string> bg_unit_names;
    std::vector<std::vector<int>> unit_to_bg_libs;
    // For sample i: background unit index in [0, n_bg_units) to exclude under LODO, or n_bg_units if external
    std::vector<int> sample_excl_unit;
};

CohortGrouping build_cohort_grouping(
    const std::vector<std::string>& sample_names, BgUnit bg_unit,
    const std::string& donor_map_path, const std::vector<std::pair<int, int>>& tumor_normal_pairs,
    const std::string& bg_samples_path,
    const std::vector<std::string>* extra_known_samples = nullptr);

BlockPlan partition_blocks(const std::vector<GenomicInterval>& merged_targets, bool has_bg_model);

// Compact panel count table across callable A/C/G/T reference coordinates.
struct PosMeta {
    int32_t rid = 0;
    int64_t pos0 = 0;
    uint16_t block_id = 0;
    uint8_t ref_nt = 0;
    uint8_t flank_l = 4; // 0..3 or 4 for N
    uint8_t flank_r = 4;
    uint8_t hp_mask = 0; // bit b set iff homopolymer_run(seq, idx, nt_to_base(b)) >= 4
    char cont7[8] = {'N', 'N', 'N', 'x', 'N', 'N', 'N', '\0'};
    uint32_t alt_begin = 0;
    uint32_t alt_end = 0;
};

struct BaseCell {
    int32_t dp = 0;
    int32_t ref_plus = 0;
    int32_t ref_minus = 0;
};

struct AltCell {
    uint16_t sample = 0;
    uint8_t alt_nt = 0;
    uint8_t pad = 0;
    int32_t plus = 0;
    int32_t minus = 0;
};

struct PanelCounts {
    size_t n_samples = 0;
    std::vector<PosMeta> positions;
    std::vector<BaseCell> base_cells; // [n_positions * n_samples]
    std::vector<AltCell> alt_cells;   // CSR slices [positions[p].alt_begin .. alt_end]
};

struct FoldParameters {
    std::array<double, N_CTX192> a192{};
    std::array<double, N_CTX192> b192{};
    std::array<uint8_t, N_CTX192> tier192{};
    std::array<double, N_SUB6> a6{};
    std::array<double, N_SUB6> b6{};
    std::array<uint8_t, N_SUB6> tier6{};
    double a_glob = 0.5;
    double b_glob = 25000.0;

    bool hard_gated = true;
    double kappa0 = 1e6;
    double c0 = 1.0;
    std::array<double, N_SUB12> kappa_m{};
    std::array<double, N_SUB12> c_m{};
    std::array<double, N_SUB12> q05_m{};
    std::array<double, N_SUB12> q95_m{};
    // Multiplier for every background library k in [0, n_bg_libs) under this fold [k * 12 + m]
    std::vector<double> s_bg_lib;
};

struct PgTimings {
    double train_sec = 0.0;
    double score_sec = 0.0;
    double export_sec = 0.0;
    double load_sec = 0.0;
};

struct TrainedPgModel {
    CallingModel model = CallingModel::PgLodo;
    BgUnit bg_unit = BgUnit::Donor;
    int min_dp = 30;
    int min_bg_donors = 3;
    double max_bg_af = 0.20;
    int mapq = 0;
    int baseq = 13;
    int max_depth = 0;
    bool baq = true;
    bool redo_baq = false;
    Overlap overlap = Overlap::Htslib;

    std::vector<std::pair<std::string, int64_t>> contigs;
    std::string contigs_sha256;
    std::string target_seq_sha256;
    std::vector<GenomicInterval> targets;
    BlockPlan block_plan;
    CohortGrouping cohort;

    int n_blocks = 0;
    int n_excl_states = 0; // cohort.bg_unit_names.size() + 1 (last index = EXTERNAL)
    // Indexed by [excl_unit * n_blocks + block_id]
    std::vector<FoldParameters> folds;
    // Precomputed target multipliers for cohort samples [sample_idx * n_blocks * 12 + block_id * 12 + m]
    std::vector<double> cohort_sample_mult;

    // Clean training locus summary per block for Mode 2 full-panel external target multiplier fitting:
    // E_unit_rate[block_id][ctx192] = a^{(1)}_{EXTERNAL, block_id, ctx192} / b^{(1)}_{EXTERNAL, block_id, ctx192}
    std::vector<std::array<double, N_CTX192>> ext_pass1_rate192;
    std::vector<std::array<double, N_SUB6>> ext_pass1_rate6;

    const FoldParameters& fold(int excl_unit, int block_id) const {
        return folds[size_t(excl_unit) * size_t(n_blocks) + size_t(block_id)];
    }
    double cohort_mult(size_t sample_idx, int block_id, int m) const {
        return cohort_sample_mult[(sample_idx * size_t(n_blocks) + size_t(block_id)) * N_SUB12 +
                                  size_t(m)];
    }
};

// Fit complete block- and donor-cross-fitted PG model across panel counts.
// If fit_all_export_folds is true, fits all (n_bg_units + 1) * n_blocks folds for artifact export;
// otherwise fits only the exclusion states referenced by active scored samples (plus EXTERNAL).
TrainedPgModel fit_panel_model(
    const Options& opt, const std::vector<std::pair<std::string, int64_t>>& contigs,
    const std::string& target_seq_sha256, const std::vector<GenomicInterval>& full_targets,
    const BlockPlan& block_plan, const CohortGrouping& cohort, const PanelCounts& panel,
    bool fit_all_export_folds, int compute_threads, PgTimings* timings = nullptr,
    bool exact_oracle = false);

struct AlleleSampleScore {
    double pgq = std::numeric_limits<double>::quiet_NaN();
    double s_mult = 1.0;
    double post_alpha = 0.0;
    double post_beta = 0.0;
    int32_t bg_don = 0;
    int32_t bg_dp = 0;
    int32_t bg_ao = 0;
    bool insufficient_bg = false;
    bool zero_bg_alt = false;
    bool suspected_high_af = false;
    bool bg_carriers_excluded = false;
    bool s_extrap = false;
    std::string bg_stat_str() const;
};

// Check whether a sample meets detection criteria (depth, usable background, min-AO, min-AF) at
// the discrete 1st-percentile alternative count y_0.01, and evaluate its LODO Negative-Binomial
// detection-power score (FORMAT/QVAL_minAF in biallelic `call` output).
bool sample_pg_power_eligible(int dp, double af, double normal_sigma, const Options& opt,
                              const AlleleSampleScore& sc);
bool sample_pg_power_eligible(int dp, double af, double normal_sigma, const Options& opt,
                              const AlleleSampleScore* scores, size_t n_alts);
double sample_pg_power(int dp, double af, double normal_sigma, const Options& opt,
                       const AlleleSampleScore& sc);
double sample_pg_power(int dp, double af, double normal_sigma, const Options& opt,
                       const AlleleSampleScore* scores, size_t n_alts);

struct BgLocusRecord {
    int32_t rid = 0;
    int64_t pos0 = 0;
    uint16_t block_id = 0;
    uint8_t ref_nt = 0;
    uint8_t flank_l = 4;
    uint8_t flank_r = 4;
    uint8_t hp_mask = 0;
    std::vector<int32_t> bg_dp;                  // [n_bg_libs]
    std::array<std::vector<std::pair<uint16_t, int32_t>>, 4> bg_alt; // per alt_nt: (bg_lib_idx, ao)
    // Bitmask of clean training alt alleles under EXTERNAL fold (bit a in 0..3 set iff clean in EXTERNAL)
    uint8_t ext_clean_mask = 0;
};

// Score one SNV alternate allele across all active samples given per-bg-library depths/AOs and
// per-target-sample (dp, ao, excl_unit, s_mult).
void score_snv_allele(
    const TrainedPgModel& model, const Options& opt, int block_id, int ref_nt, int alt_nt,
    int ctx192, const int32_t* bg_lib_dp, const int32_t* bg_lib_ao, size_t n_target_samples,
    const int32_t* target_dp, const int32_t* target_ao, const int* target_excl_unit,
    const double* target_s_mult, std::vector<AlleleSampleScore>& out_scores,
    std::string& out_ctx_label, std::string* out_prior_label = nullptr);

struct BgChunkIndexEntry {
    int32_t rid = 0;
    int64_t begin_pos0 = 0;
    int64_t end_pos0 = 0; // inclusive last pos0 + 1
    uint32_t count = 0;
    int64_t voffset = 0;
};

std::pair<std::string, std::string> resolve_bg_model_paths(const std::string& prefix);

void export_bg_model(const Options& opt, const TrainedPgModel& model, const PanelCounts& panel,
                     PgTimings* timings = nullptr);

struct LoadedBgArtifact {
    TrainedPgModel model;
    std::string json_path;
    std::string counts_path;
    std::vector<BgChunkIndexEntry> chunks;
};

LoadedBgArtifact load_bg_model_metadata(
    const Options& opt, const std::vector<std::pair<std::string, int64_t>>& contigs,
    PgTimings* timings = nullptr, bool check_pileup_options = true);

// Query indexed background locus records overlapping [begin_pos0, end_pos0) on rid.
std::vector<BgLocusRecord> read_bg_locus_slice(const LoadedBgArtifact& art, int32_t rid,
                                               int64_t begin_pos0, int64_t end_pos0);

struct FrozenTargetPlan {
    bool same_cohort = false;
    std::vector<std::string> donor_names;
    std::vector<std::string> unit_names;
    std::vector<int> target_excl_unit;
    std::vector<size_t> unlisted_samples;
};

FrozenTargetPlan resolve_frozen_targets(
    const TrainedPgModel& trained, const Options& opt,
    const std::vector<std::string>& sample_names,
    const std::vector<std::pair<int, int>>& tumor_normal_pairs);

void fit_frozen_external_multipliers(
    const LoadedBgArtifact& art, const PanelCounts& panel, const FrozenTargetPlan& plan,
    std::vector<double>& io_target_mult, int compute_threads = 1);

// Validate disjointness and writability of output VCF/BCF and exported background model files.
void validate_output_destinations(const Options& opt);

} // namespace ns::pg
