// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once
#include "cli.hpp"
#include "pg_model.hpp"
#include <htslib/thread_pool.h>
#include <htslib/vcf.h>
#include <memory>
#include <stdexcept>
#include <utility>

namespace ns {
struct Strand {
    int plus = 0, minus = 0;
    int total() const { return plus + minus; }
    void add(bool reverse) {
        if (reverse)
            ++minus;
        else
            ++plus;
    }
    void merge(Strand other) {
        plus += other.plus;
        minus += other.minus;
    }
};
struct Evidence {
    int depth;
    Strand ref, alt;
};
struct Allele {
    int rid;
    int64_t pos;
    std::string ref, alt, context;
    bool snv() const { return ref.size() == 1 && alt.size() == 1; }
};
struct Pair {
    int tumor, normal;
};
using Header = std::unique_ptr<bcf_hdr_t, decltype(&bcf_hdr_destroy)>;
using Record = std::unique_ptr<bcf1_t, decltype(&bcf_destroy)>;
using File = std::unique_ptr<htsFile, decltype(&hts_close)>;
using Pairs = std::vector<Pair>;

inline void check(int code, const std::string& msg) {
    if (code < 0) throw std::runtime_error(msg);
}
inline float missing() {
    float x;
    bcf_float_set_missing(x);
    return x;
}
inline Record record() {
    Record r(bcf_init(), bcf_destroy);
    if (!r) throw std::bad_alloc();
    return r;
}
void model_header(bcf_hdr_t*, const Options&);
void pg_model_header(bcf_hdr_t*, const Options&, bool for_annotate);
Header call_header(const Options&, const std::vector<std::pair<std::string, int64_t>>&,
                   const std::vector<std::string>&);
Pairs read_pairs(const std::string&, const std::vector<std::string>&);
Record variant(const Options&, const Pairs&, const bcf_hdr_t*, const Allele&,
               const std::vector<Evidence>&, Stats&,
               const std::vector<std::string>* sample_donors = nullptr);
Record pg_variant(const Options&, const Pairs&, const std::vector<std::string>& sample_donors,
                  const bcf_hdr_t*, const Allele&, const std::vector<Evidence>&,
                  const std::vector<pg::AlleleSampleScore>&, const std::string& ctx_label,
                  const std::string& prior_label, Stats&);
std::string warning(const Fit&);
const char* fit_status(const Fit&);
std::string other_fits(const Fit&);

// Declare before input and output handles so the pool outlives both.
class BgzfPool {
    std::unique_ptr<hts_tpool, decltype(&hts_tpool_destroy)> pool{nullptr, hts_tpool_destroy};
    bool compress = false;

  public:
    int configure(const Options&, htsFile* input = nullptr);
    int attach_output(htsFile*) const;
};

class Writer {
    std::string path, tmp;
    bool force;
    int truncate_fd = -1; // borrowed descriptor sharing the output offset
    File stream{nullptr, hts_close};
    bcf_hdr_t* header;

  public:
    Writer(const Options&, bcf_hdr_t*, const BgzfPool&);
    ~Writer();
    void write(bcf1_t*);
    void finish();
};
} // namespace ns
