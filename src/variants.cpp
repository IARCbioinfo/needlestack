// SPDX-License-Identifier: GPL-3.0-or-later
#include "variants.hpp"

#include <algorithm>
#include <cctype>
#include <cerrno>
#include <charconv>
#include <climits>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <fcntl.h>
#include <filesystem>
#include <fstream>
#include <htslib/hfile.h>
#include <limits>
#include <map>
#include <set>
#include <sstream>
#include <string_view>
#include <sys/stat.h>
#include <unistd.h>

namespace ns {
namespace {
using std::runtime_error;
using std::string;
using std::vector;

void line(bcf_hdr_t* h, const string& s) {
    check(bcf_hdr_append(h, s.c_str()), "invalid header line: " + s);
}
void field(bcf_hdr_t* h, const string& kind, const string& id, const string& n, const string& type,
           const string& desc) {
    line(h, "##" + kind + "=<ID=" + id + ",Number=" + n + ",Type=" + type + ",Description=\"" + desc +
                "\">");
}
string mode(const Options& o) {
    char f = o.format;
    if (!f) {
        auto ext = std::filesystem::path(o.output).extension();
        f = ext == ".bcf" ? 'b' : (ext == ".gz" || ext == ".bgz" ? 'z' : 'v');
    }
    switch (f) {
    case 'u':
        return "wbu";
    case 'b':
        return "wb";
    case 'z':
        return "wz";
    default:
        return "w";
    }
}
struct Bias {
    double sor = -1, rvsb = -1, fs = 0;
    Bias(Strand ref, Strand alt) {
        double a = ref.plus, b = ref.minus, c = alt.plus, d = alt.minus;
        double x = c * (d + b), y = d * (c + a);
        if (x + y > 0) rvsb = std::max(x, y) / (x + y);
        if (a && b && (c || d)) {
            if (c && d) {
                double odds = (a * d) / (b * c);
                sor = std::log((odds + 1 / odds) * (std::min(a, b) / std::max(a, b)) *
                               (std::max(c, d) / std::min(c, d)));
            } else
                sor = 99;
        } else if ((a && d) || (b && c)) {
            // With REF on one strand, the zero-cell limit is twice the log
            // of the opposing/same-strand ALT ratio when that ratio exceeds one.
            double same = a ? c : d, opposite = a ? d : c;
            sor = same ? 2 * std::log(std::max(1., opposite / same)) : 99;
        }
        fs = fisher_phred(ref.plus, ref.minus, alt.plus, alt.minus);
    }
    double get(const string& type) const { return type == "SOR" ? sor : (type == "FS" ? fs : rvsb); }
};

enum class State {
    Positive,
    Negative,
    StrandBias,
    LowPower,
    NoDepth,
    NoFit,
    ModelConflict,
    InsufficientBg
};

const char* filter(State state) {
    switch (state) {
    case State::Positive:
    case State::Negative:
        return "PASS";
    case State::StrandBias:
        return "StrandBias";
    case State::LowPower:
        return "LowPower";
    case State::NoDepth:
        return "NoDepth";
    case State::NoFit:
        return "NoFit";
    case State::ModelConflict:
        return "ModelConflict";
    case State::InsufficientBg:
        return "InsufficientBg";
    }
    throw std::logic_error("unknown sample state");
}

struct Sample {
    Bias bias;
    double score;
    double power = 0;
    string status = ".";
    State state;
};

void classify(const Options& o, const Pairs& pairs, const Fit& fit, const vector<Evidence>& counts,
              const bcf_hdr_t* h, vector<Sample>& s,
              const vector<string>* sample_donors = nullptr) {
    if (!fit) return;
    vector<Power> powers;
    powers.emplace_back(fit, o.p_adjust);
    for (auto& alternative : fit.alternatives) powers.emplace_back(alternative, o.p_adjust);
    vector<double> af(s.size(), o.power_af);
    vector<int> matched(s.size(), -1);
    for (auto [t, n] : pairs) {
        if (n >= 0) af[n] = -1;
        if (t >= 0) {
            matched[t] = n;
            af[t] =
                (n >= 0 && s[n].state == State::Positive) ? -1 : (o.power_af < 0 ? .01 : o.power_af);
        }
    }
    std::map<std::pair<int, double>, double> cache;
    for (size_t i = 0; i < s.size(); ++i) {
        auto [it, inserted] = cache.emplace(std::make_pair(counts[i].depth, af[i]), 0.);
        if (inserted) {
            it->second = std::numeric_limits<double>::infinity();
            for (auto& power : powers)
                it->second = std::min(it->second, power.score(counts[i].depth, af[i], o.normal_sigma));
        }
        s[i].power = it->second;
        if (s[i].state == State::Negative && s[i].power < o.threshold) s[i].state = State::LowPower;
    }
    for (auto [t, n] : pairs) {
        bool tumor = t >= 0 && s[t].state == State::Positive;
        bool normal = n >= 0 && s[n].state == State::Positive;
        if (!tumor && !normal) continue;
        if (normal) {
            bool negative = t >= 0 && s[t].state == State::Negative;
            const char* status = tumor      ? "GERMLINE_CONFIRMED"
                                 : negative ? "GERMLINE_UNCONFIRMED"
                                            : "GERMLINE_UNCONFIRMABLE";
            if (t >= 0) s[t].status = status;
            // Each tumour retains its own result. Report the strongest evidence on the normal.
            if (tumor || s[n].status == "." || (negative && s[n].status == "GERMLINE_UNCONFIRMABLE"))
                s[n].status = status;
        } else if (n >= 0 && s[n].state == State::Negative)
            s[t].status = "SOMATIC";
        else {
            s[t].status = "UNKNOWN";
            if (n >= 0) s[n].status = "UNKNOWN";
        }
    }
    vector<size_t> donors;
    for (size_t i = 0; i < s.size(); ++i)
        if (s[i].state == State::StrandBias || s[i].state == State::ModelConflict ||
            (s[i].state == State::Positive && s[i].status != "SOMATIC"))
            donors.push_back(i);
    for (auto [t, n] : pairs) {
        if (t < 0 || s[t].status != "SOMATIC") continue;
        string others;
        for (auto i : donors) {
            if (matched[i] == n) continue;
            if (sample_donors && sample_donors->size() == s.size() &&
                (*sample_donors)[i] == (*sample_donors)[size_t(t)])
                continue;
            others += '_';
            for (char c : std::string_view(h->samples[i])) {
                if (c == '%')
                    others += "%25";
                else if (c == '=')
                    others += "%3D";
                else
                    others += c;
            }
        }
        if (!others.empty()) s[t].status = "POSSIBLE_CONTAMINATION_FROM" + others;
    }
}

void pg_classify(const Options& o, const Pairs& pairs, const vector<string>& sample_donors,
                 const vector<Evidence>& counts,
                 const vector<pg::AlleleSampleScore>& pg_scores, const bcf_hdr_t* h,
                 vector<Sample>& s) {
    vector<double> af(s.size(), o.power_af);
    vector<int> matched(s.size(), -1);
    for (auto [t, n] : pairs) {
        if (n >= 0) af[n] = -1.0;
        if (t >= 0) {
            matched[t] = n;
            af[t] =
                (n >= 0 && s[n].state == State::Positive) ? -1.0 : (o.power_af < 0 ? .01 : o.power_af);
        }
    }
    for (size_t i = 0; i < s.size(); ++i) {
        bool eligible =
            pg::sample_pg_power_eligible(counts[i].depth, af[i], o.normal_sigma, o, pg_scores[i]);
        s[i].power =
            eligible ? pg::sample_pg_power(counts[i].depth, af[i], o.normal_sigma, o, pg_scores[i])
                     : 0.0;
        if (s[i].state == State::Negative && (!eligible || s[i].power < o.min_pgq))
            s[i].state = State::LowPower;
    }
    for (auto [t, n] : pairs) {
        bool tumor = t >= 0 && s[t].state == State::Positive;
        bool normal = n >= 0 && s[n].state == State::Positive;
        if (!tumor && !normal) continue;
        if (normal) {
            bool negative = t >= 0 && s[t].state == State::Negative;
            const char* status = tumor      ? "GERMLINE_CONFIRMED"
                                 : negative ? "GERMLINE_UNCONFIRMED"
                                            : "GERMLINE_UNCONFIRMABLE";
            if (t >= 0) s[t].status = status;
            if (tumor || s[n].status == "." || (negative && s[n].status == "GERMLINE_UNCONFIRMABLE"))
                s[n].status = status;
        } else if (n >= 0 && s[n].state == State::Negative) {
            s[t].status = "SOMATIC";
        } else {
            s[t].status = "UNKNOWN";
            if (n >= 0 && s[n].status == ".") s[n].status = "UNKNOWN";
        }
    }
    vector<size_t> donors;
    for (size_t i = 0; i < s.size(); ++i) {
        if (s[i].state == State::StrandBias ||
            (s[i].state == State::Positive && s[i].status != "SOMATIC"))
            donors.push_back(i);
    }
    for (auto [t, n] : pairs) {
        if (t < 0 || s[t].status != "SOMATIC") continue;
        string others;
        for (auto i : donors) {
            if (n >= 0 && matched[i] == n) continue;
            if (sample_donors.size() == s.size() && sample_donors[i] == sample_donors[size_t(t)])
                continue;
            others += '_';
            for (char c : std::string_view(h->samples[i])) {
                if (c == '%')
                    others += "%25";
                else if (c == '=')
                    others += "%3D";
                else
                    others += c;
            }
        }
        if (!others.empty()) s[t].status = "POSSIBLE_CONTAMINATION_FROM" + others;
    }
}
// Descriptor paths denote inherited streams, independent of the filesystem's
// representation of /dev/fd (and even when /proc is unavailable).
int descriptor(const string& path) {
    if (path == "/dev/stdout") return STDOUT_FILENO;
    if (path == "/dev/stdin") return STDIN_FILENO;
    for (std::string_view prefix : {"/dev/fd/", "/proc/self/fd/"}) {
        if (path.compare(0, prefix.size(), prefix) != 0) continue;
        int fd;
        auto end = path.data() + path.size();
        auto r = std::from_chars(path.data() + prefix.size(), end, fd);
        if (r.ec != std::errc{} || r.ptr != end || fd < 0)
            throw runtime_error("invalid file descriptor: " + path);
        return fd;
    }
    return -1;
}

// Check aliases too, including a symlink used for the input.
void protect_inputs(const Options& opt, const struct stat& output) {
    auto protect = [&](const string& name) {
        if (name.empty()) return;
        struct stat input;
        int fd = name == "-" ? STDIN_FILENO : descriptor(name);
        int rc = fd >= 0 ? fstat(fd, &input) : stat(name.c_str(), &input);
        if (!rc && output.st_dev == input.st_dev && output.st_ino == input.st_ino)
            throw runtime_error("output would replace input: " + name);
    };
    for (auto& f : opt.files) protect(f);
    for (auto& f : opt.lists) protect(f);
    protect(opt.reference);
    protect(opt.bed);
    protect(opt.pairs);
    protect(opt.donor_map);
    protect(opt.bg_samples);
    if (!opt.bg_model.empty()) {
        auto [jp, cp] = pg::resolve_bg_model_paths(opt.bg_model);
        protect(jp);
        protect(cp);
    }
    if (!opt.export_bg_model.empty()) {
        auto [ej, ec] = pg::resolve_bg_model_paths(opt.export_bg_model);
        protect(ej);
        protect(ec);
    }
}

int open_output(const Options& opt, string& tmp) {
    const auto& path = opt.output;
    struct stat s;
    if (lstat(path.c_str(), &s) == 0) {
        bool symlink = S_ISLNK(s.st_mode);
        if (symlink && stat(path.c_str(), &s) != 0)
            throw runtime_error("cannot resolve " + path + ": " + strerror(errno));
        if (S_ISCHR(s.st_mode) || S_ISFIFO(s.st_mode)) {
            int fd = open(path.c_str(), O_WRONLY | (symlink ? 0 : O_NOFOLLOW));
            if (fd < 0) throw runtime_error("cannot open " + path + ": " + strerror(errno));
            struct stat actual;
            if (fstat(fd, &actual) != 0 || (!S_ISCHR(actual.st_mode) && !S_ISFIFO(actual.st_mode)) ||
                actual.st_dev != s.st_dev || actual.st_ino != s.st_ino) {
                close(fd);
                throw runtime_error("output changed during open: " + path);
            }
            return fd;
        }
        if (symlink || !S_ISREG(s.st_mode)) throw runtime_error("unsupported output type: " + path);
        if (!opt.force) throw runtime_error("output already exists: " + path);
        protect_inputs(opt, s);
    } else if (errno != ENOENT) {
        throw runtime_error("cannot inspect " + path + ": " + strerror(errno));
    }
    tmp = path + ".tmp.XXXXXX";
    int fd = mkstemp(tmp.data());
    if (fd < 0) throw runtime_error("cannot create " + path + ": " + strerror(errno));
    if (fchmod(fd, opt.output_mode) != 0) {
        int code = errno;
        close(fd);
        unlink(tmp.c_str());
        throw runtime_error("cannot set permissions for " + path + ": " + strerror(code));
    }
    return fd;
}

int rename_exclusive(const char* from, const char* to) {
#if defined(__APPLE__)
    return renamex_np(from, to, RENAME_EXCL);
#elif defined(__linux__) && defined(RENAME_NOREPLACE)
    return renameat2(AT_FDCWD, from, AT_FDCWD, to, RENAME_NOREPLACE);
#else
    (void)from;
    (void)to;
    errno = ENOTSUP;
    return -1;
#endif
}
} // namespace

int BgzfPool::configure(const Options& opt, htsFile* input) {
    if (!opt.io_threads) return opt.threads;
    bool decompress = input && hts_get_format(input)->compression == bgzf;
    auto m = mode(opt);
    compress = m == "wb" || m == "wz";
    if (!compress && !decompress)
        throw runtime_error("--io-threads requires BGZF variant input or output");
    // HTSlib stream coordinators wait on queues and do not consume worker slots.
    int compute = opt.threads - opt.io_threads;
    if (compute < 1)
        throw runtime_error("increase -t to at least " + std::to_string(opt.io_threads + 1) +
                            " for this --io-threads setting");
    pool.reset(hts_tpool_init(opt.io_threads));
    if (!pool) throw runtime_error("cannot allocate BGZF workers");
    if (decompress) {
        htsThreadPool shared{pool.get(), 0};
        check(hts_set_thread_pool(input, &shared), "cannot configure BGZF input workers");
    }
    return compute;
}
int BgzfPool::attach_output(htsFile* output) const {
    if (!compress) return 0;
    htsThreadPool shared{pool.get(), 0};
    return hts_set_thread_pool(output, &shared);
}

Writer::Writer(const Options& opt, bcf_hdr_t* h, const BgzfPool& io)
    : path(opt.output), force(opt.force), header(h) {
    auto m = mode(opt);
    int source = path == "-" ? STDOUT_FILENO : descriptor(path);
    if (source >= 0) {
        struct stat s;
        if (fstat(source, &s) != 0) throw runtime_error("cannot inspect descriptor: " + path);
        if (S_ISREG(s.st_mode)) {
            protect_inputs(opt, s);
            if (source != STDOUT_FILENO && s.st_size) {
                if (!force) throw runtime_error("output already exists: " + path);
                int flags = fcntl(source, F_GETFL);
                if (flags < 0) throw runtime_error("cannot inspect descriptor: " + path);
                if (!(flags & O_APPEND)) truncate_fd = source;
            }
        }
    }
    if (source == STDOUT_FILENO)
        stream.reset(hts_open("-", m.c_str()));
    else {
        int fd = source >= 0 ? dup(source) : open_output(opt, tmp);
        if (fd < 0) throw runtime_error("cannot duplicate " + path + ": " + strerror(errno));
        hFILE* fp = hdopen(fd, "w");
        if (fp) stream.reset(hts_hopen(fp, path.c_str(), m.c_str()));
        if (!stream) {
            if (fp)
                hclose_abruptly(fp);
            else
                close(fd);
            if (!tmp.empty()) unlink(tmp.c_str());
        }
    }
    if (!stream) throw runtime_error("cannot open output: " + path);
    // Writing the header identifies VCF. HTSlib 1.19 routes generic text through the SAM pool.
    if (bcf_hdr_write(stream.get(), h) < 0 || io.attach_output(stream.get()) < 0) {
        stream.reset();
        if (!tmp.empty()) unlink(tmp.c_str());
        throw runtime_error("cannot write header: " + path);
    }
}
Writer::~Writer() {
    stream.reset();
    if (!tmp.empty()) unlink(tmp.c_str());
}
void Writer::write(bcf1_t* record) {
    check(bcf_write(stream.get(), header, record), "cannot write record to " + path);
}
void Writer::finish() {
    check(hts_close(stream.release()), "cannot close " + path);
    if (truncate_fd >= 0) {
        off_t end = lseek(truncate_fd, 0, SEEK_CUR);
        if (end < 0 || ftruncate(truncate_fd, end) < 0)
            throw runtime_error("cannot truncate " + path + ": " + strerror(errno));
    }
    if (tmp.empty()) return;
    // The file is complete. Even if publication fails, keep it for recovery.
    auto finished = std::exchange(tmp, {});
    if (force) {
        if (rename(finished.c_str(), path.c_str()) == 0) return;
    } else {
        if (link(finished.c_str(), path.c_str()) == 0) {
            if (unlink(finished.c_str()) != 0)
                throw runtime_error("published " + path + " but cannot remove " + finished);
            return;
        }
        // Never race another writer with an exists() check followed by rename().
        if (errno != EEXIST && rename_exclusive(finished.c_str(), path.c_str()) == 0) return;
    }
    int code = errno;
    throw runtime_error("cannot publish " + path + ": " + strerror(code) +
                        ". Completed output retained at " + finished);
}

void model_header(bcf_hdr_t* h, const Options& opt) {
    line(h, "##source=needlestack-" NS_VERSION);
    std::ostringstream args;
    args.precision(15);
    const char* solver = opt.solver == Solver::Compat    ? "compat"
                         : opt.solver == Solver::Profile ? "profile"
                                                         : "legacy";
    const char* p_adjust = opt.p_adjust == PAdjust::None ? "none" : "bh";
    args << "##needlestackModel=<ID=needlestack,minDP=\"" << opt.min_dp << "\",minAO=\"" << opt.min_ao
         << "\",minAF=\"" << opt.min_af << "\",extraRobust=\"" << opt.extra << "\",extraAF=\""
         << opt.extra_af << "\",extraMin=\"" << opt.extra_min << "\",extraMax=\"" << opt.extra_max
         << "\",solver=\"" << solver << "\",p_adjust=\"" << p_adjust << "\">";
    line(h, args.str());
    field(h, "INFO", "ERR", "A", "Float", "Fitted sequencing error rate");
    field(h, "INFO", "SIG", "A", "Float", "Fitted negative binomial overdispersion");
    field(h, "INFO", "WARN", "A", "String",
          "Advisory flags per allele separated by / (ZERO_BACKGROUND: all tested counts zero after "
          "exclusion)");
    if (opt.solver == Solver::Compat) {
        field(h, "INFO", "SLOPE_RES", "A", "Float",
              "Discrete log-error update at reported fit (warn if absolute value exceeds 1e-6)");
        field(
            h, "INFO", "DISP_RES", "A", "Float",
            "Normalized 1/SIG score after boundary constraints (warn if absolute value exceeds 1e-6)");
    }
    field(h, "INFO", "OTHER_FITS", "A", "String",
          "Other accepted ERR|SIG pairs per allele, separated by /");
    field(h, "INFO", "FIT", "A", "String",
          "Primary fit: COMPAT, INTERIOR, SIG_MIN, SIG_MAX, NO_BACKGROUND, UNRESOLVED, SKIPPED or "
          "LEGACY");
    if (opt.p_adjust == PAdjust::None) {
        field(h, "FORMAT", "QVAL", "A", "Float", "Phred upper-tail score");
        field(h, "FORMAT", "QVAL_INV", "A", "Float",
              "Phred upper-tail score for reference in an inverted model");
        field(h, "FORMAT", "QVAL_LO", "A", "Float",
              "Lowest Phred upper-tail score across detected solutions");
        field(h, "FORMAT", "QVAL_HI", "A", "Float",
              "Highest Phred upper-tail score across detected solutions");
    } else {
        field(h, "FORMAT", "QVAL", "A", "Float", "Phred BH-adjusted inclusive upper tail");
        field(h, "FORMAT", "QVAL_INV", "A", "Float",
              "Phred BH score for reference in an inverted model");
        field(h, "FORMAT", "QVAL_LO", "A", "Float",
              "Lowest Phred BH score across detected solutions");
        field(h, "FORMAT", "QVAL_HI", "A", "Float",
              "Highest Phred BH score across detected solutions");
    }
}

void pg_model_header(bcf_hdr_t* hdr, const Options& o, bool for_annotate) {
    const char* mname = o.model == CallingModel::PgLodo ? "pg-lodo" : "pg-lodo-m2";
    const char* bunit = o.bg_unit == BgUnit::Donor ? "donor" : "library";
    std::ostringstream pg_args;
    pg_args.precision(15);
    pg_args << "##needlestackPGModel=<ID=needlestack,model=\"" << mname << "\",minPGQ=\""
            << o.min_pgq << "\",bgUnit=\"" << bunit << "\",maxBgAF=\"" << o.max_bg_af
            << "\",minBgDonors=\"" << o.min_bg_donors << "\"";
    if (for_annotate)
        pg_args << ",allSites=\"" << o.all_sites << "\"";
    else
        pg_args << ",ampliconSingleEnd=\"" << o.amplicon_single_end << "\"";
    pg_args << ",frozenBgModel=\"" << !o.bg_model.empty() << "\">";
    line(hdr, pg_args.str());
    if (o.bg_unit == BgUnit::Library)
        line(hdr, "##needlestackWarning=LIBRARY_BG_UNIT_NO_INTER_DONOR_CALIBRATION");
    field(hdr, "INFO", "MODEL", "A", "String",
          "Statistical calling model per alternate allele: COMPAT, PG_LODO or PG_LODO_M2");
    field(hdr, "INFO", "PG_CTX", "A", "String",
          "Cohort reference directed SNV context key and prior hierarchy tier per alternate allele "
          "(EXTERNAL fold; per-sample scoring uses donor-excluded LODO fits)");
    field(hdr, "INFO", "PG_PRIOR", "A", "String",
          "Cohort reference Gamma prior shape|rate (a|b) per alternate allele from EXTERNAL fold "
          "(per-sample scoring uses donor-excluded LODO priors)");
    field(hdr, "FORMAT", "PGQ", "A", "Float",
          "Unadjusted Phred Poisson-Gamma LODO upper-tail predictive score");
    field(hdr, "FORMAT", "S_MULT", "A", "Float",
          "Cross-fitted sample error multiplier per alternate allele");
    field(hdr, "FORMAT", "BG_DON", "A", "Integer",
          "Distinct usable LODO background units per alternate allele");
    field(hdr, "FORMAT", "BG_DP", "A", "Integer",
          "Total usable LODO background depth per alternate allele");
    field(hdr, "FORMAT", "BG_AO", "A", "Integer",
          "Total usable LODO background alternate count per alternate allele");
    field(hdr, "FORMAT", "BG_STAT", "A", "String",
          "LODO background status flags per alternate allele separated by /");
}

Header call_header(const Options& o, const vector<std::pair<string, int64_t>>& contigs,
                   const vector<string>& names) {
    Header h(bcf_hdr_init("w"), bcf_hdr_destroy);
    if (!h) throw std::bad_alloc();
    auto hdr = h.get();
    check(bcf_hdr_set_version(hdr, "VCFv4.3"), "cannot set VCF version");
    for (const auto& [name, len] : contigs)
        line(hdr, "##contig=<ID=" + name + ",length=" + std::to_string(len) + ">");
    model_header(hdr, o);
    const char* overlap = o.overlap == Overlap::Htslib              ? "htslib"
                          : o.overlap == Overlap::DiscardDiscordant ? "discard-discordant"
                                                                    : "independent";
    std::ostringstream args;
    args.precision(15);
    args << "##needlestackCall=<ID=needlestack,minQVAL=\"" << o.threshold << "\",minMAPQ=\"" << o.mapq
         << "\",minBQ=\"" << o.baseq << "\",maxDepth=\"" << o.max_depth << "\",BAQ=\"" << o.baq
         << "\",redoBAQ=\"" << o.redo_baq << "\",dedupOverlap=\""
         << (o.overlap != Overlap::Independent) << "\",overlapMode=\"" << overlap << "\",indels=\""
         << o.indels << "\",allSNVs=\"" << o.all << "\",bias=\"" << o.bias << "\",snvLimit=\""
         << o.snv_bias << "\",indelLimit=\"" << o.indel_bias << "\",powerAF=\"" << o.power_af
         << "\",normalSigma=\"" << o.normal_sigma << "\",paired=\"" << !o.pairs.empty()
         << "\",legacyGT=\"" << o.legacy_gt << "\">";
    line(hdr, args.str());
    if (o.model != CallingModel::Compat) pg_model_header(hdr, o, false);
    field(hdr, "INFO", "TYPE", "1", "String", "Allele type: snv, ins or del");
    field(hdr, "INFO", "CONT", "1", "String", "Three flanking bases on each side of the event");
    field(hdr, "INFO", "NS", "1", "Integer", "Samples with positive FORMAT/DP");
    field(hdr, "INFO", "NS_CALL_FRAC", "A", "Float",
          "Positive calls divided by NS after all filters (tested ALT, or REF for INV_REF)");
    if (o.model != CallingModel::Compat) {
        line(hdr, "##needlestackQUAL=Unadjusted Phred Poisson-Gamma LODO predictive upper-tail "
                  "score (PGQ) for PG-scored SNVs (or QVAL for compat-scored indels). PASS uses "
                  "the highest accepted score across called samples; filtered sites report the "
                  "highest observed score or . when usable background or fit is absent. PGQ is a "
                  "background-null tail score, not a posterior false-positive probability.");
    } else {
        line(hdr,
             string("##needlestackQUAL=") +
                 (o.p_adjust == PAdjust::None ? "Phred upper-tail score" : "Phred BH score") +
                 " for ALT (REF at INV_REF). PASS uses the highest accepted score after taking "
                 "each sample's minimum across fits. Filtered sites report the highest primary "
                 "score or . without a fit. This score does not estimate the probability of ALT "
                 "absence.");
    }
    for (auto id : {"SRF", "SRR", "SAF", "SAR"})
        field(hdr, "INFO", id, "1", "Integer",
              string("Total ") + (id[1] == 'R' ? "reference" : "alternate") + " observations on the " +
                  (id[2] == 'F' ? "forward" : "reverse") + " strand");
    for (auto key : {"INFO", "FORMAT"}) {
        field(hdr, key, "DP", "1", "Integer", "Usable base depth or informative indel junction depth");
        field(hdr, key, "RO", "1", "Integer", "Reference bases or uninterrupted indel junctions");
        field(hdr, key, "AO", "A", "Integer", "Alternate observation count");
        field(hdr, key, "SOR", "1", "Float", "Symmetric odds ratio (-1 undefined, 99 infinite)");
        field(hdr, key, "RVSB", "1", "Float", "Relative variant strand bias (-1 undefined)");
        field(hdr, key, "FS", "1", "Float", "Phred two-sided Fisher strand bias");
    }
    field(hdr, "FORMAT", "GT", "1", "String", "Genotype");
    line(hdr, "##FILTER=<ID=LowQVAL,Description=\"No sample reaches the QVAL threshold\">");
    line(hdr, "##FILTER=<ID=StrandBias,Description=\"Significant evidence fails the strand limit\">");
    line(hdr, "##FILTER=<ID=LowPower,Description=\"Insufficient power for a negative genotype\">");
    line(hdr, "##FILTER=<ID=NoDepth,Description=\"No usable observations\">");
    line(hdr, "##FILTER=<ID=NoFit,Description=\"No reliable error model\">");
    line(hdr, "##FILTER=<ID=ModelConflict,Description=\"Fits disagree at the QVAL threshold\">");
    if (o.model != CallingModel::Compat) {
        line(hdr, "##FILTER=<ID=LowPGQ,Description=\"No sample reaches the PGQ threshold\">");
        line(hdr, "##FILTER=<ID=InsufficientBg,Description=\"Insufficient usable LODO background "
                  "units or depth\">");
    }
    field(hdr, "FORMAT", "FT", "1", "String",
          o.model != CallingModel::Compat
              ? "Sample filter: PASS, StrandBias, ModelConflict, LowPower, NoDepth, NoFit or "
                "InsufficientBg"
              : "Sample filter: PASS, StrandBias, ModelConflict, LowPower, NoDepth or NoFit");
    field(hdr, "FORMAT", "AF", "A", "Float", "Alternate observations divided by depth");
    field(hdr, "FORMAT", "SB", "4", "Integer", "Strand counts SRF,SRR,SAF,SAR");
    field(hdr, "FORMAT", "QVAL_minAF", "1", "Float",
          o.model != CallingModel::Compat
              ? "Phred detection-power score at the discrete first percentile of the alternative"
              : (o.p_adjust == PAdjust::None
                     ? "Lowest Phred power score across fits at the first percentile of the "
                       "alternative"
                     : "Lowest Holm-adjusted Phred power score across fits at the first percentile "
                       "of the alternative"));
    field(hdr, "FORMAT", "STATUS", "1", "String", "Tumor-normal classification");
    for (const auto& name : names)
        check(bcf_hdr_add_sample(hdr, name.c_str()), "cannot add sample " + name);
    check(bcf_hdr_add_sample(hdr, nullptr), "cannot finish sample header");
    check(bcf_hdr_sync(hdr), "cannot finalize VCF header");
    return h;
}

Pairs read_pairs(const string& file, const vector<string>& names) {
    Pairs pairs;
    if (file.empty()) return pairs;
    std::ifstream in(file);
    if (!in) throw runtime_error("cannot open pairs file: " + file);
    bool header = true, swap = false;
    enum class Role { Unused, Tumor, Normal, Alone };
    vector<Role> roles(names.size());
    auto index = [&](const string& name) {
        if (name == "NA" || name == ".") return -1;
        auto found = std::find(names.begin(), names.end(), name);
        if (found == names.end()) throw runtime_error("unknown sample in pairs file: " + name);
        return int(found - names.begin());
    };
    string row;
    while (std::getline(in, row)) {
        std::istringstream fields(row);
        string a, b, extra;
        if (!(fields >> a) || a[0] == '#') continue;
        if (!(fields >> b) || fields >> extra) throw runtime_error("expected two columns in " + file);
        if (header) {
            for (auto* token : {&a, &b})
                for (char& c : *token) c = std::toupper((unsigned char)c);
            swap = a == "NORMAL";
            if (swap) std::swap(a, b);
            if ((a != "TUMOR" && a != "TUMOUR") || b != "NORMAL")
                throw runtime_error("expected TUMOR NORMAL header");
            header = false;
            continue;
        }
        if (swap) std::swap(a, b);
        Pair p{index(a), index(b)};
        if (p.tumor < 0 && p.normal < 0) throw runtime_error("empty pair in " + file);
        if (p.tumor >= 0) {
            if (roles[p.tumor] != Role::Unused)
                throw runtime_error("repeated or conflicting tumor: " + a);
            roles[p.tumor] = Role::Tumor;
        }
        if (p.normal >= 0) {
            auto& role = roles[p.normal];
            if (role != Role::Unused && (role != Role::Normal || p.tumor < 0))
                throw runtime_error("repeated or conflicting normal: " + b);
            role = p.tumor < 0 ? Role::Alone : Role::Normal;
        }
        pairs.push_back(p);
    }
    if (pairs.empty() || !in.eof()) throw runtime_error("invalid pairs file: " + file);
    return pairs;
}

const char* fit_status(const Fit& fit) {
    switch (fit.status) {
    case FitStatus::Interior:
        return "INTERIOR";
    case FitStatus::Lower:
        return "SIG_MIN";
    case FitStatus::Upper:
        return "SIG_MAX";
    case FitStatus::Skipped:
        return "SKIPPED";
    case FitStatus::Unresolved:
        return "UNRESOLVED";
    case FitStatus::NoBackground:
        return "NO_BACKGROUND";
    case FitStatus::Compat:
        return "COMPAT";
    case FitStatus::Legacy:
        return "LEGACY";
    }
    throw std::logic_error("unknown fit status");
}

string other_fits(const Fit& fit) {
    if (fit.alternatives.empty()) return ".";
    std::ostringstream values;
    values.precision(15);
    for (size_t i = 0; i < fit.alternatives.size(); ++i) {
        if (i) values << '/';
        values << fit.alternatives[i].error << '|' << fit.alternatives[i].sigma;
    }
    return values.str();
}

string warning(const Fit& fit) {
    string w;
    auto add = [&](const char* flag) {
        if (!w.empty()) w += '/';
        w += flag;
    };
    if (fit.extra) add("EXTRA_ROBUST_GL");
    if (fit.inverted) add("INV_REF");
    if (fit.limited) add("ITER_LIMIT");
    if (fit.slope_warning()) add("SLOPE_RESIDUAL");
    if (fit.dispersion_warning()) add("DISPERSION_RESIDUAL");
    if (fit.zero_background) add("ZERO_BACKGROUND");
    if (fit.single_support) add("SINGLE_SUPPORT");
    if (fit.flat) add("FLAT_PROFILE");
    if (!fit.alternatives.empty()) add("MULTIPLE_FITS");
    if (!fit) add("NO_FIT");
    return w.empty() ? "." : w;
}

Record variant(const Options& o, const Pairs& pairs, const bcf_hdr_t* h, const Allele& a,
               const vector<Evidence>& counts, Stats& stats,
               const vector<string>* sample_donors) {
    Record empty(nullptr, bcf_destroy);
    const bool all = a.snv() && o.all;
    const size_t n = counts.size();
    vector<Observation> obs;
    obs.reserve(n);
    for (auto c : counts) obs.push_back({c.depth, c.alt.total(), c.ref.total()});
    auto m = fit(obs, o);
    stats.observe(m);
    if (!m && !all && !m.failed()) return empty;
    double best = m ? *std::max_element(m.q.begin(), m.q.end()) : 0;
    if (!all && m && m.alternatives.empty() && best < o.threshold) return empty;

    int64_t total = 0;
    for (auto c : counts) total += c.depth;
    if (total > INT_MAX / 2) throw runtime_error("cohort depth exceeds strand table range");
    auto strand_bias = [&](Strand ref, Strand alt) {
        return m.inverted ? Bias(alt, ref) : Bias(ref, alt);
    };
    Strand ref, alt;
    vector<Sample> samples;
    samples.reserve(n);
    int covered = 0, called = 0;
    bool conflicts = false, strand_rejected = false;
    double best_call = 0;
    for (size_t i = 0; i < n; ++i) {
        auto c = counts[i];
        ref.merge(c.ref);
        alt.merge(c.alt);
        auto bias = strand_bias(c.ref, c.alt);
        double score = m ? m.q[i] : 0;
        auto [lo, hi] = m ? m.range(i) : std::pair{0., 0.};
        bool pass = m && c.depth && lo >= o.threshold;
        bool call = pass && bias.get(o.bias) <= (a.snv() ? o.snv_bias : o.indel_bias);
        State state = State::Negative;
        if (!c.depth)
            state = State::NoDepth;
        else if (!m)
            state = State::NoFit;
        else if (pass) {
            state = call ? State::Positive : State::StrandBias;
            if (!call) strand_rejected = true;
        } else if (hi >= o.threshold) {
            state = State::ModelConflict;
            conflicts = true;
        }
        samples.push_back({bias, score, 0, ".", state});
        covered += c.depth > 0;
        if (call) {
            ++called;
            best_call = std::max(best_call, lo);
        }
    }
    if (!called && !all && !conflicts && !m.failed()) return empty;
    classify(o, pairs, m, counts, h, samples, sample_donors);

    auto rec = record();
    auto r = rec.get();
    r->rid = a.rid;
    r->pos = a.pos;
    r->qual = m ? float(called ? best_call : best) : missing();
    const char* alleles[] = {a.ref.c_str(), a.alt.c_str()};
    check(bcf_update_alleles(h, r, alleles, 2), "invalid alleles");
    auto add_filter = [&](const char* id) {
        check(bcf_add_filter(h, r, bcf_hdr_id2int(h, BCF_DT_ID, id)), "cannot set FILTER");
    };
    if (called)
        add_filter("PASS");
    else if (!m)
        add_filter("NoFit");
    else if (!conflicts && !strand_rejected)
        add_filter("LowQVAL");
    else {
        if (conflicts) add_filter("ModelConflict");
        if (strand_rejected) add_filter("StrandBias");
    }
    auto info = [&](const char* key, const string& value) {
        check(bcf_update_info_string(h, r, key, value.c_str()), key);
    };
    auto integer = [&](const char* key, int32_t value) {
        check(bcf_update_info_int32(h, r, key, &value, 1), key);
    };
    auto number = [&](const char* key, float value) {
        check(bcf_update_info_float(h, r, key, &value, 1), key);
    };
    info("TYPE", a.snv() ? "snv" : (a.ref.size() > 1 ? "del" : "ins"));
    integer("NS", covered);
    number("NS_CALL_FRAC", covered && m ? float(called) / covered : missing());
    integer("DP", total);
    integer("RO", ref.total());
    integer("AO", alt.total());
    integer("SRF", ref.plus);
    integer("SRR", ref.minus);
    integer("SAF", alt.plus);
    integer("SAR", alt.minus);
    auto bias = strand_bias(ref, alt);
    number("SOR", bias.sor);
    number("RVSB", bias.rvsb);
    number("FS", bias.fs);
    // Promoting HTSlib's missing float to double can change its reserved NaN bits.
    if (o.model != CallingModel::Compat) info("MODEL", "COMPAT");
    number("ERR", m ? float(m.error) : missing());
    number("SIG", m ? float(m.sigma) : missing());
    info("FIT", fit_status(m));
    if (m.status == FitStatus::Compat) {
        number("SLOPE_RES", m.slope_residual);
        number("DISP_RES", m.dispersion_residual);
    }
    if (!m.alternatives.empty()) info("OTHER_FITS", other_fits(m));
    info("CONT", a.context);
    string warn = warning(m);
    if (warn != ".") info("WARN", warn);

    vector<int32_t> gt(2 * n), dp(n), ro(n), ao(n), sb(4 * n);
    vector<float> q(n), af(n), sor(n), rvsb(n), fs(n), power(n);
    vector<const char*> status(n), filters(n);
    for (size_t i = 0; i < n; ++i) {
        auto& s = samples[i];
        auto c = counts[i];
        dp[i] = c.depth;
        ro[i] = c.ref.total();
        ao[i] = c.alt.total();
        af[i] = dp[i] ? float(ao[i]) / dp[i] : missing();
        q[i] = m ? float(s.score) : missing();
        power[i] = m ? float(s.power) : missing();
        status[i] = s.status.c_str();
        filters[i] = filter(s.state);
        sb[4 * i] = c.ref.plus;
        sb[4 * i + 1] = c.ref.minus;
        sb[4 * i + 2] = c.alt.plus;
        sb[4 * i + 3] = c.alt.minus;
        sor[i] = s.bias.sor;
        rvsb[i] = s.bias.rvsb;
        fs[i] = s.bias.fs;
        int copies = m.inverted ? 2 : 0;
        if (s.state == State::Positive) {
            if (o.legacy_gt) {
                copies = (m.inverted ? ro[i] : ao[i]) < .75 * dp[i] ? 1 : 2 - copies;
            } else {
                const int k = m.inverted ? ro[i] : ao[i];
                const double err = std::clamp(m.error, 1e-3, 0.05);
                const double llr =
                    k * std::log(2.0 * (1.0 - err)) + (dp[i] - k) * std::log(2.0 * err);
                copies = llr >= 0 ? (2 - copies) : 1;
            }
        }
        if (s.state != State::Positive && s.state != State::Negative) {
            gt[2 * i] = gt[2 * i + 1] = bcf_gt_missing;
        } else {
            gt[2 * i] = bcf_gt_unphased(copies == 2);
            gt[2 * i + 1] = bcf_gt_unphased(copies > 0);
        }
    }
    auto ints = [&](const char* key, const vector<int32_t>& v) {
        check(bcf_update_format_int32(h, r, key, v.data(), v.size()), key);
    };
    auto floats = [&](const char* key, const vector<float>& v) {
        check(bcf_update_format_float(h, r, key, v.data(), v.size()), key);
    };
    check(bcf_update_genotypes(h, r, gt.data(), gt.size()), "GT");
    floats(m.inverted ? "QVAL_INV" : "QVAL", q);
    if (!m.alternatives.empty()) {
        vector<float> lo(n), hi(n);
        for (size_t i = 0; i < n; ++i) {
            auto range = m.range(i);
            lo[i] = range.first;
            hi[i] = range.second;
        }
        floats("QVAL_LO", lo);
        floats("QVAL_HI", hi);
    }
    ints("DP", dp);
    ints("RO", ro);
    ints("AO", ao);
    floats("AF", af);
    ints("SB", sb);
    floats("SOR", sor);
    floats("RVSB", rvsb);
    floats("FS", fs);
    floats("QVAL_minAF", power);
    check(bcf_update_format_string(h, r, "FT", filters.data(), n), "FT");
    check(bcf_update_format_string(h, r, "STATUS", status.data(), n), "STATUS");
    return rec;
}

Record pg_variant(const Options& o, const Pairs& pairs, const vector<string>& sample_donors,
                  const bcf_hdr_t* h, const Allele& a, const vector<Evidence>& counts,
                  const vector<pg::AlleleSampleScore>& pg_scores, const string& ctx_label,
                  const string& prior_label, Stats& stats) {
    Record empty(nullptr, bcf_destroy);
    const bool all = a.snv() && o.all;
    const size_t n = counts.size();
    ++stats.fitted;

    int64_t total = 0;
    for (auto c : counts) total += c.depth;
    if (total > INT_MAX / 2) throw runtime_error("cohort depth exceeds strand table range");

    Strand ref, alt;
    vector<Sample> samples;
    samples.reserve(n);
    int covered = 0, called = 0;
    bool strand_rejected = false, any_insuff = false, any_cand_insuff = false;
    bool has_finite_pgq = false;
    double best_pgq = 0.0, best_call = 0.0;

    for (size_t i = 0; i < n; ++i) {
        auto c = counts[i];
        const auto& sc = pg_scores[i];
        ref.merge(c.ref);
        alt.merge(c.alt);
        Bias bias(c.ref, c.alt);
        int ao_i = c.alt.total();
        bool cand_i = ao_i > 0 && c.depth >= o.min_dp && ao_i >= o.min_ao &&
                      (double(ao_i) / double(c.depth) >= o.min_af);

        if (sc.insufficient_bg) any_insuff = true;
        if (cand_i && sc.insufficient_bg) any_cand_insuff = true;
        if (std::isfinite(sc.pgq)) {
            has_finite_pgq = true;
            best_pgq = std::max(best_pgq, sc.pgq);
        }

        State state = State::Negative;
        if (!c.depth) {
            state = State::NoDepth;
        } else if (sc.insufficient_bg) {
            state = State::InsufficientBg;
        } else if (c.depth < o.min_dp) {
            state = State::LowPower;
        } else if (cand_i && std::isfinite(sc.pgq) && sc.pgq >= o.min_pgq) {
            bool sb_ok = o.amplicon_single_end || (bias.get(o.bias) <= o.snv_bias);
            state = sb_ok ? State::Positive : State::StrandBias;
            if (!sb_ok) strand_rejected = true;
        }

        double s_val = std::isfinite(sc.pgq) ? sc.pgq : 0.0;
        samples.push_back({bias, s_val, 0.0, ".", state});
        covered += c.depth > 0;
        if (state == State::Positive) {
            ++called;
            best_call = std::max(best_call, s_val);
        }
    }
    if (any_insuff) ++stats.insufficient_bg;
    if (!called && !all && !strand_rejected && !any_cand_insuff) return empty;

    pg_classify(o, pairs, sample_donors, counts, pg_scores, h, samples);

    auto rec = record();
    auto r = rec.get();
    r->rid = a.rid;
    r->pos = a.pos;
    r->qual = called ? float(best_call) : (has_finite_pgq ? float(best_pgq) : missing());
    const char* alleles[] = {a.ref.c_str(), a.alt.c_str()};
    check(bcf_update_alleles(h, r, alleles, 2), "invalid alleles");
    auto add_filter = [&](const char* id) {
        check(bcf_add_filter(h, r, bcf_hdr_id2int(h, BCF_DT_ID, id)), "cannot set FILTER");
    };
    if (called) {
        add_filter("PASS");
    } else if (strand_rejected) {
        add_filter("StrandBias");
        if (any_cand_insuff) add_filter("InsufficientBg");
    } else if (any_cand_insuff || (covered > 0 && !has_finite_pgq)) {
        add_filter("InsufficientBg");
    } else {
        add_filter("LowPGQ");
    }

    auto info = [&](const char* key, const string& value) {
        check(bcf_update_info_string(h, r, key, value.c_str()), key);
    };
    auto integer = [&](const char* key, int32_t value) {
        check(bcf_update_info_int32(h, r, key, &value, 1), key);
    };
    auto number = [&](const char* key, float value) {
        check(bcf_update_info_float(h, r, key, &value, 1), key);
    };
    info("TYPE", "snv");
    info("MODEL", o.model == CallingModel::PgLodo ? "PG_LODO" : "PG_LODO_M2");
    info("PG_CTX", ctx_label);
    if (!prior_label.empty()) info("PG_PRIOR", prior_label);
    integer("NS", covered);
    number("NS_CALL_FRAC", covered ? float(called) / float(covered) : missing());
    integer("DP", int32_t(total));
    integer("RO", ref.total());
    integer("AO", alt.total());
    integer("SRF", ref.plus);
    integer("SRR", ref.minus);
    integer("SAF", alt.plus);
    integer("SAR", alt.minus);
    Bias cohort_bias(ref, alt);
    number("SOR", float(cohort_bias.sor));
    number("RVSB", float(cohort_bias.rvsb));
    number("FS", float(cohort_bias.fs));
    info("CONT", a.context);

    vector<int32_t> gt(2 * n), dp(n), ro(n), ao(n), sb(4 * n), bg_don(n), bg_dp(n), bg_ao(n);
    vector<float> pgq(n), s_mult(n), af(n), sor(n), rvsb(n), fs(n), power(n);
    vector<string> bg_stat_buf(n);
    vector<const char*> bg_stat_ptrs(n), status(n), filters(n);

    for (size_t i = 0; i < n; ++i) {
        const auto& s = samples[i];
        const auto& sc = pg_scores[i];
        auto c = counts[i];
        dp[i] = c.depth;
        ro[i] = c.ref.total();
        ao[i] = c.alt.total();
        af[i] = dp[i] ? float(ao[i]) / float(dp[i]) : missing();
        pgq[i] = std::isfinite(sc.pgq) ? float(sc.pgq) : missing();
        s_mult[i] = dp[i] > 0 ? float(sc.s_mult) : missing();
        power[i] = float(s.power);
        bg_don[i] = sc.bg_don;
        bg_dp[i] = sc.bg_dp;
        bg_ao[i] = sc.bg_ao;
        bg_stat_buf[i] = sc.bg_stat_str();
        bg_stat_ptrs[i] = bg_stat_buf[i].c_str();
        status[i] = s.status.c_str();
        filters[i] = filter(s.state);
        sb[4 * i] = c.ref.plus;
        sb[4 * i + 1] = c.ref.minus;
        sb[4 * i + 2] = c.alt.plus;
        sb[4 * i + 3] = c.alt.minus;
        sor[i] = float(s.bias.sor);
        rvsb[i] = float(s.bias.rvsb);
        fs[i] = float(s.bias.fs);

        int copies = 0;
        if (s.state == State::Positive) {
            if (o.legacy_gt) {
                copies = ao[i] < .75 * dp[i] ? 1 : 2;
            } else {
                double bg_rate =
                    sc.post_beta > 0.0
                        ? (sc.post_alpha / sc.post_beta)
                        : (sc.bg_dp > 0 ? double(sc.bg_ao) / double(sc.bg_dp) : 1e-3);
                const double err = std::clamp(bg_rate, 1e-3, 0.05);
                const double llr =
                    ao[i] * std::log(2.0 * (1.0 - err)) + (dp[i] - ao[i]) * std::log(2.0 * err);
                copies = llr >= 0.0 ? 2 : 1;
            }
        }
        if (s.state != State::Positive && s.state != State::Negative) {
            gt[2 * i] = gt[2 * i + 1] = bcf_gt_missing;
        } else {
            gt[2 * i] = bcf_gt_unphased(copies == 2);
            gt[2 * i + 1] = bcf_gt_unphased(copies > 0);
        }
    }

    auto ints = [&](const char* key, const vector<int32_t>& v) {
        check(bcf_update_format_int32(h, r, key, v.data(), int(v.size())), key);
    };
    auto floats = [&](const char* key, const vector<float>& v) {
        check(bcf_update_format_float(h, r, key, v.data(), int(v.size())), key);
    };
    check(bcf_update_genotypes(h, r, gt.data(), int(gt.size())), "GT");
    floats("PGQ", pgq);
    floats("S_MULT", s_mult);
    ints("BG_DON", bg_don);
    ints("BG_DP", bg_dp);
    ints("BG_AO", bg_ao);
    check(bcf_update_format_string(h, r, "BG_STAT", bg_stat_ptrs.data(), int(n)), "BG_STAT");
    ints("DP", dp);
    ints("RO", ro);
    ints("AO", ao);
    floats("AF", af);
    ints("SB", sb);
    floats("SOR", sor);
    floats("RVSB", rvsb);
    floats("FS", fs);
    floats("QVAL_minAF", power);
    check(bcf_update_format_string(h, r, "FT", filters.data(), int(n)), "FT");
    check(bcf_update_format_string(h, r, "STATUS", status.data(), int(n)), "STATUS");
    return rec;
}
} // namespace ns
