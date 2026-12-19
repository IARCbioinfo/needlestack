// SPDX-License-Identifier: GPL-3.0-or-later
#include "cli.hpp"
#include <charconv>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <getopt.h>
#include <htslib/hts.h>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string_view>
#include <sys/stat.h>

namespace ns {
namespace {
constexpr auto help = R"(Needlestack )" NS_VERSION R"( | multi-sample variant calling

Usage:
  needlestack call -f REF.fa [-b LIST] [options] [SAMPLE.bam ...]
  needlestack annotate [options] INPUT.vcf.gz
  needlestack --version

Calling (one coordinate-sorted, indexed BAM or CRAM per sample):
  -f, --reference FILE   Indexed FASTA (.fai, also .gzi if compressed)
  -b, --bam-list FILE    One path per line, '-' reads the list from stdin
  -r, --region REGION    Contig or contig:start-end (1-based, inclusive)
  -L, --bed FILE         BED intervals (0-based, half-open, unioned)
      --shard I/N        Process part I of N ordered, disjoint target slices
      --use-file-name    Use file stems instead of read group SM tags
  -q, --min-mapq INT     Minimum mapping quality [0]
  -Q, --min-baseq INT    Minimum base quality after BAQ and overlap handling [13]
  -d, --max-depth INT    Per-sample usable depth limit [0, unlimited]
  -B, --no-baq           Disable base alignment quality adjustment
  -E, --redo-baq         Recompute BAQ ignoring stored BQ tags (incompatible with -B)
      --overlap-mode M   Overlapping mate handling: htslib [default],
                         discard-discordant or independent
  -x, --count-overlaps   Alias for --overlap-mode independent
      --no-indels        Only consider SNVs
      --all-snvs         Emit three SNV records at each covered A/C/G/T site
      --min-qval FLOAT   Minimum Phred score for a call [65]
      --sb-type METHOD   Strand bias metric, SOR, RVSB or FS [SOR]
      --sb-snv FLOAT     Maximum SNV strand bias [4 for SOR, 100 for RVSB, 1000 for FS]
      --sb-indel FLOAT   Maximum indel strand bias [10 for SOR, 100 for RVSB, 1000 for FS]
      --pairs FILE       Table with TUMOR and NORMAL headers, NA for absent
      --power-min-af F   Binomial power AF [0.01 for tumors, NB otherwise]
      --sigma-normal F   Germline power overdispersion [0.1]
      --legacy-gt        Use legacy 75% allele-fraction threshold for homozygous genotypes

Model (both commands, requires at least 10 samples above minimum depth):
      --min-dp INT       Minimum median depth [30]
      --min-ao INT       Minimum peak alternative count [3]
      --min-af FLOAT     Minimum peak allele fraction [0]
      --p-adjust METHOD  Multiple-testing adjustment: none [default] or bh
      --extra-robust     Exclude common high-AF samples from the fit [default]
      --no-extra-robust  Do not exclude high-AF samples from the fit
      --extra-af FLOAT   High-AF cutoff [0.2]
      --extra-min FLOAT  Lower excluded fraction, exclusive [0]
      --extra-max FLOAT  Upper excluded fraction, exclusive [0.5]
      --solver MODE      compat [default], profile or legacy
                         compat checks the v1 estimates and flags large residuals
                         profile requires agreement across detected fits (experimental)
                         legacy reproduces v1 fitting for comparison
      --legacy-model     Reproduce v1.1 defaults (--solver legacy, --p-adjust bh, --min-qval 50, --no-extra-robust, --extra-min 0.1, --legacy-gt, permissive strand limits)

I/O (both commands):
  -t, --threads INT      Total compute and BGZF workers [1]
      --io-threads INT   BGZF workers for I/O-bound jobs, at most -t minus one [0]
                         HTSlib stream coordinators are additional threads
  -o, --output FILE      File (respects umask), FIFO, device or '-' for stdout
                         Symlinks allowed for FIFOs and character devices
      --force            Atomically replace an existing regular output
  -O, --output-type FMT  v VCF, z BGZF VCF, b BCF, u raw BCF [infer, else v]
      --quiet            Suppress run summary
  -h, --help             Show usage
  -V, --version          Print versions

Annotation reads integer FORMAT/AD and optional integer FORMAT/DP from VCF or BCF.
Model depth is max(DP, sum(AD)), reference support is AD[0].
      --ad-depth         Use sum(AD) alone for unsplit input (annotate only)
Use '-' for stdin. All samples stay together in each fit.
)";
struct Usage : std::invalid_argument {
    using invalid_argument::invalid_argument;
};
int integer(std::string_view s, int low = 0, int high = std::numeric_limits<int>::max()) {
    int x;
    auto r = std::from_chars(s.data(), s.data() + s.size(), x);
    if (r.ec != std::errc{} || r.ptr != s.end() || x < low || x > high)
        throw Usage("expected an integer in [" + std::to_string(low) + "," + std::to_string(high) +
                    "], got '" + std::string(s) + "'");
    return x;
}
double number(const char* s, double high = 1) {
    char* end;
    double x = std::strtod(s, &end);
    if (end == s || *end || !std::isfinite(x) || x < 0 || x > high)
        throw Usage("invalid numeric argument '" + std::string(s) + "'");
    return x;
}
void read_list(Options& o, const char* file) {
    std::ifstream in;
    if (std::string_view(file) != "-") {
        o.lists.emplace_back(file);
        in.open(file);
        if (!in) throw Usage("cannot open alignment list " + std::string(file));
    }
    auto& stream = in.is_open() ? static_cast<std::istream&>(in) : std::cin;
    std::string line;
    while (std::getline(stream, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (!line.empty() && line.front() != '#') o.files.push_back(line);
    }
    if (!stream.eof()) throw Usage("error reading alignment list");
}
Options parse(int argc, char** argv, bool ann) {
    Options o;
    enum {
        DP = 256,
        AO,
        AF,
        P_ADJUST,
        EXTRA,
        NO_EXTRA,
        EAF,
        EMIN,
        EMAX,
        SOLVER,
        LEGACY,
        QUIET,
        AD_DEPTH,
        IO_THREADS,
        FORCE,
        NAMES,
        SNVS,
        ALL,
        QVAL,
        BIAS,
        SB_SNV,
        SB_INDEL,
        PAIRS,
        POWER,
        SIGMA,
        SHARD,
        LEGACY_GT,
        OVERLAP
    };
    const option flags[] = {{"help", 0, nullptr, 'h'},
                            {"version", 0, nullptr, 'V'},
                            {"threads", 1, nullptr, 't'},
                            {"io-threads", 1, nullptr, IO_THREADS},
                            {"ad-depth", 0, nullptr, AD_DEPTH},
                            {"output", 1, nullptr, 'o'},
                            {"output-type", 1, nullptr, 'O'},
                            {"quiet", 0, nullptr, QUIET},
                            {"force", 0, nullptr, FORCE},
                            {"min-dp", 1, nullptr, DP},
                            {"min-ao", 1, nullptr, AO},
                            {"min-af", 1, nullptr, AF},
                            {"p-adjust", 1, nullptr, P_ADJUST},
                            {"extra-robust", 0, nullptr, EXTRA},
                            {"no-extra-robust", 0, nullptr, NO_EXTRA},
                            {"extra-af", 1, nullptr, EAF},
                            {"extra-min", 1, nullptr, EMIN},
                            {"extra-max", 1, nullptr, EMAX},
                            {"solver", 1, nullptr, SOLVER},
                            {"legacy-model", 0, nullptr, LEGACY},
                            {"reference", 1, nullptr, 'f'},
                            {"bam-list", 1, nullptr, 'b'},
                            {"region", 1, nullptr, 'r'},
                            {"bed", 1, nullptr, 'L'},
                            {"min-mapq", 1, nullptr, 'q'},
                            {"min-baseq", 1, nullptr, 'Q'},
                            {"max-depth", 1, nullptr, 'd'},
                            {"no-baq", 0, nullptr, 'B'},
                            {"redo-baq", 0, nullptr, 'E'},
                            {"overlap-mode", 1, nullptr, OVERLAP},
                            {"count-overlaps", 0, nullptr, 'x'},
                            {"use-file-name", 0, nullptr, NAMES},
                            {"no-indels", 0, nullptr, SNVS},
                            {"all-snvs", 0, nullptr, ALL},
                            {"min-qval", 1, nullptr, QVAL},
                            {"sb-type", 1, nullptr, BIAS},
                            {"sb-snv", 1, nullptr, SB_SNV},
                            {"sb-indel", 1, nullptr, SB_INDEL},
                            {"pairs", 1, nullptr, PAIRS},
                            {"power-min-af", 1, nullptr, POWER},
                            {"sigma-normal", 1, nullptr, SIGMA},
                            {"shard", 1, nullptr, SHARD},
                            {"legacy-gt", 0, nullptr, LEGACY_GT},
                            {nullptr, 0, nullptr, 0}};
    int c;
    bool solver_set = false, legacy_model = false, padj_set = false, qval_set = false,
         extra_set = false, emin_set = false, overlap_set = false;
    opterr = 0;
    while ((c = getopt_long(argc, argv, "hVt:o:O:f:b:r:L:q:Q:d:BEx", flags, nullptr)) != -1) {
        if (ann && (c >= NAMES || (c < 256 && std::string_view("fbrLqQdBEx").find(char(c)) !=
                                                  std::string_view::npos)))
            throw Usage("calling option used with annotate");
        switch (c) {
        case 'h':
            std::cout << help;
            std::exit(0);
        case 'V':
            std::cout << "needlestack " NS_VERSION " (HTSlib " << hts_version() << ")\n";
            std::exit(0);
        case 't':
            o.threads = integer(optarg, 1, 1024);
            break;
        case 'o':
            o.output = optarg;
            break;
        case 'O':
            if (std::string_view(optarg).size() != 1 ||
                std::string_view("vzbu").find(*optarg) == std::string_view::npos)
                throw Usage("-O must be v, z, b or u");
            o.format = *optarg;
            break;
        case 'f':
            if (!*optarg) throw Usage("empty reference path");
            o.reference = optarg;
            break;
        case 'b':
            read_list(o, optarg);
            break;
        case 'r':
            if (!*optarg || !o.region.empty()) throw Usage("expected one nonempty region");
            o.region = optarg;
            break;
        case 'L':
            if (!*optarg || !o.bed.empty()) throw Usage("specify one BED file");
            o.bed = optarg;
            break;
        case 'q':
            o.mapq = integer(optarg, 0, 255);
            break;
        case 'Q':
            o.baseq = integer(optarg, 0, 255);
            break;
        case 'd':
            o.max_depth = integer(optarg);
            break;
        case 'B':
            o.baq = false;
            break;
        case 'E':
            o.redo_baq = true;
            break;
        case 'x':
        case OVERLAP: {
            Overlap mode = Overlap::Independent;
            if (c == OVERLAP) {
                std::string_view m = optarg;
                if (m == "htslib")
                    mode = Overlap::Htslib;
                else if (m == "discard-discordant")
                    mode = Overlap::DiscardDiscordant;
                else if (m == "independent")
                    mode = Overlap::Independent;
                else
                    throw Usage("--overlap-mode must be htslib, discard-discordant or independent");
            }
            if (overlap_set && o.overlap != mode)
                throw Usage("conflicting overlap options");
            o.overlap = mode;
            overlap_set = true;
            break;
        }
        case NAMES:
            o.filenames = true;
            break;
        case SNVS:
            o.indels = false;
            break;
        case ALL:
            o.all = true;
            break;
        case DP:
            o.min_dp = integer(optarg);
            break;
        case AO:
            o.min_ao = integer(optarg);
            break;
        case AF:
            o.min_af = number(optarg);
            break;
        case P_ADJUST: {
            std::string_view m = optarg;
            if (m == "none")
                o.p_adjust = PAdjust::None;
            else if (m == "bh")
                o.p_adjust = PAdjust::BH;
            else
                throw Usage("--p-adjust must be none or bh");
            padj_set = true;
            break;
        }
        case EXTRA:
            o.extra = true;
            extra_set = true;
            break;
        case NO_EXTRA:
            o.extra = false;
            extra_set = true;
            break;
        case EAF:
            o.extra_af = number(optarg);
            break;
        case EMIN:
            o.extra_min = number(optarg);
            emin_set = true;
            break;
        case EMAX:
            o.extra_max = number(optarg);
            break;
        case SOLVER:
        case LEGACY: {
            if (solver_set) throw Usage("specify the solver only once");
            solver_set = true;
            if (c == LEGACY) legacy_model = true;
            std::string_view mode = c == LEGACY ? "legacy" : optarg;
            if (mode == "compat")
                o.solver = Solver::Compat;
            else if (mode == "profile")
                o.solver = Solver::Profile;
            else if (mode == "legacy")
                o.solver = Solver::Legacy;
            else
                throw Usage("--solver must be compat, profile or legacy");
            break;
        }
        case AD_DEPTH:
            if (!ann) throw Usage("--ad-depth requires annotate");
            o.ad_depth = true;
            break;
        case IO_THREADS:
            o.io_threads = integer(optarg, 0, 1024);
            break;
        case FORCE:
            o.force = true;
            break;
        case QUIET:
            o.quiet = true;
            break;
        case QVAL:
            o.threshold = number(optarg, 1000);
            qval_set = true;
            break;
        case BIAS:
            o.bias = optarg;
            break;
        case SB_SNV:
            o.snv_bias = number(optarg, 1000);
            break;
        case SB_INDEL:
            o.indel_bias = number(optarg, 1000);
            break;
        case PAIRS:
            if (!*optarg) throw Usage("empty pairs path");
            o.pairs = optarg;
            break;
        case POWER:
            o.power_af = number(optarg);
            break;
        case SIGMA:
            o.normal_sigma = number(optarg, 1e6);
            break;
        case SHARD: {
            std::string_view s = optarg;
            size_t slash = s.find('/');
            if (slash == s.npos) throw Usage("--shard requires I/N");
            o.shards = integer(s.substr(slash + 1), 1);
            o.shard = integer(s.substr(0, slash), 1, o.shards);
            break;
        }
        case LEGACY_GT:
            o.legacy_gt = true;
            break;
        default:
            throw Usage("unknown or incomplete option " + std::string(argv[optind - 1]));
        }
    }
    for (int i = optind; i < argc; ++i) o.files.emplace_back(argv[i]);
    if (legacy_model) {
        if (!padj_set) o.p_adjust = PAdjust::BH;
        if (!qval_set) o.threshold = 50;
        if (!extra_set) o.extra = false;
        if (!emin_set) o.extra_min = 0.1;
        o.legacy_gt = true;
    }
    if (o.extra_min >= o.extra_max) throw Usage("extra-min must be below extra-max");
    if (ann) {
        if (o.files.size() != 1) throw Usage("annotate requires one input VCF/BCF");
        return o;
    }
    if (!o.baq && o.redo_baq) throw Usage("choose --redo-baq or --no-baq");
    if (o.reference.empty() || o.files.empty())
        throw Usage("call requires -f REF and alignment inputs");
    if (!o.region.empty() && !o.bed.empty()) throw Usage("choose --region or --bed");
    if (o.bias != "SOR" && o.bias != "RVSB" && o.bias != "FS")
        throw Usage("invalid strand bias method");
    if (o.power_af == 0 || o.normal_sigma == 0)
        throw Usage("power AF and normal sigma must be positive");
    double default_sb = o.bias == "FS" ? 1000 : ((o.bias == "SOR" && !legacy_model) ? 4 : 100);
    double default_sb_indel = o.bias == "FS" ? 1000 : ((o.bias == "SOR" && !legacy_model) ? 10 : 100);
    if (o.snv_bias < 0) o.snv_bias = default_sb;
    if (o.indel_bias < 0) o.indel_bias = default_sb_indel;
    return o;
}
} // namespace
void check_samples(int n, bool quiet) {
    if (n < 10) throw Usage("need at least 10 samples for the regression");
    if (n < 20 && !quiet)
        std::cerr << "needlestack: warning: fewer than 20 samples for error estimation\n";
}
} // namespace ns

int main(int argc, char** argv) {
    using namespace ns;
    try {
        if (argc == 1) {
            std::cerr << help;
            return 2;
        }
        std::string cmd = argv[1];
        if (cmd == "-h" || cmd == "--help" || cmd == "help") {
            std::cout << help;
            return 0;
        }
        if (cmd == "-V" || cmd == "--version") {
            std::cout << "needlestack " NS_VERSION " (HTSlib " << hts_version() << ")\n";
            return 0;
        }
        if (cmd != "call" && cmd != "annotate") throw Usage("unknown command " + cmd);
        auto opt = parse(argc - 1, argv + 1, cmd == "annotate");
        // Read the process mask before starting any worker threads.
        mode_t mask = umask(0);
        umask(mask);
        opt.output_mode = 0666 & ~mask;
        auto s = cmd == "call" ? call(opt) : annotate(opt);
        if (!opt.quiet) {
            std::cerr << "needlestack: " << s.positions << " sites, " << s.fitted << " fits, "
                      << s.written << " records, " << s.failed << " unresolved models";
            if (opt.solver == Solver::Profile)
                std::cerr << ", " << s.multiple << " multi-solution fits";
            else
                std::cerr << ", " << s.limited << " at iteration limit";
            if (opt.solver == Solver::Compat)
                std::cerr << ", " << s.residual << " above residual tolerance, " << s.zero_background
                          << " with zero background";
            if (opt.solver != Solver::Legacy)
                std::cerr << ", " << s.single << " with single-sample support, " << s.flat
                          << " with flat dispersion profiles";
            if (cmd == "annotate")
                std::cerr << ", " << s.ad_above << " sum(AD)>DP, " << s.ad_below << " sum(AD)<DP\n";
            else {
                if (opt.overlap == Overlap::DiscardDiscordant)
                    std::cerr << ", " << s.ambiguous_overlaps
                              << " ambiguous overlapping QNAME site-groups";
                std::cerr << ", " << s.capped << " sample depths capped\n";
            }
        }
        return 0;
    } catch (const Usage& e) {
        std::cerr << "needlestack: " << e.what() << " (see --help)\n";
        return 2;
    } catch (const std::exception& e) {
        std::cerr << "needlestack: " << e.what() << "\n";
        return 1;
    }
}
