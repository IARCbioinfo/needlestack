// SPDX-License-Identifier: GPL-3.0-or-later
#include "cli.hpp"
#include <cerrno>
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
  needlestack annotate [-f REF.fa] [options] INPUT.vcf.gz
  needlestack --version

Calling (one coordinate-sorted, indexed BAM or CRAM per sample):
  -f, --reference FILE   Indexed FASTA (.fai, also .gzi if compressed; required for PG annotate)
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
      --pairs FILE       Table with TUMOR and NORMAL headers, NA for absent (also donor grouping in PG annotate)
      --power-min-af F   Binomial power AF [0.01 for tumors, NB otherwise]
      --sigma-normal F   Germline power overdispersion [0.1]
      --legacy-gt        Use legacy 75% allele-fraction threshold for homozygous genotypes

Poisson-Gamma LODO SNV model (opt-in; indels use compat unless --no-indels):
      --model MODE       compat [default], pg-lodo or pg-lodo-m2
                         pg-lodo uses adaptive donor-aware error multipliers (s=1 fallback)
                         pg-lodo-m2 fixes multipliers at s=1
      --min-pgq FLOAT    Minimum unadjusted PGQ score for a call (required for pg-lodo*)
      --donor-map FILE   Two-column SAMPLE DONOR mapping for leave-one-donor-out background
      --bg-unit UNIT     donor [default] or library (unpaired reference-standard mode;
                         incompatible with --donor-map and --pairs)
      --bg-samples FILE  Restrict background fitting and LODO exposure to listed samples
      --max-bg-af FLOAT  Background high-AF carrier exclusion cutoff [0.2]
      --min-bg-donors N  Minimum distinct usable background units [3]
      --export-bg-model P  Export deterministic frozen background model (<P>.bg.json/.counts.gz)
      --bg-model P       Load frozen background model (required with --shard or --region)
      --amplicon-single-end  Disable bidirectional strand-bias rejection on single-end amplicons (call)
      --all-sites        Fit or cross-fit PG model on a verified multi-donor all-sites VCF/BCF
                         containing callable zero-ALT reference sites (annotate)

Model (both commands, compat requires at least 10 samples above minimum depth):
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
PG annotation (--model pg-lodo*) requires -f REF.fa and either --bg-model or --all-sites.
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
    errno = 0;
    double x = std::strtod(s, &end);
    if (errno == ERANGE || end == s || *end || !std::isfinite(x) || x < 0 || x > high)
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
        OVERLAP,
        MODEL,
        MIN_PGQ,
        DONOR_MAP,
        BG_UNIT,
        BG_SAMPLES,
        MAX_BG_AF,
        MIN_BG_DONORS,
        EXPORT_BG_MODEL,
        BG_MODEL,
        AMPLICON_SE,
        ALL_SITES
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
                            {"model", 1, nullptr, MODEL},
                            {"min-pgq", 1, nullptr, MIN_PGQ},
                            {"donor-map", 1, nullptr, DONOR_MAP},
                            {"bg-unit", 1, nullptr, BG_UNIT},
                            {"bg-samples", 1, nullptr, BG_SAMPLES},
                            {"max-bg-af", 1, nullptr, MAX_BG_AF},
                            {"min-bg-donors", 1, nullptr, MIN_BG_DONORS},
                            {"export-bg-model", 1, nullptr, EXPORT_BG_MODEL},
                            {"bg-model", 1, nullptr, BG_MODEL},
                            {"amplicon-single-end", 0, nullptr, AMPLICON_SE},
                            {"all-sites", 0, nullptr, ALL_SITES},
                            {nullptr, 0, nullptr, 0}};
    int c;
    bool solver_set = false, legacy_model = false, padj_set = false, qval_set = false,
         extra_set = false, eaf_set = false, emin_set = false, emax_set = false,
         overlap_set = false, model_set = false, min_pgq_set = false, bg_unit_set = false,
         max_bg_af_set = false, min_bg_donors_set = false;
    opterr = 0;
    while ((c = getopt_long(argc, argv, "hVt:o:O:f:b:r:L:q:Q:d:BEx", flags, nullptr)) != -1) {
        if (ann) {
            bool call_only_short =
                c < 256 && std::string_view("brLqQdBEx").find(char(c)) != std::string_view::npos;
            bool call_only_long =
                (c >= NAMES && c <= OVERLAP && c != PAIRS) || c == AMPLICON_SE;
            if (call_only_short || call_only_long)
                throw Usage("calling option used with annotate");
        }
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
            eaf_set = true;
            break;
        case EMIN:
            o.extra_min = number(optarg);
            emin_set = true;
            break;
        case EMAX:
            o.extra_max = number(optarg);
            emax_set = true;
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
        case MODEL: {
            std::string_view m = optarg;
            CallingModel cm = CallingModel::Compat;
            if (m == "compat")
                cm = CallingModel::Compat;
            else if (m == "pg-lodo")
                cm = CallingModel::PgLodo;
            else if (m == "pg-lodo-m2")
                cm = CallingModel::PgLodoM2;
            else
                throw Usage("--model must be compat, pg-lodo or pg-lodo-m2");
            if (model_set && o.model != cm) throw Usage("conflicting --model options");
            o.model = cm;
            model_set = true;
            break;
        }
        case MIN_PGQ:
            o.min_pgq = number(optarg, 100000);
            min_pgq_set = true;
            break;
        case DONOR_MAP:
            if (!*optarg || !o.donor_map.empty()) throw Usage("specify one --donor-map file");
            o.donor_map = optarg;
            break;
        case BG_UNIT: {
            std::string_view u = optarg;
            BgUnit bu = BgUnit::Donor;
            if (u == "donor")
                bu = BgUnit::Donor;
            else if (u == "library")
                bu = BgUnit::Library;
            else
                throw Usage("--bg-unit must be donor or library");
            if (bg_unit_set && o.bg_unit != bu) throw Usage("conflicting --bg-unit options");
            o.bg_unit = bu;
            bg_unit_set = true;
            break;
        }
        case BG_SAMPLES:
            if (!*optarg || !o.bg_samples.empty()) throw Usage("specify one --bg-samples file");
            o.bg_samples = optarg;
            break;
        case MAX_BG_AF:
            o.max_bg_af = number(optarg, MAX_MAX_BG_AF);
            if (o.max_bg_af < MIN_MAX_BG_AF) throw Usage("--max-bg-af must be in [1e-300, 0.5]");
            max_bg_af_set = true;
            break;
        case MIN_BG_DONORS:
            o.min_bg_donors = integer(optarg, 1, 1000000);
            min_bg_donors_set = true;
            break;
        case EXPORT_BG_MODEL:
            if (!*optarg || !o.export_bg_model.empty())
                throw Usage("specify one --export-bg-model prefix");
            o.export_bg_model = optarg;
            break;
        case BG_MODEL:
            if (!*optarg || !o.bg_model.empty()) throw Usage("specify one --bg-model prefix");
            o.bg_model = optarg;
            break;
        case AMPLICON_SE:
            o.amplicon_single_end = true;
            break;
        case ALL_SITES:
            if (!ann) throw Usage("--all-sites requires annotate");
            o.all_sites = true;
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
        if (o.model == CallingModel::Compat) {
            if (!o.reference.empty() || !o.pairs.empty())
                throw Usage("calling option used with annotate");
            if (min_pgq_set || !o.donor_map.empty() || bg_unit_set || !o.bg_samples.empty() ||
                max_bg_af_set || min_bg_donors_set || !o.export_bg_model.empty() ||
                !o.bg_model.empty() || o.all_sites) {
                throw Usage("Poisson-Gamma options require --model pg-lodo or --model pg-lodo-m2");
            }
        } else {
            if (legacy_model)
                throw Usage("--legacy-model cannot be combined with --model pg-lodo*");
            if (o.reference.empty())
                throw Usage("annotate --model pg-lodo* requires -f REF.fa");
            if (!min_pgq_set)
                throw Usage("--model pg-lodo* requires explicit --min-pgq FLOAT");
            if (o.min_dp < 1)
                throw Usage("--min-dp must be at least 1 for --model pg-lodo*");
            if (o.bg_unit == BgUnit::Library && !o.donor_map.empty())
                throw Usage("--donor-map cannot be combined with --bg-unit library");
            if (o.bg_unit == BgUnit::Library && !o.pairs.empty())
                throw Usage("--pairs cannot be combined with --bg-unit library");
            if (o.bg_model.empty() && !o.all_sites) {
                throw Usage("annotate --model pg-lodo* requires --bg-model PREFIX or "
                            "--all-sites multi-donor input");
            }
            if (!o.export_bg_model.empty() && !o.bg_model.empty()) {
                throw Usage(
                    "--export-bg-model requires live --all-sites fitting without --bg-model");
            }
        }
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
    if (o.model == CallingModel::Compat) {
        if (min_pgq_set || !o.donor_map.empty() || bg_unit_set || !o.bg_samples.empty() ||
            max_bg_af_set || min_bg_donors_set || !o.export_bg_model.empty() ||
            !o.bg_model.empty() || o.amplicon_single_end) {
            throw Usage("Poisson-Gamma options require --model pg-lodo or --model pg-lodo-m2");
        }
    } else {
        if (legacy_model)
            throw Usage("--legacy-model cannot be combined with --model pg-lodo*");
        if (!o.indels &&
            (solver_set || padj_set || qval_set || extra_set || eaf_set || emin_set || emax_set)) {
            throw Usage("robust-NB options (--solver, --p-adjust, --min-qval, --extra-*) "
                        "cannot be combined with PG-only SNV calling (--no-indels)");
        }
        if (!min_pgq_set) throw Usage("--model pg-lodo* requires explicit --min-pgq FLOAT");
        if (o.min_dp < 1) throw Usage("--min-dp must be at least 1 for --model pg-lodo*");
        if (o.bg_unit == BgUnit::Library && !o.donor_map.empty())
            throw Usage("--donor-map cannot be combined with --bg-unit library");
        if (o.bg_unit == BgUnit::Library && !o.pairs.empty())
            throw Usage("--pairs cannot be combined with --bg-unit library");
        if ((o.shards > 1 || !o.region.empty()) && o.bg_model.empty())
            throw Usage("--model pg-lodo* with --shard or --region requires --bg-model");
        if (!o.export_bg_model.empty() &&
            (!o.bg_model.empty() || o.shards > 1 || !o.region.empty())) {
            throw Usage(
                "--export-bg-model requires an unsharded full-target run without --bg-model");
        }
    }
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
            if (opt.model != CallingModel::Compat) {
                std::cerr << "needlestack: " << s.positions << " sites, " << s.fitted << " fits, "
                          << s.written << " records, " << s.insufficient_bg
                          << " alleles with insufficient background";
                if (cmd == "annotate") {
                    std::cerr << ", " << s.ad_above << " sum(AD)>DP, " << s.ad_below
                              << " sum(AD)<DP\n";
                } else {
                    if (opt.overlap == Overlap::DiscardDiscordant)
                        std::cerr << ", " << s.ambiguous_overlaps
                                  << " ambiguous overlapping QNAME site-groups";
                    std::cerr << ", " << s.capped << " sample depths capped\n";
                }
            } else {
                std::cerr << "needlestack: " << s.positions << " sites, " << s.fitted << " fits, "
                          << s.written << " records, " << s.failed << " unresolved models";
                if (opt.solver == Solver::Profile)
                    std::cerr << ", " << s.multiple << " multi-solution fits";
                else
                    std::cerr << ", " << s.limited << " at iteration limit";
                if (opt.solver == Solver::Compat)
                    std::cerr << ", " << s.residual << " above residual tolerance, "
                              << s.zero_background << " with zero background";
                if (opt.solver != Solver::Legacy)
                    std::cerr << ", " << s.single << " with single-sample support, " << s.flat
                              << " with flat dispersion profiles";
                if (cmd == "annotate")
                    std::cerr << ", " << s.ad_above << " sum(AD)>DP, " << s.ad_below
                              << " sum(AD)<DP\n";
                else {
                    if (opt.overlap == Overlap::DiscardDiscordant)
                        std::cerr << ", " << s.ambiguous_overlaps
                                  << " ambiguous overlapping QNAME site-groups";
                    std::cerr << ", " << s.capped << " sample depths capped\n";
                }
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
