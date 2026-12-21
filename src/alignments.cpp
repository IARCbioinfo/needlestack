// SPDX-License-Identifier: GPL-3.0-or-later
#include "variants.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <cerrno>
#include <charconv>
#include <climits>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <htslib/faidx.h>
#include <htslib/sam.h>
#include <iostream>
#include <limits.h>
#include <map>
#include <mutex>
#include <set>
#include <sstream>
#include <string_view>
#include <sys/resource.h>
#include <tuple>
#include <unordered_map>

namespace ns {
namespace {
using std::runtime_error;
using std::string;
using std::vector;
using Pos = hts_pos_t;
// Bits 0-3 mark A,C,G,T candidates. CAP is used only while counting.
constexpr uint8_t SNVS = 0x0f, COVERED = 0x10, INDEL = 0x20, CAP = 0x80;

struct Interval {
    int rid;
    Pos begin, end;
};
using Dictionary = vector<std::pair<string, int64_t>>;

struct Reference {
    std::unique_ptr<faidx_t, decltype(&fai_destroy)> fai;
    Dictionary contigs;
    std::map<string, int> ids;
    std::mutex mutex;
    explicit Reference(const string& path)
        : fai(fai_load3(path.c_str(), nullptr, nullptr, 0), fai_destroy) {
        if (!fai) throw runtime_error("cannot read indexed reference " + path);
        for (int i = 0; i < faidx_nseq(fai.get()); ++i) {
            string name = faidx_iseq(fai.get(), i);
            Pos size = faidx_seq_len64(fai.get(), name.c_str());
            // VCF 4.3 uses the SAM reference name alphabet.
            constexpr auto allowed = "0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz"
                                     "!#$%&*+./:;=?@^_|~-";
            if (size <= 0 || name.empty() || name.front() == '*' || name.front() == '=' ||
                name.find_first_not_of(allowed) != string::npos)
                throw runtime_error("invalid reference contig " + name);
            contigs.emplace_back(name, size);
            ids.emplace(name, i);
        }
        if (contigs.empty()) throw runtime_error("empty FASTA index");
    }
    int id(const string& name) const {
        auto it = ids.find(name);
        if (it == ids.end()) throw runtime_error("unknown contig: " + name);
        return it->second;
    }
    string get(int rid, Pos begin, Pos end) {
        const auto& [name, size] = contigs[rid];
        if (begin < 0 || end > size || end <= begin)
            throw runtime_error("out of range reference request on " + name);
        Pos len;
        std::lock_guard lock(mutex);
        std::unique_ptr<char, decltype(&std::free)> seq(
            faidx_fetch_seq64(fai.get(), name.c_str(), begin, end - 1, &len), std::free);
        if (!seq || len != end - begin) throw runtime_error("cannot read reference sequence: " + name);
        string s(seq.get(), size_t(len));
        for (char& c : s) c = std::toupper((unsigned char)c);
        return s;
    }
};

vector<Interval> targets(const Options& o, const Reference& ref) {
    vector<Interval> v;
    auto add = [&](int rid, Pos begin, Pos end) {
        if (begin < 0 || end <= begin || end > ref.contigs[rid].second)
            throw runtime_error("invalid interval on " + ref.contigs[rid].first);
        v.push_back({rid, begin, end});
    };
    if (!o.bed.empty()) {
        std::ifstream in(o.bed);
        if (!in) throw runtime_error("cannot open BED " + o.bed);
        string row;
        while (std::getline(in, row)) {
            std::istringstream ss(row);
            string name;
            Pos a, b;
            if (!(ss >> name) || name[0] == '#' || name == "track" || name == "browser") continue;
            if (!(ss >> a >> b) || (ss.peek() != EOF && !std::isspace(ss.peek())))
                throw runtime_error("invalid BED row: " + row);
            add(ref.id(name), a, b);
        }
        if (!in.eof() || v.empty()) throw runtime_error("empty or unreadable BED " + o.bed);
    } else if (!o.region.empty()) {
        auto colon = o.region.rfind(':');
        if (ref.ids.count(o.region)) {
            int id = ref.id(o.region);
            add(id, 0, ref.contigs[id].second);
        } else {
            auto dash = o.region.find('-', colon + 1);
            auto parse = [](std::string_view s) {
                Pos x = 0;
                auto r = std::from_chars(s.data(), s.data() + s.size(), x);
                if (r.ec != std::errc{} || r.ptr != s.end() || x <= 0)
                    throw runtime_error("invalid region coordinate");
                return x;
            };
            if (colon == string::npos || dash == string::npos)
                throw runtime_error("expected contig or contig:start-end");
            add(ref.id(o.region.substr(0, colon)),
                parse(o.region.substr(colon + 1, dash - colon - 1)) - 1,
                parse(o.region.substr(dash + 1)));
        }
    } else {
        for (size_t i = 0; i < ref.contigs.size(); ++i) add(i, 0, ref.contigs[i].second);
    }
    std::sort(v.begin(), v.end(),
              [](auto a, auto b) { return std::tie(a.rid, a.begin) < std::tie(b.rid, b.begin); });
    vector<Interval> merged;
    for (auto r : v) {
        if (!merged.empty() && r.rid == merged.back().rid && r.begin <= merged.back().end)
            merged.back().end = std::max(merged.back().end, r.end);
        else
            merged.push_back(r);
    }
    if (o.shards == 1) return merged;
    Pos total = 0;
    for (auto r : merged) total += r.end - r.begin;
    auto cut = [&](Pos i) { return total / o.shards * i + std::min<Pos>(i, total % o.shards); };
    Pos begin = cut(o.shard - 1), end = cut(o.shard), offset = 0;
    v.clear();
    for (auto r : merged) {
        Pos len = r.end - r.begin;
        Pos a = std::max<Pos>(0, begin - offset), b = std::min<Pos>(len, end - offset);
        if (a < b) v.push_back({r.rid, r.begin + a, r.begin + b});
        offset += len;
    }
    return v;
}

struct Tile {
    Reference& ref;
    int rid;
    Pos begin, end, size, left, right;
    string seq;
    vector<uint8_t> bases;
    Tile(Reference& ref, const vector<Interval>& regions, size_t first, size_t last, Pos begin, Pos end)
        : ref(ref), rid(regions[first].rid), begin(begin), end(end), size(ref.contigs[rid].second),
          left(std::max<Pos>(0, begin - 4096)), right(std::min<Pos>(end + 4096, size)),
          seq(ref.get(rid, left, right)), bases(end - begin, 4) {
        for (size_t j = first; j <= last; ++j) {
            for (Pos p = std::max(begin, regions[j].begin); p < std::min(end, regions[j].end); ++p)
                bases[p - begin] = seq_nt16_int[seq_nt16_table[(unsigned char)seq[p - left]]];
        }
    }
    string slice(Pos start, Pos stop) const {
        auto a = std::max<Pos>(start, 0), b = std::min(size, stop);
        return string(a - start, 'N') +
               (a >= left && b <= right ? seq.substr(a - left, b - a)
                                        : (b > a ? ref.get(rid, a, b) : "")) +
               string(stop - b, 'N');
    }
    Allele allele(Pos pos, int del, const string& inserted, bool snv = false) const {
        if (del >= size - pos) throw runtime_error("deletion beyond reference end");
        string reference = slice(pos, pos + 1 + del);
        // VCF 4.3 requires the first possible base in A,C,G,T order for
        // ambiguous REF codes other than N. HTSlib stores those bases as bits.
        for (char& c : reference) {
            int mask = seq_nt16_table[(unsigned char)c];
            c = mask == 0 || mask == 15 ? 'N' : seq_nt16_str[mask & -mask];
        }
        string alt = snv ? inserted : reference.front() + inserted;
        Pos split = snv ? pos : pos + 1;
        string context = slice(split - 3, split) + "x" + slice(pos + 1 + del, pos + 4 + del);
        return {rid, pos, std::move(reference), std::move(alt), std::move(context)};
    }
};

struct Row {
    Strand bases[4];
    int depth = 0;
    // At a junction, a read supports either uninterrupted alignment or one
    // simple event. Other events contribute to depth but never to RO.
    Strand uninterrupted;
    int events = 0;
    int junction_depth() const { return uninterrupted.total() + events; }
};
struct Indel {
    Pos pos;
    int deletion;
    string insertion;
    bool operator<(const Indel& b) const {
        if (pos != b.pos) return pos < b.pos;
        if (deletion != b.deletion) return deletion > b.deletion;
        return insertion < b.insertion;
    }
};
void raise_descriptor_limit(size_t samples, int threads, size_t handles) {
    // Each CRAM handle can hold an open reference descriptor as well as the
    // alignment stream. Allow for concurrent index opens and standard streams,
    // without ever attempting to raise the hard limit.
    struct rlimit limit;
    if (getrlimit(RLIMIT_NOFILE, &limit) != 0) return;
    rlim_t wanted = 2 * samples * handles + std::min(samples, size_t(threads)) + 64;
    if (wanted > limit.rlim_cur && limit.rlim_cur < limit.rlim_max) {
        rlim_t target = limit.rlim_max == RLIM_INFINITY ? wanted : std::min(limit.rlim_max, wanted);
        limit.rlim_cur = target;
#ifdef OPEN_MAX
        if (setrlimit(RLIMIT_NOFILE, &limit) != 0 && target > OPEN_MAX) {
            if (getrlimit(RLIMIT_NOFILE, &limit) == 0 && limit.rlim_cur < OPEN_MAX) {
                limit.rlim_cur = std::min<rlim_t>(limit.rlim_max, OPEN_MAX);
                setrlimit(RLIMIT_NOFILE, &limit);
            }
        }
#else
        setrlimit(RLIMIT_NOFILE, &limit);
#endif
    }
}

size_t cap_handles_to_descriptors(size_t samples, size_t crams, int threads, size_t handles) {
    struct rlimit limit;
    if (getrlimit(RLIMIT_NOFILE, &limit) != 0 || limit.rlim_cur == RLIM_INFINITY) return handles;
    size_t per_set = samples + crams;
    size_t extra = std::min(samples, size_t(threads)) + 32;
    if (limit.rlim_cur <= extra + per_set) return 1;
    return std::max<size_t>(1, std::min(handles, size_t((limit.rlim_cur - extra) / per_set)));
}

// Bound total HTSlib block caches across all active alignment handles so large
// cohorts cannot accumulate multi-gigabyte cache allocations per process.
constexpr size_t process_cache_budget = 64 << 20;
constexpr size_t max_handle_cache = 4 << 20;
constexpr size_t min_handle_cache = 128 << 10;

size_t handle_cache_bytes(size_t total_handles) {
    if (!total_handles) return 0;
    size_t bytes = std::min(max_handle_cache, process_cache_budget / total_handles);
    return bytes >= min_handle_cache ? bytes : 0;
}

struct Handle {
    string path;
    File stream{nullptr, hts_close};
    std::unique_ptr<sam_hdr_t, decltype(&sam_hdr_destroy)> header{nullptr, sam_hdr_destroy};
    std::unique_ptr<hts_idx_t, decltype(&hts_idx_destroy)> index{nullptr, hts_idx_destroy};
    bool is_cram = false;

    string open(const Options& opt, const string& file, bool read_name, size_t cache_bytes) {
        path = file;
        if (path == "-") throw runtime_error("alignments must be indexed files");
        auto open_error = [&](const char* what) {
            int code = errno;
            return runtime_error(what + path + (code ? ": " + string(std::strerror(code)) : ""));
        };
        errno = 0;
        stream.reset(sam_open(path.c_str(), "r"));
        if (!stream) throw open_error("cannot open ");
        if (cache_bytes) hts_set_cache_size(stream.get(), int(cache_bytes));
        auto fmt = hts_get_format(stream.get())->format;
        if (fmt != bam && fmt != cram) throw runtime_error("expected BAM or CRAM: " + path);
        is_cram = (fmt == cram);
        if (hts_check_EOF(stream.get()) < 1) throw runtime_error("missing EOF marker: " + path);
        if (is_cram)
            check(hts_set_fai_filename(stream.get(), opt.reference.c_str()),
                  "cannot configure CRAM reference");
        header.reset(sam_hdr_read(stream.get()));
        if (!header) throw runtime_error("cannot read header of " + path);
        errno = 0;
        index.reset(sam_index_load3(stream.get(), path.c_str(), nullptr, 0));
        if (!index) throw open_error("cannot load index for ");
        if (!read_name) return {};
        string name;
        if (opt.filenames)
            name = std::filesystem::path(path).stem().string();
        else {
            int n = sam_hdr_count_lines(header.get(), "RG");
            for (int i = 0; i < n; ++i) {
                kstring_t tag = KS_INITIALIZE;
                int rc = sam_hdr_find_tag_pos(header.get(), "RG", i, "SM", &tag);
                std::unique_ptr<char, decltype(&std::free)> mem(tag.s, std::free);
                if (rc < 0 || !tag.l)
                    throw runtime_error("missing SM tag in " + path + " (see --use-file-name)");
                if (!name.empty() && name != tag.s) throw runtime_error("multiple samples in " + path);
                name = tag.s;
            }
        }
        if (name.empty() || name.find_first_of(":,;") != string::npos ||
            std::any_of(name.begin(), name.end(), [](unsigned char c) { return c <= ' '; }))
            throw runtime_error("invalid or absent sample name in " + path + " (see --use-file-name)");
        return name;
    }
    int tid(const std::pair<string, int64_t>& contig) const {
        int id = sam_hdr_name2tid(header.get(), contig.first.c_str());
        if (id < 0 || sam_hdr_tid2len(header.get(), id) != contig.second)
            throw runtime_error("missing or different length for " + contig.first + " in " + path);
        return id;
    }
};

struct SlotState {
    vector<Row> rows;
    vector<uint8_t> masks;
    vector<uint32_t> ambiguous_col;
    std::map<Indel, Strand> indels;
    uint64_t capped = 0, ambiguous = 0;
};

struct Sample {
    string path, name;
    std::array<Handle, 3> handles;
    SlotState state;
    uint64_t capped = 0, ambiguous = 0;

    void open(const Options& opt, const string& file, size_t cache_bytes) {
        path = file;
        name = handles[0].open(opt, file, true, cache_bytes);
    }
    void close_from(size_t first) {
        for (size_t h = first; h < handles.size(); ++h) handles[h] = {};
    }
};

struct Reader {
    const Options& opt;
    const Tile& tile;
    Handle& handle;
    SlotState& state;
    std::unique_ptr<hts_itr_t, decltype(&hts_itr_destroy)> itr{nullptr, hts_itr_destroy};
    std::exception_ptr error;
    bool direct = false, pileup = false, retry = false;
    Pos pending_end = 0;
    size_t batch = 0;
    bool paused = false;

    Reader(const Options& o, const Tile& t, Handle& h, SlotState& s)
        : opt(o), tile(t), handle(h), state(s) {}

    bool target(size_t j) const { return tile.bases[j] < 4 && (!retry || state.masks[j] == CAP); }
    bool saturated(Pos begin, Pos end) const {
        Pos first = std::max(begin, tile.begin) - tile.begin;
        Pos last = std::min(end, tile.end) - tile.begin;
        // Only a dropped usable base sets CAP. Replay keeps that mask but resets depth.
        for (Pos j = first; j < last; ++j)
            if (target(j) && (state.masks[j] != CAP || state.rows[j].depth < opt.max_depth))
                return false;
        return true;
    }

    bool needs_reference(const bam1_t* b) const {
        // HTSlib applies stored tags before checking skips. An invalid BQ
        // can trigger recomputation even without -E, so check the type/length.
        if (bam_aux_get(b, "ZQ")) return false;
        if (!opt.redo_baq) {
            auto* tag = bam_aux_get(b, "BQ");
            if (tag && *tag == 'Z' && std::strlen(bam_aux2Z(tag)) == size_t(b->core.l_qseq))
                return false;
        }
        auto* cigar = bam_get_cigar(b);
        for (uint32_t i = 0; i < b->core.n_cigar; ++i)
            if (bam_cigar_op(cigar[i]) == BAM_CREF_SKIP) return false;
        return true;
    }

    void realign(bam1_t* b) const {
        // BAQ operates on read coordinates relative to the reference pointer.
        // Include enough flanking sequence even for clipped and long reads.
        Pos start = b->core.pos, end = bam_endpos(b);
        Pos pad = b->core.l_qseq + (end - start + b->core.l_qseq + 8) / 2;
        Pos left = tile.left;
        const string* ref = &tile.seq;
        string extra;
        if (((left > 0 && start - pad < left) || (tile.right < tile.size && end + pad > tile.right)) &&
            needs_reference(b)) {
            left = std::max<Pos>(0, start - pad);
            extra = tile.ref.get(tile.rid, left, std::min(tile.size, end + pad));
            ref = &extra;
        }
        b->core.pos -= left;
        int flags = BAQ_APPLY | BAQ_EXTEND;
        if (opt.redo_baq) flags |= BAQ_REDO;
        int rc = sam_prob_realn(b, ref->c_str(), ref->size(), flags);
        b->core.pos = start;
        if (rc == -4) throw runtime_error("BAQ failed for " + handle.path);
    }
    // Contiguous matches need neither a pileup node nor a CIGAR lookup per
    // base. Keep the read hot in cache while adding it to the count matrix.
    bool contiguous(const bam1_t* b) {
        if (retry) return false;
        const auto* cigar = bam_get_cigar(b);
        uint32_t first = 0, last = b->core.n_cigar;
        if (first < last && bam_cigar_op(cigar[first]) == BAM_CHARD_CLIP) ++first;
        int qstart = 0;
        if (first < last && bam_cigar_op(cigar[first]) == BAM_CSOFT_CLIP)
            qstart = bam_cigar_oplen(cigar[first++]);
        if (first < last && bam_cigar_op(cigar[last - 1]) == BAM_CHARD_CLIP) --last;
        if (first < last && bam_cigar_op(cigar[last - 1]) == BAM_CSOFT_CLIP) --last;
        Pos len = 0;
        for (uint32_t i = first; i < last; ++i) {
            // M, = and X consume both query and reference.
            if (bam_cigar_type(bam_cigar_op(cigar[i])) != 3) return false;
            len += bam_cigar_oplen(cigar[i]);
        }
        if (!len) return false;
        if (qstart + len > b->core.l_qseq) throw runtime_error("invalid CIGAR in " + handle.path);
        if (opt.overlap != Overlap::Independent && (b->core.flag & BAM_FPROPER_PAIR)) {
            // Keep possible overlaps together in HTSlib. A left mate ending
            // before the right starts cannot overlap. In coordinate order a
            // right mate beyond all pending left ends cannot overlap either.
            const auto& c = b->core;
            if (c.mpos < 0 || (c.mpos >= c.pos ? c.mpos < c.pos + len : c.pos < pending_end))
                return false;
        }
        const auto* seq = bam_get_seq(b);
        const auto* qual = bam_get_qual(b);
        const bool reverse = bam_is_rev(b);
        Pos origin = b->core.pos - tile.begin;
        Pos begin = std::max<Pos>(0, origin), end = std::min<Pos>(tile.bases.size(), origin + len);
        const int cap = opt.max_depth ? opt.max_depth : INT_MAX;
        for (Pos j = begin; j < end; ++j) {
            int q = int(j - origin) + qstart;
            if (qual[q] < opt.baseq || tile.bases[j] >= 4) continue;
            int nt = bam_seqi(seq, q);
            int k = nt ? seq_nt16_int[nt] : tile.bases[j];
            if (k >= 4) continue;
            auto& row = state.rows[j];
            if (row.depth >= cap) {
                if (!opt.max_depth) throw runtime_error("sample depth exceeds integer range");
                state.masks[j] = CAP;
                continue;
            }
            ++row.depth;
            row.bases[k].add(reverse);
            if (opt.indels && k == tile.bases[j] && j + 1 < origin + len)
                row.uninterrupted.add(reverse);
        }
        return true;
    }

    static int next(void* ptr, bam1_t* b) noexcept {
        auto& self = *static_cast<Reader*>(ptr);
        if (self.paused) return -1;
        try {
            for (;;) {
                int rc = sam_itr_next(self.handle.stream.get(), self.itr.get(), b);
                if (rc < 0) return rc;
                const auto flag = b->core.flag;
                if (flag & (BAM_FUNMAP | BAM_FSECONDARY | BAM_FQCFAIL | BAM_FDUP)) continue;
                if ((flag & BAM_FPAIRED) && !(flag & BAM_FPROPER_PAIR)) continue;
                if (!b->core.l_qseq || b->core.qual < self.opt.mapq) continue;
                const auto& c = b->core;
                bool paired = self.opt.overlap != Overlap::Independent && (flag & BAM_FPROPER_PAIR);
                if (self.opt.max_depth && (!paired || c.pos >= self.pending_end) &&
                    self.saturated(c.pos, bam_endpos(b)))
                    continue;
                if (self.opt.baq) self.realign(b);
                if (self.contiguous(b)) {
                    self.direct = true;
                    continue;
                }
                if (paired && (c.mpos < 0 || c.mpos >= c.pos)) {
                    Pos end = bam_endpos(b);
                    if (c.mpos < end) self.pending_end = std::max(self.pending_end, end);
                }
                // Drain capped pileups in file order. Do not separate possible
                // mates, even if they extend past the batch boundary.
                if (self.opt.max_depth &&
                    ++self.batch >= size_t(std::clamp(self.opt.max_depth, 256, 4096)) &&
                    self.pending_end <= b->core.pos)
                    self.paused = true;
                self.pileup = true;
                return rc;
            }
        } catch (...) {
            self.error = std::current_exception();
            return -2;
        }
    }
    void junction(const bam_pileup1_t& p, Pos pos, bool reverse, Row& row) {
        if (p.is_tail) return;
        auto* cigar = bam_get_cigar(p.b);
        unsigned next = p.cigar_ind + 1, n = p.b->core.n_cigar;
        if (!p.indel) {
            // A reference skip is not support for a continuous junction.
            // Check the query boundary only on blocks followed by a skip or pad.
            if (next < n &&
                (bam_cigar_op(cigar[next]) == BAM_CREF_SKIP || bam_cigar_op(cigar[next]) == BAM_CPAD)) {
                int64_t end = 0;
                for (unsigned i = 0; i < next; ++i)
                    if (bam_cigar_type(bam_cigar_op(cigar[i])) & 1) end += bam_cigar_oplen(cigar[i]);
                if (p.qpos + 1 == end) return;
            }
            row.uninterrupted.add(reverse);
            return;
        }
        // Require an aligned base after the event. In particular neither I+D
        // nor D+I is evidence for a simple insertion or deletion.
        const unsigned op = p.indel < 0 ? BAM_CDEL : BAM_CINS;
        if (next >= n || bam_cigar_op(cigar[next]) != op) return;
        int64_t length = 0;
        while (next < n && bam_cigar_op(cigar[next]) == op) length += bam_cigar_oplen(cigar[next++]);
        if (next == n || bam_cigar_type(bam_cigar_op(cigar[next])) != 3) return;
        if (!length || length > INT_MAX) throw runtime_error("invalid indel length in " + handle.path);
        Indel key{pos, 0, {}};
        if (p.indel < 0)
            key.deletion = int(length);
        else {
            if (p.qpos + length + 1 >= p.b->core.l_qseq)
                throw runtime_error("malformed insertion in " + handle.path);
            auto* seq = bam_get_seq(p.b);
            key.insertion.reserve(length);
            for (int q = p.qpos + 1; q <= p.qpos + length; ++q) {
                int base = seq_nt16_int[bam_seqi(seq, q)];
                if (base >= 4) return;
                key.insertion += "ACGT"[base];
            }
        }
        state.indels[std::move(key)].add(reverse);
        ++row.events;
    }
    void count() {
        size_t len = tile.bases.size();
        state.rows.assign(len, {});
        state.masks.assign(len, 0);
        if (opt.overlap == Overlap::DiscardDiscordant)
            state.ambiguous_col.assign(len, 0);
        else
            state.ambiguous_col.clear();
        state.indels.clear();
        state.capped = 0;
        state.ambiguous = 0;
        accumulate(tile.begin, tile.end);
        finish_counts(len);
    }
    void accumulate(Pos begin, Pos end) {
        itr.reset(
            sam_itr_queryi(handle.index.get(), handle.tid(tile.ref.contigs[tile.rid]), begin, end));
        if (!itr) throw runtime_error("cannot query " + handle.path);
        void* data = this;
        std::unique_ptr<bam_mplp_s, decltype(&bam_mplp_destroy)> pile(bam_mplp_init(1, next, &data),
                                                                      bam_mplp_destroy);
        if (!pile) throw std::bad_alloc();
        if (opt.overlap != Overlap::Independent)
            check(bam_mplp_init_overlaps(pile.get()), "cannot initialize overlap removal");
        // An admission limit would discard later usable bases after filtering.
        bam_mplp_set_maxcnt(pile.get(), INT_MAX);
        for (;;) {
            count_batch(pile.get());
            if (!paused) break;
            bam_mplp_reset(pile.get());
            batch = 0;
            paused = false;
        }
    }
    static int aligned_base(const bam_pileup1_t& p, int ref) {
        if (p.is_del || p.is_refskip || p.qpos < 0 || p.qpos >= p.b->core.l_qseq) return -1;
        int nt = bam_seqi(bam_get_seq(p.b), p.qpos);
        int base = nt ? seq_nt16_int[nt] : ref;
        return base < 4 ? base : -1;
    }
    static const char* read_group(const bam1_t* b, bool& present) {
        uint8_t* tag = bam_aux_get(b, "RG");
        present = tag != nullptr;
        if (!tag) return "";
        return *tag == 'Z' ? bam_aux2Z(tag) : nullptr;
    }
    static bool valid_primary_mates(const bam1_t* a, const bam1_t* b) {
        constexpr uint16_t bad =
            BAM_FUNMAP | BAM_FSECONDARY | BAM_FQCFAIL | BAM_FDUP | BAM_FSUPPLEMENTARY;
        constexpr uint16_t r12 = BAM_FREAD1 | BAM_FREAD2;
        const auto &ca = a->core, &cb = b->core;
        const uint16_t fa = ca.flag, fb = cb.flag;
        if ((fa & bad) || (fb & bad) || !(fa & BAM_FPAIRED) || !(fb & BAM_FPAIRED)) return false;
        if ((fa & r12) == 0 || (fa & r12) == r12 || ((fa & r12) ^ (fb & r12)) != r12) return false;
        if (ca.tid < 0 || ca.tid != cb.tid || ca.mtid != ca.tid || cb.mtid != cb.tid) return false;
        if (ca.mpos != cb.pos || cb.mpos != ca.pos) return false;
        bool has_a = false, has_b = false;
        const char* rga = read_group(a, has_a);
        const char* rgb = read_group(b, has_b);
        return rga && rgb && has_a == has_b && std::strcmp(rga, rgb) == 0;
    }
    void count_batch(bam_mplp_t pile) {
        int rc, tid, n;
        Pos pos;
        const bam_pileup1_t* reads;
        const bool dedup = opt.overlap != Overlap::Independent;
        const bool discard_discordant = opt.overlap == Overlap::DiscardDiscordant;
        struct Group {
            std::string_view qname;
            uint32_t epoch = 0;
            int first = -1, second = -1, first_base = -1, second_base = -1, count = 0;
        };
        vector<Group> table;
        vector<size_t> pairs;
        vector<uint8_t> skip;
        vector<int> amb_firsts;
        uint32_t epoch = 0;
        std::unordered_map<std::string_view, int> mates;
        while ((rc = bam_mplp64_auto(pile, &tid, &pos, &n, &reads)) > 0) {
            if (pos >= tile.end) break;
            if (pos < tile.begin) continue;
            auto off = pos - tile.begin;
            if (!target(off)) continue;
            int ref = tile.bases[off];
            auto& row = state.rows[off];
            bool has_discordant = false;
            amb_firsts.clear();
            if (discard_discordant && n > 1) {
                int paired = 0;
                for (int i = 0; i < n && paired < 2; ++i)
                    paired += (reads[i].b->core.flag & BAM_FPAIRED) != 0;
                if (paired >= 2) {
                    size_t cap = 64;
                    while (cap < 2 * size_t(n)) cap <<= 1;
                    if (table.size() < cap) {
                        table.assign(cap, {});
                        epoch = 0;
                    }
                    if (++epoch == 0) {
                        for (auto& g : table) g.epoch = 0;
                        epoch = 1;
                    }
                    pairs.clear();
                    const size_t mask = table.size() - 1;
                    for (int i = 0; i < n; ++i) {
                        const auto& p = reads[i];
                        int base = aligned_base(p, ref);
                        if (base < 0) continue;
                        std::string_view qname(bam_get_qname(p.b));
                        if (qname.empty() || qname == "*") continue;
                        size_t slot = std::hash<std::string_view>{}(qname) & mask;
                        while (table[slot].epoch == epoch && table[slot].qname != qname)
                            slot = (slot + 1) & mask;
                        auto& g = table[slot];
                        if (g.epoch != epoch) {
                            g = {qname, epoch, i, -1, base, -1, 1};
                        } else if (g.count == 1) {
                            g.second = i;
                            g.second_base = base;
                            g.count = 2;
                            pairs.push_back(slot);
                        } else {
                            ++g.count;
                        }
                    }
                    for (size_t slot : pairs) {
                        const auto& g = table[slot];
                        if (g.count != 2 ||
                            !valid_primary_mates(reads[g.first].b, reads[g.second].b)) {
                            amb_firsts.push_back(g.first);
                            continue;
                        }
                        if (g.first_base == g.second_base) continue;
                        if (!has_discordant) {
                            skip.assign(size_t(n), 0);
                            has_discordant = true;
                        }
                        skip[size_t(g.first)] = 1;
                        skip[size_t(g.second)] = 1;
                    }
                }
            }
            // HTSlib marks the discarded mate with Q0. At -Q0 distinguish
            // an actual overlap from a genuine zero-quality singleton.
            if (dedup && !opt.baseq) {
                mates.clear();
                for (int i = 0; i < n; ++i) {
                    if (has_discordant && skip[size_t(i)]) continue;
                    const auto& p = reads[i];
                    if (!(p.b->core.flag & BAM_FPROPER_PAIR) || p.is_del || p.is_refskip ||
                        p.qpos < 0 || p.qpos >= p.b->core.l_qseq)
                        continue;
                    auto [it, first] = mates.emplace(bam_get_qname(p.b), i);
                    if (!first && bam_get_qual(p.b)[p.qpos] > 0) it->second = i;
                }
            }
            int cutoff = (opt.max_depth && row.depth >= opt.max_depth) ? 0 : n;
            for (int i = 0; i < n; ++i) {
                if (has_discordant && skip[size_t(i)]) continue;
                const auto& p = reads[i];
                if (p.is_del || p.is_refskip || p.qpos < 0 || p.qpos >= p.b->core.l_qseq) continue;
                auto q = bam_get_qual(p.b)[p.qpos];
                if (q < opt.baseq) continue;
                if (!q && dedup && (p.b->core.flag & BAM_FPROPER_PAIR) &&
                    mates.at(bam_get_qname(p.b)) != i)
                    continue;
                int nt = bam_seqi(bam_get_seq(p.b), p.qpos);
                int base = nt ? seq_nt16_int[nt] : ref;
                if (base >= 4) continue;
                if (opt.max_depth && row.depth == opt.max_depth) {
                    state.masks[off] = CAP;
                    cutoff = i;
                    break;
                }
                if (row.depth == INT_MAX) throw runtime_error("sample depth exceeds integer range");
                ++row.depth;
                bool reverse = bam_is_rev(p.b);
                row.bases[base].add(reverse);
                if (opt.indels && base == ref) junction(p, pos, reverse, row);
            }
            if (!amb_firsts.empty()) {
                uint32_t amb_here = 0;
                for (int fi : amb_firsts) amb_here += uint32_t(fi < cutoff);
                state.ambiguous_col[size_t(off)] += amb_here;
            }
        }
        if (error) std::rethrow_exception(error);
        if (rc < 0) throw runtime_error("error reading pileup from " + handle.path);
    }
    void finish_counts(size_t len) {
        auto capped = std::count(state.masks.begin(), state.masks.end(), CAP);
        // Direct counts can overtake queued pileup reads. Only capped columns
        // need file-order replay. Keep the original counts everywhere else.
        if (capped && direct && pileup) {
            Pos first = tile.end, end = tile.begin;
            for (size_t j = 0; j < len; ++j) {
                if (state.masks[j] != CAP) continue;
                state.rows[j] = {};
                if (!state.ambiguous_col.empty()) state.ambiguous_col[j] = 0;
                first = std::min(first, tile.begin + Pos(j));
                end = tile.begin + j + 1;
            }
            for (auto it = state.indels.begin(); it != state.indels.end();) {
                if (state.masks[it->first.pos - tile.begin] == CAP)
                    it = state.indels.erase(it);
                else
                    ++it;
            }
            Reader replay(opt, tile, handle, state);
            replay.retry = true;
            replay.accumulate(first, end);
        }
        state.capped = capped;
        uint64_t amb_sum = 0;
        for (uint32_t v : state.ambiguous_col) amb_sum += v;
        state.ambiguous = amb_sum;
        for (size_t off = 0; off < len; ++off) {
            const auto& row = state.rows[off];
            if (!row.depth) continue;
            uint8_t mask = COVERED;
            for (int k = 0; k < 4; ++k) {
                int ao = row.bases[k].total();
                if (k != tile.bases[off] && (opt.all || (ao && ao >= opt.min_ao))) mask |= 1 << k;
            }
            state.masks[off] = mask;
        }
    }
};

template <class StateAt>
void emit_tile(const Tile& t, const Options& opt, size_t n_samp, StateAt state_at,
               const Pairs& pairs, const bcf_hdr_t* hdr, Writer& out, Workers& workers,
               Stats& stats) {
    // A byte per offset lets most positions exit before gathering a cohort.
    vector<uint8_t> masks(t.bases.size());
    std::set<Indel> events;
    for (size_t i = 0; i < n_samp; ++i) {
        const auto& s = state_at(i);
        for (size_t j = 0; j < masks.size(); ++j) masks[j] |= s.masks[j];
        for (const auto& [key, v] : s.indels) {
            auto j = key.pos - t.begin;
            if (v.total() >= opt.min_ao) {
                events.insert(key);
                masks[j] |= INDEL;
            }
        }
    }
    vector<size_t> positions;
    for (size_t j = 0; j < masks.size(); ++j) {
        stats.positions += bool(masks[j] & COVERED);
        if (masks[j] & (SNVS | INDEL)) positions.push_back(j);
    }
    struct Result {
        Stats stats;
        vector<Record> records;
    };
    // Bound the completed-but-unwritten records even under --all-snvs.
    const size_t batch = std::clamp<size_t>(32768 / n_samp, 1, 1024);
    const auto& all_events = events;
    for (size_t start = 0; start < positions.size(); start += batch) {
        vector<Result> results(std::min(batch, positions.size() - start));
        workers.each(results.size(), [&](size_t idx) {
            auto& result = results[idx];
            size_t j = positions[start + idx];
            Pos pos = t.begin + j;
            vector<Evidence> counts(n_samp);
            auto emit = [&](const Allele& a) {
                try {
                    auto rec = variant(opt, pairs, hdr, a, counts, result.stats);
                    if (rec) result.records.push_back(std::move(rec));
                } catch (const std::exception& e) {
                    throw runtime_error(t.ref.contigs[a.rid].first + ":" + std::to_string(pos + 1) +
                                        " " + a.ref + ">" + a.alt + ": " + e.what());
                }
            };
            for (size_t i = 0; i < n_samp; ++i) {
                const auto& row = state_at(i).rows[j];
                counts[i] = {row.depth, row.bases[t.bases[j]], {}};
            }
            for (int k : {0, 3, 1, 2}) {
                if (!(masks[j] & (1 << k))) continue;
                for (size_t i = 0; i < n_samp; ++i)
                    counts[i].alt = state_at(i).rows[j].bases[k];
                emit(t.allele(pos, 0, string(1, "ACGT"[k]), true));
            }
            if (masks[j] & INDEL) {
                auto it = all_events.lower_bound({pos, INT_MAX, {}});
                for (; it != all_events.end() && it->pos == pos; ++it) {
                    for (size_t i = 0; i < n_samp; ++i) {
                        const auto& s = state_at(i);
                        auto hit = s.indels.find(*it);
                        const auto& row = s.rows[j];
                        counts[i] = {row.junction_depth(), row.uninterrupted,
                                     hit == s.indels.end() ? Strand{} : hit->second};
                    }
                    emit(t.allele(pos, it->deletion, it->insertion));
                }
            }
        });
        for (auto& result : results) {
            stats.add(result.stats);
            for (auto& rec : result.records) {
                out.write(rec.get());
                ++stats.written;
            }
        }
    }
}

vector<pg::GenomicInterval> to_pg_intervals(const vector<Interval>& ivs) {
    vector<pg::GenomicInterval> out;
    out.reserve(ivs.size());
    for (const auto& iv : ivs) out.push_back({iv.rid, iv.begin, iv.end});
    return out;
}

string hash_target_sequence(Reference& ref, const vector<pg::GenomicInterval>& ivs) {
    pg::Sha256 h;
    for (const auto& iv : ivs) {
        int64_t clen = ref.contigs[size_t(iv.rid)].second;
        int64_t pad_beg = std::max<int64_t>(0, iv.begin - 3);
        int64_t pad_end = std::min<int64_t>(clen, iv.end + 3);
        string seq = ref.get(iv.rid, pad_beg, pad_end);
        for (char& c : seq) c = char(std::toupper(static_cast<unsigned char>(c)));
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

void verify_frozen_reference_and_targets(Reference& ref, const Options& o,
                                         const pg::LoadedBgArtifact& art,
                                         const vector<Interval>& req_intervals,
                                         bool same_cohort) {
    const auto& trained = art.model;
    auto interval_covered = [&](int32_t rid, int64_t beg, int64_t end) {
        auto it = std::upper_bound(
            trained.targets.begin(), trained.targets.end(),
            pg::GenomicInterval{rid, beg, std::numeric_limits<int64_t>::max()},
            [](const pg::GenomicInterval& a, const pg::GenomicInterval& x) {
                return a.rid != x.rid ? a.rid < x.rid : a.begin < x.begin;
            });
        if (it == trained.targets.begin()) return false;
        --it;
        return it->rid == rid && it->begin <= beg && end <= it->end;
    };

    if (!o.bed.empty()) {
        Options full_opt = o;
        full_opt.shard = 1;
        full_opt.shards = 1;
        full_opt.region.clear();
        auto full_ivs = to_pg_intervals(targets(full_opt, ref));
        if (same_cohort && full_ivs != trained.targets) {
            throw runtime_error("target BED intervals do not match --bg-model");
        }
        for (const auto& iv : full_ivs) {
            if (!interval_covered(iv.rid, iv.begin, iv.end)) {
                throw runtime_error("target BED interval " +
                                    ref.contigs[size_t(iv.rid)].first + ":" +
                                    std::to_string(iv.begin + 1) + "-" +
                                    std::to_string(iv.end) + " is not covered by --bg-model");
            }
        }
    }

    int64_t total_trained_span = 0;
    for (const auto& iv : trained.targets) total_trained_span += (iv.end - iv.begin);
    // For targeted panels up to 16 Mb, verify the full target + +-3 bp flanking sequence digest upfront.
    if (total_trained_span <= 16000000LL) {
        if (hash_target_sequence(ref, trained.targets) != trained.target_seq_sha256) {
            throw runtime_error(
                "reference target or flanking sequence bases do not match --bg-model");
        }
    }

    // For every queried interval (supporting arbitrary reference sizes with fast random access),
    // verify coordinate coverage and exact reference base, flanks, and homopolymer mask before output.
    for (const auto& iv : req_intervals) {
        if (!interval_covered(iv.rid, iv.begin, iv.end)) {
            throw runtime_error("target interval " + ref.contigs[size_t(iv.rid)].first + ":" +
                                std::to_string(iv.begin + 1) + "-" + std::to_string(iv.end) +
                                " is not covered by --bg-model");
        }
        int64_t clen = ref.contigs[size_t(iv.rid)].second;
        int64_t pad_beg = std::max<int64_t>(0, iv.begin - 3);
        int64_t pad_end = std::min<int64_t>(clen, iv.end + 3);
        string seq = ref.get(iv.rid, pad_beg, pad_end);
        auto bg_recs = pg::read_bg_locus_slice(art, iv.rid, iv.begin, iv.end);
        size_t bi = 0;
        for (int64_t pos = iv.begin; pos < iv.end; ++pos) {
            int64_t s_idx = pos - pad_beg;
            int rnt = pg::base_to_nt(seq[size_t(s_idx)]);
            if (rnt < 0) {
                if (bi < bg_recs.size() && bg_recs[bi].pos0 == pos) {
                    throw runtime_error("reference base at " +
                                        ref.contigs[size_t(iv.rid)].first + ":" +
                                        std::to_string(pos + 1) + " does not match --bg-model");
                }
                continue;
            }
            if (bi >= bg_recs.size() || bg_recs[bi].pos0 != pos) {
                throw runtime_error("reference coordinate " +
                                    ref.contigs[size_t(iv.rid)].first + ":" +
                                    std::to_string(pos + 1) +
                                    " is missing or mismatched in --bg-model");
            }
            const auto& br = bg_recs[bi++];
            int fl = (pos >= 1) ? pg::base_to_nt(seq[size_t(s_idx - 1)]) : -1;
            int fr = (pos + 1 < clen) ? pg::base_to_nt(seq[size_t(s_idx + 1)]) : -1;
            uint8_t exp_fl = (fl >= 0) ? uint8_t(fl) : 4;
            uint8_t exp_fr = (fr >= 0) ? uint8_t(fr) : 4;
            uint8_t exp_hp = 0;
            for (int b = 0; b < 4; ++b) {
                if (pg::homopolymer_run(seq, s_idx, "ACGT"[b]) >= 4) exp_hp |= uint8_t(1u << b);
            }
            if (br.ref_nt != uint8_t(rnt) || br.flank_l != exp_fl || br.flank_r != exp_fr ||
                br.hp_mask != exp_hp) {
                throw runtime_error("reference sequence or flanking context at " +
                                    ref.contigs[size_t(iv.rid)].first + ":" +
                                    std::to_string(pos + 1) + " does not match --bg-model");
            }
        }
        if (bi != bg_recs.size()) {
            throw runtime_error("unexpected background records in queried interval for --bg-model");
        }
    }
}

pg::PosMeta build_pos_meta(const Tile& t, Pos pos, uint16_t block_id) {
    pg::PosMeta pm;
    pm.rid = t.rid;
    pm.pos0 = pos;
    pm.block_id = block_id;
    size_t off = size_t(pos - t.begin);
    pm.ref_nt = t.bases[off];
    int64_t s_idx = pos - t.left;
    int fl = (s_idx >= 1) ? pg::base_to_nt(t.seq[size_t(s_idx - 1)]) : -1;
    int fr = (s_idx + 1 < int64_t(t.seq.size())) ? pg::base_to_nt(t.seq[size_t(s_idx + 1)]) : -1;
    pm.flank_l = fl >= 0 ? uint8_t(fl) : 4;
    pm.flank_r = fr >= 0 ? uint8_t(fr) : 4;
    uint8_t hpm = 0;
    for (int b = 0; b < 4; ++b) {
        if (pg::homopolymer_run(t.seq, s_idx, "ACGT"[b]) >= 4) hpm |= uint8_t(1u << b);
    }
    pm.hp_mask = hpm;
    string c7 = t.slice(pos - 3, pos) + "x" + t.slice(pos + 1, pos + 4);
    for (size_t i = 0; i < 7 && i < c7.size(); ++i) pm.cont7[i] = c7[i];
    pm.cont7[7] = '\0';
    return pm;
}

template <class OnTile>
void run_tile_batches(
    const Options& count_opt, Reference& ref, vector<Interval> intervals, vector<Sample>& samples,
    size_t& n_handles, size_t cache_bytes, Workers& workers, OnTile&& on_tile) {
    const size_t n_samp = samples.size();
    std::vector<std::array<std::mutex, 3>> handle_mtx(n_samp);
    const Pos span = std::clamp<Pos>((64LL << 20) / (sizeof(Row) * n_samp), 256, 65536);
    const size_t max_tiles = count_opt.threads > 1 ? 64 : 1;
    bool extra_opened = false;

    for (size_t i = 0; i < intervals.size();) {
        vector<Tile> batch_tiles;
        batch_tiles.reserve(max_tiles);
        Pos sum_bases = 0;
        while (i < intervals.size() && batch_tiles.size() < max_tiles) {
            auto r = intervals[i];
            Pos end = std::min(r.end, r.begin + span);
            size_t last = i;
            while (last + 1 < intervals.size()) {
                auto next = intervals[last + 1];
                if (next.rid != r.rid || next.begin >= r.begin + span || next.begin > end + 2048)
                    break;
                ++last;
                end = std::min(next.end, r.begin + span);
            }
            Pos tile_len = end - r.begin;
            if (!batch_tiles.empty() && sum_bases + tile_len > span) break;
            batch_tiles.emplace_back(ref, intervals, i, last, r.begin, end);
            sum_bases += tile_len;
            if (end < intervals[last].end) {
                intervals[last].begin = end;
                i = last;
            } else {
                i = last + 1;
            }
        }
        const size_t nt = batch_tiles.size();
        if (nt == 1) {
            const Tile& t = batch_tiles[0];
            workers.each(n_samp, [&](size_t si) {
                Reader(count_opt, t, samples[si].handles[0], samples[si].state).count();
            });
            for (size_t si = 0; si < n_samp; ++si) {
                samples[si].capped += samples[si].state.capped;
                samples[si].ambiguous += samples[si].state.ambiguous;
            }
            on_tile(t, [&](size_t si) -> const SlotState& { return samples[si].state; });
        } else {
            for (auto& s : samples) s.state = {};
            if (!extra_opened && n_handles > 1) {
                for (size_t h = 1; h < n_handles; ++h) {
                    size_t opened = 0;
                    bool exhausted = false;
                    for (size_t si = 0; si < n_samp; ++si) {
                        errno = 0;
                        try {
                            samples[si].handles[h].open(count_opt, samples[si].path, false,
                                                        cache_bytes);
                            ++opened;
                        } catch (...) {
                            if (errno == EMFILE || errno == ENFILE) {
                                exhausted = true;
                                break;
                            }
                            for (size_t k = 0; k <= opened && k < n_samp; ++k)
                                samples[k].close_from(h);
                            throw;
                        }
                    }
                    if (exhausted) {
                        for (size_t k = 0; k < n_samp; ++k) samples[k].close_from(h);
                        n_handles = h;
                        break;
                    }
                }
                extra_opened = true;
            }
            vector<SlotState> grid(nt * n_samp);
            struct Task {
                size_t ti, si, len;
            };
            vector<Task> tasks;
            tasks.reserve(nt * n_samp);
            for (size_t ti = 0; ti < nt; ++ti) {
                size_t len = batch_tiles[ti].bases.size();
                for (size_t si = 0; si < n_samp; ++si) tasks.push_back({ti, si, len});
            }
            std::stable_sort(tasks.begin(), tasks.end(),
                             [](const Task& a, const Task& b) { return a.len > b.len; });
            workers.each(tasks.size(), [&](size_t idx) {
                const auto& task = tasks[idx];
                size_t ti = task.ti, si = task.si;
                size_t chosen = ti % n_handles;
                std::unique_lock<std::mutex> lock;
                for (size_t h = 0; h < n_handles; ++h) {
                    std::unique_lock<std::mutex> attempt(handle_mtx[si][h], std::try_to_lock);
                    if (attempt.owns_lock()) {
                        chosen = h;
                        lock = std::move(attempt);
                        break;
                    }
                }
                if (!lock.owns_lock()) lock = std::unique_lock<std::mutex>(handle_mtx[si][chosen]);
                Reader(count_opt, batch_tiles[ti], samples[si].handles[chosen],
                       grid[ti * n_samp + si])
                    .count();
            });
            for (size_t ti = 0; ti < nt; ++ti) {
                for (size_t si = 0; si < n_samp; ++si) {
                    samples[si].capped += grid[ti * n_samp + si].capped;
                    samples[si].ambiguous += grid[ti * n_samp + si].ambiguous;
                }
                on_tile(batch_tiles[ti],
                        [&](size_t si) -> const SlotState& { return grid[ti * n_samp + si]; });
                for (size_t si = 0; si < n_samp; ++si) grid[ti * n_samp + si] = {};
            }
        }
    }
}

struct CandIndel {
    int32_t rid = 0;
    int64_t pos0 = 0;
    Allele allele;
    vector<Evidence> counts;
};

template <class StateAt>
void append_tile_to_panel(const Tile& t, const Options& opt, const pg::BlockPlan& bplan,
                          size_t n_samp, StateAt state_at, pg::PanelCounts& panel,
                          vector<CandIndel>& indels, Stats& stats) {
    const size_t len = t.bases.size();
    for (size_t off = 0; off < len; ++off) {
        bool any_cov = false;
        for (size_t si = 0; si < n_samp; ++si) {
            if (state_at(si).rows[off].depth > 0) {
                any_cov = true;
                break;
            }
        }
        if (any_cov) ++stats.positions;
        uint8_t rnt = t.bases[off];
        if (rnt >= 4) continue;
        Pos pos = t.begin + Pos(off);
        int blk = bplan.block_of(t.rid, pos);
        if (blk < 0)
            throw runtime_error("target coordinate outside partitioned PG blocks: " +
                                t.ref.contigs[size_t(t.rid)].first + ":" +
                                std::to_string(pos + 1));
        pg::checked_panel_positions(panel.positions.size() + 1);
        pg::PosMeta pm = build_pos_meta(t, pos, uint16_t(blk));
        pm.alt_begin =
            pg::checked_csr_offset(panel.alt_cells.size(), 0, "PG panel alternate cell count");
        size_t base_off = panel.positions.size() * n_samp;
        panel.base_cells.resize(base_off + n_samp);
        for (size_t si = 0; si < n_samp; ++si) {
            const auto& row = state_at(si).rows[off];
            panel.base_cells[base_off + si] = {row.depth, row.bases[rnt].plus,
                                               row.bases[rnt].minus};
            for (int ant = 0; ant < 4; ++ant) {
                if (ant == int(rnt)) continue;
                const auto& st = row.bases[ant];
                if (st.plus + st.minus > 0) {
                    panel.alt_cells.push_back(
                        {uint16_t(si), uint8_t(ant), 0, st.plus, st.minus});
                }
            }
        }
        pm.alt_end =
            pg::checked_csr_offset(panel.alt_cells.size(), 0, "PG panel alternate cell count");
        panel.positions.push_back(pm);
    }

    if (opt.indels) {
        std::set<Indel> events;
        for (size_t si = 0; si < n_samp; ++si) {
            const auto& s = state_at(si);
            for (const auto& [key, v] : s.indels) {
                if (v.total() >= opt.min_ao) events.insert(key);
            }
        }
        for (const auto& ev : events) {
            size_t off = size_t(ev.pos - t.begin);
            CandIndel ci;
            ci.rid = t.rid;
            ci.pos0 = ev.pos;
            ci.allele = t.allele(ev.pos, ev.deletion, ev.insertion);
            ci.counts.resize(n_samp);
            for (size_t si = 0; si < n_samp; ++si) {
                const auto& s = state_at(si);
                auto hit = s.indels.find(ev);
                const auto& row = s.rows[off];
                ci.counts[si] = {row.junction_depth(), row.uninterrupted,
                                 hit == s.indels.end() ? Strand{} : hit->second};
            }
            indels.push_back(std::move(ci));
        }
    }
}

void score_panel_positions(
    const Options& o, const Reference& ref, const Pairs& pairs,
    const vector<string>& sample_donors, const pg::TrainedPgModel& trained,
    const pg::PanelCounts& panel, const vector<CandIndel>& indels,
    const vector<int>& target_excl_unit,
    const vector<double>& target_mult_bm, // [sample * n_blocks * 12 + b * 12 + m]
    bool use_artifact_bg, const pg::LoadedBgArtifact* art, const bcf_hdr_t* hdr, Writer& out,
    Workers& workers, Stats& stats) {
    const size_t n_samp = panel.n_samples;
    const size_t n_pos = panel.positions.size();
    const size_t n_bg_libs = trained.cohort.bg_lib_to_sample.size();

    // Collect candidate SNV position indices (covered positions with >= 1 candidate alt or --all-snvs)
    vector<size_t> cand_pos;
    for (size_t p = 0; p < n_pos; ++p) {
        const auto& pm = panel.positions[p];
        const auto* row = &panel.base_cells[p * n_samp];
        bool cov = false;
        for (size_t s = 0; s < n_samp; ++s)
            if (row[s].dp > 0) {
                cov = true;
                break;
            }
        if (!cov) continue;
        if (o.all) {
            cand_pos.push_back(p);
            continue;
        }
        bool has_alt = false;
        for (uint32_t ai = pm.alt_begin; ai < pm.alt_end; ++ai) {
            const auto& ac = panel.alt_cells[ai];
            int32_t ao = ac.plus + ac.minus;
            if (ao >= o.min_ao) {
                has_alt = true;
                break;
            }
        }
        if (has_alt) cand_pos.push_back(p);
    }

    // If use_artifact_bg, load indexed background locus records for the candidate SNV ranges per contig
    std::unordered_map<uint64_t, pg::BgLocusRecord> bg_lookup;
    auto make_key = [](int32_t rid, int64_t pos0) -> uint64_t {
        return (uint64_t(uint32_t(rid)) << 40) | (uint64_t(pos0) & ((1ULL << 40) - 1));
    };
    if (use_artifact_bg && !cand_pos.empty()) {
        size_t i = 0;
        while (i < cand_pos.size()) {
            int32_t rid = panel.positions[cand_pos[i]].rid;
            int64_t p_lo = panel.positions[cand_pos[i]].pos0;
            size_t j = i;
            while (j < cand_pos.size() && panel.positions[cand_pos[j]].rid == rid) ++j;
            int64_t p_hi = panel.positions[cand_pos[j - 1]].pos0 + 1;
            auto slice = pg::read_bg_locus_slice(*art, rid, p_lo, p_hi);
            for (auto& rec : slice) bg_lookup.emplace(make_key(rec.rid, rec.pos0), std::move(rec));
            i = j;
        }
    }

    // Merge SNV candidate positions and candidate indels in strict coordinate order
    constexpr size_t NO_SNV_POS = std::numeric_limits<size_t>::max();
    struct SiteWork {
        int32_t rid = 0;
        int64_t pos0 = 0;
        size_t snv_pos_idx = NO_SNV_POS;
        size_t indel_begin = 0;
        size_t indel_end = 0;
    };
    vector<SiteWork> works;
    works.reserve(cand_pos.size() + indels.size());
    size_t si_cur = 0, ii_cur = 0;
    while (si_cur < cand_pos.size() || ii_cur < indels.size()) {
        bool take_snv = false, take_ind = false;
        int32_t rid = 0;
        int64_t pos0 = 0;
        if (si_cur < cand_pos.size() && ii_cur < indels.size()) {
            const auto& pm = panel.positions[cand_pos[si_cur]];
            const auto& ci = indels[ii_cur];
            if (pm.rid < ci.rid || (pm.rid == ci.rid && pm.pos0 < ci.pos0)) {
                take_snv = true;
                rid = pm.rid;
                pos0 = pm.pos0;
            } else if (ci.rid < pm.rid || (ci.rid == pm.rid && ci.pos0 < pm.pos0)) {
                take_ind = true;
                rid = ci.rid;
                pos0 = ci.pos0;
            } else {
                take_snv = true;
                take_ind = true;
                rid = pm.rid;
                pos0 = pm.pos0;
            }
        } else if (si_cur < cand_pos.size()) {
            const auto& pm = panel.positions[cand_pos[si_cur]];
            take_snv = true;
            rid = pm.rid;
            pos0 = pm.pos0;
        } else {
            const auto& ci = indels[ii_cur];
            take_ind = true;
            rid = ci.rid;
            pos0 = ci.pos0;
        }
        SiteWork sw;
        sw.rid = rid;
        sw.pos0 = pos0;
        if (take_snv) sw.snv_pos_idx = cand_pos[si_cur++];
        if (take_ind) {
            sw.indel_begin = ii_cur;
            while (ii_cur < indels.size() && indels[ii_cur].rid == rid &&
                   indels[ii_cur].pos0 == pos0) {
                ++ii_cur;
            }
            sw.indel_end = ii_cur;
        }
        works.push_back(sw);
    }

    struct Result {
        Stats stats;
        vector<Record> records;
    };
    const size_t batch = std::clamp<size_t>(32768 / std::max<size_t>(1, n_samp), 1, 1024);
    for (size_t start = 0; start < works.size(); start += batch) {
        vector<Result> results(std::min(batch, works.size() - start));
        workers.each(results.size(), [&](size_t idx) {
            auto& result = results[idx];
            const auto& sw = works[start + idx];

            if (sw.snv_pos_idx != NO_SNV_POS) {
                size_t p = sw.snv_pos_idx;
                const auto& pm = panel.positions[p];
                const auto* row = &panel.base_cells[p * n_samp];

                uint8_t alt_mask = 0;
                std::array<vector<Strand>, 4> sample_alts;
                if (o.all) {
                    for (int k = 0; k < 4; ++k)
                        if (k != int(pm.ref_nt)) alt_mask |= uint8_t(1u << k);
                }
                for (uint32_t ai = pm.alt_begin; ai < pm.alt_end; ++ai) {
                    const auto& ac = panel.alt_cells[ai];
                    if (ac.alt_nt >= 4) continue;
                    if (sample_alts[ac.alt_nt].empty()) sample_alts[ac.alt_nt].assign(n_samp, {});
                    sample_alts[ac.alt_nt][ac.sample] = {ac.plus, ac.minus};
                    if (ac.plus + ac.minus >= o.min_ao) alt_mask |= uint8_t(1u << ac.alt_nt);
                }
                if (alt_mask) {
                    vector<int32_t> bg_dp(n_bg_libs, 0), bg_ao(n_bg_libs, 0);
                    const pg::BgLocusRecord* bg_rec = nullptr;
                    if (use_artifact_bg) {
                        auto it = bg_lookup.find(make_key(pm.rid, pm.pos0));
                        if (it == bg_lookup.end()) {
                            throw runtime_error("target coordinate " +
                                                ref.contigs[size_t(pm.rid)].first + ":" +
                                                std::to_string(pm.pos0 + 1) +
                                                " is not covered by --bg-model");
                        }
                        bg_rec = &it->second;
                        bg_dp = bg_rec->bg_dp;
                    } else {
                        for (size_t k = 0; k < n_bg_libs; ++k)
                            bg_dp[k] = row[size_t(trained.cohort.bg_lib_to_sample[k])].dp;
                    }

                    vector<Evidence> counts(n_samp);
                    vector<int32_t> t_dp(n_samp), t_ao(n_samp);
                    vector<double> t_smult(n_samp, 1.0);
                    for (size_t s = 0; s < n_samp; ++s) {
                        counts[s] = {row[s].dp, {row[s].ref_plus, row[s].ref_minus}, {}};
                        t_dp[s] = row[s].dp;
                    }

                    char left_ch = (pm.flank_l < 4) ? "ACGT"[pm.flank_l] : 'N';
                    char right_ch = (pm.flank_r < 4) ? "ACGT"[pm.flank_r] : 'N';
                    int hp_ref = (pm.hp_mask & (1u << pm.ref_nt)) ? 4 : 1;
                    string ref_s(1, "ACGT"[pm.ref_nt]);
                    string cont_s(pm.cont7);

                    vector<pg::AlleleSampleScore> pg_scores;
                    string ctx_label, prior_label;
                    for (int k : {0, 3, 1, 2}) {
                        if (!(alt_mask & (1u << k))) continue;
                        std::fill(bg_ao.begin(), bg_ao.end(), 0);
                        if (use_artifact_bg) {
                            for (auto [k_idx, ao_val] : bg_rec->bg_alt[size_t(k)])
                                bg_ao[k_idx] = ao_val;
                        } else if (!sample_alts[size_t(k)].empty()) {
                            for (size_t bl = 0; bl < n_bg_libs; ++bl) {
                                int s_idx = trained.cohort.bg_lib_to_sample[bl];
                                bg_ao[bl] = sample_alts[size_t(k)][size_t(s_idx)].total();
                            }
                        }
                        for (size_t s = 0; s < n_samp; ++s) {
                            Strand as = sample_alts[size_t(k)].empty() ? Strand{}
                                                                       : sample_alts[size_t(k)][s];
                            counts[s].alt = as;
                            t_ao[s] = as.total();
                        }
                        int hp_alt = (pm.hp_mask & (1u << k)) ? 4 : 0;
                        int sub6 = 0;
                        int ctx = pg::encode_snv_ctx192(left_ch, pm.ref_nt, k, right_ch,
                                                        std::max(hp_ref, hp_alt), sub6);
                        int sub12 = pg::encode_subst12(pm.ref_nt, k);
                        for (size_t s = 0; s < n_samp; ++s) {
                            t_smult[s] = target_mult_bm[(s * size_t(trained.n_blocks) +
                                                         size_t(pm.block_id)) *
                                                            pg::N_SUB12 +
                                                        size_t(sub12)];
                        }

                        pg::score_snv_allele(trained, o, pm.block_id, pm.ref_nt, k, ctx,
                                             bg_dp.data(), bg_ao.data(), n_samp, t_dp.data(),
                                             t_ao.data(), target_excl_unit.data(), t_smult.data(),
                                             pg_scores, ctx_label, &prior_label);

                        Allele al{pm.rid, pm.pos0, ref_s, string(1, "ACGT"[k]), cont_s};
                        try {
                            auto rec = pg_variant(o, pairs, sample_donors, hdr, al, counts,
                                                  pg_scores, ctx_label, prior_label, result.stats);
                            if (rec) result.records.push_back(std::move(rec));
                        } catch (const std::exception& e) {
                            throw runtime_error(ref.contigs[size_t(al.rid)].first + ":" +
                                                std::to_string(pm.pos0 + 1) + " " + al.ref + ">" +
                                                al.alt + ": " + e.what());
                        }
                    }
                }
            }

            for (size_t ii = sw.indel_begin; ii < sw.indel_end; ++ii) {
                const auto& ci = indels[ii];
                try {
                    auto rec =
                        variant(o, pairs, hdr, ci.allele, ci.counts, result.stats, &sample_donors);
                    if (rec) result.records.push_back(std::move(rec));
                } catch (const std::exception& e) {
                    throw runtime_error(ref.contigs[size_t(ci.rid)].first + ":" +
                                        std::to_string(ci.pos0 + 1) + " " + ci.allele.ref + ">" +
                                        ci.allele.alt + ": " + e.what());
                }
            }
        });
        for (auto& result : results) {
            stats.add(result.stats);
            for (auto& rec : result.records) {
                out.write(rec.get());
                ++stats.written;
            }
        }
    }
}

Stats call_pg(const Options& o, BgzfPool& io, Workers& workers, int compute_threads,
              size_t n_handles, size_t cache_bytes, Reference& ref, vector<Interval>& intervals,
              vector<Sample>& samples, const vector<string>& names, const Pairs& pairs) {
    const size_t n_samp = samples.size();
    Options count_opt = o;

    vector<std::pair<int, int>> raw_pairs;
    raw_pairs.reserve(pairs.size());
    for (auto p : pairs) raw_pairs.push_back({p.tumor, p.normal});

    Stats stats;

    // Path 1: Live cohort fitting (unsharded, no --bg-model)
    if (o.bg_model.empty()) {
        auto pg_targets = to_pg_intervals(intervals);
        auto bplan = pg::partition_blocks(pg_targets, false);
        auto cohort = pg::build_cohort_grouping(names, o.bg_unit, o.donor_map, raw_pairs,
                                                o.bg_samples, nullptr);
        const int n_bg_units = int(cohort.bg_unit_names.size());
        if (n_bg_units < o.min_bg_donors) {
            throw runtime_error("need at least " + std::to_string(o.min_bg_donors) +
                                " distinct background " +
                                (o.bg_unit == BgUnit::Donor ? "donors" : "libraries") +
                                ", found " + std::to_string(n_bg_units));
        }
        if (o.model == CallingModel::PgLodo && n_bg_units < 10 && !o.quiet) {
            std::cerr << "needlestack: warning: fewer than 10 background units (" << n_bg_units
                      << "); hard-gating PG multipliers to s=1\n";
        }
        string tseq_sha = hash_target_sequence(ref, pg_targets);

        pg::PanelCounts panel;
        panel.n_samples = n_samp;
        vector<CandIndel> indels;
        run_tile_batches(count_opt, ref, intervals, samples, n_handles, cache_bytes, workers,
                         [&](const Tile& t, auto state_at) {
                             append_tile_to_panel(t, count_opt, bplan, n_samp, state_at, panel,
                                                  indels, stats);
                         });

        auto trained = pg::fit_panel_model(o, ref.contigs, tseq_sha, pg_targets, bplan, cohort,
                                           panel, !o.export_bg_model.empty(), compute_threads);
        if (!o.export_bg_model.empty()) pg::export_bg_model(o, trained, panel);

        auto hdr = call_header(o, ref.contigs, names);
        Writer out(o, hdr.get(), io);
        score_panel_positions(o, ref, pairs, trained.cohort.donor_names, trained, panel, indels,
                              trained.cohort.sample_excl_unit, trained.cohort_sample_mult, false,
                              nullptr, hdr.get(), out, workers, stats);
        for (const auto& s : samples) {
            stats.capped += s.capped;
            stats.ambiguous_overlaps += s.ambiguous;
        }
        out.finish();
        return stats;
    }

    // Path 2: Frozen --bg-model scoring (Mode 1 same-cohort sharded/region OR Mode 2 standalone)
    auto art = pg::load_bg_model_metadata(o, ref.contigs);
    const auto& trained = art.model;
    const int n_blocks = trained.n_blocks;

    auto fplan = pg::resolve_frozen_targets(trained, o, names, raw_pairs);
    verify_frozen_reference_and_targets(ref, o, art, intervals, fplan.same_cohort);

    if (fplan.same_cohort) {
        // Stream tile-by-tile in bounded memory for Mode 1 same-cohort sharded/region calling
        auto hdr = call_header(o, ref.contigs, names);
        Writer out(o, hdr.get(), io);
        run_tile_batches(
            count_opt, ref, intervals, samples, n_handles, cache_bytes, workers,
            [&](const Tile& t, auto state_at) {
                pg::PanelCounts tile_panel;
                tile_panel.n_samples = n_samp;
                vector<CandIndel> tile_indels;
                append_tile_to_panel(t, count_opt, trained.block_plan, n_samp, state_at, tile_panel,
                                     tile_indels, stats);
                score_panel_positions(o, ref, pairs, fplan.donor_names, trained, tile_panel,
                                      tile_indels, fplan.target_excl_unit,
                                      trained.cohort_sample_mult, false, nullptr, hdr.get(), out,
                                      workers, stats);
            });
        for (const auto& s : samples) {
            stats.capped += s.capped;
            stats.ambiguous_overlaps += s.ambiguous;
        }
        out.finish();
        return stats;
    }

    // Mode 2: Standalone reference-panel scoring using indexed .counts.gz
    std::unordered_map<string, size_t> cohort_sample_to_idx;
    for (size_t c = 0; c < trained.cohort.sample_names.size(); ++c)
        cohort_sample_to_idx[trained.cohort.sample_names[c]] = c;

    vector<double> target_mult(n_samp * size_t(n_blocks) * pg::N_SUB12, 1.0);
    if (o.model == CallingModel::PgLodo) {
        for (size_t s = 0; s < n_samp; ++s) {
            auto cs_it = cohort_sample_to_idx.find(names[s]);
            if (cs_it != cohort_sample_to_idx.end()) {
                size_t cidx = cs_it->second;
                for (int b = 0; b < n_blocks; ++b)
                    for (int m = 0; m < pg::N_SUB12; ++m)
                        target_mult[(s * size_t(n_blocks) + size_t(b)) * pg::N_SUB12 + size_t(m)] =
                            trained.cohort_mult(cidx, b, m);
            }
        }
    }

    if (!fplan.unlisted_samples.empty() && o.model == CallingModel::PgLodo) {
        auto req_ivs = to_pg_intervals(intervals);
        if (o.shards > 1 || !o.region.empty() || req_ivs != trained.targets) {
            throw runtime_error("standalone --model pg-lodo for external samples not in "
                                "--bg-model requires full-panel targets (no --shard or --region); "
                                "use --model pg-lodo-m2 or export a combined cohort model");
        }
        pg::PanelCounts panel;
        panel.n_samples = n_samp;
        vector<CandIndel> indels;
        run_tile_batches(count_opt, ref, intervals, samples, n_handles, cache_bytes, workers,
                         [&](const Tile& t, auto state_at) {
                             append_tile_to_panel(t, count_opt, trained.block_plan, n_samp,
                                                  state_at, panel, indels, stats);
                         });
        pg::fit_frozen_external_multipliers(art, panel, fplan, target_mult, compute_threads);

        auto hdr = call_header(o, ref.contigs, names);
        Writer out(o, hdr.get(), io);
        score_panel_positions(o, ref, pairs, fplan.donor_names, trained, panel, indels,
                              fplan.target_excl_unit, target_mult, true, &art, hdr.get(), out,
                              workers, stats);
        for (const auto& s : samples) {
            stats.capped += s.capped;
            stats.ambiguous_overlaps += s.ambiguous;
        }
        out.finish();
        return stats;
    }

    // Stream tile-by-tile in bounded memory for Mode 2 (--model pg-lodo-m2 or known panel samples)
    auto hdr = call_header(o, ref.contigs, names);
    Writer out(o, hdr.get(), io);
    run_tile_batches(
        count_opt, ref, intervals, samples, n_handles, cache_bytes, workers,
        [&](const Tile& t, auto state_at) {
            pg::PanelCounts tile_panel;
            tile_panel.n_samples = n_samp;
            vector<CandIndel> tile_indels;
            append_tile_to_panel(t, count_opt, trained.block_plan, n_samp, state_at, tile_panel,
                                 tile_indels, stats);
            score_panel_positions(o, ref, pairs, fplan.donor_names, trained, tile_panel,
                                  tile_indels, fplan.target_excl_unit, target_mult, true, &art,
                                  hdr.get(), out, workers, stats);
        });
    for (const auto& s : samples) {
        stats.capped += s.capped;
        stats.ambiguous_overlaps += s.ambiguous;
    }
    out.finish();
    return stats;
}
} // namespace

Stats call(const Options& o) {
    pg::validate_output_destinations(o);
    BgzfPool io;
    int compute_threads = io.configure(o);
    Workers workers(compute_threads);
    const size_t n_samp = o.files.size();
    if (o.model == CallingModel::Compat) check_samples(n_samp, o.quiet);
    size_t n_handles =
        o.threads > 1 ? std::clamp<size_t>((2 * size_t(o.threads) + n_samp - 1) / n_samp, 1, 3) : 1;
    raise_descriptor_limit(n_samp, o.threads, n_handles);
    // HTSlib probaln_glocal initializes a shared Phred lookup table on
    // first use. Finish that once before any worker needs uncached BAQ.
    if (o.baq && o.threads > 1) {
        const uint8_t bases[]{0, 1, 2, 3};
        const probaln_par_t defaults{.001f, .1f, 7};
        if (probaln_glocal(bases, 4, bases, 4, nullptr, &defaults, nullptr, nullptr) == INT_MIN)
            throw runtime_error("cannot initialize base alignment quality calculation");
    }
    Reference ref(o.reference);
    auto intervals = targets(o, ref);
    vector<Sample> samples(n_samp);
    size_t initial_cache = handle_cache_bytes(n_samp * n_handles);
    workers.each(n_samp, [&](size_t i) { samples[i].open(o, o.files[i], initial_cache); });
    size_t n_cram =
        std::count_if(samples.begin(), samples.end(), [](const Sample& s) { return s.handles[0].is_cram; });
    n_handles = cap_handles_to_descriptors(n_samp, n_cram, o.threads, n_handles);
    size_t cache_bytes = handle_cache_bytes(n_samp * n_handles);
    if (cache_bytes != initial_cache) {
        for (auto& s : samples)
            if (cache_bytes) hts_set_cache_size(s.handles[0].stream.get(), int(cache_bytes));
    }
    vector<string> names;
    std::set<string> seen;
    for (auto& sample : samples) {
        if (!seen.insert(sample.name).second) throw runtime_error("duplicate sample " + sample.name);
        names.push_back(sample.name);
    }
    auto pairs = read_pairs(o.pairs, names);
    if (o.model != CallingModel::Compat) {
        return call_pg(o, io, workers, compute_threads, n_handles, cache_bytes, ref, intervals,
                       samples, names, pairs);
    }
    auto hdr = call_header(o, ref.contigs, names);
    Writer out(o, hdr.get(), io);
    Stats stats;
    std::vector<std::array<std::mutex, 3>> handle_mtx(n_samp);
    const Pos span = std::clamp<Pos>((64LL << 20) / (sizeof(Row) * n_samp), 256, 65536);
    const size_t max_tiles = o.threads > 1 ? 64 : 1;
    bool extra_opened = false;
    for (size_t i = 0; i < intervals.size();) {
        vector<Tile> batch_tiles;
        batch_tiles.reserve(max_tiles);
        Pos sum_bases = 0;
        while (i < intervals.size() && batch_tiles.size() < max_tiles) {
            auto r = intervals[i];
            Pos end = std::min(r.end, r.begin + span);
            size_t last = i;
            while (last + 1 < intervals.size()) {
                auto next = intervals[last + 1];
                if (next.rid != r.rid || next.begin >= r.begin + span || next.begin > end + 2048) break;
                ++last;
                end = std::min(next.end, r.begin + span);
            }
            Pos tile_len = end - r.begin;
            if (!batch_tiles.empty() && sum_bases + tile_len > span) break;
            batch_tiles.emplace_back(ref, intervals, i, last, r.begin, end);
            sum_bases += tile_len;
            if (end < intervals[last].end) {
                intervals[last].begin = end;
                i = last;
            } else
                i = last + 1;
        }
        const size_t nt = batch_tiles.size();
        if (nt == 1) {
            const Tile& t = batch_tiles[0];
            workers.each(n_samp, [&](size_t si) {
                Reader(o, t, samples[si].handles[0], samples[si].state).count();
            });
            for (size_t si = 0; si < n_samp; ++si) {
                samples[si].capped += samples[si].state.capped;
                samples[si].ambiguous += samples[si].state.ambiguous;
            }
            emit_tile(
                t, o, n_samp, [&](size_t si) -> const SlotState& { return samples[si].state; }, pairs,
                hdr.get(), out, workers, stats);
        } else {
            for (auto& s : samples) s.state = {};
            if (!extra_opened && n_handles > 1) {
                for (size_t h = 1; h < n_handles; ++h) {
                    size_t opened = 0;
                    bool exhausted = false;
                    for (size_t si = 0; si < n_samp; ++si) {
                        errno = 0;
                        try {
                            samples[si].handles[h].open(o, samples[si].path, false, cache_bytes);
                            ++opened;
                        } catch (...) {
                            if (errno == EMFILE || errno == ENFILE) {
                                exhausted = true;
                                break;
                            }
                            for (size_t k = 0; k <= opened && k < n_samp; ++k) samples[k].close_from(h);
                            throw;
                        }
                    }
                    if (exhausted) {
                        for (size_t k = 0; k < n_samp; ++k) samples[k].close_from(h);
                        n_handles = h;
                        break;
                    }
                }
                extra_opened = true;
            }
            vector<SlotState> grid(nt * n_samp);
            struct Task {
                size_t ti, si, len;
            };
            vector<Task> tasks;
            tasks.reserve(nt * n_samp);
            for (size_t ti = 0; ti < nt; ++ti) {
                size_t len = batch_tiles[ti].bases.size();
                for (size_t si = 0; si < n_samp; ++si) tasks.push_back({ti, si, len});
            }
            std::stable_sort(tasks.begin(), tasks.end(),
                             [](const Task& a, const Task& b) { return a.len > b.len; });
            workers.each(tasks.size(), [&](size_t idx) {
                const auto& task = tasks[idx];
                size_t ti = task.ti, si = task.si;
                size_t chosen = ti % n_handles;
                std::unique_lock<std::mutex> lock;
                for (size_t h = 0; h < n_handles; ++h) {
                    std::unique_lock<std::mutex> attempt(handle_mtx[si][h], std::try_to_lock);
                    if (attempt.owns_lock()) {
                        chosen = h;
                        lock = std::move(attempt);
                        break;
                    }
                }
                if (!lock.owns_lock()) lock = std::unique_lock<std::mutex>(handle_mtx[si][chosen]);
                Reader(o, batch_tiles[ti], samples[si].handles[chosen], grid[ti * n_samp + si]).count();
            });
            for (size_t ti = 0; ti < nt; ++ti) {
                for (size_t si = 0; si < n_samp; ++si) {
                    samples[si].capped += grid[ti * n_samp + si].capped;
                    samples[si].ambiguous += grid[ti * n_samp + si].ambiguous;
                }
                emit_tile(
                    batch_tiles[ti], o, n_samp,
                    [&](size_t si) -> const SlotState& { return grid[ti * n_samp + si]; }, pairs,
                    hdr.get(), out, workers, stats);
                for (size_t si = 0; si < n_samp; ++si) grid[ti * n_samp + si] = {};
            }
        }
    }
    for (auto& sample : samples) {
        stats.capped += sample.capped;
        stats.ambiguous_overlaps += sample.ambiguous;
    }
    out.finish();
    return stats;
}
} // namespace ns
