#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <limits>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

// A small, self-contained mapper.  The index uses canonical two-bit words;
// the index entries are sorted so that lookup does not require a large hash
// table (which matters for the larger evaluation references).

struct Hit {
    uint64_t key;
    uint64_t loc; // contig in the high bits, reference position and strand below
    bool operator<(const Hit& x) const {
        return key < x.key || (key == x.key && loc < x.loc);
    }
};

struct Kmer {
    uint64_t key;
    int pos;
    int strand;
};

struct Accum {
    int support = 0;
    int64_t sum_start = 0;
    int64_t first_start = 0;
};

struct Candidate {
    int cid = -1;
    int strand = 0;
    int64_t start = 0;
    int support = 0;
    int quality = 0;
    int matches = 0;
    int score = std::numeric_limits<int>::min();
};

struct Result {
    bool mapped = false;
    int cid = -1;
    int strand = 0;
    int64_t start = 0;
    int mapq = 0;
    bool proper = false;
    int score = std::numeric_limits<int>::min();
    int support = 0;
    int second_score = std::numeric_limits<int>::min();
    std::vector<Candidate> alternatives;
};

static inline uint8_t base_code(char c) {
    switch (c) {
        case 'A': case 'a': return 0;
        case 'C': case 'c': return 1;
        case 'G': case 'g': return 2;
        case 'T': case 't': return 3;
        default: return 4;
    }
}

static inline char comp_base(char c) {
    switch (c) {
        case 'A': case 'a': return 'T';
        case 'C': case 'c': return 'G';
        case 'G': case 'g': return 'C';
        case 'T': case 't': return 'A';
        default: return 'N';
    }
}

static std::string reverse_complement(const std::string& s) {
    std::string r(s.size(), 'N');
    for (size_t i = 0; i < s.size(); ++i) r[s.size() - 1 - i] = comp_base(s[i]);
    return r;
}

static inline uint64_t loc_encode(int cid, uint32_t pos, int strand) {
    return (uint64_t(cid) << 33) | (uint64_t(pos) << 1) | uint64_t(strand);
}
static inline int loc_contig(uint64_t x) { return int(x >> 33); }
static inline uint32_t loc_pos(uint64_t x) { return uint32_t((x >> 1) & 0xffffffffULL); }
static inline int loc_strand(uint64_t x) { return int(x & 1ULL); }

// Create k-mer minimizers.  The monotone deque makes this linear in sequence
// length rather than O(window) per position.
static std::vector<Kmer> minimizers(const std::string& s, int k, int w) {
    std::vector<Kmer> out;
    if ((int)s.size() < k) return out;
    const uint64_t mask = (1ULL << (2 * k)) - 1ULL;
    std::vector<uint64_t> vals;
    std::vector<uint8_t> strands;
    vals.reserve(s.size()); strands.reserve(s.size());
    uint64_t f = 0, r = 0;
    int valid = 0;
    for (int i = 0; i < (int)s.size(); ++i) {
        uint8_t b = base_code(s[i]);
        if (b > 3) {
            valid = 0; f = r = 0;
            vals.push_back(UINT64_MAX); strands.push_back(0);
            continue;
        }
        f = ((f << 2) | b) & mask;
        r = (r >> 2) | (uint64_t(3 - b) << (2 * (k - 1)));
        ++valid;
        if (valid < k) {
            vals.push_back(UINT64_MAX); strands.push_back(0);
        } else {
            uint64_t canonical = std::min(f, r);
            vals.push_back(canonical);
            strands.push_back(uint8_t(f == canonical ? 0 : 1));
        }
    }
    std::vector<int> dq;
    dq.reserve(w + 2);
    int last = -1;
    for (int i = 0; i < (int)vals.size(); ++i) {
        while (!dq.empty() && (dq.front() <= i - w || vals[dq.front()] == UINT64_MAX)) dq.erase(dq.begin());
        if (vals[i] != UINT64_MAX) {
            while (!dq.empty() && vals[dq.back()] >= vals[i]) dq.pop_back();
            dq.push_back(i);
        }
        if (i >= w - 1 && !dq.empty()) {
            int p = dq.front();
            if (p != last) {
                out.push_back({vals[p], p - k + 1, int(strands[p])});
                last = p;
            }
        }
    }
    return out;
}

// A faster minimizer implementation used for reference contigs.  It avoids
// vector erase in the hot loop while retaining exactly the same definition.
static void append_reference_minimizers(const std::string& s, int cid, int k, int w,
                                        std::vector<Hit>& dst) {
    if ((int)s.size() < k) return;
    const uint64_t mask = (1ULL << (2 * k)) - 1ULL;
    std::vector<uint64_t> vals(s.size(), UINT64_MAX);
    std::vector<uint8_t> strands(s.size(), 0);
    uint64_t f = 0, r = 0;
    int valid = 0;
    for (int i = 0; i < (int)s.size(); ++i) {
        uint8_t b = base_code(s[i]);
        if (b > 3) { valid = 0; f = r = 0; continue; }
        f = ((f << 2) | b) & mask;
        r = (r >> 2) | (uint64_t(3 - b) << (2 * (k - 1)));
        ++valid;
        if (valid >= k) {
            uint64_t canonical = std::min(f, r);
            vals[i] = canonical;
            strands[i] = uint8_t(f == canonical ? 0 : 1);
        }
    }
    std::vector<int> dq;
    dq.reserve(w + 2);
    int last = -1;
    for (int i = 0; i < (int)vals.size(); ++i) {
        while (!dq.empty() && dq.front() <= i - w) dq.erase(dq.begin());
        if (vals[i] != UINT64_MAX) {
            while (!dq.empty() && vals[dq.back()] >= vals[i]) dq.pop_back();
            dq.push_back(i);
        }
        if (i >= w - 1 && !dq.empty()) {
            int p = dq.front();
            if (p != last) {
                dst.push_back({vals[p], loc_encode(cid, uint32_t(p - k + 1), strands[p])});
                last = p;
            }
        }
    }
}

static bool read_fastq_record(FILE* fp, std::string& name, std::string& seq) {
    char* line = nullptr; size_t cap = 0;
    ssize_t n = getline(&line, &cap, fp);
    if (n < 0) { free(line); return false; }
    if (n && line[n - 1] == '\n') --n;
    if (n && line[n - 1] == '\r') --n;
    name.assign(line, size_t(n));
    if (!name.empty() && name[0] == '@') name.erase(0, 1);
    n = getline(&line, &cap, fp); if (n < 0) { free(line); return false; }
    if (n && line[n - 1] == '\n') --n; if (n && line[n - 1] == '\r') --n;
    seq.assign(line, size_t(n));
    n = getline(&line, &cap, fp); if (n < 0) { free(line); return false; }
    n = getline(&line, &cap, fp); free(line); if (n < 0) return false;
    return true;
}

static std::string shell_quote(const std::string& s) {
    std::string r = "'";
    for (char c : s) { if (c == '\'') r += "'\\''"; else r += c; }
    r += "'"; return r;
}

static FILE* open_fastq(const std::string& path) {
    if (path.size() >= 3 && path.substr(path.size() - 3) == ".gz") {
        // The execution image guarantees Python and its gzip module, whereas
        // it does not require C zlib headers or a gzip command-line tool.
        std::string cmd = "python3 -c 'import gzip,sys;f=gzip.open(sys.argv[1],\"rb\");[sys.stdout.buffer.write(b) for b in iter(lambda:f.read(1048576),b\"\")]' " + shell_quote(path);
        return popen(cmd.c_str(), "r");
    }
    return fopen(path.c_str(), "r");
}

static void close_fastq(FILE* fp, const std::string& path) {
    if (path.size() >= 3 && path.substr(path.size() - 3) == ".gz") pclose(fp);
    else fclose(fp);
}

class Mapper {
public:
    std::vector<std::string> names;
    std::vector<std::string> refs;
    std::vector<Hit> index;
    std::vector<Hit> index_alt;
    int k = 19, w = 8;
    bool long_mode = false;

    void build(const std::string& ref_path, const std::string& tech) {
        long_mode = (tech == "ont" || tech == "hifi");
        if (tech == "ont") { k = 15; w = 8; }
        else if (tech == "hifi") { k = 17; w = 8; }
        else { k = 19; w = 8; }
        std::ifstream in(ref_path);
        std::string line, cur_name, cur;
        auto finish = [&]() {
            if (!cur_name.empty()) {
                names.push_back(cur_name); refs.push_back(std::move(cur)); cur.clear();
            }
        };
        while (std::getline(in, line)) {
            if (!line.empty() && line.back() == '\r') line.pop_back();
            if (!line.empty() && line[0] == '>') {
                finish();
                size_t p = line.find_first_of(" \t");
                cur_name = line.substr(1, p == std::string::npos ? p : p - 1);
            } else cur += line;
        }
        finish();
        size_t reserve_n = 0;
        for (const auto& s : refs) reserve_n += s.size() / (w / 2 + 1);
        index.reserve(reserve_n);
        for (int i = 0; i < (int)refs.size(); ++i) append_reference_minimizers(refs[i], i, k, w, index);
        std::sort(index.begin(), index.end());
        if (!long_mode) {
            // A shorter companion index keeps sensitivity when the donor is
            // several percent diverged, while the longer index supplies
            // strong specificity on ordinary reads.
            index_alt.reserve(reserve_n);
            for (int i = 0; i < (int)refs.size(); ++i) append_reference_minimizers(refs[i], i, 17, 8, index_alt);
            std::sort(index_alt.begin(), index_alt.end());
        }
    }

    static std::pair<size_t,size_t> range_in(const std::vector<Hit>& tab, uint64_t key) {
        auto a = std::lower_bound(tab.begin(), tab.end(), Hit{key, 0});
        auto b = std::upper_bound(tab.begin(), tab.end(), Hit{key, UINT64_MAX});
        return {size_t(a - tab.begin()), size_t(b - tab.begin())};
    }

    Result map_read(const std::string& seq) const {
        if (long_mode) return map_long(seq);
        return map_short(seq);
    }

private:
    static uint64_t cand_key(int cid, int strand, int64_t bin) {
        return (uint64_t(cid * 2 + strand) << 32) ^ uint32_t(int32_t(bin));
    }

    static int64_t floor_bin(int64_t x, int width) {
        if (x >= 0) return x / width;
        return -(((-x) + width - 1) / width);
    }

    void add_short_seeds(const std::string& seq, int kk, const std::vector<Hit>& tab,
                         int weight, std::unordered_map<uint64_t, Accum>& acc) const {
        if ((int)seq.size() < kk) return;
        std::vector<Kmer> qs;
        // Query every k-mer.  The reference is sparsified by minimizers, and
        // all query words improve sensitivity when donor SNPs disturb a min.
        qs.reserve(seq.size());
        const uint64_t mask = (1ULL << (2 * kk)) - 1ULL;
        uint64_t f = 0, r = 0; int valid = 0;
        for (int i = 0; i < (int)seq.size(); ++i) {
            uint8_t b = base_code(seq[i]);
            if (b > 3) { valid = 0; f = r = 0; continue; }
            f = ((f << 2) | b) & mask;
            r = (r >> 2) | (uint64_t(3 - b) << (2 * (kk - 1)));
            ++valid;
            if (valid >= kk) {
                uint64_t c = std::min(f, r);
                qs.push_back({c, i - kk + 1, int(f == c ? 0 : 1)});
            }
        }
        for (const Kmer& q : qs) {
            auto rr = range_in(tab, q.key);
            size_t n = rr.second - rr.first;
            if (n == 0 || n > 80) continue;
            for (size_t j = rr.first; j < rr.second; ++j) {
                uint64_t x = tab[j].loc;
                int cid = loc_contig(x), rs = loc_strand(x);
                int strand = q.strand ^ rs;
                int64_t rp = loc_pos(x);
                int64_t start = strand == 0 ? rp - q.pos : rp - ((int64_t)seq.size() - 1 - q.pos);
                int64_t bin = floor_bin(start, 12);
                uint64_t key = cand_key(cid, strand, bin);
                Accum& a = acc[key];
                a.support += weight; a.sum_start += start * weight; if (a.support == weight) a.first_start = start;
            }
        }
    }

    Result map_short(const std::string& seq) const {
        Result result;
        if ((int)seq.size() < 15) return result;
        std::unordered_map<uint64_t, Accum> acc;
        acc.reserve(seq.size() * 6 + 8);
        add_short_seeds(seq, k, index, 2, acc);
        if (!index_alt.empty()) add_short_seeds(seq, 17, index_alt, 1, acc);
        if (acc.empty()) return result;
        std::vector<Candidate> cs;
        cs.reserve(acc.size());
        for (const auto& kv : acc) {
            uint64_t key = kv.first; const Accum& a = kv.second;
            int cidstrand = int(key >> 32);
            Candidate c;
            c.cid = cidstrand / 2; c.strand = cidstrand & 1;
            c.start = (a.sum_start + (a.support > 0 ? a.support / 2 : 0)) / a.support;
            c.support = a.support;
            c.quality = a.support * a.support;
            cs.push_back(c);
        }
        std::sort(cs.begin(), cs.end(), [](const Candidate& a, const Candidate& b) {
            if (a.quality != b.quality) return a.quality > b.quality;
            return a.support > b.support;
        });
        if (cs.size() > 12) cs.resize(12);
        std::string rc = reverse_complement(seq);
        int eval = std::min<int>(8, cs.size());
        for (int i = 0; i < eval; ++i) {
            Candidate& c = cs[i];
            const std::string& q = c.strand ? rc : seq;
            int bestm = -1; int64_t bestst = c.start;
            // Seed-based starts are already close; these offsets also absorb
            // a few donor indels before the winning seed.
            static const int deltas[] = {-12,-8,-5,-3,-1,0,1,3,5,8,12};
            for (int d : deltas) {
                int64_t st = c.start + d;
                if (st < 0 || st + (int64_t)q.size() > (int64_t)refs[c.cid].size()) continue;
                int m = 0;
                const std::string& r = refs[c.cid];
                for (int p = 0; p < (int)q.size(); ++p) m += (q[p] == r[(size_t)st + p]);
                if (m > bestm) { bestm = m; bestst = st; }
            }
            c.matches = std::max(0, bestm);
            c.start = bestst;
            c.score = c.matches * 10 + c.support * 4;
        }
        // If a true placement was not in the four most supported bins, the
        // vote is still preferable to emitting no alignment; retain its vote.
        for (size_t i = eval; i < cs.size(); ++i) cs[i].score = cs[i].support * 4;
        std::sort(cs.begin(), cs.end(), [](const Candidate& a, const Candidate& b) { return a.score > b.score; });
        if (cs.empty() || cs[0].support < 1 || cs[0].start < 0 || cs[0].start + (int64_t)seq.size() > (int64_t)refs[cs[0].cid].size()) return result;
        result.mapped = true; result.cid = cs[0].cid; result.strand = cs[0].strand;
        result.start = cs[0].start; result.score = cs[0].score; result.support = cs[0].support;
        int second = std::numeric_limits<int>::min();
        for (size_t i = 1; i < cs.size(); ++i) {
            // Nearby bins are the same placement, not an alternate locus.
            if (cs[i].cid == cs[0].cid && cs[i].strand == cs[0].strand && std::llabs(cs[i].start - cs[0].start) < 50) continue;
            second = cs[i].score; break;
        }
        int delta = second == std::numeric_limits<int>::min() ? 80 : std::max(0, cs[0].score - second);
        result.second_score = second;
        result.mapq = std::min(60, std::max(0, delta / 5));
        if (cs[0].support >= 3) result.mapq = std::min(60, result.mapq + 5);
        result.alternatives.assign(cs.begin(), cs.begin() + std::min<size_t>(cs.size(), 8));
        return result;
    }

    Result map_long(const std::string& seq) const {
        Result result;
        if ((int)seq.size() < k) return result;
        std::vector<Kmer> qs = minimizers(seq, k, w);
        if (qs.empty()) return result;
        std::unordered_map<uint64_t, Accum> acc;
        acc.reserve(qs.size() * 2 + 8);
        for (const Kmer& q : qs) {
            auto rr = range_in(index, q.key);
            size_t n = rr.second - rr.first;
            if (n == 0 || n > 100) continue;
            for (size_t j = rr.first; j < rr.second; ++j) {
                uint64_t x = index[j].loc;
                int cid = loc_contig(x), rs = loc_strand(x);
                int strand = q.strand ^ rs;
                int64_t qcoord = strand == 0 ? q.pos : (int64_t)seq.size() - 1 - q.pos;
                int64_t diag = int64_t(loc_pos(x)) - qcoord;
                // A 128 bp diagonal bin tolerates ONT indel drift while
                // retaining enough resolution to distinguish nearby loci.
                int64_t bin = floor_bin(diag, 128);
                uint64_t key = cand_key(cid, strand, bin);
                Accum& a = acc[key]; ++a.support; a.sum_start += diag; if (a.support == 1) a.first_start = diag;
            }
        }
        if (acc.empty()) return result;
        std::vector<Candidate> cs; cs.reserve(acc.size());
        for (const auto& kv : acc) {
            uint64_t key = kv.first; const Accum& a = kv.second;
            int cidstrand = int(key >> 32); Candidate c;
            c.cid = cidstrand / 2; c.strand = cidstrand & 1;
            c.start = (a.sum_start + (a.support > 0 ? a.support / 2 : 0)) / a.support;
            c.support = a.support; c.quality = a.support * a.support;
            cs.push_back(c);
        }
        std::sort(cs.begin(), cs.end(), [](const Candidate& a, const Candidate& b) { return a.quality > b.quality; });
        if (cs.size() > 16) cs.resize(16);
        for (Candidate& c : cs) c.score = c.support * 10;
        std::sort(cs.begin(), cs.end(), [](const Candidate& a, const Candidate& b) { return a.score > b.score; });
        Candidate& best = cs[0];
        if (best.support < 2 || best.start < 0 || best.start >= (int64_t)refs[best.cid].size()) return result;
        result.mapped = true; result.cid = best.cid; result.strand = best.strand;
        result.start = best.start; result.score = best.score; result.support = best.support;
        int second = std::numeric_limits<int>::min();
        for (size_t i = 1; i < cs.size(); ++i) {
            if (cs[i].cid == best.cid && cs[i].strand == best.strand && std::llabs(cs[i].start - best.start) < 400) continue;
            second = cs[i].score; break;
        }
        int delta = second == std::numeric_limits<int>::min() ? 80 : std::max(0, best.score - second);
        result.second_score = second;
        result.mapq = std::min(60, std::max(0, delta));
        if (best.support < 5) result.mapq = std::min(result.mapq, 25);
        result.alternatives.assign(cs.begin(), cs.begin() + std::min<size_t>(cs.size(), 8));
        return result;
    }
};

static bool parse_manifest(const std::string& path, std::string& tech, std::vector<std::string>& files) {
    std::ifstream in(path); std::string line;
    if (!std::getline(in, line)) return false;
    if (!std::getline(in, line)) return false;
    size_t a = line.find('\t'), b = line.find('\t', a + 1);
    if (a == std::string::npos || b == std::string::npos) return false;
    tech = line.substr(a + 1, b - a - 1);
    std::string fs = line.substr(b + 1);
    size_t p = 0;
    while (p <= fs.size()) {
        size_t q = fs.find(',', p); if (q == std::string::npos) q = fs.size();
        files.push_back(fs.substr(p, q - p)); p = q + 1; if (q == fs.size()) break;
    }
    std::string base = path.substr(0, path.find_last_of("/\\") + 1);
    for (std::string& f : files) if (f.empty() || f[0] != '/') f = base + f;
    return true;
}

static void write_record(std::ofstream& out, const std::string& name, const std::string& seq,
                         const Mapper& mp, const Result& r, int mate, bool proper) {
    int flag = mate == 1 ? 0x41 : mate == 2 ? 0x81 : 0;
    if (r.mapped) {
        if (r.strand) flag |= 0x10;
        if (proper && mate != 0) flag |= 0x2;
        out << name << '\t' << flag << '\t' << mp.names[r.cid] << '\t' << (r.start + 1)
            << '\t' << r.mapq << '\t' << seq.size() << "M\t*\t0\t0\t*\t*"
            << "\tZS:i:" << r.support << "\tZX:i:" << r.second_score << '\n';
    } else {
        flag |= 0x4;
        out << name << '\t' << flag << "\t*\t0\t0\t*\t*\t0\t0\t*\t*\n";
    }
}

static bool pair_compatible(const Result& a, const Result& b) {
    if (!a.mapped || !b.mapped || a.cid != b.cid || a.strand == b.strand) return false;
    int64_t d = std::llabs(a.start - b.start);
    return d >= 60 && d <= 1400;
}

int main(int argc, char** argv) {
    if (argc != 5) { std::cerr << "usage: mapper ref.fa manifest.tsv out.sam threads\n"; return 2; }
    std::string ref = argv[1], manifest = argv[2], outpath = argv[3];
    std::string tech; std::vector<std::string> files;
    if (!parse_manifest(manifest, tech, files) || files.empty()) return 3;
    Mapper mp; mp.build(ref, tech);
    std::ofstream out(outpath);
    if (!out) return 4;
    out << "@HD\tVN:1.6\tSO:unknown\n";
    for (size_t i = 0; i < mp.names.size(); ++i) out << "@SQ\tSN:" << mp.names[i] << "\tLN:" << mp.refs[i].size() << '\n';
    if (tech == "illumina" && files.size() >= 2) {
        FILE* f1 = open_fastq(files[0]); FILE* f2 = open_fastq(files[1]);
        if (!f1 || !f2) return 5;
        std::string n1,s1,n2,s2;
        while (read_fastq_record(f1,n1,s1) && read_fastq_record(f2,n2,s2)) {
            Result a = mp.map_read(s1), b = mp.map_read(s2);
            bool proper = pair_compatible(a,b);
            // Pair evidence rescues an ambiguous individual placement.  The
            // independent placement remains preferred when it has a strong
            // seed/vote margin.
            if (a.mapped && b.mapped) {
                int best_pair = std::numeric_limits<int>::min();
                Candidate best_a, best_b; bool found = false;
                for (const Candidate& ca : a.alternatives) for (const Candidate& cb : b.alternatives) {
                    if (ca.cid < 0 || cb.cid < 0 || ca.start < 0 || cb.start < 0 ||
                        ca.start + (int64_t)s1.size() > (int64_t)mp.refs[ca.cid].size() ||
                        cb.start + (int64_t)s2.size() > (int64_t)mp.refs[cb.cid].size()) continue;
                    Result aa=a,bb=b; aa.cid=ca.cid;aa.strand=ca.strand;aa.start=ca.start;aa.score=ca.score;
                    bb.cid=cb.cid;bb.strand=cb.strand;bb.start=cb.start;bb.score=cb.score;
                    if (!pair_compatible(aa,bb)) continue;
                    int64_t d = std::llabs(aa.start - bb.start);
                    int pair_bonus = d < 700 ? 18 : (d < 1100 ? 6 : 0);
                    int ps = ca.score + cb.score + pair_bonus;
                    if (!found || ps > best_pair) { found=true; best_pair=ps; best_a=ca; best_b=cb; }
                }
                if (found) {
                    a.cid=best_a.cid; a.strand=best_a.strand; a.start=best_a.start; a.score=best_a.score;
                    b.cid=best_b.cid; b.strand=best_b.strand; b.start=best_b.start; b.score=best_b.score;
                }
                proper = pair_compatible(a,b);
            }
            // Correctly oriented pairs receive a small confidence bonus.
            if (proper) { a.proper=b.proper=true; a.mapq=std::min(60,a.mapq+4); b.mapq=std::min(60,b.mapq+4); }
            write_record(out,n1,s1,mp,a,1,proper); write_record(out,n2,s2,mp,b,2,proper);
        }
        close_fastq(f1, files[0]); close_fastq(f2, files[1]);
    } else {
        FILE* f = open_fastq(files[0]); if (!f) return 5;
        std::string n,s;
        while (read_fastq_record(f,n,s)) { Result r=mp.map_read(s); write_record(out,n,s,mp,r,0,false); }
        close_fastq(f, files[0]);
    }
    return 0;
}
