// HelixMap: an original seed-and-extend read mapper.
//
// Usage: mapper <ref.fa> <out.sam> <threads> <fd_reads1> <fd_reads2|-> <tech>
//
// The process reads FASTQ records from the given file descriptors (already
// decompressed by the python front end), builds a k-mer index of the
// reference on the fly and writes SAM records to <out.sam>.
//
// Everything here is written from scratch; no external mapper code or
// library is used.

#include <algorithm>
#include <atomic>
#include <cctype>
#include <cmath>
#include <condition_variable>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <deque>
#include <mutex>
#include <string>
#include <thread>
#include <vector>

#include <fcntl.h>
#include <unistd.h>

namespace {

// ---------------------------------------------------------------- utilities

inline uint64_t splitmix64(uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

inline int baseCode(char c) {
    switch (c) {
        case 'A': case 'a': return 0;
        case 'C': case 'c': return 1;
        case 'G': case 'g': return 2;
        case 'T': case 't': return 3;
        default: return -1;
    }
}

inline char compBase(char c) {
    switch (c) {
        case 'A': case 'a': return 'T';
        case 'C': case 'c': return 'G';
        case 'G': case 'g': return 'C';
        case 'T': case 't': return 'A';
        default: return 'N';
    }
}

inline void reverseComplement(const char* src, int len, char* dst) {
    for (int i = 0; i < len; ++i) dst[i] = compBase(src[len - 1 - i]);
}

std::string toUpper(std::string s) {
    for (char& c : s) c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
    return s;
}

// -------------------------------------------------------------- reference index

struct Reference {
    std::vector<uint8_t> seq;         // concatenated, upper case ACGTN
    std::vector<uint64_t> contigOff;  // size ncontig+1
    std::vector<std::string> contigName;
    uint64_t length() const { return seq.size(); }

    int contigOf(uint64_t pos) const {
        // contigOff is increasing; find the last offset <= pos
        size_t lo = 0, hi = contigOff.size() - 1;
        while (lo + 1 < hi) {
            size_t mid = (lo + hi) / 2;
            if (contigOff[mid] <= pos) lo = mid; else hi = mid;
        }
        return static_cast<int>(lo);
    }
};

// A k-mer index.  Every canonical k-mer occurrence of the reference gets one
// entry.  The entry is packed into a 64 bit word: the high 32 bits hold the
// top half of a 64 bit hash of the canonical k-mer, the low 32 bits hold the
// reference position.  The array is sorted by the hash (radix sort on the
// high 32 bits), and a bucketed lookup table on the top bits of the hash
// gives O(1) access to the group of positions sharing a hash.
struct KmerIndex {
    const Reference* ref = nullptr;
    uint32_t k = 19;
    uint32_t bucketBits = 0;
    std::vector<uint32_t> bucketStart;  // size 2^bucketBits + 1
    std::vector<uint64_t> packed;

    void build(const Reference& r, uint32_t kmerLen) {
        ref = &r;
        k = kmerLen;
        const uint64_t n = r.length();
        const uint64_t mask = (k >= 32) ? ~0ULL : ((1ULL << (2 * k)) - 1);
        const int shiftRc = 2 * (static_cast<int>(k) - 1);

        packed.clear();
        if (n >= k) packed.reserve(n - k + 1);

        for (size_t c = 0; c + 1 < r.contigOff.size(); ++c) {
            const uint64_t cs = r.contigOff[c];
            const uint64_t cl = r.contigOff[c + 1] - cs;
            if (cl < k) continue;
            uint64_t f = 0, rc = 0;
            int valid = 0;
            for (uint64_t i = 0; i < cl; ++i) {
                const int b = baseCode(static_cast<char>(r.seq[cs + i]));
                if (b < 0) { valid = 0; f = 0; rc = 0; continue; }
                f = ((f << 2) | static_cast<uint64_t>(b)) & mask;
                rc = (rc >> 2) | (static_cast<uint64_t>(3 - b) << shiftRc);
                if (valid < static_cast<int>(k)) ++valid;
                if (valid < static_cast<int>(k)) continue;
                const uint64_t canon = std::min(f, rc);
                const uint32_t h32 = static_cast<uint32_t>(splitmix64(canon) >> 32);
                packed.push_back((static_cast<uint64_t>(h32) << 32) | (cs + i - k + 1));
            }
        }
        radixSortHigh32(packed);

        // bucket table on the leading bits of the hash
        uint64_t bits = 12;
        while ((1ULL << bits) < packed.size() / 2 && bits < 27) ++bits;
        bucketBits = static_cast<uint32_t>(bits);
        const size_t nb = size_t(1) << bucketBits;
        bucketStart.assign(nb + 1, 0);
        const int drop = 32 - static_cast<int>(bucketBits);
        for (uint64_t x : packed) {
            const uint32_t h32 = static_cast<uint32_t>(x >> 32);
            bucketStart[(h32 >> drop) + 1]++;
        }
        for (size_t i = 1; i <= nb; ++i) bucketStart[i] += bucketStart[i - 1];
        if (getenv("HELIX_DEBUG")) {
            fprintf(stderr, "[idx] n=%zu bits=%u nb=%zu sum=%u\n", packed.size(), bucketBits,
                    nb, bucketStart[nb]);
            for (int z = 0; z < 3; ++z)
                fprintf(stderr, "[idx] ent%d h32=%08x pos=%u\n", z,
                        (unsigned)(packed[z] >> 32), (unsigned)(packed[z] & 0xffffffffu));
            size_t bad = 0;
            for (size_t z = 1; z < packed.size(); ++z)
                if ((packed[z] >> 32) < (packed[z - 1] >> 32)) ++bad;
            fprintf(stderr, "[idx] order violations=%zu\n", bad);
        }
    }

    static void radixSortHigh32(std::vector<uint64_t>& a) {
        if (a.size() < 2) return;
        std::vector<uint64_t> tmp(a.size());
        const size_t n = a.size();
        for (int pass = 0; pass < 4; ++pass) {
            const int shift = 32 + pass * 8;
            size_t cnt[256];
            memset(cnt, 0, sizeof(cnt));
            for (size_t i = 0; i < n; ++i) ++cnt[(a[i] >> shift) & 0xFF];
            size_t sum = 0;
            for (int b = 0; b < 256; ++b) { const size_t c = cnt[b]; cnt[b] = sum; sum += c; }
            for (size_t i = 0; i < n; ++i) tmp[cnt[(a[i] >> shift) & 0xFF]++] = a[i];
            a.swap(tmp);
        }
    }

    // Collect reference positions of the canonical k-mer.  Returns the total
    // number of occurrences (possibly more than stored in out).
    int lookup(uint64_t canon, uint32_t* out, int maxOut) const {
        const uint32_t h32 = static_cast<uint32_t>(splitmix64(canon) >> 32);
        const int drop = 32 - static_cast<int>(bucketBits);
        const uint32_t b = h32 >> drop;
        uint32_t lo = bucketStart[b], hi = bucketStart[b + 1];
        const uint32_t bucketEnd = hi;
        // lower bound on h32
        while (lo < hi) {
            const uint32_t mid = lo + (hi - lo) / 2;
            if (static_cast<uint32_t>(packed[mid] >> 32) < h32) lo = mid + 1; else hi = mid;
        }
        const uint32_t start = lo;
        hi = bucketEnd;
        while (lo < hi) {
            const uint32_t mid = lo + (hi - lo) / 2;
            if (static_cast<uint32_t>(packed[mid] >> 32) <= h32) lo = mid + 1; else hi = mid;
        }
        const uint32_t end = lo;
        const int total = static_cast<int>(end - start);
        int n = 0;
        for (uint32_t i = start; i < end && n < maxOut; ++i) {
            out[n++] = static_cast<uint32_t>(packed[i] & 0xFFFFFFFFULL);
        }
        return total;
    }
};

// ------------------------------------------------------------------ fastq input

class LineReader {
public:
    explicit LineReader(int fd) : fd_(fd) { buf_.resize(1 << 20); }
    ~LineReader() { if (fd_ >= 0) ::close(fd_); }

    // Reads one line (without the newline) into out.  Returns false at EOF.
    bool next(std::string& out) {
        out.clear();
        bool any = false;
        for (;;) {
            if (pos_ >= len_) {
                if (eof_) break;
                ssize_t got = ::read(fd_, buf_.data(), buf_.size());
                if (got <= 0) { eof_ = true; break; }
                pos_ = 0; len_ = static_cast<size_t>(got);
            }
            const char* start = buf_.data() + pos_;
            const size_t avail = len_ - pos_;
            const void* nl = memchr(start, '\n', avail);
            if (nl) {
                const size_t n = static_cast<size_t>(static_cast<const char*>(nl) - start);
                out.append(start, n);
                pos_ += n + 1;
                any = true;
                break;
            }
            out.append(start, avail);
            pos_ = len_;
            any = true;
        }
        if (!out.empty() && out.back() == '\r') out.pop_back();
        return any;
    }

private:
    int fd_;
    std::vector<char> buf_;
    size_t pos_ = 0, len_ = 0;
    bool eof_ = false;
};

bool readFastqRecord(LineReader& lr, std::string& name, std::string& seq, std::string& qual) {
    if (!lr.next(name)) return false;
    if (name.empty()) return false;
    if (name[0] == '@') name.erase(0, 1);
    if (!lr.next(seq)) return false;
    std::string plus;
    if (!lr.next(plus)) return false;
    if (!lr.next(qual)) return false;
    return true;
}

// --------------------------------------------------------------------- seeding

struct Hit {
    uint32_t r;      // reference position (0 based, global)
    uint32_t q;      // query k-mer start position
    uint8_t orient;  // 0: read k-mer matches the forward strand, 1: reverse
};

// Compute the canonical k-mer values and their hashes for a query sequence.
// canon[j] is UINT64_MAX when the k-mer contains an unknown base.
void queryKmers(const char* seq, int len, int k, std::vector<uint64_t>& canon,
                std::vector<uint64_t>& hash) {
    const int n = len - k + 1;
    canon.assign(n > 0 ? n : 0, UINT64_MAX);
    hash.assign(n > 0 ? n : 0, 0);
    if (n <= 0) return;
    const uint64_t mask = (k >= 32) ? ~0ULL : ((1ULL << (2 * k)) - 1);
    const int shiftRc = 2 * (k - 1);
    uint64_t f = 0, rc = 0;
    int valid = 0;
    for (int i = 0; i < len; ++i) {
        const int b = baseCode(seq[i]);
        if (b < 0) { valid = 0; f = 0; rc = 0; continue; }
        f = ((f << 2) | static_cast<uint64_t>(b)) & mask;
        rc = (rc >> 2) | (static_cast<uint64_t>(3 - b) << shiftRc);
        if (valid < k) ++valid;
        if (valid >= k) {
            const uint64_t c = std::min(f, rc);
            const int j = i - k + 1;
            canon[j] = c;
            hash[j] = splitmix64(c);
        }
    }
}

// Positions of the window minimisers of a query (sliding window minimum with
// right-most tie breaking).  A minimiser is a k-mer whose hash is the smallest
// in a window of w consecutive k-mers.
void minimizerPositions(const std::vector<uint64_t>& hash, int w, std::vector<uint32_t>& out) {
    out.clear();
    const int n = static_cast<int>(hash.size());
    if (n <= 0) return;
    if (n <= w) { out.push_back(0); return; }
    std::vector<int> dq(n);
    int head = 0, tail = 0;  // dq holds indices
    int last = -1;
    for (int s = 0; s + w <= n; ++s) {
        const int add = s + w - 1;
        while (head < tail && hash[dq[tail - 1]] >= hash[add]) --tail;
        dq[tail++] = add;
        while (head < tail && dq[head] < s) ++head;
        if (head < tail) {
            const int m = dq[head];
            if (m != last) { out.push_back(static_cast<uint32_t>(m)); last = m; }
        }
    }
}

// Find seed hits of a query against the reference index.
void seedQuery(const KmerIndex& idx, const char* seq, int len, int k, int w,
               std::vector<Hit>& hits, int maxHits, int maxPerSeed) {
    hits.clear();
    std::vector<uint64_t> canon, hash;
    queryKmers(seq, len, k, canon, hash);
    std::vector<uint32_t> mins;
    minimizerPositions(hash, w, mins);
    std::vector<uint32_t> pos;
    pos.reserve(1024);
    for (uint32_t q : mins) {
        if (static_cast<int>(hits.size()) >= maxHits) break;
        if (canon[q] == UINT64_MAX) continue;
        const int total = idx.lookup(canon[q], pos.data(), maxPerSeed);
        if (total > maxPerSeed) {
            // Highly repetitive seed: skip it, it carries no placement
            // information and would only slow the voting down.
            continue;
        }
        for (int i = 0; i < total && static_cast<int>(hits.size()) < maxHits; ++i) {
            Hit h;
            h.r = pos[i];
            h.q = q;
            // The seed is an exact match, so the first base decides the strand.
            const char rb = static_cast<char>(idx.ref->seq[pos[i]]);
            const char qb = seq[q];
            h.orient = (rb == qb) ? 0 : 1;
            hits.push_back(h);
        }
    }
}

// ------------------------------------------------------------- diagonal voting

struct DiagTable {
    static const uint32_t CAP = 1024;
    int32_t key[CAP];
    uint32_t cnt[CAP];
    uint32_t stamp[CAP];
    uint32_t gen = 1;

    DiagTable() {
        for (uint32_t i = 0; i < CAP; ++i) { key[i] = 0; cnt[i] = 0; stamp[i] = 0; }
    }
    void clear() { ++gen; }
    void add(int32_t k, uint32_t w) {
        uint32_t h = static_cast<uint32_t>(static_cast<uint32_t>(k) * 2654435761u);
        h ^= h >> 15;
        uint32_t i = h & (CAP - 1);
        for (uint32_t probe = 0; probe < CAP; ++probe) {
            if (stamp[i] != gen) {
                stamp[i] = gen; key[i] = k; cnt[i] = w; return;
            }
            if (key[i] == k) { cnt[i] += w; return; }
            i = (i + 1) & (CAP - 1);
        }
    }
};

// --------------------------------------------------------------- banded aligner

const int32_t NEG = -1000000;
const int MATCH = 2, MISMATCH = -4, GAP_OPEN = -5, GAP_EXT = -1;
const int MAX_LOCI = 12;          // alternative placements kept per read
const int PAIR_TOLERANCE = 12;    // score a pair consistent placement may lose
const int PAIR_BONUS = 6;         // log odds bonus for a fragment size match

double envDouble(const char* name, double dflt) {
    const char* v = getenv(name);
    if (!v || !*v) return dflt;
    return atof(v);
}

struct DpWorkspace {
    std::vector<int32_t> M, I, D;
    void resize(size_t n) { M.assign(n, NEG); I.assign(n, NEG); D.assign(n, NEG); }
};

struct Alignment {
    bool ok = false;
    int score = NEG;
    int64_t start = 0;   // 0 based, global reference coordinate
    int64_t end = 0;     // exclusive
    int matches = 0;
    int alnLen = 0;
    std::string cigar;
};

// Semi-global banded affine alignment of the read against a window of the
// reference.  The read is fully consumed; the reference window may extend on
// both sides of the alignment (those flanks are outside the reported span).
// The band is expressed in "diagonal offset" units: d = j - i where j is the
// reference offset in the window and i the read offset.
bool bandedAlign(const Reference& ref, const char* read, int L, int64_t winStart,
                 int64_t winLen, int64_t diagCenter, int band, DpWorkspace& ws,
                 Alignment& out) {
    if (winLen <= 0 || L <= 0) return false;
    const int64_t j0 = diagCenter - winStart;   // desired diagonal offset
    const int dmin = static_cast<int>(j0 - band);
    const int dmax = static_cast<int>(j0 + band);
    const int nD = dmax - dmin + 1;
    if (nD <= 0) return false;
    ws.resize(static_cast<size_t>(L + 1) * nD);
    int32_t* M = ws.M.data();
    int32_t* I = ws.I.data();
    int32_t* D = ws.D.data();

    const uint8_t* rseq = ref.seq.data() + winStart;

    // row 0: free reference prefix
    for (int d = dmin; d <= dmax; ++d) {
        const int64_t j = d;
        if (j < 0 || j > winLen) continue;
        M[d - dmin] = 0;
    }
    for (int i = 1; i <= L; ++i) {
        const int32_t* pM = M + static_cast<size_t>(i - 1) * nD;
        const int32_t* pI = I + static_cast<size_t>(i - 1) * nD;
        const int32_t* pD = D + static_cast<size_t>(i - 1) * nD;
        int32_t* cM = M + static_cast<size_t>(i) * nD;
        int32_t* cI = I + static_cast<size_t>(i) * nD;
        int32_t* cD = D + static_cast<size_t>(i) * nD;
        const int base = baseCode(read[i - 1]);
        for (int d = dmin; d <= dmax; ++d) {
            const int64_t j = i + d;
            if (j < 0 || j > winLen) continue;
            const int idx = d - dmin;
            // match / mismatch
            int32_t best = pM[idx];
            if (pI[idx] > best) best = pI[idx];
            if (pD[idx] > best) best = pD[idx];
            if (best > NEG / 2) {
                const int rb = baseCode(static_cast<char>(rseq[j - 1]));
                const bool ok = (base >= 0 && rb >= 0 && base == rb);
                cM[idx] = best + (ok ? MATCH : MISMATCH);
            }
            // insertion (consumes a read base)
            if (idx + 1 < nD) {
                const int32_t a = pM[idx + 1] + GAP_OPEN;
                const int32_t b = pI[idx + 1] + GAP_EXT;
                cI[idx] = a > b ? a : b;
            }
            // deletion (consumes a reference base)
            if (idx > 0) {
                const int32_t a = cM[idx - 1] + GAP_OPEN;
                const int32_t b = cD[idx - 1] + GAP_EXT;
                cD[idx] = a > b ? a : b;
            }
        }
    }

    if (getenv("HELIX_DP")) {
        for (int i = 0; i <= L; ++i) {
            int32_t mx = NEG;
            const int32_t* a = M + static_cast<size_t>(i) * nD;
            const int32_t* b = I + static_cast<size_t>(i) * nD;
            const int32_t* c = D + static_cast<size_t>(i) * nD;
            for (int z = 0; z < nD; ++z) {
                mx = std::max(mx, std::max(a[z], std::max(b[z], c[z])));
            }
            fprintf(stderr, "  row %d max=%d vals:", i, mx);
            for (int z = 0; z < nD; z += 32)
                fprintf(stderr, " [%d]M=%d I=%d D=%d", z, a[z], b[z], c[z]);
            fprintf(stderr, "\n");
            if (i > 2) break;
        }
    }
    // best end
    int bestScore = NEG, bestD = dmin, bestState = 0;
    {
        const int32_t* cM = M + static_cast<size_t>(L) * nD;
        const int32_t* cI = I + static_cast<size_t>(L) * nD;
        const int32_t* cD = D + static_cast<size_t>(L) * nD;
        for (int d = dmin; d <= dmax; ++d) {
            const int64_t j = L + d;
            if (j < 0 || j > winLen) continue;
            const int idx = d - dmin;
            if (cM[idx] > bestScore) { bestScore = cM[idx]; bestD = d; bestState = 0; }
            if (cI[idx] > bestScore) { bestScore = cI[idx]; bestD = d; bestState = 1; }
            if (cD[idx] > bestScore) { bestScore = cD[idx]; bestD = d; bestState = 2; }
        }
    }
    if (bestScore <= NEG / 2) return false;

    // traceback
    std::vector<std::pair<int, char>> ops;
    ops.reserve(L + 8);
    int i = L, d = bestD, state = bestState;
    int matches = 0, alnLen = 0;
    while (i > 0) {
        const int idx = d - dmin;
        if (state == 0) {
            const size_t p = static_cast<size_t>(i - 1) * nD + idx;
            int32_t best = ws.M[p];
            int st = 0;
            if (ws.I[p] > best) { best = ws.I[p]; st = 1; }
            if (ws.D[p] > best) { best = ws.D[p]; st = 2; }
            const int64_t j = i + d;
            const int rb = baseCode(static_cast<char>(rseq[j - 1]));
            const int qb = baseCode(read[i - 1]);
            const bool ok = (qb >= 0 && rb >= 0 && qb == rb);
            if (ok) ++matches;
            ++alnLen;
            ops.emplace_back(1, 'M');
            state = st;
            --i;
        } else if (state == 1) {
            ops.emplace_back(1, 'I');
            ++alnLen;
            const size_t p = static_cast<size_t>(i - 1) * nD + (idx + 1);
            int32_t best = ws.M[p];
            int st = 0;
            if (ws.I[p] > best) { best = ws.I[p]; st = 1; }
            state = st;
            --i;
            ++d;
        } else {
            ops.emplace_back(1, 'D');
            ++alnLen;
            const size_t p = static_cast<size_t>(i) * nD + (idx - 1);
            int32_t best = ws.M[p];
            int st = 0;
            if (ws.D[p] > best) { best = ws.D[p]; st = 2; }
            state = st;
            --d;
        }
    }
    const int dStart = d;
    const int64_t jStart = dStart;
    const int64_t jEnd = static_cast<int64_t>(L) + bestD;

    // build cigar
    std::string cig;
    cig.reserve(ops.size() * 2 + 8);
    int runLen = 0;
    char runOp = 0;
    for (size_t t = ops.size(); t-- > 0;) {
        if (ops[t].second == runOp) { ++runLen; continue; }
        if (runOp) { cig += std::to_string(runLen); cig += runOp; }
        runOp = ops[t].second;
        runLen = 1;
    }
    if (runOp) { cig += std::to_string(runLen); cig += runOp; }

    out.ok = true;
    out.score = bestScore;
    out.start = winStart + jStart;
    out.end = winStart + jEnd;
    out.matches = matches;
    out.alnLen = alnLen;
    out.cigar.swap(cig);
    return true;
}

// ------------------------------------------------------------- mapping results

// One candidate placement of a read: the alignment itself plus the seed
// support that produced it.  Several placements are kept per read so that
// the pairing step can look for a combination that fits the fragment size.
struct Placement {
    int score = NEG;
    int contig = -1;
    bool reverse = false;
    int64_t start = 0;   // global reference coordinate, 0 based
    int64_t end = 0;     // exclusive
    int matches = 0;
    int alnLen = 0;
    int votes = 0;
    std::string cigar;
};

struct MapResult {
    bool mapped = false;
    int secondScore = 0;
    int nHits = 0;
    int nLoci = 0;
    bool reverse = false;
    int contig = -1;
    int64_t pos = 0;    // contig relative, 0 based
    int64_t gpos = 0;   // global reference coordinate, 0 based
    int64_t end = 0;
    int score = NEG;
    int mapq = 0;
    int votes = 0;
    int matches = 0;
    int alnLen = 0;
    std::string cigar;
    std::vector<Placement> alts;
};

// Copy a placement into a result (also refreshes the contig relative offset).
void applyPlacement(MapResult& res, const Placement& p, const Reference& ref) {
    res.mapped = true;
    res.reverse = p.reverse;
    res.contig = p.contig;
    res.gpos = p.start;
    res.pos = p.start - ref.contigOff[p.contig];
    res.end = p.end;
    res.score = p.score;
    res.votes = p.votes;
    res.matches = p.matches;
    res.alnLen = p.alnLen;
    res.cigar = p.cigar;
}

struct Candidate {
    int64_t diag = 0;   // diagonal in read coordinates (see mapShortRead)
    uint32_t votes = 0;
    bool reverse = false;
};

bool candGreater(const Candidate& a, const Candidate& b) {
    if (a.votes != b.votes) return a.votes > b.votes;
    return a.diag < b.diag;
}

// Map a short read using the pre-computed seed hits.
//
// A seed that matches the forward strand of the reference has r - q constant
// along the alignment; a seed that matches the reverse strand has r + q
// constant.  Both are voted separately so that the strand falls out of the
// placement instead of being guessed.
bool mapShortRead(const Reference& ref, const KmerIndex& idx, const char* read, int L,
                  const std::vector<Hit>& hits, DpWorkspace& ws, DiagTable& tabF,
                  DiagTable& tabR, std::vector<Candidate>& cands,
                  std::vector<char>& rcbuf, int64_t restrictCenter, int64_t restrictHalf,
                  MapResult& res) {
    res = MapResult();
    if (L <= 0 || hits.empty()) return false;

    tabF.clear();
    tabR.clear();
    for (const Hit& h : hits) {
        if (restrictHalf > 0) {
            // Implied alignment start of this seed.
            const int64_t st = (h.orient == 0)
                ? static_cast<int64_t>(h.r) - static_cast<int64_t>(h.q)
                : static_cast<int64_t>(h.r) + static_cast<int64_t>(h.q) - (L - 1);
            if (st < restrictCenter - restrictHalf || st > restrictCenter + restrictHalf) continue;
        }
        if (h.orient == 0) {
            tabF.add(static_cast<int32_t>(static_cast<int64_t>(h.r) - static_cast<int64_t>(h.q)), 1);
        } else {
            tabR.add(static_cast<int32_t>(static_cast<int64_t>(h.r) + static_cast<int64_t>(h.q)), 1);
        }
    }
    cands.clear();
    for (uint32_t i = 0; i < DiagTable::CAP; ++i) {
        if (tabF.stamp[i] == tabF.gen && tabF.cnt[i] >= 2)
            cands.push_back({tabF.key[i], tabF.cnt[i], false});
    }
    for (uint32_t i = 0; i < DiagTable::CAP; ++i) {
        if (tabR.stamp[i] == tabR.gen && tabR.cnt[i] >= 2)
            cands.push_back({tabR.key[i], tabR.cnt[i], true});
    }
    if (cands.empty()) {
        for (uint32_t i = 0; i < DiagTable::CAP; ++i) {
            if (tabF.stamp[i] == tabF.gen) cands.push_back({tabF.key[i], tabF.cnt[i], false});
        }
        for (uint32_t i = 0; i < DiagTable::CAP; ++i) {
            if (tabR.stamp[i] == tabR.gen) cands.push_back({tabR.key[i], tabR.cnt[i], true});
        }
    }
    if (cands.empty()) return false;
    std::sort(cands.begin(), cands.end(), candGreater);
    if (cands.size() > 16) cands.resize(16);

    const int band = 64;
    const int64_t pad = 64;
    Placement loci[MAX_LOCI];
    int nLoci = 0;

    rcbuf.assign(static_cast<size_t>(L) + 1, 0);

    for (size_t ci = 0; ci < cands.size(); ++ci) {
        const Candidate& c = cands[ci];
        const char* useRead = read;
        int64_t diagCenter = c.diag;
        if (c.reverse) {
            reverseComplement(read, L, rcbuf.data());
            useRead = rcbuf.data();
            diagCenter = c.diag - (L - 1);
        }
        const int64_t winStart = std::max<int64_t>(0, diagCenter - pad);
        const int64_t winEnd = std::min<int64_t>(ref.length(), diagCenter + L + pad);
        const int64_t winLen = winEnd - winStart;
        if (winLen <= 0) continue;
        Alignment aln;
        if (!bandedAlign(ref, useRead, L, winStart, winLen, diagCenter, band, ws, aln)) continue;
        const int contig = ref.contigOf(static_cast<uint64_t>(aln.start));

        int sameIdx = -1;
        for (int li = 0; li < nLoci; ++li) {
            const Placement& lo = loci[li];
            if (lo.contig != contig) continue;
            const int64_t olo = std::max(lo.start, aln.start);
            const int64_t ohi = std::min(lo.end, aln.end);
            if (ohi <= olo) continue;
            const double ov = static_cast<double>(ohi - olo);
            const double mn = std::min(static_cast<double>(lo.end - lo.start),
                                       static_cast<double>(aln.end - aln.start));
            if (ov > 0.5 * mn) { sameIdx = li; break; }
        }
        if (sameIdx >= 0) {
            Placement& lo = loci[sameIdx];
            if (aln.score > lo.score) {
                lo.score = aln.score;
                lo.start = aln.start;
                lo.end = aln.end;
                lo.matches = aln.matches;
                lo.alnLen = aln.alnLen;
                lo.cigar = aln.cigar;
                lo.votes = static_cast<int>(c.votes);
            }
            continue;
        }
        if (nLoci < MAX_LOCI) {
            Placement& lo = loci[nLoci++];
            lo.score = aln.score;
            lo.contig = contig;
            lo.reverse = c.reverse;
            lo.start = aln.start;
            lo.end = aln.end;
            lo.matches = aln.matches;
            lo.alnLen = aln.alnLen;
            lo.votes = static_cast<int>(c.votes);
            lo.cigar = aln.cigar;
        }
        if (nLoci >= 10) break;
    }
    if (nLoci == 0) return false;
    std::sort(loci, loci + nLoci, [](const Placement& a, const Placement& b) {
        return a.score > b.score;
    });
    const Placement& best = loci[0];
    if (getenv("HELIX_DEBUG")) {
        static std::atomic<int> dbgc{0};
        if (dbgc++ < 3) {
            fprintf(stderr, "[dbg] L=%d diag=%lld rev=%d score=%d start=%lld end=%lld cigar=%s\n",
                    L, (long long)cands[0].diag, (int)cands[0].reverse, best.score,
                    (long long)best.start, (long long)best.end, best.cigar.substr(0, 60).c_str());
        }
    }

    applyPlacement(res, best, ref);
    res.secondScore = (nLoci > 1 && loci[1].score > NEG / 2) ? loci[1].score : 0;
    res.nLoci = nLoci;
    res.nHits = static_cast<int>(hits.size());
    res.alts.assign(loci, loci + nLoci);

    res.mapped = true;

    // MAPQ: confidence based on the margin between the best and the second
    // best placement, tempered by how many seeds support the winner.
    double p = 0.0;
    if (res.secondScore > 0) {
        p = static_cast<double>(res.secondScore) / static_cast<double>(std::max(1, best.score));
    }
    double mapq;
    if (p <= 0.0) mapq = 60.0;
    else mapq = -10.0 * std::log10(p);
    if (best.votes < 2) mapq = std::min(mapq, 5.0);
    else if (best.votes < 4) mapq = std::min(mapq, 20.0);
    if (best.score < L) mapq = std::min(mapq, 15.0);   // poor alignment
    if (mapq < 0) mapq = 0;
    if (mapq > 60) mapq = 60;
    res.mapq = static_cast<int>(mapq);
    return true;
}

// ------------------------------------------------------------ long read chaining

struct Anchor {
    uint32_t q;
    uint32_t r;
};

struct Chain {
    std::vector<Anchor> anchors;
    double score = 0;
};

// Beam-search chaining of long read anchors.  Hits must be sorted by query
// position.  Returns the best chain.
Chain chainAnchors(const std::vector<Anchor>& hits, int maxGap) {
    const int BEAM = 12;
    struct Live {
        int lastHit = -1;
        double score = 0;
        std::vector<Anchor> anchors;
    };
    std::vector<Live> beam;
    Chain best;
    for (size_t i = 0; i < hits.size(); ++i) {
        std::vector<Live> next;
        next.reserve(BEAM + 1);
        Live solo;
        solo.lastHit = static_cast<int>(i);
        solo.score = 0.0;
        solo.anchors.push_back(hits[i]);
        next.push_back(std::move(solo));
        for (const Live& ch : beam) {
            const Anchor& a = ch.anchors.back();
            const Anchor& b = hits[i];
            if (b.q <= a.q) continue;
            const int64_t dq = static_cast<int64_t>(b.q) - a.q;
            const int64_t dr = static_cast<int64_t>(b.r) - a.r;
            if (dr < 0 || dr > maxGap || dq > maxGap) continue;
            double add = static_cast<double>(std::min(dq, dr));
            add -= 0.25 * static_cast<double>(std::abs(dq - dr));
            add -= 0.5 * std::sqrt(static_cast<double>(dq));
            Live nl = ch;
            nl.lastHit = static_cast<int>(i);
            nl.score = ch.score + add;
            nl.anchors.push_back(b);
            next.push_back(std::move(nl));
        }
        // keep the best BEAM by score
        std::sort(next.begin(), next.end(), [](const Live& x, const Live& y) {
            return x.score > y.score;
        });
        if (next.size() > BEAM) next.resize(BEAM);
        beam.swap(next);
        for (const Live& ch : beam) {
            if (ch.score > best.score) {
                best.score = ch.score;
                best.anchors = ch.anchors;
            }
        }
    }
    return best;
}

// Build an approximate CIGAR from a chain of anchors.
std::string anchorsToCigar(const Chain& chain, int readLen, int64_t& start, int64_t& refSpan) {
    std::string cig;
    int runLen = 0;
    char runOp = 0;
    auto emit = [&](int n, char op) {
        if (n <= 0) return;
        if (op == runOp) { runLen += n; return; }
        if (runOp) { cig += std::to_string(runLen); cig += runOp; }
        runOp = op;
        runLen = n;
    };
    if (chain.anchors.empty()) return cig;
    int64_t qCur = chain.anchors[0].q;
    int64_t rCur = chain.anchors[0].r;
    start = rCur - qCur;
    if (qCur > 0) emit(static_cast<int>(qCur), 'M');
    int64_t refUsed = qCur;
    for (size_t i = 1; i < chain.anchors.size(); ++i) {
        const int64_t dq = static_cast<int64_t>(chain.anchors[i].q) - qCur;
        int64_t dr = static_cast<int64_t>(chain.anchors[i].r) - rCur;
        if (dq <= 0) continue;
        if (dr < 0) dr = 0;
        if (dr > dq) { emit(static_cast<int>(dq), 'M'); emit(static_cast<int>(dr - dq), 'D'); }
        else { emit(static_cast<int>(dr), 'M'); emit(static_cast<int>(dq - dr), 'I'); }
        refUsed += dr;
        qCur = chain.anchors[i].q;
        rCur = chain.anchors[i].r;
    }
    if (readLen > qCur) {
        const int rest = static_cast<int>(readLen - qCur);
        emit(rest, 'M');
        refUsed += rest;
    }
    if (runOp) { cig += std::to_string(runLen); cig += runOp; }
    refSpan = refUsed;
    return cig;
}

std::atomic<uint64_t> gLongNoHits{0}, gLongNoChain{0}, gLongOk{0};
std::atomic<uint64_t> gLongHitTotal{0};

bool mapLongRead(const Reference& ref, const KmerIndex& idx, const char* read, int L, int k,
                 int w, std::vector<Hit>& hits, MapResult& res) {
    res = MapResult();
    if (L < k + 10) return false;
    seedQuery(idx, read, L, k, w, hits, 400000, 64);
    gLongHitTotal += hits.size();
    if (hits.size() < 2) { gLongNoHits++; return false; }

    // Seeds that match the forward strand of the reference have growing r with
    // growing q; seeds that match the reverse strand have shrinking r.  Work in
    // reverse-complement read coordinates for the latter so that both chains
    // run left to right.
    std::vector<Anchor> fwdA, revA;
    fwdA.reserve(hits.size());
    revA.reserve(hits.size());
    for (const Hit& h : hits) {
        if (h.orient == 0) fwdA.push_back({h.q, h.r});
        else revA.push_back({static_cast<uint32_t>(L - 1 - static_cast<int>(h.q)), h.r});
    }
    auto byQ = [](const Anchor& a, const Anchor& b) {
        if (a.q != b.q) return a.q < b.q;
        return a.r < b.r;
    };
    std::sort(fwdA.begin(), fwdA.end(), byQ);
    std::sort(revA.begin(), revA.end(), byQ);

    const int maxGap = 5000;
    Chain cf = chainAnchors(fwdA, maxGap);
    Chain cr = chainAnchors(revA, maxGap);
    const bool useRev = (cr.score > cf.score);
    Chain& best = useRev ? cr : cf;
    if (best.anchors.size() < 2) { gLongNoChain++; return false; }
    const Chain& second = useRev ? cf : cr;

    int64_t start = 0, refSpan = 0;
    std::string cig = anchorsToCigar(best, L, start, refSpan);
    if (cig.empty()) { gLongNoChain++; return false; }
    if (start < 0) start = 0;
    if (start + refSpan > static_cast<int64_t>(ref.length()))
        start = std::max<int64_t>(0, static_cast<int64_t>(ref.length()) - refSpan);

    // A competing chain elsewhere in the genome lowers the confidence.
    double secondScore = second.score;
    {
        std::vector<Anchor> others;
        const int64_t dlo = static_cast<int64_t>(best.anchors.front().r) - best.anchors.front().q;
        const int64_t dhi = static_cast<int64_t>(best.anchors.back().r) - best.anchors.back().q;
        const std::vector<Anchor>& pool = useRev ? fwdA : revA;
        for (const Anchor& a : pool) {
            const int64_t d = static_cast<int64_t>(a.r) - a.q;
            if (d >= dlo - 3000 && d <= dhi + 3000) continue;
            others.push_back(a);
        }
        if (others.size() >= 2) {
            Chain alt = chainAnchors(others, maxGap);
            if (alt.score > secondScore) secondScore = alt.score;
        }
    }

    res.mapped = true;
    res.reverse = useRev;
    res.contig = ref.contigOf(static_cast<uint64_t>(start));
    res.gpos = start;
    res.pos = start - static_cast<int64_t>(ref.contigOff[res.contig]);
    res.end = start + refSpan;
    res.score = static_cast<int>(best.score);
    res.votes = static_cast<int>(best.anchors.size());
    res.matches = 0;
    res.alnLen = L;
    res.cigar = cig;
    gLongOk++;

    double p = 0.0;
    if (secondScore > 0) p = secondScore / std::max(1.0, best.score);
    double mapq = (p <= 0) ? 60.0 : -10.0 * std::log10(p);
    if (best.anchors.size() < 5) mapq = std::min(mapq, 10.0);
    if (mapq < 0) mapq = 0;
    if (mapq > 60) mapq = 60;
    res.mapq = static_cast<int>(mapq);
    return true;
}

// --------------------------------------------------------------- sam writing

struct SamRecord {
    std::string text;
};

class Writer {
public:
    explicit Writer(int fd) : fd_(fd) { buf_.reserve(1 << 22); }
    ~Writer() { flush(); }
    void put(const std::string& s) {
        buf_ += s;
        if (buf_.size() >= (1u << 21)) flush();
    }
    void flush() {
        size_t off = 0;
        while (off < buf_.size()) {
            ssize_t w = ::write(fd_, buf_.data() + off, buf_.size() - off);
            if (w <= 0) break;
            off += static_cast<size_t>(w);
        }
        buf_.clear();
    }

private:
    int fd_;
    std::string buf_;
};

// ----------------------------------------------------------------- work queues

template <typename T>
class BlockingQueue {
public:
    explicit BlockingQueue(size_t cap) : cap_(cap) {}
    bool push(T v) {
        std::unique_lock<std::mutex> lk(m_);
        notFull_.wait(lk, [&] { return q_.size() < cap_ || closed_; });
        if (closed_) return false;
        q_.push_back(std::move(v));
        notEmpty_.notify_one();
        return true;
    }
    bool pop(T& out) {
        std::unique_lock<std::mutex> lk(m_);
        notEmpty_.wait(lk, [&] { return !q_.empty() || closed_; });
        if (q_.empty()) return false;
        out = std::move(q_.front());
        q_.pop_front();
        notFull_.notify_one();
        return true;
    }
    void close() {
        std::lock_guard<std::mutex> lk(m_);
        closed_ = true;
        notEmpty_.notify_all();
        notFull_.notify_all();
    }

private:
    std::mutex m_;
    std::condition_variable notEmpty_, notFull_;
    std::deque<T> q_;
    size_t cap_;
    bool closed_ = false;
};

struct ReadPair {
    std::string name1, name2;
    std::string seq1, seq2;
};

// Running estimate of the fragment length distribution, learned from the
// pairs that map consistently.  Used for the proper pair flag and to rescue a
// mate that could not be placed on its own.
class InsertStats {
public:
    double mu() const { return mu_; }
    double sd() const { return sd_; }
    void add(int32_t v) {
        std::lock_guard<std::mutex> lk(m_);
        if (done_) return;
        samples_.push_back(v);
        if (samples_.size() >= 20000) {
            std::sort(samples_.begin(), samples_.end());
            const size_t n = samples_.size();
            mu_ = samples_[n / 2];
            // Robust scale from the inter quartile range (normal reference:
            // sigma = IQR / 1.349).
            const double iqr = static_cast<double>(samples_[(3 * n) / 4]) -
                               static_cast<double>(samples_[n / 4]);
            sd_ = std::max(10.0, iqr / 1.349);
            done_ = true;
        }
    }

private:
    std::mutex m_;
    std::vector<int32_t> samples_;
    double mu_ = 350.0;
    double sd_ = 100.0;
    bool done_ = false;
};

// ------------------------------------------------------------------- fasta read

bool loadFasta(const std::string& path, Reference& ref) {
    FILE* f = fopen(path.c_str(), "rb");
    if (!f) return false;
    std::string data;
    {
        fseek(f, 0, SEEK_END);
        const long sz = ftell(f);
        fseek(f, 0, SEEK_SET);
        data.resize(sz > 0 ? static_cast<size_t>(sz) : 0);
        if (sz > 0 && fread(data.data(), 1, static_cast<size_t>(sz), f) != static_cast<size_t>(sz)) {
            fclose(f);
            return false;
        }
        fclose(f);
    }
    ref.contigName.clear();
    ref.contigOff.clear();
    ref.seq.clear();
    size_t i = 0;
    const size_t n = data.size();
    std::string name;
    while (i < n) {
        // find next header
        while (i < n && data[i] != '>') ++i;
        if (i >= n) break;
        ++i;
        size_t j = i;
        while (j < n && data[j] != '\n' && data[j] != ' ' && data[j] != '\t' && data[j] != '\r') ++j;
        name.assign(data, i, j - i);
        // skip to end of line
        while (j < n && data[j] != '\n') ++j;
        ++j;
        const size_t seqStart = ref.seq.size();
        ref.contigOff.push_back(seqStart);
        ref.contigName.push_back(name);
        while (j < n && data[j] != '>') {
            if (data[j] != '\n' && data[j] != '\r' && data[j] != ' ' && data[j] != '\t') {
                ref.seq.push_back(static_cast<uint8_t>(data[j]));
            }
            ++j;
        }
        // upper case
        for (size_t p = seqStart; p < ref.seq.size(); ++p) {
            ref.seq[p] = static_cast<uint8_t>(std::toupper(ref.seq[p]));
        }
    }
    if (!ref.contigOff.empty()) {
        // drop empty contigs
        std::vector<uint64_t> off;
        std::vector<std::string> nm;
        size_t start = 0;
        for (size_t c = 0; c + 1 < ref.contigOff.size(); ++c) {
            const uint64_t len = ref.contigOff[c + 1] - ref.contigOff[c];
            (void)len;
        }
        (void)start; (void)off; (void)nm;
    }
    ref.contigOff.push_back(ref.seq.size());
    return !ref.seq.empty();
}

// ------------------------------------------------------------------------ main

struct Config {
    uint32_t kShort = 19, wShort = 10;
    uint32_t kLong = 15, wLong = 10;
    bool paired = true;
};

}  // namespace

int main(int argc, char** argv) {
    if (argc < 7) {
        fprintf(stderr, "usage: %s ref.fa out.sam threads fd1 fd2 tech\n", argv[0]);
        return 2;
    }
    const std::string refPath = argv[1];
    const std::string outPath = argv[2];
    const int threads = std::max(1, atoi(argv[3]));
    const int fd1 = atoi(argv[4]);
    const int fd2 = atoi(argv[5]);
    const std::string tech = argv[6];

    Config cfg;
    cfg.paired = (fd2 >= 0);
    if (tech == "ont") { cfg.kLong = 15; cfg.wLong = 10; cfg.kShort = 19; cfg.wShort = 10; }
    else if (tech == "hifi") { cfg.kLong = 19; cfg.wLong = 10; cfg.kShort = 19; cfg.wShort = 10; }
    else { cfg.kLong = 19; cfg.wLong = 10; cfg.kShort = 19; cfg.wShort = 10; }

    Reference ref;
    if (!loadFasta(refPath, ref)) {
        fprintf(stderr, "failed to read reference %s\n", refPath.c_str());
        return 3;
    }
    fprintf(stderr, "[helixmap] reference: %zu contigs, %llu bp\n", ref.contigName.size(),
            static_cast<unsigned long long>(ref.length()));

    // The index k-mer length is chosen from the technology.
    uint32_t kIndex = cfg.paired ? cfg.kShort : cfg.kLong;
    KmerIndex idx;
    idx.build(ref, kIndex);
    fprintf(stderr, "[helixmap] index: k=%u entries=%zu\n", kIndex, idx.packed.size());

    const int outFd = ::open(outPath.c_str(), O_WRONLY | O_CREAT | O_TRUNC, 0644);
    if (outFd < 0) { fprintf(stderr, "cannot open %s\n", outPath.c_str()); return 4; }
    Writer writer(outFd);

    // header
    {
        std::string hdr = "@HD\tVN:1.6\tSO:unsorted\n";
        for (size_t c = 0; c < ref.contigName.size(); ++c) {
            hdr += "@SQ\tSN:" + ref.contigName[c] + "\tLN:" +
                   std::to_string(ref.contigOff[c + 1] - ref.contigOff[c]) + "\n";
        }
        writer.put(hdr);
    }

    const char* featPath = getenv("HELIX_FEATURES");
    FILE* featFile = featPath ? fopen(featPath, "w") : nullptr;
    InsertStats stats;
    std::atomic<uint64_t> nUnmappedMate{0}, nInconsistent{0}, nRescueTry{0}, nRescueOk{0};
    std::atomic<uint64_t> nPairFixed{0};
    BlockingQueue<ReadPair> inQueue(cfg.paired ? 2048 : 512);
    BlockingQueue<std::string> outQueue(4096);

    // ---- reader thread
    std::thread reader([&]() {
        LineReader lr1(fd1);
        LineReader* lr2 = cfg.paired ? new LineReader(fd2) : nullptr;
        std::string h1, h2, s1, s2, q1, q2;
        for (;;) {
            ReadPair rp;
            if (!readFastqRecord(lr1, rp.name1, rp.seq1, q1)) break;
            if (lr2) {
                if (!readFastqRecord(*lr2, rp.name2, rp.seq2, q2)) break;
            }
            if (!inQueue.push(std::move(rp))) break;
        }
        delete lr2;
        inQueue.close();
    });

    // ---- writer thread
    std::thread writerThread([&]() {
        std::string rec;
        while (outQueue.pop(rec)) writer.put(rec);
        writer.flush();
    });

    // ---- workers
    auto worker = [&](int tid) {
        DpWorkspace ws;
        DiagTable tabF, tabR;
        std::vector<Candidate> cands;
        std::vector<Hit> hits1, hits2;
        std::vector<char> rcbuf;
        std::string rec;
        for (;;) {
            ReadPair rp;
            if (!inQueue.pop(rp)) break;
            const int L1 = static_cast<int>(rp.seq1.size());
            const int L2 = cfg.paired ? static_cast<int>(rp.seq2.size()) : 0;
            const bool longRead = (L1 > 400) || (cfg.paired && L2 > 400);
            MapResult r1, r2;
            if (longRead) {
                if (cfg.paired) {
                    mapLongRead(ref, idx, rp.seq1.data(), L1, cfg.kLong, cfg.wLong, hits1, r1);
                    mapLongRead(ref, idx, rp.seq2.data(), L2, cfg.kLong, cfg.wLong, hits2, r2);
                } else {
                    mapLongRead(ref, idx, rp.seq1.data(), L1, cfg.kLong, cfg.wLong, hits1, r1);
                }
            } else {
                seedQuery(idx, rp.seq1.data(), L1, cfg.kShort, cfg.wShort, hits1, 20000, 128);
                mapShortRead(ref, idx, rp.seq1.data(), L1, hits1, ws, tabF, tabR, cands, rcbuf,
                                 INT64_MIN, 0, r1);
                if (cfg.paired) {
                    seedQuery(idx, rp.seq2.data(), L2, cfg.kShort, cfg.wShort, hits2, 20000, 128);
                    mapShortRead(ref, idx, rp.seq2.data(), L2, hits2, ws, tabF, tabR, cands, rcbuf,
                                 INT64_MIN, 0, r2);
                }
            }

            // ---- pairing: choose the placement pair that best explains the data
            bool proper = false;
            bool consistent = false;
            bool pairFixed1 = false, pairFixed2 = false;
            bool rescue1 = false, rescue2 = false;
            const double pairTol = envDouble("HELIX_PAIR_TOL", PAIR_TOLERANCE);
            const double insWeight = envDouble("HELIX_INS_WEIGHT", 1.0);
            const double rescueTol = envDouble("HELIX_RESCUE_TOL", 30.0);
            if (cfg.paired) {
                const double mu = stats.mu();
                const double sd = stats.sd();
                const int64_t maxIns = static_cast<int64_t>(mu + 5.0 * sd);
                const int64_t minIns = static_cast<int64_t>(std::max(1.0, mu - 5.0 * sd));
                int64_t ins = 0;
                int chosen1 = -1, chosen2 = -1;

                // Fragment size implied by two placements.  Mate 1 on the
                // forward strand means mate 2 is the rightmost one.
                auto insertOf = [&](const Placement& p1, const Placement& p2) -> int64_t {
                    return p1.reverse ? (p1.start + L1) - p2.start : (p2.start + L2) - p1.start;
                };
                auto pairOk = [&](const Placement& p1, const Placement& p2) -> bool {
                    if (p1.contig != p2.contig || p1.reverse == p2.reverse) return false;
                    const int64_t t = insertOf(p1, p2);
                    return t >= minIns && t <= maxIns;
                };

                if (r1.mapped && r2.mapped) {
                    chosen1 = 0;
                    chosen2 = 0;
                    if (pairOk(r1.alts[0], r2.alts[0])) {
                        consistent = true;
                        ins = insertOf(r1.alts[0], r2.alts[0]);
                    } else {
                        // The two best placements do not fit each other.  Look
                        // for the best combination that does and compare it
                        // with the best combination that does not.  A fragment
                        // size close to the expected one is worth a few points.
                        double bestCons = -1e18, bestIncons = -1e18;
                        int bi = -1, bj = -1;
                        int64_t bestIns = 0;
                        for (size_t i = 0; i < r1.alts.size(); ++i) {
                            for (size_t j = 0; j < r2.alts.size(); ++j) {
                                const Placement& a = r1.alts[i];
                                const Placement& b = r2.alts[j];
                                const double s = a.score + b.score;
                                int64_t t = 0;
                                bool ok = false;
                                if (a.contig == b.contig && a.reverse != b.reverse) {
                                    t = insertOf(a, b);
                                    ok = (t >= minIns && t <= maxIns);
                                }
                                if (!ok) {
                                    if (s > bestIncons) bestIncons = s;
                                    continue;
                                }
                                const double z = (static_cast<double>(t) - mu) / std::max(1.0, sd);
                                const double comb = s - insWeight * 0.5 * z * z;
                                if (comb > bestCons) {
                                    bestCons = comb;
                                    bi = static_cast<int>(i);
                                    bj = static_cast<int>(j);
                                    bestIns = t;
                                }
                            }
                        }
                        if (bi >= 0 && bestCons >= bestIncons - pairTol) {
                            applyPlacement(r1, r1.alts[bi], ref);
                            applyPlacement(r2, r2.alts[bj], ref);
                            chosen1 = bi;
                            chosen2 = bj;
                            consistent = true;
                            ins = bestIns;
                        pairFixed1 = (bi != 0) || (bj != 0);
                        pairFixed2 = pairFixed1;
                            nPairFixed++;
                        }
                    }
                    if (!consistent) nInconsistent++;
                } else if (r1.mapped || r2.mapped) {
                    nUnmappedMate++;
                }

                // Rescue: if one mate is well placed and the other is not (or
                // is inconsistent), re-place the other one in the window that
                // the well placed mate implies.  Both directions are tried.
                if (r1.mapped && (!r2.mapped || !consistent) && r1.votes >= 2) {
                    nRescueTry++;
                    const int64_t expect = r1.reverse ? (r1.gpos - static_cast<int64_t>(mu) + L1)
                                                      : (r1.gpos + static_cast<int64_t>(mu) - L2);
                    const int64_t half = static_cast<int64_t>(5.0 * sd) + 30;
                    MapResult r2b;
                    if (mapShortRead(ref, idx, rp.seq2.data(), L2, hits2, ws, tabF, tabR, cands,
                                     rcbuf, expect, half, r2b) && r2b.mapped &&
                        r2b.contig == r1.contig && r2b.reverse != r1.reverse) {
                        int64_t ins2 = r1.reverse ? (r1.pos + L1) - r2b.pos : (r2b.pos + L2) - r1.pos;
                        if (ins2 >= minIns && ins2 <= maxIns &&
                            static_cast<double>(r2b.score) >= r2.score - rescueTol) {
                            r2 = r2b;
                            r2.mapq = std::min(r2.mapq, 40);
                            nRescueOk++;
                            consistent = true;
                            ins = ins2;
                            rescue1 = false;
                            rescue2 = true;
                        }
                    }
                }
                if (!consistent && r2.mapped && (!r1.mapped) && r2.votes >= 2) {
                    nRescueTry++;
                    const int64_t expect = r2.reverse ? (r2.gpos - static_cast<int64_t>(mu) + L2)
                                                      : (r2.gpos + static_cast<int64_t>(mu) - L1);
                    const int64_t half = static_cast<int64_t>(5.0 * sd) + 30;
                    MapResult r1b;
                    if (mapShortRead(ref, idx, rp.seq1.data(), L1, hits1, ws, tabF, tabR, cands,
                                     rcbuf, expect, half, r1b) && r1b.mapped &&
                        r1b.contig == r2.contig && r1b.reverse != r2.reverse) {
                        int64_t ins2 = r2.reverse ? (r2.pos + L2) - r1b.pos : (r1b.pos + L1) - r2.pos;
                        if (ins2 >= minIns && ins2 <= maxIns &&
                            static_cast<double>(r1b.score) >= r1.score - rescueTol) {
                            r1 = r1b;
                            r1.mapq = std::min(r1.mapq, 40);
                            nRescueOk++;
                            consistent = true;
                            ins = ins2;
                            rescue1 = true;
                            rescue2 = false;
                        }
                    }
                }

                // Confidence of a read in the light of the pair: a rival
                // placement that fits the fragment size is a stronger
                // competitor than one that does not.
                auto pairMapq = [&](const MapResult& r, int chosen, const MapResult& other,
                                    int otherChosen, bool mate1, int readLen) -> int {
                    const Placement& p = r.alts[chosen];
                    const Placement& q = other.alts[otherChosen];
                    auto compat = [&](const Placement& x) {
                        return mate1 ? pairOk(x, q) : pairOk(q, x);
                    };
                    double best = p.score;
                    if (compat(p)) best += PAIR_BONUS;
                    int second = 0;
                    for (size_t i = 0; i < r.alts.size(); ++i) {
                        if (static_cast<int>(i) == chosen) continue;
                        int s = r.alts[i].score;
                        s += compat(r.alts[i]) ? PAIR_BONUS : -PAIR_BONUS;
                        if (s > second) second = s;
                    }
                    double prob = 0.0;
                    if (second > 0) prob = static_cast<double>(second) / std::max(1.0, best);
                    double mapq = (prob <= 0.0) ? 60.0 : -10.0 * std::log10(prob);
                    if (p.votes < 2) mapq = std::min(mapq, 5.0);
                    else if (p.votes < 4) mapq = std::min(mapq, 20.0);
                    if (p.score < readLen) mapq = std::min(mapq, 15.0);
                    if (mapq < 0) mapq = 0;
                    if (mapq > 60) mapq = 60;
                    return static_cast<int>(mapq);
                };

                if (consistent) {
                    if (chosen1 >= 0 && chosen2 >= 0) {
                        r1.mapq = pairMapq(r1, chosen1, r2, chosen2, true, L1);
                        r2.mapq = pairMapq(r2, chosen2, r1, chosen1, false, L2);
                    }
                    proper = true;
                    const int boost = 10;
                    r1.mapq = std::min(60, r1.mapq + boost);
                    r2.mapq = std::min(60, r2.mapq + boost);
                    if (ins > 0 && ins < 100000) stats.add(static_cast<int32_t>(ins));
                }
            }

            if (featFile) {
                fprintf(featFile, "%s\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\n",
                        rp.name1.c_str(), r1.mapped ? 1 : 0, r1.votes, r1.score, r1.secondScore,
                        r1.mapq, r1.nHits, r1.nLoci, r1.reverse ? 1 : 0,
                        pairFixed1 ? 1 : 0, consistent ? 1 : 0, rescue1 ? 1 : 0);
                if (cfg.paired)
                    fprintf(featFile, "%s\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\n",
                            rp.name2.c_str(), r2.mapped ? 1 : 0, r2.votes, r2.score, r2.secondScore,
                            r2.mapq, r2.nHits, r2.nLoci, r2.reverse ? 1 : 0,
                            pairFixed2 ? 1 : 0, consistent ? 1 : 0, rescue2 ? 1 : 0);
            }
            // emit
            auto emit = [&](const std::string& name, const MapResult& r, bool second) {
                rec.clear();
                rec += name; rec += '\t';
                int flag = second ? 0x80 : 0x40;
                if (r.mapped) {
                    if (r.reverse) flag |= 0x10;
                    if (proper) flag |= 0x2;
                    rec += std::to_string(flag);
                    rec += '\t';
                    rec += ref.contigName[r.contig];
                    rec += '\t';
                    rec += std::to_string(r.pos + 1);
                    rec += '\t';
                    rec += std::to_string(r.mapq);
                    rec += '\t';
                    rec += r.cigar;
                    rec += "\t*\t0\t0\t";
                } else {
                    flag |= 0x4;
                    rec += std::to_string(flag);
                    rec += "\t*\t0\t0\t*\t*\t0\t0\t";
                }
                rec += second ? rp.seq2 : rp.seq1;
                rec += '\t';
                rec += std::string(second ? rp.seq2.size() : rp.seq1.size(), 'I');
                rec += '\n';
                outQueue.push(std::move(rec));
                rec.clear();
            };
            emit(rp.name1, r1, false);
            if (cfg.paired) emit(rp.name2, r2, true);
        }
    };

    std::vector<std::thread> ws;
    for (int i = 0; i < threads; ++i) ws.emplace_back(worker, i);
    for (auto& t : ws) t.join();
    outQueue.close();
    writerThread.join();
    reader.join();
    if (featFile) fclose(featFile);
    fprintf(stderr, "[helixmap] insert estimate mu=%.1f sd=%.1f\n", stats.mu(), stats.sd());
    fprintf(stderr, "[helixmap] long: nohits=%llu nochain=%llu ok=%llu avgHits=%.1f\n",
            (unsigned long long)gLongNoHits.load(), (unsigned long long)gLongNoChain.load(),
            (unsigned long long)gLongOk.load(),
            gLongOk.load() ? (double)gLongHitTotal.load() / (double)gLongOk.load() : 0.0);
    fprintf(stderr, "[helixmap] unmapped-mate=%llu inconsistent=%llu rescue-try=%llu rescue-ok=%llu pair-fixed=%llu\n",
            (unsigned long long)nUnmappedMate.load(), (unsigned long long)nInconsistent.load(),
            (unsigned long long)nRescueTry.load(), (unsigned long long)nRescueOk.load(),
            (unsigned long long)nPairFixed.load());
    ::close(outFd);
    return 0;
}
