// iTAPAS -- improved Traffic Assignment by Paired Alternative Segments
//
// Implements the algorithm of Xie & Xie (2016), "New insights and improvements
// of using paired alternative segments for traffic assignment",
// Transportation Research Part B 93, 406-424:
//   * Procedure 4 (maximum-flow-first search, MFS) for PAS identification,
//     including the feedback loop and on-the-fly cycle removal;
//   * Procedure 5 (iTAPAS main loop) with one origin per PAS, PAS matching,
//     the "shift first" rule, local random PAS shifts and repeated PAS sweeps.
//
// Where this code departs from the paper (all switchable, see Params; the
// option -paper restores the paper's choices):
//   * shortest path trees are warm-started from the origin's previous tree and
//     accept a new label only if it is better by a small relative margin;
//   * Step 2 runs up to 100 PAS sweeps instead of 20 and the random local
//     shifts of Step 1.3 are off, which needs fewer (expensive) origin passes;
//   * when the origin owning a PAS runs out of flow on the costlier segment,
//     the replacement is picked from the origins known to use that segment
//     rather than from the next 50 origins;
//   * Newton steps that overshoot are corrected with a secant step.
//
// Input is the TNTP format used by github.com/bstabler/TransportationNetworks
// (and by tap-b).  Link cost is  fft*(1+B*(x/cap)^power) + tollFactor*toll
// + distanceFactor*length,  and the convergence measure is the relative gap
// TSTT/SPTT - 1, both exactly as in tap-b, so results are directly comparable.
//
// Build:  g++ -O3 -march=native -std=c++17 -pthread -o itapas itapas.cpp

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <string>
#include <thread>
#include <vector>

using std::vector;

static const double INF = std::numeric_limits<double>::infinity();

static void die(const char* fmt, const char* a = "") {
    fprintf(stderr, fmt, a);
    fprintf(stderr, "\n");
    exit(1);
}

typedef std::chrono::steady_clock Clock;
static double secondsSince(Clock::time_point t0) {
    return std::chrono::duration<double>(Clock::now() - t0).count();
}

// ----------------------------------------------------------------------------
// Network
// ----------------------------------------------------------------------------

enum CostType : uint8_t { COST_CONST = 0, COST_LINEAR = 1, COST_QUARTIC = 2, COST_GENERAL = 3 };

struct Network {
    int N = 0, A = 0, Z = 0, ftn = 0;  // nodes, links, zones, first through node (0-based)
    // Links are stored sorted by tail node (forward star order).
    vector<int> tail, head;
    vector<int> origId;       // position of the link in the input file
    vector<int> fstar;        // N+1 offsets into the link arrays
    vector<int> rstar, rlink; // reverse star: offsets and link ids sorted by head
    // cost(x) = t0 + k * x^beta
    vector<double> t0, k, beta;
    vector<uint8_t> ctype;
    // state
    vector<double> x, t, d;   // total flow, cost, derivative of cost
    // demand, sparse by origin
    vector<vector<std::pair<int, double>>> demand;
    double totalDemand = 0;
};

static inline void updateLink(Network& g, int a) {
    double xa = g.x[a];
    switch (g.ctype[a]) {
    case COST_CONST:
        break; // t = t0, d = 0 set once
    case COST_LINEAR:
        g.t[a] = g.t0[a] + g.k[a] * xa;
        break; // d = k set once
    case COST_QUARTIC: {
        if (xa <= 0) { g.t[a] = g.t0[a]; g.d[a] = 0; break; }
        double x2 = xa * xa;
        double kx3 = g.k[a] * x2 * xa;
        g.t[a] = g.t0[a] + kx3 * xa;
        g.d[a] = 4.0 * kx3;
        break;
    }
    default: {
        if (xa <= 0) { g.t[a] = g.t0[a]; g.d[a] = 0; break; }
        double b = g.beta[a];
        double p = g.k[a] * std::pow(xa, b - 1.0);
        g.t[a] = g.t0[a] + p * xa;
        g.d[a] = b * p;
    }
    }
}

// --- TNTP parsing ------------------------------------------------------------

static std::string readFile(const char* fn) {
    FILE* f = fopen(fn, "rb");
    if (!f) die("Cannot open file %s", fn);
    std::string s;
    char buf[1 << 16];
    size_t n;
    while ((n = fread(buf, 1, sizeof buf, f)) > 0) s.append(buf, n);
    fclose(f);
    return s;
}

// Reads "<TAG> value" metadata lines up to <END OF METADATA>; returns the
// offset of the first byte after the metadata block.
static size_t parseMetadata(const std::string& s, vector<std::pair<std::string, std::string>>& md) {
    size_t pos = 0;
    while (pos < s.size()) {
        size_t eol = s.find('\n', pos);
        if (eol == std::string::npos) eol = s.size();
        std::string line = s.substr(pos, eol - pos);
        size_t lt = line.find('<');
        size_t firstNonWs = line.find_first_not_of(" \t\r");
        if (lt != std::string::npos && lt == firstNonWs) {
            size_t gt = line.find('>', lt);
            if (gt != std::string::npos) {
                std::string tag = line.substr(lt + 1, gt - lt - 1);
                std::string val = line.substr(gt + 1);
                size_t c = val.find('~');
                if (c != std::string::npos) val = val.substr(0, c);
                for (auto& ch : tag) ch = (char)toupper((unsigned char)ch);
                md.push_back({tag, val});
                if (tag.find("END OF METADATA") != std::string::npos) return eol + 1;
            }
        } else if (firstNonWs != std::string::npos && line[firstNonWs] != '~') {
            // Data began without an END OF METADATA marker.
            return pos;
        }
        pos = eol + 1;
    }
    return pos;
}

static void readNetwork(Network& g, const char* netFile, const char* tripFile, double demandMult) {
    std::string s = readFile(netFile);
    vector<std::pair<std::string, std::string>> md;
    size_t pos = parseMetadata(s, md);
    int nLinks = -1;
    double distFactor = 0, tollFactor = 0;
    g.ftn = 0;
    for (auto& m : md) {
        if (m.first == "NUMBER OF ZONES") g.Z = atoi(m.second.c_str());
        else if (m.first == "NUMBER OF NODES") g.N = atoi(m.second.c_str());
        else if (m.first == "NUMBER OF LINKS") nLinks = atoi(m.second.c_str());
        else if (m.first == "FIRST THRU NODE") g.ftn = atoi(m.second.c_str()) - 1;
        else if (m.first == "DISTANCE FACTOR") distFactor = atof(m.second.c_str());
        else if (m.first == "TOLL FACTOR") tollFactor = atof(m.second.c_str());
    }
    if (g.Z <= 0 || g.N <= 0 || nLinks <= 0) die("Network file %s: missing metadata", netFile);
    if (g.ftn < 0) g.ftn = 0;

    struct RawLink { int tail, head, id; double cap, len, fft, B, power, toll; };
    vector<RawLink> raw;
    raw.reserve(nLinks);
    const char* p = s.c_str() + pos;
    const char* end = s.c_str() + s.size();
    while (p < end && (int)raw.size() < nLinks) {
        const char* eol = (const char*)memchr(p, '\n', end - p);
        if (!eol) eol = end;
        const char* q = p;
        while (q < eol && (*q == ' ' || *q == '\t' || *q == '\r')) q++;
        if (q < eol && *q != '~' && *q != '<') {
            double v[10];
            int n = 0;
            char* e;
            const char* c = q;
            while (n < 10 && c < eol) {
                double val = strtod(c, &e);
                if (e == c) break;
                v[n++] = val;
                c = e;
            }
            if (n >= 7) {
                RawLink L;
                L.tail = (int)v[0] - 1; L.head = (int)v[1] - 1;
                L.cap = v[2]; L.len = v[3]; L.fft = v[4]; L.B = v[5]; L.power = v[6];
                L.toll = n >= 9 ? v[8] : 0;
                L.id = (int)raw.size();
                if (L.tail < 0 || L.tail >= g.N || L.head < 0 || L.head >= g.N)
                    die("Network file %s: link endpoint out of range", netFile);
                raw.push_back(L);
            }
        }
        p = eol + 1;
    }
    if ((int)raw.size() != nLinks) die("Network file %s: fewer links than stated", netFile);
    g.A = nLinks;
    std::stable_sort(raw.begin(), raw.end(), [](const RawLink& a, const RawLink& b) { return a.tail < b.tail; });

    int A = g.A, N = g.N;
    g.tail.resize(A); g.head.resize(A); g.origId.resize(A);
    g.t0.resize(A); g.k.resize(A); g.beta.resize(A); g.ctype.resize(A);
    g.x.assign(A, 0.0); g.t.resize(A); g.d.resize(A);
    g.fstar.assign(N + 1, 0);
    for (int a = 0; a < A; a++) {
        const RawLink& L = raw[a];
        g.tail[a] = L.tail; g.head[a] = L.head; g.origId[a] = L.id;
        g.fstar[L.tail + 1]++;
        g.t0[a] = L.fft + tollFactor * L.toll + distFactor * L.len;
        g.beta[a] = L.power;
        double kk = (L.cap > 0) ? L.fft * L.B / std::pow(L.cap, L.power) : 0.0;
        g.k[a] = kk;
        if (kk == 0 || L.power == 0) {
            g.ctype[a] = COST_CONST;
            if (L.power == 0) g.t0[a] += kk; // x^0 = 1
            g.k[a] = 0;
        } else if (L.power == 1) g.ctype[a] = COST_LINEAR;
        else if (L.power == 4) g.ctype[a] = COST_QUARTIC;
        else g.ctype[a] = COST_GENERAL;
        g.t[a] = g.t0[a];
        g.d[a] = (g.ctype[a] == COST_LINEAR) ? g.k[a] : 0.0;
    }
    for (int n = 0; n < N; n++) g.fstar[n + 1] += g.fstar[n];
    g.rstar.assign(N + 1, 0);
    g.rlink.resize(A);
    for (int a = 0; a < A; a++) g.rstar[g.head[a] + 1]++;
    for (int n = 0; n < N; n++) g.rstar[n + 1] += g.rstar[n];
    {
        vector<int> fill(g.rstar.begin(), g.rstar.end() - 1);
        for (int a = 0; a < A; a++) g.rlink[fill[g.head[a]]++] = a;
    }

    // Trips
    std::string ts = readFile(tripFile);
    vector<std::pair<std::string, std::string>> tmd;
    size_t tpos = parseMetadata(ts, tmd);
    g.demand.assign(g.Z, {});
    const char* c = ts.c_str() + tpos;
    const char* tend = ts.c_str() + ts.size();
    int origin = -1;
    while (c < tend) {
        while (c < tend && (*c == ' ' || *c == '\t' || *c == '\r' || *c == '\n' || *c == ';')) c++;
        if (c >= tend) break;
        if (*c == '~') { while (c < tend && *c != '\n') c++; continue; }
        if (*c == 'O' || *c == 'o') {
            while (c < tend && !isdigit((unsigned char)*c) && *c != '\n') c++;
            origin = (int)strtol(c, (char**)&c, 10) - 1;
            if (origin < 0 || origin >= g.Z) die("Trips file %s: origin out of range", tripFile);
            continue;
        }
        char* e;
        long dest = strtol(c, &e, 10);
        if (e == c) { c++; continue; }
        c = e;
        while (c < tend && (*c == ' ' || *c == '\t')) c++;
        if (c < tend && *c == ':') c++;
        double val = strtod(c, &e);
        if (e == c) die("Trips file %s: malformed entry", tripFile);
        c = e;
        if (origin < 0) die("Trips file %s: demand before first Origin", tripFile);
        if (dest < 1 || dest > g.Z) die("Trips file %s: destination out of range", tripFile);
        val *= demandMult;
        if (val > 0 && dest - 1 != origin) {
            g.demand[origin].push_back({(int)dest - 1, val});
            g.totalDemand += val;
        }
    }
}

// ----------------------------------------------------------------------------
// Shortest paths: label-correcting with a deque (d'Esopo-Pape), honouring the
// first-through-node rule (centroids below ftn are never expanded unless they
// are the root).
// ----------------------------------------------------------------------------

struct SPWork {
    vector<int> queue;
    vector<uint8_t> state;
    explicit SPWork(int N) : queue(N + 1), state(N) {}
};

static void shortestPaths(const Network& g, int root, double* u, int* pred, SPWork& w) {
    const int N = g.N, cap = N + 1, ftn = g.ftn;
    const int* fstar = g.fstar.data();
    const int* head = g.head.data();
    const double* t = g.t.data();
    int* q = w.queue.data();
    uint8_t* st = w.state.data();
    for (int n = 0; n < N; n++) { u[n] = INF; pred[n] = -1; }
    memset(st, 0, N);
    int qh = 0, qt = 0;
    u[root] = 0;
    q[qt++] = root;
    st[root] = 1;
    while (qh != qt) {
        int n = q[qh];
        if (++qh == cap) qh = 0;
        st[n] = 2;
        double un = u[n];
        for (int a = fstar[n], ae = fstar[n + 1]; a < ae; a++) {
            int h = head[a];
            double nu = un + t[a];
            if (nu < u[h]) {
                u[h] = nu;
                pred[h] = a;
                if (h >= ftn && st[h] != 1) {
                    if (st[h] == 0) {
                        q[qt] = h;
                        if (++qt == cap) qt = 0;
                    } else {
                        if (--qh < 0) qh = cap - 1;
                        q[qh] = h;
                    }
                    st[h] = 1;
                }
            }
        }
    }
}

// Breadth-first order of the tree given by pred (parents before children).
// Returns the number of nodes in the tree; order[0] = root.
struct TreeWork {
    vector<int> first, child;
    explicit TreeWork(int N) : first(N + 2), child(N) {}
};

static int buildTreeOrder(const Network& g, int root, const int* pred, int* order, TreeWork& w) {
    const int N = g.N;
    const int* tail = g.tail.data();
    int* first = w.first.data();
    int* child = w.child.data();
    memset(first, 0, (N + 2) * sizeof(int));
    for (int n = 0; n < N; n++)
        if (pred[n] >= 0) first[tail[pred[n]] + 2]++;
    for (int n = 0; n < N; n++) first[n + 2] += first[n + 1];
    // first[p+1] is now the start of p's children; advance it while filling
    for (int n = 0; n < N; n++)
        if (pred[n] >= 0) child[first[tail[pred[n]] + 1]++] = n;
    // after filling, first[p] .. first[p+1] delimit p's children
    int cnt = 0;
    order[cnt++] = root;
    for (int k = 0; k < cnt; k++) {
        int p = order[k];
        for (int c = first[p], ce = first[p + 1]; c < ce; c++) order[cnt++] = child[c];
    }
    return cnt;
}

// Warm-started shortest paths.  pred/order describe the tree found for this
// root last time.  Labels are first recomputed along that tree with current
// costs (valid upper bounds), then corrected: one pass over the nodes in tree
// order followed by an ordinary label-correcting loop for whatever is left.
// Returns true if the tree changed (order must then be rebuilt).
//
// shrink = 1 - tol: a label is only replaced when the new one is smaller by a
// relative margin tol.  With tol = 0 the result is exact.  A small positive
// tol stops the tree from flipping between (nearly) equal-cost alternatives,
// which near equilibrium is most of the work.
static bool warmShortestPaths(const Network& g, int root, double* u, int* pred, const int* order, int cnt,
                              SPWork& w, double shrink) {
    const int N = g.N, cap = N + 1, ftn = g.ftn;
    const int* fstar = g.fstar.data();
    const int* head = g.head.data();
    const int* tail = g.tail.data();
    const double* t = g.t.data();
    int* q = w.queue.data();
    uint8_t* st = w.state.data();
    if (cnt < N)
        for (int n = 0; n < N; n++) u[n] = INF;
    u[root] = 0;
    for (int k = 1; k < cnt; k++) {
        int n = order[k];
        int a = pred[n];
        u[n] = u[tail[a]] + t[a];
    }
    memset(st, 0, N);
    bool changed = false;
    int qh = 0, qt = 0;
    for (int k = 0; k < cnt; k++) {
        int n = order[k];
        st[n] = 2;
        if (n < ftn && n != root) continue;
        double un = u[n];
        for (int a = fstar[n], ae = fstar[n + 1]; a < ae; a++) {
            int h = head[a];
            double nu = un + t[a];
            if (nu < u[h] * shrink) {
                u[h] = nu;
                pred[h] = a;
                changed = true;
                if (st[h] == 2 && h >= ftn) {
                    q[qt] = h;
                    if (++qt == cap) qt = 0;
                    st[h] = 1;
                }
            }
        }
    }
    if (cnt < N) // nodes that were unreachable before but have a label now
        for (int n = 0; n < N; n++)
            if (st[n] == 0 && u[n] < INF && n >= ftn) {
                q[qt] = n;
                if (++qt == cap) qt = 0;
                st[n] = 1;
            }
    while (qh != qt) {
        int n = q[qh];
        if (++qh == cap) qh = 0;
        st[n] = 2;
        double un = u[n];
        for (int a = fstar[n], ae = fstar[n + 1]; a < ae; a++) {
            int h = head[a];
            double nu = un + t[a];
            if (nu < u[h] * shrink) {
                u[h] = nu;
                pred[h] = a;
                if (h >= ftn && st[h] != 1) {
                    if (st[h] == 0) {
                        q[qt] = h;
                        if (++qt == cap) qt = 0;
                    } else {
                        if (--qh < 0) qh = cap - 1;
                        q[qh] = h;
                    }
                    st[h] = 1;
                }
            }
        }
    }
    return changed;
}

// ----------------------------------------------------------------------------
// iTAPAS
// ----------------------------------------------------------------------------

struct PAS {
    int origin;
    int headNode;
    int n1, n2;      // number of links in each segment
    int* links;      // links[0..n1) = segment 1, links[n1..n1+n2) = segment 2; each ordered tail->head
    int posActive;   // index in the active list
};

struct Params {
    double gapTarget = 1e-12;
    double maxTime = INF;
    int maxIter = 1000;
    double epsFlow = 1e-12;     // minimum origin flow for a potential link (paper: 1e-12)
    double thetaCost = 1e-16;   // minimum reduced cost for a potential link (paper: 1e-16)
    double mu = 0.5;            // cost effective factor (PAS match)
    double nu = 0.25;           // flow effective factor (PAS match)
    int sweeps = 100;           // max PAS sweeps per iteration (Step 2; paper: 20)
    int localShifts = 0;        // random PAS shifts after each origin (Step 1.3; paper: 100/400, -1 = that rule)
    int originSearch = 256;     // origins tried when a PAS runs dry (Step 2.1; paper: the next 50 origins)
    bool userLists = true;      // ...taken from the origins known to use the segment (false: paper's rule)
    int reassignTries = 64;     // owner changes allowed per PAS visit
    bool safeguard = true;      // secant correction of overshooting Newton steps
    double overshoot = 0.1;     // ...applied when the cost difference flips by more than this fraction
    bool takeover = true;       // an origin that re-identifies an existing PAS takes it over if it has more flow on e2
    double lambdaFactor = 1e-3; // skip shifts with cost difference < lambdaFactor * gap
    double spTol = 0.1;         // relative label tolerance of the trees, as a multiple of the gap
    int threads = 0;            // threads for gap evaluation only; 0 = all cores
    bool verify = false;
    bool quiet = false;
    const char* flowsFile = nullptr;
};

struct Solver {
    Network& g;
    Params prm;
    int N, A, Z;
    double* xr = nullptr;            // origin-based link flows, Z x A
    vector<PAS*> active;
    vector<vector<PAS*>> byHead;     // P_j of the paper
    vector<vector<int>> users;       // per link: origins that (may) have flow on it; cleaned lazily
    // per-origin scratch
    vector<double> u;
    int* pred = nullptr;             // tree of the origin being processed (points into predAll)
    vector<int> predAll, orderAll;   // per-origin shortest path tree and its BFS order, Z x N
    vector<int> treeCnt;             // nodes in each origin's tree
    SPWork spw;
    TreeWork trw;
    vector<int> mark, visit;         // stamps for MFS
    int stampMark = 0, stampVisit = 0;
    vector<int> seg1, seg2;
    uint64_t rng = 0x9E3779B97F4A7C15ULL;
    double spShrink = 1.0;           // 1 - relative label tolerance for the per-origin trees
    double lambda = 0;               // current minimum cost difference worth shifting
    // statistics
    long long nShifts = 0, nPasCreated = 0, nPasDeleted = 0, nMfs = 0, nCycles = 0, nMatch = 0, nOvershoot = 0;

    Solver(Network& net, const Params& p)
        : g(net), prm(p), N(net.N), A(net.A), Z(net.Z), byHead(net.N), users(net.A), u(net.N),
          predAll((size_t)net.Z * net.N), orderAll((size_t)net.Z * net.N), treeCnt(net.Z, 0),
          spw(net.N), trw(net.N), mark(net.N, 0), visit(net.N, 0) {
        xr = (double*)calloc((size_t)Z * A, sizeof(double));
        if (!xr) die("Out of memory allocating origin flows");
    }
    ~Solver() {
        for (PAS* p : active) { free(p->links); delete p; }
        free(xr);
    }

    inline double* xo(int r) { return xr + (size_t)r * A; }
    inline uint32_t rnd() {
        rng ^= rng << 13; rng ^= rng >> 7; rng ^= rng << 17;
        return (uint32_t)(rng >> 32);
    }

    // ---- initialization: sequential all-or-nothing on shortest path trees ----
    void initialize() {
        vector<double> load(N);
        vector<int> cnt(N), stack;
        stack.reserve(N);
        for (int r = 0; r < Z; r++) {
            if (g.demand[r].empty()) continue;
            pred = predAll.data() + (size_t)r * N;
            shortestPaths(g, r, u.data(), pred, spw);
            treeCnt[r] = buildTreeOrder(g, r, pred, orderAll.data() + (size_t)r * N, trw);
            std::fill(load.begin(), load.end(), 0.0);
            for (auto& od : g.demand[r]) {
                if (pred[od.first] < 0) die("Destination unreachable from its origin%s");
                load[od.first] += od.second;
            }
            // accumulate loads from the leaves of the tree towards the root
            std::fill(cnt.begin(), cnt.end(), 0);
            for (int n = 0; n < N; n++) if (pred[n] >= 0) cnt[g.tail[pred[n]]]++;
            stack.clear();
            for (int n = 0; n < N; n++) if (cnt[n] == 0 && pred[n] >= 0) stack.push_back(n);
            double* x0 = xo(r);
            while (!stack.empty()) {
                int n = stack.back();
                stack.pop_back();
                int a = pred[n];
                if (a < 0) continue;
                int m = g.tail[a];
                if (load[n] > 0) {
                    if (x0[a] <= 0) users[a].push_back(r);
                    x0[a] += load[n];
                    g.x[a] += load[n];
                    updateLink(g, a);
                    load[m] += load[n];
                }
                if (--cnt[m] == 0) stack.push_back(m);
            }
        }
    }

    // ---- PAS flow shift (Newton step, one origin per PAS) ----
    // Returns: 0 = nothing done (below lambda), 1 = shifted, flow remains on the
    // higher-cost segment, 2 = shifted and the higher-cost segment ran dry,
    // 3 = higher-cost segment carries no flow for this origin (PAS is idle).
    inline int shiftPAS(PAS* p, double minDiff) {
        return shiftSegments(p->links, p->n1, p->links + p->n1, p->n2, p->origin, minDiff, false);
    }

    // Shifts flow of one origin (x0) between two segments.  With from2Only the
    // shift is only made if segment 2 is the costlier one (new PAS from MFS).
    inline int shiftSegments(const int* l1, int n1, const int* l2, int n2, int r, double minDiff,
                             bool from2Only) {
        double* x0 = xo(r);
        const double* t = g.t.data();
        const double* d = g.d.data();
        double c1 = 0, c2 = 0, d1 = 0, d2 = 0;
        for (int i = 0; i < n1; i++) { c1 += t[l1[i]]; d1 += d[l1[i]]; }
        for (int i = 0; i < n2; i++) { c2 += t[l2[i]]; d2 += d[l2[i]]; }
        double diff = c2 - c1;
        const int *hi = l2, *lo = l1;
        int nhi = n2, nlo = n1;
        if (diff < 0) {
            if (from2Only) return 0;
            diff = -diff; hi = l1; lo = l2; nhi = n1; nlo = n2;
        }
        if (diff <= minDiff) return 0;
        double f = INF;
        for (int i = 0; i < nhi; i++) f = std::min(f, x0[hi[i]]);
        if (f <= prm.epsFlow) return 3;
        double den = d1 + d2;
        double delta = (den > 0) ? diff / den : f;
        int ret = 1;
        if (delta >= f) { delta = f; ret = 2; }
        double chi = 0, clo = 0;
        for (int i = 0; i < nhi; i++) {
            int a = hi[i];
            x0[a] -= delta;
            g.x[a] -= delta;
            updateLink(g, a);
            chi += t[a];
        }
        for (int i = 0; i < nlo; i++) {
            int a = lo[i];
            if (x0[a] <= 0) users[a].push_back(r);
            x0[a] += delta;
            g.x[a] += delta;
            updateLink(g, a);
            clo += t[a];
        }
        nShifts++;
        // Safeguard: the Newton step uses derivatives at the current flows, which
        // badly underestimate the response of a (nearly) empty segment.  If the
        // step overshot, take back the excess estimated by a secant through the
        // two cost differences.
        double ndiff = chi - clo;
        if (prm.safeguard && ndiff < -prm.overshoot * diff) {
            double back = delta * (-ndiff) / (diff - ndiff);
            for (int i = 0; i < nhi; i++) {
                int a = hi[i];
                if (x0[a] <= 0) users[a].push_back(r);
                x0[a] += back;
                g.x[a] += back;
                updateLink(g, a);
            }
            for (int i = 0; i < nlo; i++) {
                int a = lo[i];
                x0[a] -= back;
                g.x[a] -= back;
                updateLink(g, a);
            }
            nOvershoot++;
            ret = 1;
        }
        return ret;
    }

    void removePAS(PAS* p) {
        PAS* last = active.back();
        active[p->posActive] = last;
        last->posActive = p->posActive;
        active.pop_back();
        auto& lst = byHead[p->headNode];
        for (size_t i = 0; i < lst.size(); i++)
            if (lst[i] == p) { lst[i] = lst.back(); lst.pop_back(); break; }
        free(p->links);
        delete p;
        nPasDeleted++;
    }

    // Step 2.1: the owner's higher-cost segment is dry -- look for another
    // origin that still uses it; otherwise drop the PAS.
    bool reassignOrRemove(PAS* p) {
        const int* l1 = p->links;
        const int* l2 = p->links + p->n1;
        double c1 = 0, c2 = 0;
        for (int i = 0; i < p->n1; i++) c1 += g.t[l1[i]];
        for (int i = 0; i < p->n2; i++) c2 += g.t[l2[i]];
        const int* hi = (c2 >= c1) ? l2 : l1;
        int nhi = (c2 >= c1) ? p->n2 : p->n1;
        if (prm.userLists) {
            // Candidates are the origins recorded as users of the segment's least
            // shared link; take the one with the most flow on the whole segment.
            int b = hi[0];
            for (int i = 1; i < nhi; i++)
                if (users[hi[i]].size() < users[b].size()) b = hi[i];
            vector<int>& L = users[b];
            int best = -1;
            double bf = prm.epsFlow;
            size_t pos = L.empty() ? 0 : rnd() % L.size();
            for (int seen = 0; seen < prm.originSearch && !L.empty(); seen++) {
                if (pos >= L.size()) pos = 0;
                int o = L[pos];
                const double* x0 = xo(o);
                if (x0[b] <= 0) { // stale entry
                    L[pos] = L.back();
                    L.pop_back();
                    continue;
                }
                double f = INF;
                for (int i = 0; i < nhi; i++) { f = std::min(f, x0[hi[i]]); if (f <= bf) break; }
                if (f > bf) { bf = f; best = o; }
                pos++;
                if ((size_t)seen + 1 >= L.size()) break;
            }
            if (best >= 0) { p->origin = best; return true; }
        } else {
            for (int k = 1; k <= prm.originSearch && k < Z; k++) {
                int r = p->origin + k;
                if (r >= Z) r -= Z;
                const double* x0 = xo(r);
                double f = INF;
                for (int i = 0; i < nhi; i++) { f = std::min(f, x0[hi[i]]); if (f <= prm.epsFlow) break; }
                if (f > prm.epsFlow) { p->origin = r; return true; }
            }
        }
        removePAS(p);
        return false;
    }

    // ---- Step 1.2.1: PAS match ----
    // Looks for an existing PAS ending at head(a) whose higher-cost segment
    // ends with link a and that is still effective; shifts it at its own origin.
    bool matchPAS(int a, double redCost, double xra) {
        auto& lst = byHead[g.head[a]];
        const double* t = g.t.data();
        for (size_t idx = 0; idx < lst.size(); idx++) {
            PAS* p = lst[idx];
            const int* l1 = p->links;
            const int* l2 = l1 + p->n1;
            bool last1 = (l1[p->n1 - 1] == a), last2 = (l2[p->n2 - 1] == a);
            if (!last1 && !last2) continue;
            double c1 = 0, c2 = 0;
            for (int i = 0; i < p->n1; i++) c1 += t[l1[i]];
            for (int i = 0; i < p->n2; i++) c2 += t[l2[i]];
            double diff = last2 ? c2 - c1 : c1 - c2; // segment containing a must be the costlier one
            if (diff <= prm.mu * redCost) continue;
            const int* hi = last2 ? l2 : l1;
            int nhi = last2 ? p->n2 : p->n1;
            const double* x0 = xo(p->origin);
            double f = INF;
            for (int i = 0; i < nhi; i++) f = std::min(f, x0[hi[i]]);
            if (f <= prm.nu * xra) continue;
            int s = shiftPAS(p, 0.0);
            nMatch++;
            if (s == 1) return true;  // still flow on the higher-cost segment
            return false;             // ran dry: fall through to MFS
        }
        return false;
    }

    // ---- Step 1.2.3: store a newly identified PAS unless it already exists ----
    void registerPAS(int r, int headNode) {
        auto& lst = byHead[headNode];
        int n1 = (int)seg1.size(), n2 = (int)seg2.size();
        for (PAS* p : lst) {
            const int* a = nullptr;
            const int* b = nullptr;
            if (p->n1 == n1 && p->n2 == n2) { a = p->links; b = p->links + p->n1; }
            else if (p->n1 == n2 && p->n2 == n1) { a = p->links + p->n1; b = p->links; }
            else continue;
            if (memcmp(a, seg1.data(), n1 * sizeof(int)) == 0 && memcmp(b, seg2.data(), n2 * sizeof(int)) == 0) {
                // Duplicate (whatever origin it is tied to).  If its owner has (almost) no flow
                // left on the segment just found to be costlier while r does, r takes it over.
                if (prm.takeover && p->origin != r) {
                    const double* xp = xo(p->origin);
                    const double* xn = xo(r);
                    double fp = INF, fn = INF;
                    for (int q = 0; q < n2; q++) { fp = std::min(fp, xp[seg2[q]]); fn = std::min(fn, xn[seg2[q]]); }
                    if (fn > fp) p->origin = r;
                }
                return;
            }
        }
        PAS* p = new PAS;
        p->origin = r;
        p->headNode = headNode;
        p->n1 = n1; p->n2 = n2;
        p->links = (int*)malloc((n1 + n2) * sizeof(int));
        memcpy(p->links, seg1.data(), n1 * sizeof(int));
        memcpy(p->links + n1, seg2.data(), n2 * sizeof(int));
        p->posActive = (int)active.size();
        active.push_back(p);
        lst.push_back(p);
        nPasCreated++;
    }

    // ---- Procedure 4: maximum-flow-first search for potential link a at origin r ----
    void mfs(int r, int a) {
        const int i = g.tail[a], j = g.head[a];
        double* x0 = xo(r);
        const int* rstar = g.rstar.data();
        const int* rlink = g.rlink.data();
        const int* tail = g.tail.data();
        for (int rep = 0; rep < 1000; rep++) {
            if (x0[a] <= prm.epsFlow) return;
            nMfs++;
            // Step 1: label the tree path from j back to the origin
            ++stampMark;
            for (int n = j;;) {
                mark[n] = stampMark;
                if (n == r) break;
                n = tail[pred[n]];
            }
            // Step 2: walk back from i along maximum-flow links
            ++stampVisit;
            seg2.clear();
            seg2.push_back(a);
            int n = i;
            bool cycle = false;
            int cycleNode = -1;
            while (mark[n] != stampMark) {
                visit[n] = stampVisit;
                int best = -1;
                double bf = 0;
                for (int q = rstar[n], qe = rstar[n + 1]; q < qe; q++) {
                    int b = rlink[q];
                    if (x0[b] > bf) { bf = x0[b]; best = b; }
                }
                if (best < 0) return; // numerical dust: no inflow to follow
                seg2.push_back(best);
                int m = tail[best];
                if (visit[m] == stampVisit && mark[m] != stampMark) { cycle = true; cycleNode = m; break; }
                n = m;
            }
            if (!cycle && n == j) { cycle = true; cycleNode = j; } // walked around to j itself
            if (cycle) {
                // Step 2.3: remove the cycle flow, then search again.
                // The cycle is the tail of seg2 back to the link leaving cycleNode.
                // seg2 is in walk order (seg2[k+1] enters the tail of seg2[k]), so the
                // cycle runs from the link that enters cycleNode to the last link.
                size_t start = 0;
                if (cycleNode != j) {
                    start = seg2.size() - 1;
                    while (start > 0 && g.head[seg2[start]] != cycleNode) start--;
                }
                double delta = INF;
                for (size_t q = start; q < seg2.size(); q++) delta = std::min(delta, x0[seg2[q]]);
                for (size_t q = start; q < seg2.size(); q++) {
                    int b = seg2[q];
                    x0[b] -= delta;
                    g.x[b] -= delta;
                    updateLink(g, b);
                }
                nCycles++;
                continue;
            }
            // Step 2.1: build the two segments (tail -> head order)
            const int pt = n;
            std::reverse(seg2.begin(), seg2.end());
            seg1.clear();
            for (int m = j; m != pt; m = tail[pred[m]]) seg1.push_back(pred[m]);
            std::reverse(seg1.begin(), seg1.end());
            // Step 2.2: shift flow from e2 to e1 ("shift first")
            int st = shiftSegments(seg1.data(), (int)seg1.size(), seg2.data(), (int)seg2.size(), r, 0.0, true);
            if (st == 0 || st == 3) return; // tree is stale: e2 is no longer the costlier segment
            if (st == 1) {
                registerPAS(r, j);
                return;
            }
            // e2 ran dry before the costs were equalised: search for another PAS
        }
    }

    // ---- Step 1 for one origin ----
    double tSP = 0, tScan = 0, tLocal = 0, tSweep = 0;
    void processOrigin(int r) {
        auto c0 = Clock::now();
        pred = predAll.data() + (size_t)r * N;
        int* order = orderAll.data() + (size_t)r * N;
        if (warmShortestPaths(g, r, u.data(), pred, order, treeCnt[r], spw, spShrink))
            treeCnt[r] = buildTreeOrder(g, r, pred, order, trw);
        auto c1 = Clock::now();
        tSP += std::chrono::duration<double>(c1 - c0).count();
        double* x0 = xo(r);
        const double* t = g.t.data();
        const int* tail = g.tail.data();
        const int* head = g.head.data();
        const double eps = prm.epsFlow, theta = prm.thetaCost;
        for (int a = 0; a < A; a++) {
            double xa = x0[a];
            if (xa <= eps) continue;
            int j = head[a];
            if (pred[j] == a) continue;
            double rc = u[tail[a]] + t[a] - u[j];
            if (rc <= theta) continue;
            if (matchPAS(a, rc, xa)) continue;
            mfs(r, a);
        }
        auto c2 = Clock::now();
        tScan += std::chrono::duration<double>(c2 - c1).count();
        struct LT { double& acc; Clock::time_point s; ~LT() { acc += secondsSince(s); } } lt{tLocal, c2};
        // Step 1.3: local PAS shifts
        int nLocal = prm.localShifts;
        size_t np = active.size();
        if (np == 0) return;
        if (nLocal > (int)np) nLocal = (int)np;
        for (int q = 0; q < nLocal; q++) {
            PAS* p = active[rnd() % active.size()];
            shiftPAS(p, lambda);
        }
    }

    // ---- Step 2: repeated sweeps over all PASs ----
    void sweepPAS() {
        for (int s = 0; s < prm.sweeps; s++) {
            long long before = nShifts;
            for (size_t idx = 0; idx < active.size();) {
                PAS* p = active[idx];
                bool removed = false;
                for (int tries = 0;;) {
                    int st = shiftPAS(p, lambda);
                    if (st == 2) continue; // ran dry: check whether the costs are equal now
                    if (st != 3) break;
                    // the owner has no flow left on the costlier segment
                    if (tries++ >= prm.reassignTries) break;
                    if (!reassignOrRemove(p)) { removed = true; break; }
                }
                if (removed) continue; // slot idx now holds another PAS
                idx++;
            }
            if (nShifts == before) break;
        }
    }

    // ---- relative gap (TSTT / SPTT - 1), evaluated with fresh shortest paths ----
    double relativeGap(double* tsttOut = nullptr, double* spttOut = nullptr) {
        int nt = prm.threads > 0 ? prm.threads : (int)std::thread::hardware_concurrency();
        if (nt < 1) nt = 1;
        if (nt > Z) nt = Z;
        vector<double> part(nt, 0.0);
        auto work = [&](int tid) {
            vector<double> lu(N);
            vector<int> lp(N);
            SPWork w(N);
            double s = 0;
            for (int r = tid; r < Z; r += nt) {
                if (g.demand[r].empty()) continue;
                memcpy(lp.data(), predAll.data() + (size_t)r * N, N * sizeof(int));
                warmShortestPaths(g, r, lu.data(), lp.data(), orderAll.data() + (size_t)r * N, treeCnt[r], w, 1.0);
                for (auto& od : g.demand[r]) s += od.second * lu[od.first];
            }
            part[tid] = s;
        };
        if (nt == 1) work(0);
        else {
            vector<std::thread> th;
            for (int k = 0; k < nt; k++) th.emplace_back(work, k);
            for (auto& x : th) x.join();
        }
        double sptt = 0;
        for (double v : part) sptt += v;
        double tstt = 0;
        for (int a = 0; a < A; a++) tstt += g.x[a] * g.t[a];
        if (tsttOut) *tsttOut = tstt;
        if (spttOut) *spttOut = sptt;
        return tstt / sptt - 1.0;
    }

    double beckmann() const {
        double z = 0;
        for (int a = 0; a < A; a++) {
            double xa = g.x[a];
            if (xa <= 0) continue;
            z += xa * g.t0[a];
            if (g.ctype[a] != COST_CONST) z += g.k[a] * std::pow(xa, g.beta[a] + 1.0) / (g.beta[a] + 1.0);
        }
        return z;
    }

    // Consistency checks: sum of origin flows equals link flows; conservation per origin.
    void verify() {
        double maxLinkErr = 0, maxConsErr = 0, minFlow = 0;
        vector<double> sum(A, 0.0), bal(N);
        for (int r = 0; r < Z; r++) {
            const double* x0 = xo(r);
            std::fill(bal.begin(), bal.end(), 0.0);
            for (int a = 0; a < A; a++) {
                sum[a] += x0[a];
                bal[g.head[a]] += x0[a];
                bal[g.tail[a]] -= x0[a];
                minFlow = std::min(minFlow, x0[a]);
            }
            double tot = 0;
            for (auto& od : g.demand[r]) { bal[od.first] -= od.second; tot += od.second; }
            bal[r] += tot;
            for (int n = 0; n < N; n++) maxConsErr = std::max(maxConsErr, std::fabs(bal[n]));
        }
        for (int a = 0; a < A; a++) maxLinkErr = std::max(maxLinkErr, std::fabs(sum[a] - g.x[a]));
        printf("verify: max |sum_r x^r - x| = %.3e, max conservation error = %.3e, min origin flow = %.3e\n",
               maxLinkErr, maxConsErr, minFlow);
    }

    void run() {
        if (prm.localShifts < 0) prm.localShifts = (A > 10000) ? 400 : 100;
        auto t0 = Clock::now();
        initialize();
        double algTime = secondsSince(t0);
        double tstt, sptt;
        auto tg = Clock::now();
        double gap = relativeGap(&tstt, &sptt);
        double gapTime = secondsSince(tg);
        if (!prm.quiet)
            printf("Initialization: gap %.6e, time %.3f s\n", gap, algTime);
        int iter = 0;
        while (gap > prm.gapTarget && iter < prm.maxIter && algTime < prm.maxTime) {
            iter++;
            auto ti = Clock::now();
            // cost differences below lambda are not worth a shift at the current gap
            lambda = prm.lambdaFactor * gap;
            spShrink = 1.0 - std::min(1e-3, prm.spTol * gap);
            for (int r = 0; r < Z; r++) {
                if (g.demand[r].empty()) continue;
                processOrigin(r);
            }
            { auto cs = Clock::now(); sweepPAS(); tSweep += secondsSince(cs); }
            algTime += secondsSince(ti);
            tg = Clock::now();
            gap = relativeGap(&tstt, &sptt);
            gapTime += secondsSince(tg);
            if (!prm.quiet) {
                printf("Iteration %d: gap %.6e, obj %.10f, time %.4f, PAS %zu, shifts %lld\n", iter, gap,
                       beckmann(), algTime, active.size(), nShifts);
                fflush(stdout);
            }
        }
        printf("Finished: %d iterations, gap %.6e, time %.3f s (plus %.3f s evaluating gaps)\n", iter, gap,
               algTime, gapTime);
        printf("TSTT %.6f, SPTT %.6f, Beckmann %.10f\n", tstt, sptt, beckmann());
        printf("PAS: %zu active, %lld created, %lld removed; %lld shifts, %lld MFS searches, %lld matches, %lld cycles removed, %lld overshoots corrected\n",
               active.size(), nPasCreated, nPasDeleted, nShifts, nMfs, nMatch, nCycles, nOvershoot);
        printf("Time split: shortest paths %.2f, link scan + MFS/match %.2f, local shifts %.2f, PAS sweeps %.2f\n", tSP, tScan, tLocal, tSweep);
        if (prm.verify) verify();
    }

    void writeFlows(const char* fn) {
        FILE* f = fopen(fn, "w");
        if (!f) die("Cannot write %s", fn);
        vector<int> order(A);
        for (int a = 0; a < A; a++) order[g.origId[a]] = a;
        fprintf(f, "tail head flow cost\n");
        for (int k = 0; k < A; k++) {
            int a = order[k];
            fprintf(f, "%d %d %.12f %.12f\n", g.tail[a] + 1, g.head[a] + 1, g.x[a], g.t[a]);
        }
        fclose(f);
    }
};

static void usage() {
    printf("Usage: itapas <net.tntp> <trips.tntp> [options]\n"
           "  -gap <g>        target relative gap (default 1e-12)\n"
           "  -maxtime <s>    time limit in seconds (algorithm time, excluding gap evaluation)\n"
           "  -maxiter <n>    iteration limit\n"
           "  -flows <file>   write link flows\n"
           "  -demand <m>     demand multiplier\n"
           "  -threads <n>    threads used for gap evaluation (default: all cores)\n"
           "  -sweeps <n> -local <n> -lambda <f> -sptol <f> -eps <f> -theta <f> -mu <f> -nu <f>   tuning\n"
           "  -search <n> -tries <n> -overshoot <f> -notakeover -nouserlists -nosafeguard   tuning\n"
           "  -paper          follow Xie & Xie (2016) literally: 20 sweeps, 100/400 random local shifts,\n"
           "                  exact trees, dry PASs re-assigned among the next 50 origins only\n"
           "  -verify         check flow conservation at the end\n"
           "  -quiet          only print the summary\n");
}

int main(int argc, char** argv) {
    if (argc < 3) { usage(); return 1; }
    Params prm;
    double demandMult = 1.0;
    for (int i = 3; i < argc; i++) {
        std::string o = argv[i];
        auto next = [&]() -> const char* {
            if (i + 1 >= argc) die("Missing value for option %s", argv[i]);
            return argv[++i];
        };
        if (o == "-gap") prm.gapTarget = atof(next());
        else if (o == "-maxtime") prm.maxTime = atof(next());
        else if (o == "-maxiter") prm.maxIter = atoi(next());
        else if (o == "-flows") prm.flowsFile = next();
        else if (o == "-demand") demandMult = atof(next());
        else if (o == "-threads") prm.threads = atoi(next());
        else if (o == "-sweeps") prm.sweeps = atoi(next());
        else if (o == "-local") prm.localShifts = atoi(next());
        else if (o == "-lambda") prm.lambdaFactor = atof(next());
        else if (o == "-paper") {
            prm.sweeps = 20; prm.localShifts = -1; prm.lambdaFactor = 1e-3; prm.spTol = 0;
            prm.userLists = false; prm.originSearch = 50; prm.reassignTries = 1;
            prm.takeover = false; prm.safeguard = false;
        }
        else if (o == "-search") prm.originSearch = atoi(next());
        else if (o == "-notakeover") prm.takeover = false;
        else if (o == "-nouserlists") prm.userLists = false;
        else if (o == "-tries") prm.reassignTries = atoi(next());
        else if (o == "-nosafeguard") prm.safeguard = false;
        else if (o == "-overshoot") prm.overshoot = atof(next());
        else if (o == "-sptol") prm.spTol = atof(next());
        else if (o == "-eps") prm.epsFlow = atof(next());
        else if (o == "-theta") prm.thetaCost = atof(next());
        else if (o == "-mu") prm.mu = atof(next());
        else if (o == "-nu") prm.nu = atof(next());
        else if (o == "-verify") prm.verify = true;
        else if (o == "-quiet") prm.quiet = true;
        else { usage(); die("Unknown option %s", argv[i]); }
    }
    auto t0 = Clock::now();
    Network g;
    readNetwork(g, argv[1], argv[2], demandMult);
    printf("Network: %d nodes, %d links, %d zones, first through node %d, total demand %.3f (read in %.2f s)\n",
           g.N, g.A, g.Z, g.ftn + 1, g.totalDemand, secondsSince(t0));
    Solver s(g, prm);
    s.run();
    if (prm.flowsFile) s.writeFlows(prm.flowsFile);
    printf("Total wall time %.3f s\n", secondsSince(t0));
    return 0;
}
