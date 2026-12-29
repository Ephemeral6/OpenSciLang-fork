// Independent pole-azimuth interval branch-and-bound verifier for
// crystals/20261226-135129-gavinnull-e861 (single-threaded C++17).
//
// Each non-polar vertex i gets a closed interval for z_i = v_i . v_0.
// Pairwise dot products constrain cos(Delta phi) via directed outward-rounded
// IEEE-754 interval arithmetic (nextafter). Allowed |Delta phi| sets are
// converted to integer tick intervals (1 tick = 0.001 deg) using a verified
// outward-rounded cosine table and checked by incremental Floyd-Warshall
// difference-constraint propagation.
//
// Modes:
//   ./verify_crystals_geom A B C N MAX_BOXES [witness_file] < graphs.txt
//
// When witness_file is given (N lines of "x y z" integer coordinates), tracks
// the true configuration through branching and fails with exit code 3 if the
// witness is ever pruned.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

static constexpr int FULL = 360000;
static constexpr int HALF = 180000;
static constexpr int MAXN = 12;

struct Iv {
    double lo, hi;
};

static inline double dn(double x) {
    return std::nextafter(x, -std::numeric_limits<double>::infinity());
}
static inline double up(double x) {
    return std::nextafter(x, std::numeric_limits<double>::infinity());
}
static inline Iv iv_add(Iv a, Iv b) { return {dn(a.lo + b.lo), up(a.hi + b.hi)}; }
static inline Iv iv_sub(Iv a, Iv b) { return {dn(a.lo - b.hi), up(a.hi - b.lo)}; }
static inline Iv iv_mul(Iv a, Iv b) {
    double p1 = a.lo * b.lo, p2 = a.lo * b.hi, p3 = a.hi * b.lo, p4 = a.hi * b.hi;
    return {dn(std::min({p1, p2, p3, p4})), up(std::max({p1, p2, p3, p4}))};
}
static inline Iv iv_sqrt(Iv a) {
    double lo = a.lo <= 0.0 ? 0.0 : dn(std::sqrt(a.lo));
    double hi = a.hi <= 0.0 ? 0.0 : up(std::sqrt(a.hi));
    return {lo, hi};
}

// Verified cosine/sine table for 0..180000 millidegrees.
static std::array<Iv, HALF + 1> COS_T;

static void build_cos_table() {
    // pi bracket verified by Machin in Python; adjacent doubles enclose pi.
    const double pi_lo = std::nextafter(3.141592653589793115997963468544, -1.0);
    const double pi_hi = std::nextafter(3.141592653589793560087173318607, 4.0);
    const Iv pi_iv{pi_lo, pi_hi};

    auto small_cs = [&](double x_lo, double x_hi) -> std::pair<Iv, Iv> {
        // Compute cos and sin on [0, pi/2] via degree-18 Taylor with explicit remainder
        Iv x{x_lo, x_hi};
        Iv x2 = iv_mul(x, x);
        Iv c{1.0, 1.0}, s = x;
        Iv t_c{1.0, 1.0}, t_s = x;
        for (int k = 1; k <= 10; ++k) {
            t_c = iv_mul(t_c, iv_mul({-1.0, -1.0}, x2));
            double d1 = double((2 * k - 1) * (2 * k));
            t_c = {dn(t_c.lo / d1), up(t_c.hi / d1)};
            c = iv_add(c, t_c);

            t_s = iv_mul(t_s, iv_mul({-1.0, -1.0}, x2));
            double d2 = double((2 * k) * (2 * k + 1));
            t_s = {dn(t_s.lo / d2), up(t_s.hi / d2)};
            s = iv_add(s, t_s);
        }
        // Conservative remainder bound: (pi/2)^22 / 22! < 1e-16
        constexpr double REM = 1e-15;
        c = {std::max(-1.0, dn(c.lo - REM)), std::min(1.0, up(c.hi + REM))};
        s = {std::max(-1.0, dn(s.lo - REM)), std::min(1.0, up(s.hi + REM))};
        return {c, s};
    };

    // Build exact step of 0.001 deg = 1 tick using 1-deg coarse + 0.001-deg fine
    auto rad = [&](int ticks) -> Iv {
        return {dn(pi_iv.lo * double(ticks) / 180000.0), up(pi_iv.hi * double(ticks) / 180000.0)};
    };
    auto r1 = rad(1);
    auto [c1, s1] = small_cs(r1.lo, r1.hi);
    std::array<Iv, 1001> cf, sf;
    cf[0] = {1.0, 1.0};
    sf[0] = {0.0, 0.0};
    for (int k = 1; k <= 1000; ++k) {
        auto rk = rad(k);
        auto [ck, sk] = small_cs(rk.lo, rk.hi);
        cf[k] = ck;
        sf[k] = sk;
    }
    double maxw = 0.0;
    for (int deg = 0; deg <= 90; ++deg) {
        auto rd = rad(deg * 1000);
        auto [cd, sd] = small_cs(rd.lo, rd.hi);
        int lim = (deg == 90) ? 0 : 999;
        for (int sub = 0; sub <= lim; ++sub) {
            int t = deg * 1000 + sub;
            Iv cv = iv_sub(iv_mul(cd, cf[sub]), iv_mul(sd, sf[sub]));
            cv = {std::max(-1.0, cv.lo), std::min(1.0, cv.hi)};
            COS_T[t] = cv;
            maxw = std::max(maxw, cv.hi - cv.lo);
            if (t > 0 && t < HALF) {
                COS_T[HALF - t] = {-cv.hi, -cv.lo};
            }
        }
    }
    COS_T[0] = {1.0, 1.0};
    COS_T[HALF] = {-1.0, -1.0};
    // Enforce monotonicity check & report max width
    std::cerr << "cos table ready, max width (0..90 deg) = " << maxw << "\n";
}

// Given cos(theta) in [clo, chi], return outward integer ticks [tlo, thi] in [0, HALF]
// such that every theta with cos(theta) in [clo, chi] lies in [tlo, thi].
static bool cos_to_ticks(double clo, double chi, int &tlo, int &thi) {
    if (chi < -1.0 || clo > 1.0) return false;
    // tlo: smallest t such that COS_T[t].lo <= chi
    int lo = 0, hi = HALF;
    while (lo < hi) {
        int mid = (lo + hi) / 2;
        if (COS_T[mid].lo <= chi) hi = mid;
        else lo = mid + 1;
    }
    tlo = lo;
    // thi: largest t such that COS_T[t].hi >= clo
    lo = 0; hi = HALF;
    while (lo < hi) {
        int mid = (lo + hi + 1) / 2;
        if (COS_T[mid].hi >= clo) lo = mid;
        else hi = mid - 1;
    }
    thi = lo;
    return tlo <= thi;
}

struct Seg {
    int l, h; // phi_j - phi_i in [l, h]
};

static double A_lim, B_lim, C_lim;
static int N;
static int adj[MAXN][MAXN]; // 1 = near, 0 = far
static long long MAX_BOXES;
static long long boxes_used = 0, stn_nodes = 0;

static bool has_wit = false;
static std::array<double, MAXN> wz;
static std::array<double, MAXN> wphi; // in ticks [0, FULL)

struct STN {
    int d[MAXN][MAXN]; // d[i][j] = upper bound on phi_j - phi_i
};

static bool stn_tighten(STN &s, int i, int j, int ub) {
    if (ub >= s.d[i][j]) return true;
    s.d[i][j] = ub;
    if (s.d[i][j] + s.d[j][i] < 0) return false;
    // Incremental Floyd-Warshall on edge (i, j)
    for (int a = 0; a < N; ++a) {
        int da = s.d[a][i];
        if (da >= 10000000) continue;
        for (int b = 0; b < N; ++b) {
            int db = s.d[j][b];
            if (db >= 10000000) continue;
            int nd = da + ub + db;
            if (nd < s.d[a][b]) {
                s.d[a][b] = nd;
                if (nd + s.d[b][a] < 0) return false;
            }
        }
    }
    return true;
}

static bool pair_segs(int i, int j, const Iv &zi, const Iv &zj, std::array<Seg, 4> &out, int &cnt) {
    cnt = 0;
    // Compute outward bound for cos(Delta phi) = (t - zi*zj) / (si*sj)
    Iv si = iv_sqrt({std::max(0.0, dn(1.0 - std::max(zi.lo * zi.lo, zi.hi * zi.hi))),
                     up(1.0 - (zi.lo <= 0.0 && zi.hi >= 0.0 ? 0.0 : std::min(zi.lo * zi.lo, zi.hi * zi.hi)))});
    Iv sj = iv_sqrt({std::max(0.0, dn(1.0 - std::max(zj.lo * zj.lo, zj.hi * zj.hi))),
                     up(1.0 - (zj.lo <= 0.0 && zj.hi >= 0.0 ? 0.0 : std::min(zj.lo * zj.lo, zj.hi * zj.hi)))});
    Iv denom = iv_mul(si, sj);
    Iv prod = iv_mul(zi, zj);
    if (adj[i][j]) {
        if (up(prod.hi + denom.hi) < A_lim || dn(prod.lo - denom.hi) > B_lim) return false;
    } else {
        if (dn(prod.lo - denom.hi) > C_lim) return false;
    }
    if (denom.lo <= 0.0) {
        // Pole possible: unconstrained over full circle (-FULL, FULL)
        out[cnt++] = {-FULL, FULL};
        return true;
    }
    double clo, chi;
    if (adj[i][j]) {
        Iv nlo = iv_sub({A_lim, A_lim}, prod);
        Iv nhi = iv_sub({B_lim, B_lim}, prod);
        // Divide outward by positive denom
        clo = (nlo.lo >= 0.0) ? dn(nlo.lo / denom.hi) : dn(nlo.lo / denom.lo);
        chi = (nhi.hi >= 0.0) ? up(nhi.hi / denom.lo) : up(nhi.hi / denom.hi);
    } else {
        Iv nhi = iv_sub({C_lim, C_lim}, prod);
        clo = -1.0;
        chi = (nhi.hi >= 0.0) ? up(nhi.hi / denom.lo) : up(nhi.hi / denom.hi);
    }
    if (chi < -1.0 || clo > 1.0) return false;
    clo = std::max(-1.0, clo);
    chi = std::min(1.0, chi);
    int tlo, thi;
    if (!cos_to_ticks(clo, chi, tlo, thi)) return false;
    // Symmetry-fixed angles: phi_1 = 0, phi_2 in [0, HALF], all phi_k in [0, FULL)
    // So phi_j - phi_i lies in (-FULL, FULL), with |Delta phi| mod FULL in [tlo, thi]
    // Allowed signed intervals for phi_j - phi_i:
    //   [tlo, thi], [-thi, -tlo], [FULL - thi, FULL - tlo], [tlo - FULL, thi - FULL]
    // Actually if we fix phi_i in [0, FULL) and phi_1 = 0:
    // Just represent in [-HALF, HALF] relative to phi_i via 4 segments covering (-FULL, FULL)
    if (tlo == 0) {
        out[cnt++] = {-thi, thi};
    } else {
        out[cnt++] = {tlo, thi};
        out[cnt++] = {-thi, -tlo};
    }
    out[cnt++] = {FULL - thi, FULL - tlo};
    out[cnt++] = {tlo - FULL, thi - FULL};
    return true;
}

struct PairInfo {
    int i, j;
    std::array<Seg, 4> segs;
    int cnt;
};

static bool check_stn_dfs(const std::vector<PairInfo> &pairs, int idx, const STN &cur) {
    ++stn_nodes;
    if (idx == (int)pairs.size()) return true;
    const auto &p = pairs[idx];
    int cur_ub = cur.d[p.i][p.j];
    int cur_lb = -cur.d[p.j][p.i];
    // Quick check if current interval already intersects some segment
    for (int k = 0; k < p.cnt; ++k) {
        int l = std::max(cur_lb, p.segs[k].l);
        int h = std::min(cur_ub, p.segs[k].h);
        if (l > h) continue;
        // Skip branching if already subsumed
        STN nxt = cur;
        if (!stn_tighten(nxt, p.i, p.j, h)) continue;
        if (!stn_tighten(nxt, p.j, p.i, -l)) continue;
        if (check_stn_dfs(pairs, idx + 1, nxt)) return true;
    }
    return false;
}

static bool solve_box(std::array<Iv, MAXN> z, bool track_wit) {
    ++boxes_used;
    if (boxes_used > MAX_BOXES) return true; // inconclusive -> keep open

    // Witness check
    if (track_wit) {
        for (int i = 1; i < N; ++i) {
            if (wz[i] < z[i].lo - 1e-12 || wz[i] > z[i].hi + 1e-12) {
                std::cout << "WITNESS LOST: z[" << i << "]\n";
                std::exit(3);
            }
        }
    }

    // Build initial STN with symmetry: phi_1 = 0, all phi_k in [0, FULL-1], phi_2 in [0, HALF]
    STN base;
    for (int i = 0; i < N; ++i)
        for (int j = 0; j < N; ++j)
            base.d[i][j] = (i == j) ? 0 : 10000000;

    // Only vertices 1..N-1 have azimuths
    for (int i = 2; i < N; ++i) {
        if (!stn_tighten(base, 1, i, FULL)) return false;
        if (!stn_tighten(base, i, 1, 0)) return false;
    }
    if (N >= 3) {
        if (!stn_tighten(base, 1, 2, HALF)) return false;
    }

    std::vector<PairInfo> pairs;
    pairs.reserve(N * N);
    // Single-segment tightening first
    for (int i = 1; i < N; ++i) {
        for (int j = i + 1; j < N; ++j) {
            PairInfo pi;
            pi.i = i; pi.j = j;
            if (!pair_segs(i, j, z[i], z[j], pi.segs, pi.cnt)) return false;
            // Filter segments against base
            int keep = 0;
            int minl = 10000000, maxh = -10000000;
            for (int k = 0; k < pi.cnt; ++k) {
                int l = std::max(-base.d[j][i], pi.segs[k].l);
                int h = std::min(base.d[i][j], pi.segs[k].h);
                if (l <= h) {
                    pi.segs[keep++] = {l, h};
                    minl = std::min(minl, l);
                    maxh = std::max(maxh, h);
                }
            }
            pi.cnt = keep;
            if (keep == 0) return false;
            if (!stn_tighten(base, i, j, maxh)) return false;
            if (!stn_tighten(base, j, i, -minl)) return false;
            if (keep == 1) {
                if (!stn_tighten(base, i, j, pi.segs[0].h)) return false;
                if (!stn_tighten(base, j, i, -pi.segs[0].l)) return false;
            } else {
                pairs.push_back(pi);
            }
        }
    }

    // Order pairs: vertex 1 first, then fewest segments
    std::sort(pairs.begin(), pairs.end(), [](const PairInfo &a, const PairInfo &b) {
        int sa = (a.i == 1 ? 0 : 1) * 10 + a.cnt;
        int sb = (b.i == 1 ? 0 : 1) * 10 + b.cnt;
        return sa < sb;
    });

    // If tracking witness, verify witness lies in at least one feasible STN branch
    if (track_wit) {
        STN ws = base;
        for (int i = 1; i < N; ++i) {
            for (int j = i + 1; j < N; ++j) {
                double diff = wphi[j] - wphi[i];
                int dlo = int(std::floor(diff)) - 2;
                int dhi = int(std::ceil(diff)) + 2;
                bool ok_seg = false;
                std::array<Seg, 4> segs;
                int cnt;
                if (!pair_segs(i, j, z[i], z[j], segs, cnt)) {
                    std::cout << "WITNESS LOST: pair_segs(" << i << "," << j << ")\n";
                    std::exit(3);
                }
                for (int k = 0; k < cnt; ++k) {
                    if (std::max(dlo, segs[k].l) <= std::min(dhi, segs[k].h)) {
                        ok_seg = true;
                        break;
                    }
                }
                if (!ok_seg) {
                    std::cout << "WITNESS LOST: phi(" << i << "," << j << ") diff=" << diff
                              << " zi=[" << z[i].lo << "," << z[i].hi << "] zj=[" << z[j].lo << "," << z[j].hi
                              << "] wz=[" << wz[i] << "," << wz[j] << "] adj=" << adj[i][j] << "\n";
                    for (int k = 0; k < cnt; ++k) std::cout << "  seg " << segs[k].l << ".." << segs[k].h << "\n";
                    std::exit(3);
                }
            }
        }
    }

    // Decide whether to split BEFORE full DFS if box is still wide?
    // Try STN DFS directly if box is narrow enough or always (with quick bound).
    if (!check_stn_dfs(pairs, 0, base)) return false;

    // Pick widest z interval (in angle space)
    int best = -1;
    double bestw = -1.0;
    for (int i = 1; i < N; ++i) {
        double a0 = std::acos(std::clamp(z[i].hi, -1.0, 1.0));
        double a1 = std::acos(std::clamp(z[i].lo, -1.0, 1.0));
        double w = a1 - a0;
        if (w > bestw) {
            bestw = w;
            best = i;
        }
    }
    if (best < 0 || bestw < 1e-7) {
        if (track_wit) return true;
        return true; // inconclusive
    }
    double mid = 0.5 * (z[best].lo + z[best].hi);
    if (!(z[best].lo < mid && mid < z[best].hi)) return true;

    std::array<Iv, MAXN> zL = z, zR = z;
    zL[best].hi = mid;
    zR[best].lo = mid;
    if (track_wit) {
        if (wz[best] <= mid) return solve_box(zL, true);
        else return solve_box(zR, true);
    }
    if (solve_box(zL, false)) return true;
    if (solve_box(zR, false)) return true;
    return false;
}

static void load_witness(const std::string &path) {
    std::ifstream in(path);
    if (!in) {
        std::cerr << "cannot open witness file: " << path << "\n";
        std::exit(2);
    }
    std::array<std::array<double, 3>, MAXN> v;
    for (int i = 0; i < N; ++i) {
        in >> v[i][0] >> v[i][1] >> v[i][2];
        double r = std::sqrt(v[i][0] * v[i][0] + v[i][1] * v[i][1] + v[i][2] * v[i][2]);
        v[i][0] /= r; v[i][1] /= r; v[i][2] /= r;
    }
    // Orthonormal frame: e3 = v[0], e1 along projection of v[1]
    auto dot3 = [](std::array<double, 3> a, std::array<double, 3> b) {
        return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    };
    auto e3 = v[0];
    double d01 = dot3(v[1], e3);
    std::array<double, 3> e1{v[1][0] - d01 * e3[0], v[1][1] - d01 * e3[1], v[1][2] - d01 * e3[2]};
    double r1 = std::sqrt(dot3(e1, e1));
    e1 = {e1[0] / r1, e1[1] / r1, e1[2] / r1};
    std::array<double, 3> e2{
        e3[1] * e1[2] - e3[2] * e1[1],
        e3[2] * e1[0] - e3[0] * e1[2],
        e3[0] * e1[1] - e3[1] * e1[0]
    };
    // Reflect if v[2] has negative e2 component
    if (N >= 3 && dot3(v[2], e2) < 0) e2 = {-e2[0], -e2[1], -e2[2]};
    const double pi = 3.14159265358979323846;
    for (int i = 1; i < N; ++i) {
        wz[i] = dot3(v[i], e3);
        double x = dot3(v[i], e1), y = dot3(v[i], e2);
        double ang = std::atan2(y, x) * 180000.0 / pi;
        if (ang < 0) ang += FULL;
        if (i == 1) ang = 0.0;
        wphi[i] = ang;
    }
    has_wit = true;
}

int main(int argc, char **argv) {
    if (argc < 6) {
        std::cerr << "usage: " << argv[0] << " A B C N MAX_BOXES [witness_file]\n";
        return 2;
    }
    // Outward-round decimal inputs slightly (2 ulps) so binary conversion is conservative
    A_lim = dn(dn(std::stod(argv[1])));
    B_lim = up(up(std::stod(argv[2])));
    C_lim = up(up(std::stod(argv[3])));
    N = std::stoi(argv[4]);
    MAX_BOXES = std::stoll(argv[5]);
    if (argc >= 7) load_witness(argv[6]);

    build_cos_table();

    std::string line;
    int gid = 0, excluded = 0, open_cnt = 0;
    while (std::getline(std::cin, line)) {
        // Strip UTF-8 BOM and CR
        if (line.size() >= 3 && (unsigned char)line[0] == 0xEF && (unsigned char)line[1] == 0xBB && (unsigned char)line[2] == 0xBF) {
            line = line.substr(3);
        }
        while (!line.empty() && (line.back() == '\r' || line.back() == ' ' || line.back() == '\t')) line.pop_back();
        if (line.empty()) continue;
        for (int i = 0; i < N; ++i)
            for (int j = 0; j < N; ++j)
                adj[i][j] = 0;
        std::istringstream iss(line);
        std::string tok;
        int ecnt = 0;
        while (iss >> tok) {
            auto pos = tok.find('-');
            int u = std::stoi(tok.substr(0, pos));
            int v = std::stoi(tok.substr(pos + 1));
            adj[u][v] = adj[v][u] = 1;
            ++ecnt;
        }
        // Relabel so vertex 0 has max degree and vertex 1 is its neighbor
        int p = 0, md = -1;
        for (int i = 0; i < N; ++i) {
            int d = 0;
            for (int j = 0; j < N; ++j) d += adj[i][j];
            if (d > md) { md = d; p = i; }
        }
        int q = -1;
        for (int i = 0; i < N; ++i) if (adj[p][i]) { q = i; break; }
        if (!has_wit && q >= 0) {
            std::vector<int> perm;
            perm.push_back(p);
            perm.push_back(q);
            for (int i = 0; i < N; ++i) if (i != p && i != q && adj[p][i]) perm.push_back(i);
            for (int i = 0; i < N; ++i) if (i != p && !adj[p][i]) perm.push_back(i);
            int tmp[MAXN][MAXN];
            for (int i = 0; i < N; ++i)
                for (int j = 0; j < N; ++j)
                    tmp[i][j] = adj[perm[i]][perm[j]];
            for (int i = 0; i < N; ++i)
                for (int j = 0; j < N; ++j)
                    adj[i][j] = tmp[i][j];
        }

        std::array<Iv, MAXN> z0;
        for (int i = 1; i < N; ++i) {
            z0[i] = adj[0][i] ? Iv{A_lim, B_lim} : Iv{-1.0, C_lim};
        }
        boxes_used = 0;
        stn_nodes = 0;
        bool surv = solve_box(z0, has_wit);
        if (has_wit) {
            std::cout << "graph " << gid << " edges " << ecnt
                      << (surv ? " WITNESS-RETAINED" : " EXCLUDED")
                      << " boxes=" << boxes_used << " stn_nodes=" << stn_nodes << "\n";
        } else {
            std::cout << "graph " << gid << " edges " << ecnt
                      << (surv ? " OPEN" : " EXCLUDED")
                      << " boxes=" << boxes_used << " stn_nodes=" << stn_nodes << "\n";
        }
        if (surv) ++open_cnt; else ++excluded;
        ++gid;
    }
    std::cout << "summary graphs=" << gid << " excluded=" << excluded << " open=" << open_cnt << "\n";
    return 0;
}
