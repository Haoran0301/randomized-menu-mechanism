// Exact integer Farkas supply verification and outward degree-3 interval integration
// for the 10,420-triangle base partition and inherited upper-edge tariff archive.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <limits>
#include <omp.h>
#include <set>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>

struct Simplex {
    static constexpr double eps = 1e-12;
    int m, n;
    std::vector<int> basic, nonbasic;
    std::vector<std::vector<double>> d;
    Simplex(const std::vector<std::vector<double>>& a, const std::vector<double>& b,
            const std::vector<double>& c)
        : m(b.size()), n(c.size()), basic(m), nonbasic(n + 1),
          d(m + 2, std::vector<double>(n + 2)) {
        for (int i = 0; i < m; i++) {
            for (int j = 0; j < n; j++) d[i][j] = a[i][j];
            basic[i] = n + i;
            d[i][n] = -1;
            d[i][n + 1] = b[i];
        }
        for (int j = 0; j < n; j++) {
            nonbasic[j] = j;
            d[m][j] = -c[j];
        }
        nonbasic[n] = -1;
        d[m + 1][n] = 1;
    }
    void pivot(int r, int s) {
        double k = 1 / d[r][s];
        for (int i = 0; i < m + 2; i++)
            if (i != r && d[i][s] != 0) {
                double v = d[i][s] * k;
                for (int j = 0; j < n + 2; j++)
                    if (j != s) d[i][j] -= d[r][j] * v;
            }
        for (int j = 0; j < n + 2; j++)
            if (j != s) d[r][j] *= k;
        for (int i = 0; i < m + 2; i++)
            if (i != r) d[i][s] *= -k;
        d[r][s] = k;
        std::swap(basic[r], nonbasic[s]);
    }
    bool run(int phase) {
        int k = phase == 1 ? m + 1 : m;
        for (int it = 0; it < 180; it++) {
            int s = -1, r = -1;
            for (int j = 0; j <= n; j++)
                if ((phase == 1 || nonbasic[j] != -1) &&
                    (s < 0 || std::pair(d[k][j], nonbasic[j]) < std::pair(d[k][s], nonbasic[s])))
                    s = j;
            if (d[k][s] >= -eps) return true;
            for (int i = 0; i < m; i++)
                if (d[i][s] > eps &&
                    (r < 0 || std::pair(d[i][n + 1] / d[i][s], basic[i]) <
                                  std::pair(d[r][n + 1] / d[r][s], basic[r])))
                    r = i;
            if (r < 0) return false;
            pivot(r, s);
        }
        return false;
    }
    bool solve(std::vector<double>& x) {
        int r = 0;
        for (int i = 1; i < m; i++)
            if (d[i][n + 1] < d[r][n + 1]) r = i;
        if (d[r][n + 1] < -eps) {
            pivot(r, n);
            if (!run(1) || std::abs(d[m + 1][n + 1]) > 1e-8) return false;
            for (int i = 0; i < m; i++)
                if (basic[i] == -1) {
                    int s = 0;
                    for (int j = 1; j <= n; j++)
                        if (std::abs(d[i][j]) > std::abs(d[i][s])) s = j;
                    if (std::abs(d[i][s]) > eps) pivot(i, s);
                    break;
                }
        }
        if (!run(2)) return false;
        x.assign(n, 0);
        for (int i = 0; i < m; i++)
            if (basic[i] < n && basic[i] >= 0) x[basic[i]] = d[i][n + 1];
        return true;
    }
};

using namespace std;
using I = long long;
using Wide = __int128;
constexpr I B = 1000000000000LL, Q = 1000000, AS = 1000000000000000000LL;
using P = array<I, 6>;
using Four = array<I, 4>;
using Ds = array<I, 3>;
bool relaxed_pin = false;
I integration_tol = 350000;
struct Range { I lo, hi; };
struct Node { P lo, hi; };
using Tri = array<Node, 3>;
struct Reverse { vector<P> p; P lo, hi; };
struct Root { Tri w; I area; };
struct Line { int q; Ds d; };
struct Block { int root, mode; uint64_t path; vector<Line> lines[2]; };
vector<Reverse> region;
vector<Root> roots;

struct ReverseTreeNode { P lo, hi; int begin, end, left = -1, right = -1; };
vector<ReverseTreeNode> reverse_tree;
vector<int> reverse_order;

int build_reverse_tree(int first, int end) {
    ReverseTreeNode node;
    node.begin = first;
    node.end = end;
    node.lo.fill(INT64_MAX);
    node.hi.fill(INT64_MIN);
    for (int j = first; j < end; j++) {
        const auto& r = region[reverse_order[j]];
        for (int k = 0; k < 6; k++) {
            node.lo[k] = min(node.lo[k], r.lo[k]);
            node.hi[k] = max(node.hi[k], r.hi[k]);
        }
    }
    int idx = reverse_tree.size();
    reverse_tree.push_back(node);
    if (end - first > 7) {
        int axis = node.hi[1] - node.lo[1] > node.hi[0] - node.lo[0];
        int mid = (first + end) / 2;
        nth_element(reverse_order.begin() + first, reverse_order.begin() + mid,
                    reverse_order.begin() + end, [&](int a, int b) {
                        return region[a].lo[axis] + region[a].hi[axis] <
                               region[b].lo[axis] + region[b].hi[axis];
                    });
        int left = build_reverse_tree(first, mid), right = build_reverse_tree(mid, end);
        reverse_tree[idx].left = left;
        reverse_tree[idx].right = right;
    }
    return idx;
}

struct Ticket { I C, K, q, d; };
vector<array<Ticket, 2>> gate;
using GateVertex = array<I, 2>;
struct GateSegment { I du, dv; Wide discount; };
struct GateHull { vector<GateVertex> vertices; vector<GateSegment> segments; };
vector<array<GateHull, 2>> gate_hulls;
vector<array<int, 2>> rev_index;
vector<int> root_index;

void require(bool ok, const char* s) {
    if (!ok) {
        cerr << s << "\n";
        abort();
    }
}

I down(Wide x, I y) {
    require(y > 0, "denominator");
    Wide n = x / y - (x % y < 0);
    require(n >= INT64_MIN && n <= INT64_MAX, "integer overflow");
    return (I)n;
}
I up(Wide x, I y) { return -down(-x, y); }

struct AffineCorrection { I c = 0, s = 0, t = 0; };
AffineCorrection condition[2][32][32];
vector<int> group_id;
I correction_bound = 0;

I correction(AffineCorrection a, const P& lo, const P& hi, int strong, bool upper) {
    I x = (a.s >= 0) == upper ? hi[strong] : lo[strong];
    I y = (a.t >= 0) == upper ? hi[1 - strong] : lo[1 - strong];
    Wide z = Wide(a.c) * B + Wide(a.s) * (x - 850000000000LL) + Wide(a.t) * (y - 500000000000LL);
    return upper ? up(z, 1000000000) : down(z, 1000000000);
}

Node midpoint(const Node& a, const Node& b) {
    Node n;
    for (int i = 0; i < 6; i++) {
        n.lo[i] = down(Wide(a.lo[i]) + b.lo[i], 2);
        n.hi[i] = up(Wide(a.hi[i]) + b.hi[i], 2);
    }
    return n;
}

Tri part(Tri t, int k) {
    int i = (k - 1) / 2, j = (i + 1) % 3, z = (i + 2) % 3;
    Node m = midpoint(t[j], t[z]);
    return k % 2 ? Tri{t[i], t[j], m} : Tri{t[i], m, t[z]};
}

I target(const P& v, int f) { return f == 2 ? v[0] + v[1] : f == 3 ? v[5] : v[f]; }

Wide dot(const Four& a, const Four& b) {
    Wide v = 0;
    for (int j = 0; j < 4; j++) v += Wide(a[j]) * b[j];
    return v;
}

bool separates(const Four& n, const array<Four, 3>& w, const vector<Four>& v) {
    Wide u = dot(n, w[0]), s = dot(n, v[0]);
    for (int j = 1; j < 3; j++) u = max(u, dot(n, w[j]));
    for (size_t j = 1; j < v.size(); j++) s = max(s, dot(n, v[j]));
    return u + s <= 0;
}

static thread_local int recent_key = 0;
static thread_local vector<Four> recent;

bool witness(const array<Four, 3>& w, const vector<Four>& vs) {
    if (vs.empty()) return true;
    if (size_t(recent_key) >= recent.size()) recent.resize(recent_key + 1, Four{});
    auto& old = recent[recent_key];
    if ((old[0] | old[1] | old[2] | old[3]) && separates(old, w, vs)) return true;
    for (int g = 0; g < 4; g++) {
        I upper = max({w[0][g], w[1][g], w[2][g]});
        bool forbidden = true;
        for (const auto& p : vs)
            if (upper + p[g] > 0) {
                forbidden = false;
                break;
            }
        if (forbidden) {
            old = Four{};
            old[g] = 1;
            return true;
        }
    }
    vector<vector<double>> mat = {{0, 1, 1, 0}};
    vector<double> rhs = {1};
    const double unit = double(B) * Q;
    for (auto v : vs)
        for (auto z : w) {
            double g[4];
            for (int i = 0; i < 4; i++) g[i] = double(Wide(v[i]) + z[i]) / unit;
            mat.push_back({g[0], g[1] - g[3], g[2] - g[3], -1});
            rhs.push_back(-g[3] - 2.e-9);
        }
    vector<double> sol;
    if (!Simplex(mat, rhs, {0, 0, 0, -1}).solve(sol)) return false;
    double l0 = max(0., sol[0]), l1 = clamp(sol[1], 0., 1.), l2 = clamp(sol[2], 0., 1. - l1);
    double den = max(1., l0);
    array<double, 4> prop = {l0, l1, l2, max(0., 1 - l1 - l2)};
    Four n{};
    I sum = 0;
    for (int j = 0; j < 4; j++) {
        double v = prop[j] / den * 1e14;
        if (!(v >= 0 && v <= 1.00001e14)) return false;
        n[j] = llround(v);
        sum += n[j];
    }
    if (sum > 0 && separates(n, w, vs)) {
        old = n;
        return true;
    }
    return false;
}

bool reciprocal_rank(const array<Four, 3>& w, const vector<Four>& vs, const Tri& t,
                     const Reverse& r, int rid) {
    if (gate.empty()) return witness(w, vs);
    if (witness(w, vs)) return true;
    auto index = rev_index[rid];
    for (int h = 0; h < 2; h++) {
        int axis = h ^ index[1];
        auto g = gate[index[0]][axis];
        if (!g.C || !g.K) continue;
        const vector<GateSegment>* segments =
            gate_hulls.empty() ? nullptr : &gate_hulls[index[0]][axis].segments;
        for (size_t s = 0; s < (segments ? segments->size() : 1); s++) {
            auto z = segments ? (*segments)[s] : GateSegment{g.q, Q - g.q, Wide(Q) * g.d};
            I den = z.du + z.dv;
            Wide top = -Wide(20) * B * den;
            for (const auto& v : t)
                top = max(top, Wide(den) * v.hi[h] + Wide(z.du) * v.hi[1 - h] + z.discount);
            vector<I> height;
            vector<Four> clipped;
            bool all = true;
            for (size_t k = 0; k < vs.size(); k++) {
                Wide raw = top - Wide(z.dv) * r.p[k][2 + h] - Wide(z.du) * r.p[k][4];
                I d = segments ? up(raw, den) : static_cast<I>(raw);
                height.push_back(d);
                if (d >= 0)
                    clipped.push_back(vs[k]);
                else
                    all = false;
            }
            if (clipped.empty()) continue;
            if (all) return false;
            for (size_t i = 0; i < vs.size(); i++)
                if (height[i] > 0)
                    for (size_t j = 0; j < vs.size(); j++)
                        if (height[j] < 0) {
                            Four v;
                            for (int k = 0; k < 4; k++)
                                v[k] = up(Wide(-height[j]) * vs[i][k] + Wide(height[i]) * vs[j][k],
                                          height[i] - height[j]);
                            clipped.push_back(v);
                        }
            if (!witness(w, clipped)) return false;
        }
    }
    return true;
}

bool valid(const Tri& t, const Line& l, bool both, int root, int axis) {
    I q = l.q;
    array<Four, 3> w;
    Four wm;
    wm.fill(INT64_MIN);
    P T{};
    T.fill(INT64_MIN);
    for (int i = 0; i < 3; i++) {
        auto a = t[i].lo, b = t[i].hi;
        I d = l.d[i];
        Wide dd = Wide(d) * Q;
        if (!gate.empty()) {
            auto g = gate[root_index[root]][axis];
            if (dd > Wide(Q - q) * g.C || dd > Wide(q) * g.K) return false;
            if (!gate_hulls.empty())
                for (auto pt : gate_hulls[root_index[root]][axis].vertices)
                    if (dd > Wide(Q - q) * pt[0] + Wide(q) * pt[1]) return false;
        }
        if (dd > Wide(q) * (a[4] - b[2]) || dd > Wide(Q - q) * (a[2] + a[3] - b[4]) ||
            (relaxed_pin ? (dd > Wide(Q - q) * (a[2] - 640000000000LL) ||
                            2 * dd > Wide(Q - q) * (3 * a[2] - 2 * B))
                         : 3 * dd > Wide(Q - q) * (3 * a[2] - 2 * B)) ||
            (both && 2 * dd > Wide(Q - q) * (2 * a[2] - b[4])))
            return false;
        w[i] = {0, Q * d - (Q - q) * a[2] - q * a[4], Q * d + q * (b[2] - a[4]),
                Q * d + (Q - q) * (b[4] - a[2])};
        for (int j = 1; j < 4; j++) wm[j] = max(wm[j], w[i][j]);
        for (int f = 0; f < 4; f++) T[f] = max(T[f], target(b, f) + 1);
    }
    auto excluded = [&](const P& lo, const P& hi) {
        if (wm[2] + q * hi[1] <= 0 || wm[3] - (Q - q) * lo[1] <= 0 ||
            wm[1] + Q * hi[0] + q * hi[1] <= 0)
            return true;
        for (int f = 0; f < 4; f++)
            if (T[f] + (f == 3 ? 2 * correction_bound : 0) > lo[2 + f]) return false;
        return true;
    };
    int stack[64], count = 0;
    if (!reverse_tree.empty()) stack[count++] = 0;
    while (count) {
        const auto& subtree = reverse_tree[stack[--count]];
        if (excluded(subtree.lo, subtree.hi)) continue;
        if (subtree.left >= 0) {
            require(count < 62, "reverse index depth");
            stack[count++] = subtree.right;
            stack[count++] = subtree.left;
            continue;
        }
        for (int rid = subtree.begin; rid < subtree.end; rid++) {
            const auto& r = region[reverse_order[rid]];
            if (wm[2] + q * r.hi[1] <= 0 || wm[3] - (Q - q) * r.lo[1] <= 0 ||
                wm[1] + Q * r.hi[0] + q * r.hi[1] <= 0)
                continue;
            bool overlap = false;
            for (int f = 0; f < 4; f++)
                overlap |= T[f] + (f == 3 ? 2 * correction_bound : 0) > r.lo[2 + f];
            if (!overlap) continue;
            vector<Four> vs(r.p.size());
            I mx = INT64_MIN;
            for (size_t k = 0; k < vs.size(); k++) {
                const P& v = r.p[k];
                vs[k] = {0, Q * (v[0] + 1) + q * (v[1] + 1), q * (v[1] + 1), -(Q - q) * v[1]};
                mx = max(mx, vs[k][1]);
            }
            if (mx + wm[1] <= 0) continue;
            for (int f = 0; f < 4; f++) {
                if (T[f] + (f == 3 ? 2 * correction_bound : 0) <= r.lo[2 + f]) continue;
                if (f == 3 && !group_id.empty()) {
                    auto idx = rev_index[int(&r - region.data())];
                    int orientation = axis ^ idx[1];
                    int own = group_id[root_index[root]], other = group_id[idx[0]];
                    auto a = condition[orientation][own][other],
                         b = condition[orientation][other][own];
                    I top = INT64_MIN;
                    for (int i = 0; i < 3; i++) {
                        I ranked = t[i].hi[5] + 1 + correction(a, t[i].lo, t[i].hi, axis, true);
                        w[i][0] = Q * ranked;
                        top = max(top, ranked);
                    }
                    if (top <= r.lo[5] + correction(b, r.lo, r.hi, idx[1], false)) continue;
                    for (size_t k = 0; k < vs.size(); k++) {
                        P upper = r.p[k];
                        upper[0]++;
                        upper[1]++;
                        vs[k][0] = -Q * (r.p[k][5] + correction(b, r.p[k], upper, idx[1], false));
                    }
                } else {
                    for (size_t k = 0; k < vs.size(); k++) vs[k][0] = -Q * r.p[k][2 + f];
                    for (int i = 0; i < 3; i++) w[i][0] = Q * (target(t[i].hi, f) + 1);
                }
                recent_key = 4 * int(&r - region.data()) + f;
                if (f == 3) {
                    if (!reciprocal_rank(w, vs, t, r, int(&r - region.data()))) return false;
                } else if (!witness(w, vs))
                    return false;
            }
        }
    }
    return true;
}

struct R { I n, d; };
bool le(R x, R y) { return Wide(x.n) * y.d <= Wide(y.n) * x.d; }
struct Seg { I q, d; R start; };
struct Moments { I al = 0, ah = 0, ml = 0, mh = 0; };

Moments moments(const vector<Line>& lines, const vector<I>& ds) {
    vector<Seg> h;
    for (size_t j = 0; j <= lines.size(); j++) {
        Seg l{j == lines.size() ? Q : lines[j].q, j == lines.size() ? 0 : ds[j], {0, 1}};
        if (l.d <= 0 && l.q != Q) continue;
        while (!h.empty()) {
            auto b = h.back();
            l.start = {l.q * b.d - b.q * l.d, l.q - b.q};
            if (!le(l.start, b.start)) break;
            h.pop_back();
        }
        if (h.empty()) l.start = {0, 1};
        h.push_back(l);
    }
    Moments m;
    for (size_t j = 1; j < h.size(); j++) {
        auto l = h[j - 1];
        R x = l.start, y = h[j].start;
        I yl = down(y.n, y.d), yh = up(y.n, y.d), xl = down(x.n, x.d), xh = up(x.n, x.d);
        auto v = [&](R r, bool upper) {
            Wide num = Wide(Q) * l.d * r.d - Wide(Q - l.q) * r.n;
            return upper ? up(num, l.q * r.d) : down(num, l.q * r.d);
        };
        I vl = v(x, false), vh = v(x, true), zl = v(y, false), zh = v(y, true);
        require(xl >= 0 && yl >= 0 && vl >= 0 && zl >= 0 && max({xh, yh, vh, zh}) <= 2 * B,
                "moment support");
        I dl = max(I(0), yl - xh), dh = yh - xl;
        m.al += down(Wide(dl) * (vl + zl), 2 * B);
        m.ah += up(Wide(dh) * (vh + zh), 2 * B);
        m.ml += down(down((Wide(xl) * (2 * vl + zl) + Wide(yl) * (vl + 2 * zl)), B) * Wide(dl),
                     6 * B);
        m.mh += up(up((Wide(xh) * (2 * vh + zh) + Wide(yh) * (vh + 2 * zh)), B) * Wide(dh),
                   6 * B);
    }
    return m;
}

Range money(const Tri& t, const vector<Line>& lines, const vector<Line>& upper_lines) {
    if (lines.empty()) return {0, 0};
    I k = max(I(0), 2 * B - 3 * min({t[0].lo[2], t[1].lo[2], t[2].lo[2]})), hl = 0, hh = 0;
    Ds L, H;
    for (int i = 0; i < 3; i++) {
        L[i] = 3 * t[i].lo[2] - 2 * B + k;
        H[i] = 3 * t[i].hi[2] - 2 * B + k;
        hl += L[i];
        hh += H[i];
    }
    vector<I> d, bar, weighted;
    Moments vert[3];
    for (int i = 0; i < 3; i++) {
        d.clear();
        for (auto& l : upper_lines) d.push_back(l.d[i]);
        vert[i] = moments(upper_lines, d);
    }
    for (auto& l : lines) {
        Wide s = 0, b = 0;
        for (int i = 0; i < 3; i++) {
            s += l.d[i];
            b += Wide(hl + L[i]) * l.d[i];
        }
        bar.push_back(down(s, 3));
        weighted.push_back(hl ? down(b, 4 * hl) : 0);
    }
    auto c = moments(lines, bar), wc = moments(lines, weighted);
    I sum = 0, first = 0;
    Wide upper = 0;
    for (int i = 0; i < 3; i++) {
        sum += vert[i].ah;
        first += vert[i].mh;
        upper += Wide(hh + H[i]) * vert[i].ah;
    }
    I lo = down(Wide(hl) * wc.al - Wide(k) * sum, 3 * B) - first;
    I hi = up(upper - 12 * Wide(k) * c.al, 12 * B) - 3 * c.ml;
    require(hi >= max(lo, I(0)), "reversed revenue interval");
    return {max(I(0), lo), hi};
}

vector<Line> half_prices(const vector<Line>& lines, int digit, bool ceil) {
    int i = (digit - 1) / 2, j = (i + 1) % 3, k = (i + 2) % 3;
    vector<Line> out = lines;
    for (auto& l : out) {
        Ds d = l.d;
        auto m = ceil ? up(Wide(d[j]) + d[k], 2) : down(Wide(d[j]) + d[k], 2);
        l.d = digit % 2 ? Ds{d[i], d[j], m} : Ds{d[i], m, d[k]};
    }
    return out;
}

struct Knot { int share; Ds d; };
static Wide turn(const Knot& a, const Knot& b, const Knot& c, int vertex) {
    return Wide(b.share - a.share) * (c.d[vertex] - a.d[vertex]) -
           Wide(c.share - a.share) * (b.d[vertex] - a.d[vertex]);
}
static vector<Knot> stable_lower(const vector<Knot>& z) {
    vector<int> id;
    for (size_t j = 0; j < z.size(); ++j) {
        while (id.size() >= 2) {
            auto& a = z[id[id.size() - 2]];
            auto& b = z[id.back()];
            if (turn(a, b, z[j], 0) + turn(a, b, z[j], 1) + turn(a, b, z[j], 2) < 0) break;
            id.pop_back();
        }
        id.push_back(j);
    }
    vector<Knot> kept;
    for (int j : id) {
        while (kept.size() >= 2) {
            auto& a = kept[kept.size() - 2];
            auto& b = kept.back();
            if (max({turn(a, b, z[j], 0), turn(a, b, z[j], 1), turn(a, b, z[j], 2)}) <= 0) break;
            kept.pop_back();
        }
        kept.push_back(z[j]);
    }
    return kept;
}
static vector<Knot> stable_upper(const vector<Knot>& z) {
    vector<int> h[3];
    vector<int> use(z.size());
    for (int v = 0; v < 3; ++v) {
        for (size_t j = 0; j < z.size(); ++j) {
            while (h[v].size() >= 2 && turn(z[h[v][h[v].size() - 2]], z[h[v].back()], z[j], v) >= 0)
                h[v].pop_back();
            h[v].push_back(j);
        }
        for (int j : h[v]) use[j] = 1;
    }
    size_t pos[3]{};
    vector<Knot> cap;
    for (size_t j = 0; j < z.size(); ++j)
        if (use[j]) {
            Knot p = z[j];
            for (int v = 0; v < 3; ++v) {
                while (h[v][pos[v] + 1] < int(j)) ++pos[v];
                auto& a = z[h[v][pos[v]]];
                auto& b = z[h[v][pos[v] + 1]];
                p.d[v] = a.d[v] + up(Wide(p.share - a.share) * (b.d[v] - a.d[v]), b.share - a.share);
            }
            cap.push_back(p);
        }
    return cap;
}
static vector<Line> interior_knots(const vector<Knot>& cap) {
    vector<Line> lines;
    for (auto& p : cap)
        if (0 < p.share && p.share < Q) lines.push_back({p.share, p.d});
    return lines;
}
static Range cubic_money(const Tri& t, const vector<Line>& lo, const vector<Line>& hi) {
    if (lo.empty()) return {0, 0};
    vector<Knot> zlo{{0, {0, 0, 0}}}, zhi = zlo;
    for (auto& l : lo) zlo.push_back({l.q, l.d});
    zlo.push_back({int(Q), {0, 0, 0}});
    for (auto& l : hi) zhi.push_back({l.q, l.d});
    zhi.push_back({int(Q), {0, 0, 0}});
    auto low = interior_knots(stable_lower(zlo)), high = interior_knots(stable_upper(zhi));
    const I k = max<I>(0, 2 * B - 3 * min({t[0].lo[2], t[1].lo[2], t[2].lo[2]}));
    auto point = [&](const Ds& weights, I den) {
        I a = 0, b = 0;
        for (int j = 0; j < 3; ++j) {
            a += weights[j] * t[j].lo[2];
            b += weights[j] * t[j].hi[2];
        }
        vector<I> ds;
        ds.reserve(max(low.size(), high.size()));
        auto sample = [&](const vector<Line>& ls, bool upper) {
            ds.clear();
            for (auto& l : ls) {
                I v = 0;
                for (int j = 0; j < 3; ++j) v += weights[j] * l.d[j];
                ds.push_back(upper ? up(v, den) : down(v, den));
            }
            return moments(ls, ds);
        };
        auto A = sample(low, false), C = sample(high, true);
        I al = 3 * down(a, den) - 2 * B + k, ah = 3 * up(b, den) - 2 * B + k;
        require(al >= 0 && ah >= al, "cubic price range");
        return Range{down(Wide(al) * A.al - Wide(k) * C.ah, B) - 3 * C.mh,
                     up(Wide(ah) * C.ah - Wide(k) * A.al, B) - 3 * A.ml};
    };
    // Positive 7-node degree-3 cubature: each vertex 1/20, each midpoint 2/15, barycenter 9/20.
    auto center = point({1, 1, 1}, 3);
    I l = 27 * center.lo, h = 27 * center.hi;
    for (int j = 0; j < 3; ++j) {
        Ds v{0, 0, 0};
        v[j] = 1;
        Ds m{1, 1, 1};
        m[j] = 0;
        auto vertex = point(v, 1), midpoint = point(m, 2);
        l += 3 * vertex.lo + 8 * midpoint.lo;
        h += 3 * vertex.hi + 8 * midpoint.hi;
    }
    return {down(l, 60), up(h, 60)};
}

Range revenue(const Tri& t, const vector<Line>& lo, const vector<Line>& hi, int depth = 0) {
    auto out = cubic_money(t, lo, hi);
    if (out.hi - out.lo > integration_tol || out.lo < 0) {
        auto elementary = money(t, lo, hi);
        out.lo = max(out.lo, elementary.lo);
        out.hi = min(out.hi, elementary.hi);
    }
    require(out.lo >= 0 && out.lo <= out.hi, "inconsistent parent interval");
    if (out.hi - out.lo <= integration_tol || depth >= (integration_tol == 1000 ? 9 : 5))
        return out;
    int e = 0;
    Wide longest = -1;
    for (int i = 0; i < 3; i++) {
        int j = (i + 1) % 3, k = (i + 2) % 3;
        I dx = t[j].lo[0] - t[k].lo[0], dy = t[j].lo[1] - t[k].lo[1];
        Wide n = Wide(dx) * dx + Wide(dy) * dy;
        if (n > longest) {
            e = i;
            longest = n;
        }
    }
    Range sum{0, 0};
    for (int s : {2 * e + 1, 2 * e + 2}) {
        auto a = revenue(part(t, s), half_prices(lo, s, false), half_prices(hi, s, true), depth + 1);
        sum.lo += a.lo;
        sum.hi += a.hi;
    }
    return {max(out.lo, down(sum.lo, 2)), min(out.hi, up(sum.hi, 2))};
}

void replay(istream& legal) {
    int n;
    legal >> n;
    region.resize(n);
    for (auto& r : region) {
        int nv;
        legal >> nv;
        require(nv >= 3 && nv < 1000, "polygon");
        r.lo.fill(INT64_MAX);
        r.hi.fill(INT64_MIN);
        for (int i = 0; i < nv; i++) {
            P v;
            for (int j = 0; j < 6; j++) {
                legal >> v[j];
                require(-4 * B < v[j] && v[j] < 4 * B, "vertex");
                r.lo[j] = min(r.lo[j], v[j]);
                r.hi[j] = max(r.hi[j], v[j] + 1);
            }
            r.p.push_back(v);
        }
    }
    reverse_order.resize(region.size());
    for (size_t i = 0; i < region.size(); i++) reverse_order[i] = i;
    if (!region.empty()) build_reverse_tree(0, region.size());
    legal >> n;
    roots.resize(n);
    for (auto& r : roots) {
        legal >> r.area;
        require(r.area >= 0 && r.area <= AS, "area");
        for (auto& v : r.w)
            for (int j = 0; j < 6; j++) {
                legal >> v.lo[j];
                require(-4 * B < v.lo[j] && v.lo[j] < 4 * B, "root value");
                v.hi[j] = v.lo[j] + 1;
            }
    }
    int ng;
    if (legal >> ng) {
        require(ng > 0 && ng < 100000, "gate count");
        gate.resize(ng);
        for (auto& row : gate)
            for (auto& g : row) {
                legal >> g.C >> g.K;
                require(0 <= g.C && g.C <= B && 0 <= g.K && g.K <= B, "gate intercepts");
                g.q = (g.C + g.K) ? down(Wide(2) * Q * g.C + g.C + g.K, 2 * (g.C + g.K)) : 0;
                g.d = up(max(Wide(Q - g.q) * g.C, Wide(g.q) * g.K), Q);
            }
        rev_index.resize(region.size());
        for (auto& x : rev_index) {
            legal >> x[0] >> x[1];
            require(x[0] >= 0 && x[0] < ng && (x[1] == 0 || x[1] == 1), "reverse gate id");
        }
        root_index.resize(n);
        for (int& i : root_index) {
            legal >> i;
            require(i >= 0 && i < ng, "root gate id");
        }
        require(bool(legal), "truncated gates");
        int groups;
        if (legal >> groups) {
            require(groups > 0 && groups <= 32, "conditional group count");
            group_id.resize(ng);
            for (int& id : group_id) {
                legal >> id;
                require(id >= 0 && id < groups, "conditional group id");
            }
            int rows;
            legal >> rows;
            require(rows >= 0 && rows <= 2 * groups * groups, "conditional rank count");
            set<array<int, 3>> unique;
            for (int i = 0; i < rows; i++) {
                int o, g, h;
                I c, s, t;
                legal >> o >> g >> h >> c >> s >> t;
                require((o == 0 || o == 1) && g >= 0 && g < groups && h >= 0 && h < groups &&
                            unique.insert({o, g, h}).second,
                        "conditional rank key");
                require(c >= -100000000 && c <= 100000000 && s >= -100000000 && s <= 100000000 &&
                            t >= -100000000 && t <= 100000000,
                        "conditional affine range");
                condition[o][g][h] = {c, s, t};
                correction_bound = max(correction_bound, 1000 * (abs(c) + abs(s) + abs(t)) + 2);
            }
            require(bool(legal), "truncated conditional rank");
            int interior;
            if (legal >> interior) {
                require(interior == 6, "gate hull knot count");
                gate_hulls.resize(ng);
                for (int id = 0; id < ng; id++)
                    for (int h = 0; h < 2; h++) {
                        auto& hull = gate_hulls[id][h];
                        auto g = gate[id][h];
                        vector<GateVertex> points = {{0, g.K}, {g.C, 0}};
                        for (int j = 0; j < interior; j++) {
                            I u, y;
                            legal >> u >> y;
                            require(bool(legal) && 0 <= u && u <= g.C && 0 <= y && y <= g.K,
                                    "gate hull coordinates");
                            points.push_back({u, y});
                        }
                        sort(points.begin(), points.end());
                        auto& v = hull.vertices;
                        for (auto p : points) {
                            if (!v.empty() && v.back()[0] == p[0]) continue;
                            while (v.size() >= 2) {
                                auto a = v[v.size() - 2], b = v.back();
                                if (Wide(b[0] - a[0]) * (p[1] - a[1]) >
                                    Wide(b[1] - a[1]) * (p[0] - a[0]))
                                    break;
                                v.pop_back();
                            }
                            v.push_back(p);
                        }
                        for (size_t j = 1; j < v.size(); j++) {
                            I du = v[j][0] - v[j - 1][0], dv = v[j - 1][1] - v[j][1];
                            require(du > 0 && dv >= 0, "gate hull order");
                            if (dv > 0)
                                hull.segments.push_back(
                                    {du, dv, Wide(dv) * v[j][0] + Wide(du) * v[j][1]});
                        }
                    }
            }
        }
    }
    vector<Block> blocks;
    vector<unordered_map<uint64_t, int>> trees(n);
    Block b;
    while (cin >> b.root >> b.path >> b.mode) {
        require(b.root >= 0 && b.root < n && b.mode >= 0 && b.mode <= 2, "header");
        auto& tree = trees[b.root];
        uint64_t path = b.path;
        require(tree.emplace(path, -1).second, "overlapping leaf");
        while (path) {
            unsigned digit = path % 8;
            require(digit >= 1 && digit <= 6, "dyadic path");
            int edge = (digit - 1) / 2;
            path /= 8;
            auto result = tree.emplace(path, edge);
            require(result.first->second == edge, "inconsistent tree split");
        }
        for (int a = 0; a < 2; a++) {
            int m;
            cin >> m;
            require(m >= 0 && m < 100 && (!m || b.mode == 2 || b.mode == a), "mode");
            b.lines[a].resize(m);
            for (auto& l : b.lines[a]) {
                cin >> l.q;
                require(l.q > 0 && l.q < Q, "slope");
                for (auto& d : l.d) {
                    cin >> d;
                    require(-B <= d && d <= B, "discount");
                }
            }
            sort(b.lines[a].begin(), b.lines[a].end(), [](auto& x, auto& y) { return x.q < y.q; });
            for (int j = 1; j < m; j++)
                require(b.lines[a][j - 1].q != b.lines[a][j].q, "slope");
        }
        require(bool(cin), "truncated menu");
        blocks.push_back(b);
    }
    require(cin.eof(), "menu syntax");
    I low = 0, high = 0, rejects = 0, count = 0;
    const char* report = getenv("REPLAY_ROOT_LEDGER");
    vector<array<I, 8>> ledger(report ? n : 0);
    #pragma omp parallel for schedule(dynamic, 32) reduction(+ : low, high, rejects, count)
    for (size_t j = 0; j < blocks.size(); j++) {
        auto& b = blocks[j];
        auto r = roots[b.root];
        Tri t = r.w;
        vector<int> digits;
        for (auto p = b.path; p; p /= 8) digits.push_back(p % 8);
        require(digits.size() <= 20, "depth");
        for (auto it = digits.rbegin(); it != digits.rend(); ++it) t = part(t, *it);
        I size = I(1) << digits.size(), l = 0, h = 0;
        for (int a = 0; a < 2; a++) {
            if (a)
                for (auto& v : t) {
                    swap(v.lo[0], v.lo[1]);
                    swap(v.lo[2], v.lo[3]);
                    swap(v.hi[0], v.hi[1]);
                    swap(v.hi[2], v.hi[3]);
                }
            auto& lines = b.lines[a];
            for (auto it = lines.begin(); it != lines.end(); ++it) {
                if (!valid(t, *it, b.mode == 2, b.root, a)) {
                    cerr << "invalid lottery root " << b.root << " path " << b.path
                         << " axis " << a << " q " << it->q << "\n";
                    abort();
                }
                count++;
            }
            Range v = revenue(t, lines, lines);
            l += v.lo;
            h += v.hi;
            if (report) {
                vector<Line> standard;
                const bool axis_only = getenv("REPLAY_AXIS_ONLY") != nullptr;
                for (auto line : lines) {
                    bool admitted = true;
                    for (int k = 0; k < 3; k++)
                        admitted &= 3 * Wide(line.d[k]) * Q <= Wide(Q - line.q) * (3 * t[k].lo[2] - 2 * B);
                    if (admitted || axis_only) standard.push_back(line);
                }
                Range other = standard.size() == lines.size() ? v : revenue(t, standard, standard);
                array<I, 4> units = {
                    down(4 * Wide(r.area) * v.lo, B * size),
                    up(4 * Wide(r.area + 1) * v.hi, B * size),
                    down(4 * Wide(r.area) * other.lo, B * size),
                    up(4 * Wide(r.area + 1) * other.hi, B * size)};
                for (int k = 0; k < 4; k++) {
                    #pragma omp atomic update
                    ledger[b.root][4 * a + k] += units[k];
                }
            }
        }
        Range units{down(4 * Wide(r.area) * l, B * size), up(4 * Wide(r.area + 1) * h, B * size)};
        low += units.lo;
        high += units.hi;
    }
    if (report) {
        ofstream f(report);
        require(bool(f), "root ledger output");
        for (auto r : ledger) {
            for (auto i : r) f << i << " ";
            f << "\n";
        }
    }
    cout << low << ' ' << high << ' ' << count << ' ' << rejects << ' ' << blocks.size() << "\n";
}

int main(int argc, char** argv) {
    ios::sync_with_stdio(false);
    cin.tie(nullptr);
    if (const char* mode = getenv("REPLAY_RELAXED")) relaxed_pin = string(mode) == "1";
    if (const char* tol = getenv("REPLAY_TOL")) integration_tol = stoll(tol);
    require(integration_tol >= 1000 && integration_tol <= 350000, "revenue tolerance");
    if (argc != 2) return 2;
    ifstream file(argv[1]);
    require(bool(file), "integer mesh");
    replay(file);
    return 0;
}
