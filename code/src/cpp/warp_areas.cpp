// Outward buyer-space demand area enclosure for the upper-edge tariff archive.
#define main base_replay_main
#include "base_replay.cpp"
#undef main

struct Entry { int root, depth; vector<Line> line[2]; };

int main(int argc, char** argv) {
    if (argc != 5) return 2;
    ifstream fs(argv[1]), f(argv[2]);
    ofstream out(argv[3]);
    I lambda = stoll(argv[4]);
    int n;
    fs >> n;
    vector<I> volume(n), touch(n);
    vector<array<I, 2>> caps(n);
    for (int i = 0; i < n; i++) fs >> volume[i] >> touch[i];
    using A = array<I, 4>;
    A total{};
    int parts = 0;
    long long nlines = 0;
    vector<Entry> batch;
    batch.reserve(16384);
    auto flush = [&]() {
        vector<A> units(batch.size());
        #pragma omp parallel for schedule(static)
        for (size_t h = 0; h < batch.size(); h++) {
            auto& e = batch[h];
            I vol = volume.at(e.root);
            I denom = B * (I(1) << e.depth);
            A result{};
            for (auto& lines : e.line) {
                if (lines.empty()) continue;
                vector<I> middle, d;
                for (auto& l : lines)
                    middle.push_back(down(Wide(l.d[0]) + l.d[1] + l.d[2], 3));
                auto low = moments(lines, middle).al;
                I sum = 0;
                for (int i = 0; i < 3; i++) {
                    d.clear();
                    for (auto& l : lines) d.push_back(l.d[i]);
                    sum += moments(lines, d).ah;
                }
                I lo = down(4 * Wide(vol) * low, denom);
                I hi = up(4 * Wide(vol + 1) * up(sum, 3), denom);
                result[0] += lo;
                result[1] += hi;
                if (touch.at(e.root) < lambda)
                    result[3] += hi;
                else
                    result[2] += lo;
            }
            units[h] = result;
        }
        for (auto r : units)
            for (int k = 0; k < 4; k++) total[k] += r[k];
        batch.clear();
    };
    int root, mode;
    uint64_t path;
    while (f >> root >> path >> mode) {
        Entry e{root, 0, {}};
        while (path) {
            path /= 8;
            e.depth++;
        }
        require(e.depth <= 20, "area depth");
        for (int a = 0; a < 2; a++) {
            int t;
            f >> t;
            require(t >= 0 && t < 100, "area count");
            for (int k = 0; k < t; k++) {
                Line l;
                f >> l.q >> l.d[0] >> l.d[1] >> l.d[2];
                caps.at(root)[a] =
                    max(caps.at(root)[a], up(Wide(Q) * max({l.d[0], l.d[1], l.d[2]}), l.q));
                e.line[a].push_back(l);
                nlines++;
            }
            sort(e.line[a].begin(), e.line[a].end(), [](auto x, auto y) { return x.q < y.q; });
        }
        require(bool(f), "area syntax");
        batch.push_back(move(e));
        parts++;
        if (batch.size() >= 16384) flush();
    }
    require(f.eof(), "area EOF");
    flush();
    ofstream co(string(argv[3]) + ".caps");
    for (auto r : caps) co << r[0] << " " << r[1] << "\n";
    for (I q : total) out << q << " ";
    out << parts << " " << nlines << "\n";
    return 0;
}
