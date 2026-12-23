// Rebuild exact endpoint discount ceilings from every upper-edge tariff record.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>
#include <vector>

using I = std::int64_t;
using W = __int128;

static I next_int(char*& p) {
    while (*p == ' ') p++;
    int s = 1;
    if (*p == '-') {
        s = -1;
        p++;
    }
    if (*p < '0' || *p > '9') throw std::runtime_error("missing integer");
    I v = 0;
    while (*p >= '0' && *p <= '9') v = 10 * v + (*p++ - '0');
    return s * v;
}

int main(int argc, char** argv) {
    if (argc != 2) return 2;
    FILE* f = fopen(argv[1], "rb");
    if (!f) return 2;
    std::vector<std::array<I, 6>> out(10420);
    char* p = nullptr;
    size_t size = 0;
    while (getline(&p, &size, f) > 0) {
        char* z = p;
        I k = next_int(z);
        next_int(z);
        next_int(z);
        for (int a = 0; a < 2; a++) {
            I n = next_int(z);
            auto& c = out.at(k);
            c[3 * a + 2] += n;
            for (int j = 0; j < n; j++) {
                I q = next_int(z);
                if (q <= 0 || q >= 1000000) return 3;
                I h = 0;
                for (int l = 0; l < 3; l++) h = std::max(h, next_int(z));
                for (int s = 0; s < 2; s++) {
                    I d = s ? q : 1000000 - q;
                    I b = (W(h) * 1000000 + d - 1) / d;
                    c[3 * a + s] = std::max(c[3 * a + s], b);
                }
            }
        }
    }
    free(p);
    fclose(f);
    for (auto& row : out) {
        for (auto v : row) printf("%lld ", (long long)v);
        puts("");
    }
    return 0;
}
