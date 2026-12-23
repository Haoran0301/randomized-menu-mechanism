# A Randomized Menu Mechanism for the Two-Bidder Two-Item Uniform Auction

Haoran Sun · Peking University · December 2026

The [paper](paper/main.pdf) constructs a purely piecewise-affine opponent-contingent lottery-menu mechanism $\mathcal{M}$ for the symmetric two-bidder, two-item independent $\mathrm{Uniform}[0,1]$ auction, with a computer-assisted two-sided expected-revenue enclosure:

$$\mathbf{0.87734522167395187149} \;\le\; \mathrm{Rev}(\mathcal{M}) \;\le\; \mathbf{0.87734522786972591565}.$$

The dominant-strategy incentive compatibility (DSIC) and individual rationality (IR) guarantees hold in expected utility over the mechanism's internal lottery draws at every report profile in $[0,1]^4$, and marginal unit supply holds pointwise everywhere on $[0,1]^4$. Holding $\mathcal{M}$'s corner prices fixed, the dyadic partial-bundle offers raise expected revenue by strictly more than **$+0.00139233$** ($+1{,}392.33\text{ ppm}$) over its deterministic four-corner restriction $\mathcal{D}$. Relative to a separately optimized deterministic conditional-menu benchmark $\mathcal{B}$ ($\mathrm{Rev}(\mathcal{B}) \approx 0.87703617$), $\mathcal{M}$ achieves an interval-certified net gain of at least **$+0.00030905$** ($+309.05\text{ ppm}$).

## Setup

Use Python 3.10 or newer and a writable temporary directory. The core evaluator and verifier use only the Python standard library. On 64-bit Linux, use GNU `g++` with C++17, OpenMP, and signed 128-bit integers (`__int128`). On macOS, follow the [Apple Clang setup and verification run](reproduction/macos.md). Run commands from the project root.

### Restore the tariff archive first

Both evaluation and verification require the uncompressed dyadic upper-edge tariff table `code/data/upper_tariffs.txt` (`446,401,059` bytes, SHA-256 `f9ba6252dc61324eca5155d2eed1aab33e66e86d7406c64c2e739d16f654a4dc`). Download both tariff files (`upper_tariffs.manifest.json` and `upper_tariffs.txt.gz.part01`) from [release `v1.0.0`](https://github.com/Haoran0301/randomized-menu-mechanism/releases/tag/v1.0.0) into `release_assets/` at the project root. If the table is already unpacked elsewhere, set `MECHANISM_TARIFFS_PATH` to its path.

```bash
python3 code/scripts/pack_upper_tariffs.py unpack --in-dir release_assets/
sha256sum code/SHA256SUMS
python3 code/check_files.py
```

The SHA-256 digest of `code/SHA256SUMS` (`5f3cea810b13da4e65dfc5b928bc88439342bf2f2f150e9c37b5691af6a17e3f`) is pinned in the paper.

## Evaluation

```bash
python3 code/evaluate.py 0.91 0.35 0.86 0.42
python3 code/evaluate.py --menu 0.86 0.42
python3 code/evaluate.py --json 91/100 7/20 43/50 21/50
```

At `(0.91, 0.35)` vs. `(0.86, 0.42)`, buyer 1 receives item 1 with probability `1` and item 2 with probability `153003/500000` (`0.306006`) at expected payment `0.99999715`, while buyer 2 exits. See [code/README.md](code/README.md) for API notes.

## Verification

On Linux, run the following commands.

```bash
python3 code/verify.py --quick
python3 code/verify.py --threads 16 --json verification_summary.json
python3 code/compare.py --report verification_summary.json --figure paper/demand.tex
```

`--quick` verifies all `434,305,600` oriented deterministic four-corner Farkas pairs and selected profile/boundary checks in pure Python (~35 seconds). The full cold proof compiles the three C++17 kernels (`base_replay.cpp`, `warp_areas.cpp`, `endpoint_caps.cpp`), verifies all `9,743,809` upper-edge quotes across `1,839,512` dyadic leaf blocks (`0` supply rejections), rebuilds `allocation_caps.tsv` byte-for-byte, and certifies the two-sided rational revenue enclosure (~1.7 minutes on 16 OpenMP threads, `< 1 GiB` resident memory). `compare.py` computes the worked example from exact rational demand polygons and encloses the same-price four-corner restriction $\mathcal{D}$.

## Separately priced deterministic benchmark

The optional deterministic benchmark $\mathcal{B}$ and comparative plots are in [`deterministic/`](deterministic/README.md) and [`figures/`](figures/README.md) (requiring `numpy` and `sympy==1.14.0`):

```bash
python3 -m pip install -r deterministic/requirements.txt
sha256sum COMPARISON.sha256
sha256sum -c COMPARISON.sha256
python3 -B deterministic/benchmark.py --profile 0.91 0.35 0.86 0.42
python3 -B deterministic/benchmark.py --report verification_summary.json
python3 -B figures/render.py
```

## Building the paper

All four generated TikZ figures are included in `paper/`. With Bash, GNU `tar`, and a TeX Live distribution (`pdflatex`, `bibtex`, `tikz`, `lmodern`), run:

```bash
bash paper/build.sh
```

This produces `paper/main.pdf` and `paper/arxiv_submission.tar.gz` containing the manuscript, its bibliography (`main.bbl`, `references.bib`), and its four TikZ figure inputs.
