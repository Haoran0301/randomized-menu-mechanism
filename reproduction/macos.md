# Reproduce the verification on macOS

Use Apple Clang from the Xcode Command Line Tools, Homebrew's `libomp`, and Python 3.10 or newer. The commands below use Homebrew's Python 3.12. Run them from the repository root.

If the Xcode Command Line Tools are missing, install them with `xcode-select --install`. Install the Homebrew dependencies.

```bash
brew install libomp python@3.12
```

Download `upper_tariffs.manifest.json` and `upper_tariffs.txt.gz.part01` from [release `v1.0.0`](https://github.com/Haoran0301/randomized-menu-mechanism/releases/tag/v1.0.0) into `release_assets/` at the repository root. Restore the data and verify the paper's input files.

```bash
unset MECHANISM_TARIFFS_PATH
python3.12 -B code/scripts/pack_upper_tariffs.py unpack --in-dir release_assets/
shasum -a 256 code/SHA256SUMS
python3.12 -B code/check_files.py
shasum -a 256 -c COMPARISON.sha256
```

The SHA-256 digest of `code/SHA256SUMS` should be `5f3cea810b13da4e65dfc5b928bc88439342bf2f2f150e9c37b5691af6a17e3f`.

```bash
PATH="$PWD/code/scripts/macos:$PATH" \
  python3.12 -B code/verify.py --threads 8 --json verification_summary.json
python3.12 -B code/compare.py --report verification_summary.json
```

The [macOS compiler wrapper](../code/scripts/macos/g%2B%2B) uses Apple Clang and links Homebrew's `libomp`. For an existing OpenMP installation outside Homebrew, set `LIBOMP_PREFIX` to the prefix containing `include/omp.h` and `lib/libomp.dylib`. Use `--threads` to select the number of OpenMP threads on your machine.

The compiler flag `-ffp-contract=off` disables floating-point contraction during the simplex search for candidate separating normals. With Apple's default contraction, the candidate for root `738`, path `974110`, axis `1`, share `357350/1000000` failed the exact integer check in the tested environment. The same quote passed the checker with contraction disabled. Every accepted separating normal still passes the integer dot-product checks in the verifier.

To recompute the separately priced deterministic benchmark $\mathcal{B}$ and compare it with the randomized revenue bound, use an isolated Python environment.

```bash
python3.12 -m venv .venv
.venv/bin/python -m pip install -r deterministic/requirements.txt
.venv/bin/python -B deterministic/benchmark.py --report verification_summary.json
```

## Recorded results

The [full verification report](macos-verification.json) records a cold run on Apple silicon (`arm64`), macOS 26.6.2, Apple Clang 21.0.0, Python 3.12.14, LLVM `libomp` 23.1.8, and 8 OpenMP threads. The verifier reconstructed 10,420 root triangles, checked 434,305,600 oriented four-corner pairs, and replayed 9,743,809 quotes across 1,839,512 dyadic leaf blocks. It rebuilt the endpoint caps byte-for-byte and reported zero supply violations.

| Mechanism | Certified expected-revenue interval | Certified gain of M over the benchmark |
| --- | --- | --- |
| M, randomized menu | [0.87734522167395187149, 0.87734522786972591565] | |
| D, same-price four-corner restriction | [0.87595288435910304849, 0.87595288435911358865] | At least 0.00139233731483828284 |
| B, separately priced deterministic benchmark | [0.877036169553203281385932, 0.877036169614940732594348] | At least 0.000309052059011138895652 |
