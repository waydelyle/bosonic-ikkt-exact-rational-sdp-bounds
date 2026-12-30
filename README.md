# Kappa-Free Exact-Rational Dual SDP Bounds for the Large-N Bosonic D-Matrix Yang-Mills (IKKT) Integral (D = 6 to 10)

Exact-rational (`Q`) semidefinite programming (SDP) dual certificates and a standalone zero-trust verifier for planar matrix bootstrap bounds on `<tr X^2>` and `<tr X^4>` in the large-`N` bosonic `D`-matrix Yang-Mills integral (`D = 6, 7, 8, 9, 10`; `D = 10` is the bosonic IKKT matrix model).

> **Certification Scope and Assumptions:** All 217 dual certificates in this repository are **kappa-free and exact-rational (`mode == "exact_q"`)**: they remove the `kappa <= 50` moment-matrix diagonal ceiling of our earlier `L_max = 14` release ([10.5281/zenodo.25772646](https://zenodo.org/records/25772646)) and verify with literal `0/1` stationarity residual, exact fraction-free Bareiss `LDL^T` positive semidefiniteness across all 8,265 matrix blocks, and acyclic earlier-wave proof chains grounded in box-free Stage-0 polynomial refutations. All bounds hold for any normalized, positive, tracial solution of the **factorized, `O(D)`-invariant, real planar Schwinger-Dyson loop system**; existence and convergence of the large-`N` matrix integral are not proved here.

> **Relationship to Prior Releases and Monte Carlo:** Compared with the published `L_max = 12` bounds of Wenliang Li and Xinran Su (*JHEP* 12 (2026) 075, `arXiv:2510.06704v3`, Table 5), our restricted `L_max = 16` relaxation for `D = 7..10` narrows the certified intervals by `6.13x` to `8.62x` (about `6x` to `9x` given Table 5 rounding), while `D = 6` stops at the gauge-free maximum `L_max = 14` with `2.95x` (`<tr X^2>`) and `2.81x` (`<tr X^4>`) narrowing. Compared with our own prior `L_max = 14` conditional (`kappa <= 50`) release ([waydelyle/bosonic-ikkt-bootstrap-l14-bounds](https://github.com/waydelyle/bosonic-ikkt-bootstrap-l14-bounds), DOI [10.5281/zenodo.25772646](https://zenodo.org/records/25772646), 29 Dec 2026), these intervals are `3.41x` to `4.28x` narrower for `D = 7..10` and `1.58x` to `1.66x` narrower for `D = 6`, while eliminating `kappa` and achieving strict two-sided improvement over Table 5 on all 10 `(D, observable)` pairs. All bounds agree with published large-`N` Monte Carlo (Kawahara, Nishimura, and Takeuchi, `arXiv:0710.2188`), which is roughly `10x` more precise at `D = 10` `<tr X^2>`; the contribution of this work is exact-rational mathematical rigor rather than numerical precision.

![Three-Column Bosonic IKKT Bootstrap Comparison](figures/diagnostic.png)

## Three-Column Comparison of Certified Intervals

Endpoints for this work are outward-rounded from exact verified rationals (full exact fractions are stored in `certificates/manifest.json` and independently re-derived by `verification/verify_all.py`). Width ratios against Li & Su Table 5 compare different hierarchy cutoffs (`L_max = 14` or restricted `L_max = 16` vs. `L_max = 12`). Because Table 5 uncertainties carry at most two significant digits, prose summaries quote about `6x` to `9x` (`D = 7..10`) and `2.8x` to `3.0x` (`D = 6`).

| `D` | Obs. | Li & Su 2026 (`L_max = 12`, Table 5) | Prior Release (`zenodo.25772646`, `L_max = 14`, `kappa <= 50`) | This Work (Exact-Q, Kappa-Free, outward 12d) | `L_max` | vs. Li & Su | vs. `zenodo.25772646` |
|---:|---|---|---|---|---:|---:|---:|
| 6 | `<tr X^2>` | `[0.3630, 0.3730]` | `[0.367328, 0.372693]` | `[0.367409663050, 0.370797369578]` | 14 | 2.95x | 1.58x |
| 6 | `<tr X^4>` | `[0.2720, 0.2876]` | `[0.277741, 0.286965]` | `[0.277795047007, 0.283352286502]` | 14 | 2.81x | 1.66x |
| 7 | `<tr X^2>` | `[0.3238, 0.3292]` | `[0.326384, 0.329365]` | `[0.326447315735, 0.327145935794]` | 16 (restr.) | 7.73x | 4.27x |
| 7 | `<tr X^4>` | `[0.2149, 0.2233]` | `[0.218379, 0.223043]` | `[0.218503172692, 0.219593080499]` | 16 (restr.) | 7.71x | 4.28x |
| 8 | `<tr X^2>` | `[0.2947, 0.2983]` | `[0.296530, 0.298371]` | `[0.296551975673, 0.297091501870]` | 16 (restr.) | 6.67x | 3.41x |
| 8 | `<tr X^4>` | `[0.1778, 0.1824]` | `[0.179700, 0.182371]` | `[0.179736687139, 0.180487556854]` | 16 (restr.) | 6.13x | 3.56x |
| 9 | `<tr X^2>` | `[0.2723, 0.2747]` | `[0.273556, 0.274782]` | `[0.273573809661, 0.273904049945]` | 16 (restr.) | 7.27x | 3.71x |
| 9 | `<tr X^4>` | `[0.1511, 0.1545]` | `[0.152565, 0.154232]` | `[0.152586534972, 0.153017557807]` | 16 (restr.) | 7.89x | 3.87x |
| 10 | `<tr X^2>` | `[0.25420, 0.25610]` | `[0.255184, 0.256046]` | `[0.255198499706, 0.255418988064]` | 16 (restr.) | 8.62x | 3.91x |
| 10 | `<tr X^4>` | `[0.1315, 0.1337]` | `[0.132504, 0.133611]` | `[0.132518549301, 0.132784775973]` | 16 (restr.) | 8.26x | 4.16x |

At `L_max = 14` alone (all 20 endpoints across `D = 6..10` are also included and verified), our kappa-free exact-rational intervals are `2.81x` to `3.89x` narrower than Table 5 (beating both ends on 10/10 pairs) and `1.58x` to `1.82x` narrower than `zenodo.25772646` (with one lower end, `D = 10` `<tr X^4>` at `0.132501`, `3.0e-6` looser than the conditional `0.132504`, which `L_max = 16` restores to strict improvement at `0.132518549301`).

### Monte Carlo Consistency

- **Published large-`N` Monte Carlo** (Kawahara, Nishimura, and Takeuchi, `arXiv:0710.2188`, Table 1): all 4 reported infinite-`N` benchmarks (`D = 6`: `<tr X^2> = 0.36764(16)`, `<tr X^4> = 0.27868(5)`; `D = 10`: `<tr X^2> = 0.255278(11)`, `<tr X^4> = 0.13257(5)`) lie cleanly inside our certified intervals.
- **Li & Su Table 5 exploratory Monte Carlo**: `9 / 10` printed Monte Carlo centers lie strictly inside our certified intervals; the `D = 10` `<tr X^4>` center (`0.1328`) exceeds our certified `L_max = 16` upper bound (`0.132784775973`) by approximately `0.000015224`, while all `10 / 10` printed uncertainty ranges (including `[0.1320, 0.1350]` at `D = 10` `<tr X^4>`) overlap our intervals.

## Repository Structure

- `paper/MANUSCRIPT.md` -- Full standalone scientific manuscript covering model normalization, finite-`D` gauge soundness, exact facial reduction, top-moment unboundedness (with exact hypotheses), prior-art positioning, complete `L_max = 14` and restricted `L_max = 16` tables, and verification methodology.
- `certificates/D6_certs.tar.xz` .. `certificates/D10_certs.tar.xz` -- Deterministic per-dimension `.tar.xz` archives containing all **217** unmodified exact-rational (`exact_q`) dual SDP certificates (`D = 6`: 34; `D = 7`: 51; `D = 8`: 43; `D = 9`: 43; `D = 10`: 46).
- `certificates/manifest.json` -- Unified manifest recording every certificate's archive, member name, uncompressed JSON SHA-256 digest, wave index, exact rational bound, outward 12-digit decimal, and explicit parent links.
- `verification/verify_all.py` & `verification/exact_core.cpp` -- Standalone zero-trust exact-rational verifier (requires only Python 3, a C++20 compiler `clang++` or `g++`, and GMP `libgmp`; optionally uses `python-flint` if installed, otherwise falls back automatically to Python stdlib `fractions.Fraction`). Checks all 217/217 certificates, 8,265 fraction-free Bareiss `LDL^T` PSD blocks, 788 Stage-0/DAG box-side inclusions, 20/20 headline endpoints, 19 uncached peeling-vs-`(L-1)!!` brute-force checks (through `L = 16`, 65,346 orbits), 6 pure-Python uncached Brauer Gram checks, and 13 hostile negative controls (10 unit + 3 end-to-end manifest DAG) under `python3 -O`.
- `figures/make_diagnostic.py` & `figures/diagnostic.png` -- Reproducible script and publication-grade three-column comparison figure.
- `SHA256SUMS` -- SHA-256 checksums covering every tracked file in the repository.

## Quick Verification

```bash
# 1. Verify file integrity
shasum -a 256 -c SHA256SUMS

# 2. Run the full standalone exact-rational verifier (217 certs, 8,265 PSD blocks, 13 negative controls)
python3 -O verification/verify_all.py

# 3. Optional fast check (brute-force spot-checks + 13 hostile negative controls only)
python3 -O verification/verify_all.py --controls-only
```

## License and Citation

Released under the [MIT License](LICENSE). See `.zenodo.json` for dataset metadata and related-identifier links to [10.5281/zenodo.25772646](https://zenodo.org/records/25772646).
