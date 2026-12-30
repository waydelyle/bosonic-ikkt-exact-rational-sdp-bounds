# Kappa-Free Exact-Rational Dual SDP Bounds for the Large-N Bosonic D-Matrix Yang-Mills (IKKT) Integral at D = 6 to 10

**Wayde Lyle** (ORCID: [0009-0002-3379-4540](https://orcid.org/0009-0002-3379-4540))  
*Independent Researcher, Isle of Man*  
*Date: 30 December 2026*

---

## Abstract

We present 217 exact-rational (`Q`) semidefinite programming (SDP) dual certificates for planar matrix bootstrap bounds on the quadratic (`<tr X^2>`) and quartic (`<tr X^4>`) single-matrix moments of the large-`N` bosonic `D`-matrix Yang-Mills integral (`D = 6, 7, 8, 9, 10`, where `D = 10` is the bosonic IKKT matrix model). All bounds hold under the standard planar-bootstrap assumptions of large-`N` factorization, unbroken `O(D)` symmetry (including reflections), real moments, and existence of the planar limit; existence and convergence of the large-`N` matrix integral are not proved here. Unlike our earlier `L_max = 14` release ([github.com/waydelyle/bosonic-ikkt-bootstrap-l14-bounds](https://github.com/waydelyle/bosonic-ikkt-bootstrap-l14-bounds), DOI [10.5281/zenodo.25772646](https://zenodo.org/records/25772646), 29 December 2026), which used 106-bit double-double duals conditional on a moment-matrix diagonal ceiling (`kappa <= 50`), every certificate in the present release is **kappa-free and exact-rational**, verified from first principles with literal `0/1` stationarity residual, exact fraction-free Bareiss `LDL^T` positive semidefiniteness across all 8,265 symmetric matrix blocks, and acyclic earlier-wave proof chains grounded in box-free Stage-0 polynomial refutations. For `D = 7` to `10`, a restricted `L_max = 16` relaxation narrows the certified intervals by `6.13x` to `8.62x` (about `6x` to `9x` given Table 5 rounding) relative to the `L_max = 12` intervals of Li and Su (*JHEP* 12 (2026) 075, `arXiv:2510.06704v3`, Table 5), and by `3.41x` to `4.28x` relative to our earlier `L_max = 14` release (`10.5281/zenodo.25772646`). For `D = 6`, the gauge-free loop limit stops at `L_max = 14`, yielding `2.95x` (`<tr X^2>`) and `2.81x` (`<tr X^4>`) narrowing over Li and Su (`1.58x` and `1.66x` over `10.5281/zenodo.25772646`). All 10 `(D, observable)` intervals strictly improve both endpoints of Li and Su Table 5 and agree with published large-`N` Monte Carlo values (Kawahara, Nishimura, and Takeuchi, `arXiv:0710.2188`), which are roughly `10x` more precise at `D = 10` `<tr X^2>` but non-rigorous. To our knowledge, these are the first exact-rational dual SDP certificates for the bosonic Yang-Mills matrix integral at `D = 6..10` and the first certified `L_max = 16` planar bootstrap bounds for this model.

---

## 1. Introduction and Prior-Art Positioning

The matrix bootstrap combines exact Schwinger-Dyson (loop) equations with trace positivity (`<tr(O^dagger O)> >= 0`) to produce rigorous outer bounds on correlation functions in large-`N` matrix integrals and matrix quantum mechanics. For the bosonic `D`-matrix Yang-Mills integral (the zero-dimensional reduction of pure `D`-dimensional Yang-Mills theory, whose `D = 10` case is the bosonic sector of the Ishibashi-Kawai-Kitazawa-Tsuchiya (IKKT) matrix model), Wenliang Li and Xinran Su (*JHEP* 12 (2026) 075, `arXiv:2510.06704v3`) established `L_max = 12` planar bootstrap intervals for `<tr X^2>` and `<tr X^4>` across `D = 3..10` using numerical SDP solvers (MOSEK and SDPA-GMP).

Subsequent and related prior art establishes four important reference points that frame the exact scope of the present contribution:

1. **Prior `L_max = 14` conditional release (self-overlap):** On 29 December 2026 we published `L_max = 14` dual-certified bootstrap bounds for `D = 6..10` ([github.com/waydelyle/bosonic-ikkt-bootstrap-l14-bounds](https://github.com/waydelyle/bosonic-ikkt-bootstrap-l14-bounds); Zenodo record [25772646](https://zenodo.org/records/25772646), DOI `10.5281/zenodo.25772646`). That release shipped 60 repaired double-double duals narrowing Li and Su Table 5 by `1.69x` to `2.21x`, strictly improving both endpoints on 7 of 10 `(D, observable)` pairs (`D = 7, 8, 9` `<tr X^2>` upper endpoints lay slightly above Table 5 due to omitted rank-4 and rank-3 length-7 blocks), and was explicitly conditional on a moment-matrix diagonal ceiling `kappa <= 50`. The present work supersedes that release by (a) removing the `kappa <= 50` assumption altogether, (b) replacing double-double residual-charged duals with exact-rational (`Q`) literal zero-residual dual certificates, (c) achieving strict two-sided improvement over Table 5 on all 10 pairs already at `L_max = 14`, and (d) extending `D = 7..10` to a restricted `L_max = 16` relaxation.
2. **Prior exact-rational matrix-bootstrap certification at `D = 3`:** Exact-rational dual SDP certification for planar matrix models is not new in general: K. Henry ([Zenodo 25195961](https://zenodo.org/records/25195961), DOI `10.5281/zenodo.25195961`, 15 December 2026; earlier version [25162683](https://zenodo.org/records/25162683)) produced 78 exact-rational planar loop-equation SDP certificates for a three-matrix (`D = 3`) Yang-Mills-Myers model at degree 8 (and certified `t_2 >= 1/2` for pure `D = 3`). Related exact-rational certification and moment-hierarchy studies include J. Xue ([Zenodo 24453868](https://zenodo.org/records/24453868), DOI `10.5281/zenodo.24453868`, and [24453945](https://zenodo.org/records/24453945), 23 November 2026), J. W. Davis ([Zenodo 24765295](https://zenodo.org/records/24765295), one-matrix), and M. D. Stapleton ([Zenodo 24879616](https://zenodo.org/records/24879616), lattice `SU(3)`). General exact-rational rounding of SDP duals is established in Dostert, de Laat, and Moustrou (*SIAM J. Optim.* 31 (2021) 1433). Our novelty claim for exact-rational certification is therefore strictly scoped to the bosonic Yang-Mills matrix integral at `D = 6..10` (and `L_max = 14..16`).
3. **Recession rays and facial reduction in matrix bootstraps:** Unbounded operators linked to flat commuting directions in truncated matrix bootstraps were highlighted by H. W. Lin and Z. Zheng (`arXiv:2507.21007`, *Phys. Rev. Lett.* 136, 181603); J. Xue (`10.5281/zenodo.24453868`, Proposition P2) identified the exact top-moment recession ray in a truncated planar two-matrix bootstrap; Matos et al. (`arXiv:2612.29514`) analyze removing recession directions; and facial reduction for bootstrap SDPs has been developed by Reehorst (`arXiv:2610.40764`) and Luo (`arXiv:2612.26176`). Here we apply explicit exact-rational facial reduction for both the commuting recession rays and higher-level rank-2 exposing directions at `L_max = 16`.
4. **Large-`N` Monte Carlo and `1/D` benchmarks:** High-precision large-`N` Monte Carlo values for the bosonic Yang-Mills integral were published by N. Kawahara, J. Nishimura, and S. Takeuchi (`arXiv:0710.2188`, Table 1; see also Hotta, Nishimura, and Tsuchiya, `hep-th/9811220`, and X. Su, `arXiv:2611.38886`). At `D = 10` `<tr X^2>`, Kawahara et al. report `0.255278(11)` (uncertainty `1.1e-5`), roughly `10x` sharper than our certified `L_max = 16` half-width (`1.10e-4`). Accordingly, this work does not claim improved numerical estimates over Monte Carlo; its contribution is exact-rational outer bounds with machine-checked mathematical proof.

---

## 2. Model Definition, Planar Loop Equations, and Finite-D Gauge Soundness

### 2.1 Action and Normalization

Following Li and Su (`arXiv:2510.06704v3`, Eq. (1) at `h = 1`), let `X_1, ..., X_D` be `N x N` traceless Hermitian matrices with Euclidean metric `delta_{mu nu}` and normalized trace `tr(.) = Tr(.) / N`, so `tau(1) = <tr I> = 1`. The Euclidean action is

```
S(X) = (N / 4) * sum_{mu, nu = 1}^D Tr([X_mu, X_nu]^dagger [X_mu, X_nu])
     = (N / 2) * sum_{mu, nu = 1}^D Tr(X_mu^2 X_nu^2 - X_mu X_nu X_mu X_nu) >= 0.
```

Varying `X_nu -> X_nu + Y` yields `delta S = N Tr(Y F_nu)`, where the traceless force operator is

```
F_nu = sum_{rho = 1}^D [X_rho, [X_rho, X_nu]]
     = sum_{rho = 1}^D (X_nu X_rho^2 + X_rho^2 X_nu - 2 X_rho X_nu X_rho).
```

### 2.2 Finite-N Completeness and Planar Limit

Let `{T^a}` be an orthonormal basis of traceless Hermitian `N x N` matrices (`Tr(T^a T^b) = delta^{ab}`), satisfying the traceless completeness relation

```
sum_a (T^a)_{ij} (T^a)_{kl} = delta_{il} delta_{jk} - (1 / N) delta_{ij} delta_{kl}.
```

Integrating the total derivative `sum_a d/dX_nu^a (Tr(W T^a) exp(-S))` for any word `W = X_{mu_1} ... X_{mu_L}` gives, since `F_nu` is traceless (so the `-1/N` subtraction drops out of the force term):

```
<tr(W F_nu)> = sum_{W = L X_nu R} ( <tr(L) tr(R)> - (1 / N^2) <tr(L R)> ).
```

Assuming validity of integration by parts, real moments, existence of the planar `N -> infinity` limit, and large-`N` factorization `<tr(L) tr(R)> -> tau(L) tau(R)` (with the finite-`N` subtraction `-<tr(LR)>/N^2` vanishing as `N -> infinity`), we obtain the planar Schwinger-Dyson loop equations (Eq. (4) of Li and Su):

```
tau(W F_nu) = sum_{W = L X_nu R} delta_{mu_p nu} tau(L) tau(R).
```

The action and Hermitian measure are invariant under the full orthogonal group `O(D)` (including reflections, which exclude parity-odd `epsilon`-tensor invariants and force all odd-length moments to vanish) and under simultaneous matrix transposition `X_mu -> X_mu^T` (which reverses word order). Single-trace moments of even length `L = 2m` therefore expand in pairwise Kronecker-delta contractions over canonical dihedral (`D_L`) orbits `[p]`:

```
tau(X_{mu_1} ... X_{mu_L}) = sum_{p} A_{[p]} * prod_{(i,j) in p} delta_{mu_i mu_j},
```

where each matching `p` in an orbit `[p]` carries the shared coefficient `A_{[p]}`. At length 2 there is one orbit `a := A_{0-1} = <tr(X_1^2)>`. At length 4 there are two orbits: the noncrossing orbit `b := A_{0-1,2-3}` (size 2) and the crossing orbit `c := A_{0-2,1-3}` (size 1), so `<tr(X_1^4)> = 2b + c`. The `L = 1` loop equation (`W = X_nu`) gives `2(D - 1)(b - c) = 1`, yielding the exact linear relation

```
b = ( <tr(X_1^4)> + 1 / (2(D - 1)) ) / 3.
```

The numbers of canonical dihedral orbits at even lengths `L = 2, 4, 6, 8, 10, 12, 14, 16` are `1, 2, 5, 17, 79, 554, 5283, 65346`.

### 2.3 Finite-D Gauge Soundness Proof for L_max = 14 and L_max = 16

For an odd loop word `W` of length `L`, the two summed force indices `rho` are contracted before matching coefficients, leaving `L + 1 = 2 m_loop` free vector indices (`m_loop = (L + 1) / 2`). Li and Su (Appendix B of `arXiv:2510.06704v3`) state the `D >= m` linear independence criterion for delta pairings while explicitly noting `"We make no such general claim here"` regarding general `(D, L_max)`. We therefore state and verify the exact criterion directly:

**Proposition (Coefficient Matching Independence for Loop Equations).** *If `D >= m_loop = (L + 1) / 2`, then the `(2 m_loop - 1)!!` Kronecker-delta pairing tensors on `(R^D)^{otimes 2 m_loop}` are linearly independent.*

*Proof.* Given any pairing `q` of `{1, ..., 2 m_loop}`, assign a distinct coordinate label `c(e) in {1, ..., m_loop} subset {1, ..., D}` to each of the `m_loop` pairs `e in q`. On this index tuple, the delta product of `q` evaluates to `1`, whereas every other pairing `q' != q` contains at least one pair connecting vertices with distinct labels and therefore evaluates to `0`. Hence the pairing tensors have a diagonal evaluation submatrix and are linearly independent. (Equivalently, antisymmetrizing `D + 1` labels requires at least `2(D + 1)` free indices.)

Consequently, matching coefficients of the covariant loop equation of length `L` is exact with zero gauge assumption whenever `D >= (L + 1) / 2`:

- At `D = 6, L_max = 14`: `max_loop_L = 11`, so `m_loop = 6 <= D = 6` (tight boundary, gauge-safe).
- At `D = 7, L_max = 16`: `max_loop_L = 13`, so `m_loop = 7 <= D = 7` (tight boundary, gauge-safe).
- At `D = 8, 9, 10, L_max = 16`: `max_loop_L = 13`, so `m_loop = 7 < D` (strictly interior, gauge-safe).

**Distinction between top-moment redundancy and loop-equation soundness:** At the boundary cases `(D = 6, L = 14)` and `(D = 7, L = 16)`, the top-length tensor pairing map `C(D)` mapping formal orbit coordinates `A_{[p]}` to contracted traces `y_c = sum_p D^{cycles(c,p)} A_{[p]}` has a nontrivial finite-`D` kernel (`O(D)` syzygies from Young diagrams with more than `D` rows). Evaluating the `S_L` character on transposed even-row shapes averaged over the dihedral group gives exact coranks `27` at `(D = 6, L = 14)`, `65` at `(D = 7, L = 16)`, and `1,143` at `(D = 6, L = 16)`. Crucially, this kernel does **not** affect soundness of our dual certificates: (i) the loop equations have `2 m_loop <= 2D` free indices after removing the summed `rho` pair, so no finite-`D` syzygy enters any loop equation; and (ii) our verifier checks the exact dual polynomial identity on all formal dihedral orbit coordinates `A_{[p]}` directly, assuming no choice of gauge representative.

### 2.4 Why D = 6 Stops at L_max = 14 Under the Gauge-Free Loop Limit

At `D = 6`, imposing the gauge-free loop limit `max_loop_L = 11` means no loop equation contains any length-16 moment. Perturbing only the length-16 moments by the positive multiple `t > 0` of a faithful free semicircular state leaves all loop equations and all moments of length `<= 14` unchanged while adding `t G_8` (strictly positive definite on independent length-8 operators) to the `(8, 8)` diagonal corners of the Gram blocks. Any exact-rational dual certificate must therefore satisfy `<Z_{88}, G_8> = 0`, forcing `Z_{88} = 0` and (by PSD) all length-8 rows and columns of `Z` to vanish identically. Thus no `L_max = 16` bound improvement is possible at `D = 6` without going beyond the `max_loop_L = 11` coefficient equations (for example via contracted `L = 13` trace identities). We therefore terminate `D = 6` at `L_max = 14`.

---

## 3. Top-Moment Unboundedness, Facial Reduction, and Exact-Rational Dual Architecture

### 3.1 Commuting Recession Rays and Top-Moment Unboundedness

For an even cutoff `M = L_max = 2k`, let `d_j` (`j` even) denote the homogeneous perturbation adding `+1` to every dihedral orbit coefficient `A_{[p]}` of length `j` and `0` to all other lengths. By Wick's formula, `d_j` is the degree-`j` moment tensor of a standard real Gaussian vector `g ~ N(0, I_D)` (a homogeneous perturbation, not a normalized state), whose fully paired contractions scale as `E ||g||^j = D(D + 2)...(D + j - 2)`. Writing `g = r theta` with `theta` uniform on `S^{D-1}` and `C_j = E r^j`:

**Proposition (Unboundedness of Lengths `L_max` and `L_max - 2` in the Truncated Hierarchy).** *Consider the truncated planar relaxation at even cutoff `M = 2k` with loop equations up to `max_loop_L <= M - 3` and input boxes restricted to moments of length `<= M - 4`.*
1. *(Length `M`, feasibility only.)* *For every feasible point `x` of the truncated relaxation, `x + t d_M` is feasible for all `t >= 0`. Indeed, every force term `[X_rho, [X_rho, X_nu]]` vanishes identically on commuting symbols, split factors on the RHS of loop equations have length at most `M - 4`, and the increment to each moment matrix `H(x)` is `t C_M V^* V >= 0` (the spherical Gram matrix of commuting degree-`k` operator symbols). Hence every top-length orbit coefficient (`5,283` orbits at `L_max = 14`, `65,346` at `L_max = 16`) and every contraction with nonzero commuting symbol is unbounded above inside the truncated relaxation.*
2. *(Length `M - 2`, requiring strict feasibility or blockwise range dominance.)* *Let `U` and `V` denote the spherical symbol maps on degree `k - 2` and degree `k` operators, respectively. Adding `t d_{M - 2} + s d_M` (`t, s > 0`) preserves all loop equations and all moments of length `<= M - 4`, adds a PSD increment to the opposite-parity `(k - 1, k - 1)` corners, and shifts same-parity blocks by*

```
s C_M V^* V + t C_{M - 2} (U^* V + V^* U) >= -(t^2 C_{M - 2}^2 / (s C_M)) U^* U.
```

   *Therefore, if the truncated relaxation admits a feasible point `x` whose moment blocks satisfy `H(x) >= eps U^* U` for some `eps > 0` (for example, any strictly feasible point on an independent operator basis, or blockwise `ker H(x) <= ker U`), then choosing `s = O(t^2)` yields a feasible curve along which every length-`(M - 2)` orbit coefficient (`554` orbits at `L_max = 14`) grows without bound.*

*Remarks.* (i) Part 2 explicitly requires the strict-feasibility or range-dominance hypothesis; a proof from feasibility alone is not claimed, and we do not exhibit a certified interior point for every truncation. (ii) In an all-orders positive tracial solution of the planar equations, minimal-degree vanishing polynomials are ruled out by the loop equations, which would supply strict positivity, but such an argument lies outside the finite truncation. (iii) This proposition does not claim that exact zero residual is mathematically mandatory in all matrix bootstraps: external moment ceilings can arise in other models (such as massive matrix quantum mechanics; see Xue, `10.5281/zenodo.24453945`). Rather, within the massless truncated hierarchy without an assumed `kappa`, recession directions prevent charging nonzero top-moment residuals against an internal ceiling, motivating exact zero-residual dual projection. (iv) None of the 217 verified endpoint certificates depend on this proposition; each certificate is independently self-contained.

### 3.2 Stage-0 Box-Free Grounding

To eliminate both `kappa` and grid-scanning discretization, every dimension `D = 6..10` begins at wave 0 with **empty `input_boxes`**:

1. **Global upper polynomial refutation (`cert_type = "global_upper_poly"`, `L_max = 8`):** Setting `t = a - U_0 >= 0` (`a = <tr X^2>`), we certify an exact-rational identity equating a sum of PSD moment blocks and loop equations to `-(c_0 + c_1 t + c_2 t^2)` with all three rational coefficients strictly positive (`c_0 > 0, c_1 > 0, c_2 > 0`). This refutes `a >= U_0` for all `t >= 0` with zero prior upper bound, establishing `a < U_0` for `U_0 = 12/25` (`D = 6`), `397/1000` (`D = 7`), `173/500` (`D = 8`), `311/1000` (`D = 9`), and `71/250` (`D = 10`).
2. **Stage-0 lower bound (`L_max = 6` and `L_max = 8`):** Box-free exact-rational dual certificates prove `a >= L_0` right at or just below `1 / sqrt(2(D - 1))`: `683644320912/2161873163521` (`D = 6`), `552364077718/1913445293767` (`D = 7`), `2604036564004/9743412645135` (`D = 8`), `1/4` (`D = 9`), and `4072511919970/17278204770443` (`D = 10`).

### 3.3 Iterative Exact-Rational Proof Chains and Restricted L_max = 16 Relaxation

From the box-free Stage-0 roots, each dimension advances through strictly earlier-wave (`parent_wave < child_wave`) Putinar-Lasserre box localizations (`(x_v - lo) H(x) >= 0`, `(hi - x_v) H(x) >= 0`) and nonnegative scalar products of certified box slacks:

- **Waves 1 to 6 (`L_max = 8`):** Iterated exact-rational tightening of `a = <tr X^2>`, `b = A_{0-1,2-3}`, and `<tr X^4>`.
- **Wave 7 (`L_max = 10`):** Exact-rational bounds on `a`, `b`, and all five length-6 dihedral orbits `A_6` (50 two-sided certificates across `D = 6..10`).
- **Waves 8 to 9 (`L_max = 12` and `L_max = 14`):** Two-pass `L_max = 14` hierarchy incorporating rank-1 and rank-3 length-7 cubic-force insertions and all five rank-4 Brauer partitions, with exact facial reduction on the commuting recession directions so every reduced dual matrix lies strictly inside the PSD cone prior to exact-rational projection onto literal `0/1` stationarity.
- **Restricted `L_max = 16` (`D = 7..10`):** At `L_max = 16` (`65,346` length-16 orbits), a full dense relaxation is memory-prohibitive. We construct a **restricted `L_max = 16` relaxation** that keeps the `L_max = 14` basis plus selected length-8 rank-2 force operators in the four rank-2 sectors (`2+, 2-, 11+, 11-`), together with `L = 13` loop multipliers (`67,731` nonzero multipliers per `D = 8..10` certificate), the 15 quadratic `(6, 6)` products of length-6 moments, and 55 positive products of certified length-6 box slacks. Higher-rank length-8 blocks (ranks 0, 1, 3, 4, 5, 6, 7, 8 at degree 8) are omitted; as a subset of valid positivity constraints, this relaxation remains a mathematically sound outer bound.
  - For `D = 8, 9, 10`: we start from 30 length-8 force operators per sector, certify two exact rational exposing directions (ranks `(1,1,1,1)` and `(2,2,1,1)` across all 21,365 loop rows), and pass to rational kernel bases of sizes `(27, 27, 28, 28)`.
  - For `D = 7`: pass 1 uses 30 length-8 force operators per sector (after facial reduction) and feeds tightened boxes into pass 2, which enlarges the basis to 52 length-8 force operators per sector (before reduction). Both passes are included in the manifest and verified in full.

---

## 4. Complete Results

### 4.1 Three-Column Headline Comparison (`D = 6..10`)

Table 1 presents the complete three-column comparison across all 10 `(D, observable)` pairs, separating: (1) external published `L_max = 12` bounds from Li and Su (*JHEP* 12 (2026) 075, Table 5), (2) our prior `L_max = 14` conditional (`kappa <= 50`) release (`10.5281/zenodo.25772646`), and (3) the present kappa-free exact-rational bounds (`D = 6` at `L_max = 14`; `D = 7..10` at restricted `L_max = 16`). Endpoints are outward-rounded to 12 decimal places from exact verified rationals; widths are outward-rounded up independently.

| `D` | Obs. | Li & Su 2026 (`L_max = 12`, Table 5) | `zenodo.25772646` (`L_max = 14`, `kappa <= 50`) | This Work (Exact-Q, Kappa-Free) | `L_max` | Width (outward) | vs. Li & Su | vs. `zenodo.25772646` |
|---:|---|---|---|---|---:|---:|---:|---:|
| 6 | `<tr X^2>` | `[0.3630, 0.3730]` | `[0.367328, 0.372693]` | `[0.367409663050, 0.370797369578]` | 14 | `0.003387706527` | 2.95x | 1.58x |
| 6 | `<tr X^4>` | `[0.2720, 0.2876]` | `[0.277741, 0.286965]` | `[0.277795047007, 0.283352286502]` | 14 | `0.005557239495` | 2.81x | 1.66x |
| 7 | `<tr X^2>` | `[0.3238, 0.3292]` | `[0.326384, 0.329365]` | `[0.326447315735, 0.327145935794]` | 16 (r) | `0.000698620059` | 7.73x | 4.27x |
| 7 | `<tr X^4>` | `[0.2149, 0.2233]` | `[0.218379, 0.223043]` | `[0.218503172692, 0.219593080499]` | 16 (r) | `0.001089907806` | 7.71x | 4.28x |
| 8 | `<tr X^2>` | `[0.2947, 0.2983]` | `[0.296530, 0.298371]` | `[0.296551975673, 0.297091501870]` | 16 (r) | `0.000539526197` | 6.67x | 3.41x |
| 8 | `<tr X^4>` | `[0.1778, 0.1824]` | `[0.179700, 0.182371]` | `[0.179736687139, 0.180487556854]` | 16 (r) | `0.000750869714` | 6.13x | 3.56x |
| 9 | `<tr X^2>` | `[0.2723, 0.2747]` | `[0.273556, 0.274782]` | `[0.273573809661, 0.273904049945]` | 16 (r) | `0.000330240283` | 7.27x | 3.71x |
| 9 | `<tr X^4>` | `[0.1511, 0.1545]` | `[0.152565, 0.154232]` | `[0.152586534972, 0.153017557807]` | 16 (r) | `0.000431022835` | 7.89x | 3.87x |
| 10 | `<tr X^2>` | `[0.25420, 0.25610]` | `[0.255184, 0.256046]` | `[0.255198499706, 0.255418988064]` | 16 (r) | `0.000220488358` | 8.62x | 3.91x |
| 10 | `<tr X^4>` | `[0.1315, 0.1337]` | `[0.132504, 0.133611]` | `[0.132518549301, 0.132784775973]` | 16 (r) | `0.000266226671` | 8.26x | 4.16x |

*Note on ratio precision:* Because the printed Li and Su Table 5 uncertainties have at most two significant digits (for example `0.368(5)` at `D = 6` and `0.2735(12)` at `D = 9`), a half-unit rounding variation shifts the nominal width ratios by roughly +/- 0.3x. The exact ratios above use the exact decimal intervals implied by Table 5; in prose we report about `6x` to `9x` (`D = 7..10`) and `2.8x` to `3.0x` (`D = 6`).

### 4.2 Direct `L_max = 14` Comparison Across All Five Dimensions (`D = 6..10`)

To isolate the `L_max = 14` gain from the `L_max = 16` extension, Table 2 reports all 20 kappa-free exact-rational `L_max = 14` endpoints alongside both Table 5 and `zenodo.25772646`:

| `D` | Obs. | Exact-Q `L_max = 14` Interval (outward 12d) | Width (outward) | vs. Li & Su Table 5 | vs. `zenodo.25772646` | Beats Both Ends of Table 5 |
|---:|---|---|---:|---:|---:|:---:|
| 6 | `<tr X^2>` | `[0.367409663050, 0.370797369578]` | `0.003387706527` | 2.95x | 1.58x | YES |
| 6 | `<tr X^4>` | `[0.277795047007, 0.283352286502]` | `0.005557239495` | 2.81x | 1.66x | YES |
| 7 | `<tr X^2>` | `[0.326419815806, 0.328229004494]` | `0.001809188688` | 2.98x | 1.65x | YES |
| 7 | `<tr X^4>` | `[0.218380764585, 0.221097059709]` | `0.002716295124` | 3.09x | 1.72x | YES |
| 8 | `<tr X^2>` | `[0.296548543633, 0.297638118591]` | `0.001089574957` | 3.30x | 1.69x | YES |
| 8 | `<tr X^4>` | `[0.179700937594, 0.181210355243]` | `0.001509417648` | 3.05x | 1.77x | YES |
| 9 | `<tr X^2>` | `[0.273569270380, 0.274278602502]` | `0.000709332122` | 3.38x | 1.73x | YES |
| 9 | `<tr X^4>` | `[0.152565079288, 0.153488067191]` | `0.000922987903` | 3.68x | 1.81x | YES |
| 10 | `<tr X^2>` | `[0.255194998248, 0.255683999731]` | `0.000489001482` | 3.89x | 1.76x | YES |
| 10 | `<tr X^4>` | `[0.132501006284, 0.133108000452]` | `0.000606994168` | 3.62x | 1.82x | YES |

At `L_max = 14`, the kappa-free exact-rational intervals are `1.58x` to `1.82x` narrower than `zenodo.25772646`, primarily by tightening the upper ends (resolving the `D = 7, 8, 9` `<tr X^2>` upper-end protrusion of `zenodo.25772646` through inclusion of the rank-4 and rank-3 length-7 blocks). On `D = 10` `<tr X^4>`, the kappa-free `L_max = 14` lower bound (`0.132501006284`) is `3.0e-6` looser than the conditional `0.132504`; the `L_max = 16` bound (`0.132518549301`) restores strict improvement on both ends.

### 4.3 Comparison with Large-`N` Monte Carlo

1. **Kawahara, Nishimura, and Takeuchi (`arXiv:0710.2188`, Table 1, infinite-`N`):** Using their matching normalization (`chi_1 / d = <tr X^2>`, `chi_8 = <tr X^4>` at `D = d + 1`), all four reported large-`N` values fall cleanly inside our certified intervals:
   - `D = 6`: `<tr X^2> = 0.36764(16)` in `[0.367409663050, 0.370797369578]`; `<tr X^4> = 0.27868(5)` in `[0.277795047007, 0.283352286502]`.
   - `D = 10`: `<tr X^2> = 0.255278(11)` in `[0.255198499706, 0.255418988064]`; `<tr X^4> = 0.13257(5)` in `[0.132518549301, 0.132784775973]`.
2. **Li and Su Table 5 exploratory Monte Carlo:** Nine of the ten printed Monte Carlo centers lie strictly inside our certified intervals. The single exception is `D = 10` `<tr X^4>`, whose printed rough center (`0.1328`) exceeds our certified `L_max = 16` upper bound (`0.132784775973`) by approximately `0.000015224`; its printed uncertainty range `[0.1320, 0.1350]` overlaps our interval, so all `10 / 10` Table 5 Monte Carlo uncertainty ranges overlap our certified bounds. (The precision Kawahara et al. value `0.13257(5)` lies well inside our interval.)
3. **Correction to `10.5281/zenodo.25772646`:** An erratum has been posted to `waydelyle/bosonic-ikkt-bootstrap-l14-bounds` noting that the unextrapolated finite-`N` HMC quote `0.27317(12)` for `D = 9` `<tr X^2>` in `paper/summary.md` lies below that release's own certified lower bound (`0.273556`) and should not be used as a large-`N` benchmark.

---

## 5. Independent Verification Architecture and Hostile Controls

Every certificate is verified from first principles by `verification/verify_all.py` together with the C++20/GMP core `verification/exact_core.cpp`, with zero external SDP solver dependencies, zero floating-point tolerances, and zero `assert` statements (safe under `python3 -O`):

1. **Zero-trust algebraic reconstruction:** Starting from `(D, L_max, max_loop_L)` alone, the verifier enumerates all canonical dihedral pairing orbits up to `L_max = 16`, builds exact Brauer matrices `G = P^T P` from each block's rational `brauer_P` specification, contracts every operator pair `(O_i, O_j)` with `G` into canonical orbits, applies the exact `mpz_t` recursive peeling transform `Phi_D` to map contracted orbits to formal `A_{[p]}` coordinates, and expands every covariant Eq. (4) loop equation from scratch.
2. **Exact PSD and symmetry:** Every one of the **8,265** symmetric dual blocks `Z` (up to order `82 x 82`) is verified exact symmetric and exact positive semidefinite via fraction-free Bareiss `LDL^T` elimination with diagonal pivoting and explicit zero-remainder division checks (including singular blocks).
3. **Literal `0/1` stationarity and Stage-0 polynomial positivity:** Across all **217 / 217** certificates, every nonconstant lifted monomial has literal `0/1` residual after subtraction of the signed objective. All five Stage-0 `global_upper_poly` certificates satisfy `c_0 > 0, c_1 > 0, c_2 > 0` identically.
4. **Acyclic earlier-wave DAG integrity:** All 15 wave-0 roots have empty `input_boxes`. Every one of the **788** certified box sides across waves `w >= 1` (and all 470 explicit parent records in `D = 8, 9, 10`, including the exact `L = 1` conversion `b = (<tr X^4> + 1/(2(D-1)))/3`) is strictly contained by bounds proved in strictly earlier waves (`parent_wave < w`), proving acyclicity.
5. **Uncached brute-force spot-checks:** Before replaying the certificates, `verify_all.py` validates `Phi_D` against uncached `(L-1)!!` cycle-counting across 19 random trials through `L = 16` (`15!! = 2,027,025` matchings aggregated over all `65,346` orbits) and validates the C++ Brauer contraction core against an uncached pure-Python reference on 6 rank-2/3/4 blocks (`0` discrepancy on every orbit).
6. **Hostile negative controls (`13 / 13` rejected under `python3 -O`):** Mutating verified `D = 10, L_max = 16`, Stage-0, and `D = 8` manifest artifacts tests bound inflation by `+1/10^70`, loop-multiplier perturbation by `+1/10^70`, negative diagonal `Z`, null-row PSD boundary perturbation by `-1/10^15`, asymmetric `Z`, perturbed `brauer_P`, forbidden mode `conditional_kappa`, gauge-unsafe dimension (`D = 6, max_loop_L = 13`), relabelled `min`/`max` direction, Stage-0 `c_0 <= 0` and `c_2 < 0` with PSD and stationarity intact, plus three end-to-end manifest checks (corrupted SHA-256, same-wave circular dependency, and tightened uncertified parent box). Every single hostile mutation is strictly rejected.

---

## 6. References

- W. Li and X. Su, *"Bootstrapping Yang-Mills matrix integrals"*, *JHEP* 12 (2026) 075, `arXiv:2510.06704v3`, DOI `10.1007/JHEP12(2026)075`.
- W. Lyle, *"Dual-Certified L_max = 14 Bootstrap Interval-Width Records for the Large-N Bosonic D-Matrix Yang-Mills (IKKT) Integral (D = 6 to 10)"*, Zenodo (29 Dec 2026), DOI `10.5281/zenodo.25772646`, [github.com/waydelyle/bosonic-ikkt-bootstrap-l14-bounds](https://github.com/waydelyle/bosonic-ikkt-bootstrap-l14-bounds).
- K. Henry, *"Exact-rational planar loop-equation SDP certificates for the three-matrix Yang-Mills-Myers model"*, Zenodo (15 Dec 2026), DOI `10.5281/zenodo.25195961` (and v2 `10.5281/zenodo.25162683`).
- J. Xue, Zenodo (23 Nov 2026), DOI `10.5281/zenodo.24453868` and DOI `10.5281/zenodo.24453945`.
- N. Kawahara, J. Nishimura, and S. Takeuchi, *"High temperature expansion in supersymmetric matrix quantum mechanics"* / large-`N` bosonic Yang-Mills matrix integral Monte Carlo, `arXiv:0710.2188`.
- T. Hotta, J. Nishimura, and A. Tsuchiya, *"Dynamical aspects of large N reduced models"*, *Nucl. Phys. B* 545 (1999) 543, `hep-th/9811220`.
- X. Su, `arXiv:2611.38886`.
- H. W. Lin and Z. Zheng, *Phys. Rev. Lett.* 136, 181603, `arXiv:2507.21007`.
- Matos et al., `arXiv:2612.29514`.
- M. Reehorst, `arXiv:2610.40764`; Luo, `arXiv:2612.26176`.
- M. Dostert, D. de Laat, and P. Moustrou, *"Exact semidefinite programming bounds for packing problems"*, *SIAM J. Optim.* 31 (2021) 1433.
