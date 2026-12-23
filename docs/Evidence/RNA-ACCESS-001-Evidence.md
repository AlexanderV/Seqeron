# Evidence: RNA-ACCESS-001 — Region accessibility (McCaskill unpaired / accessibility probabilities)

**Status:** Stage A / Stage B re-review 2026-11-25 (campaign B12); windowed RNAplfold (F28) implemented in audit round 1 (WP-C, 2026-12-03). Engine: RNA-PARTITION-001 ([Evidence](./RNA-PARTITION-001-Evidence.md)).

## 1. Sources (what was actually opened)

| # | Source | Used for |
|---|--------|----------|
| 1 | McCaskill JS (1990) *Biopolymers* 29:1105-1119 | Z = Σ exp(−E/RT); P(i,j); per-base unpaired probability |
| 2 | Bernhart SH, Hofacker IL, Stadler PF (2006) *Bioinformatics* 22:614-615, "Local RNA base pairing probabilities in large sequences"; ViennaRNA RNAplfold man page | accessibility = probability that the length-u stretch ending at i is entirely unpaired (`-u`), computed in windows W with maximum pair span L |
| 3 | Kertesz M, Iovino N, Unnerstall U, Gaul U, Segal E (2007) *Nat Genet* 39:1278-1284 | accessibility as the free-energy cost ΔΔG_open of unpairing the target site: −RT ln P |
| 4 | Agarwal V et al. (2015) *eLife* 4:e05005 | TargetScan SA = log10 unpaired probability of a 14-nt window (RNAplfold `-L 40 -W 80 -u 20`) |
| 5 | ViennaRNA 2.7.2 sdist `partfunc/pf_window.c` (opened: `vrna_probs_window` 681-960, `compute_probs` 1029-1367, `probability_correction` 1369-1392, `compute_pU` 1549-1936, `wrap_pfl_fold`/`vrna_pfl_fold_up` 258-330), `partfunc/pf_exterior.c` (`exp_E_ext_fast`, `reduce_ext_stem_fast`: stems dangle onto the real neighbours `S1[i-1]`, `S1[j+1]` of the whole sequence), `constraints/hard.c` (`populate_hc_bp`: pair allowed iff `j-i+1 <= max_bp_span`), `fold_compound.c` l.587-601 (`window_size > n` -> n, `max_bp_span > window_size` -> window_size), Python `RNA` 2.7.2 | oracle and the semantics of the local variant (§5) |

## 2. Definition implemented

`CalculateRegionUnpairedProbability(seq, windowEnd, windowLength, minLoopSize, temperature)` = `Z_open / Z` of the WHOLE sequence
(pseudoknot-free, Turner 2004, d2): `Z_open` is the same inside recursion with every pair incident to a region position removed.
`CalculateRegionOpeningEnergy` = `−RT ln P` (RT = 1.98717e-3·T). Per-base `p_unpaired(i) = 1 − Σ_j P(i,j)` is its u = 1 case.

Equivalences (all numerically confirmed below): `Z_open/Z = exp(−(G_constrained − G_ensemble)/RT)` with the region hard-constrained
unpaired in ViennaRNA (`hc_add_up(p, CONSTRAINT_CONTEXT_ALL_LOOPS)`); `RNA.pfl_fold_up(seq, u, W = n, L = n)[end+1][u]` (RNAplfold with window and span ≥ n).

Windowed variant (F28, audit round 1): `CalculateWindowedPartition(seq, W, L, maxU, minLoopSize, temperature)` / `CalculateWindowedUnpairedProbabilities` (new
`RnaSecondaryStructure.WindowedPartition.cs`), MCP `rna_windowed_accessibility`; definition and proof of equivalence in §5.

## 3. Stage B results (ViennaRNA 2.7.2, NNDB-precision parameter file, `md` explicit, dangles = 2)

| Check | Queries | Result |
|-------|---------|--------|
| exact constrained ratio, 37 °C, 8-100 nt, u ∈ {1, 2, 4, 7, 14, random ≤ n}, regions anywhere | 880 (220 seq) | max |Δ| 0.0056, mean 1.9e-5 |
| same, 20 °C / 60 °C, 20-100 nt | 240 + 240 | max 0.00045 / 0.0036 |
| same, 120-200 nt | 80 | max 6.3e-6 |
| `RNA.pfl_fold_up(seq, 14, n, n)` vs ours | 600 (15-90 nt, u ∈ {2, 4, 7, 14}) | max |Δ| 1.0e-3 |
| constrained ratio vs `pfl_fold_up(W = L = n)` | 42 locked cases | max 2e-6 (same quantity) |
| exhaustive enumeration with `CalculateFreeEnergy` (u 1…6, 8-15 nt, minLoop 3 and 5, 20/37/70 °C) | tests | 1e-9 |

The residual (≤ 0.0066) is proven, by bisection (see "Residual bisection" below), to be exactly two things: (1) ViennaRNA's own `SMOOTH()` of the dangle5-only exterior term
of a pair that closes at the last nucleotide of the sequence (its pf and its `eval_structure` disagree on that structure), confined to windows that reach the 3' end, and (2) the
NNDB-only terms ViennaRNA lacks (single-nucleotide-bulge degeneracy, special-C bulge, special-GU closure, all-C hairpin). Test-tolerance on the 100-nt random cells: max(0.0015, 2 %)
(they cannot be brute-forced, so no cell is provably free of (2)); on NNDB-neutral small sequences the tolerance is 1e-6 away from the 3' end (WIN-NEUTRAL).

Edge cases checked: u = 1 (= per-base unpaired, 1e-9), u = n (= 1/Z), region at the 5′ / 3′ end, region longer than n, `windowEnd` negative or ≥ n,
`windowLength` ≤ 0, null / empty sequence (all `ArgumentOutOfRangeException`), DNA `T` and lower case (identical result), `N` (never pairs ⇒ 1.0),
`minLoopSize` < 3 clamped, larger `minLoopSize` ⇒ more accessible, temperature ≤ 0 throws.

## 4. The joint probability is not a product

`GGGGAAAACCCCUUUUGGGG`, 5′ arm (positions 0-3): joint P > 1.2 × Π p_unpaired(i) (positions of one helix are strongly correlated); for every window
`1 − Σ(1 − p_i) ≤ P ≤ min p_i`.

## 5. Local RNAplfold semantics (W < n, L < n): implemented (F28 closed)

**Definition (Bernhart et al. 2006; read from `pf_window.c`).** For every window `[a, a+W-1]` (`a = 0 .. n-W`) the ensemble is the set of pseudoknot-free structures inside the window whose pairs satisfy
`j - i + 1 <= L`, scored with loops evaluated on the whole sequence (stems dangle onto the real neighbours, so the segment partition functions `Q(a,b)` are those of `q_local`).
`P(i,j)` = mean over the windows containing the pair of the window probability (`pR[k][l] * qb / howoften` of `probability_correction`, `howoften = min(i, n-W) - max(0, j-W+1) + 1`);
`P(region [x,y] unpaired)` = mean over the windows containing the region of the window probability (`/(rightmost - leftmost + 1)` in `compute_pU`).

**Algorithm (own formulation, same quantity as `compute_probs` / `compute_pU`).** The inside weights V̂, ŴM, ŴM1 of a loop do not depend on the window, so they are computed once in band storage (pairs of span <= L, `FillPartitionInside(maxSpan: L)`,
the SAME engine and `TurnerModel` as the whole-sequence partition function; arrays are `n x L` instead of `n x n`). Only the exterior loop differs per window:
`Q(a,b) = Q(a,b-1)*us + Σ_k Q(a,k-1) V̂(k,b) e^(-Ext(k,b)/RT)`; the window-summed outside weight of a pair is `Ō_ext(i,j) = e^(-Ext(i,j)/RT) Σ_a Q(a,i-1) Q(j+1,a+W-1) / Q(a,a+W-1)` over the windows `a` containing `(i,j)`;
every enclosing-loop term of McCaskill's outside recursion (`ComputeOutside`, shared with the whole-sequence case, now parameterised by the exterior term and the normalisation) is a sum over windows of terms that do not depend on the window and therefore keeps its form.
A region is unpaired in a window iff it lies in the unpaired part of exactly one loop: exterior loop (`Q(a,x-1) us^u Q(y+1,b)/Q(a,b)` per window), hairpin, a strand of a bulge/interior loop (the `QI5` aggregate of ViennaRNA, accumulated while the outside recursion enumerates the loops),
a leading run of a multiloop (`us^(k-a)` term of ŴM(a,j), weight Ōwm(a,j)·ŴM1(k,j)) or a trailing run (chain ŴM1(k,x-1)·us^u → ŴM1(k,y) with the outside weight Ōg(k,y) = Σ_{y'>=y} Ōwm1(k,y') us^(y'-y)); runs are added as range updates (difference arrays), so the cost is
O(n·L²) for the inside/outside recursions, O(n·W·L) for the window sums `Q`, `Ō_ext`, O(n·u·(W+L)) for the regions; memory O(n·(L+W+u)). `W > n` is set to `n`, `L > W` to `W` (ViennaRNA `fold_compound.c`). Numerics (audit iteration 4): doubles with ViennaRNA's default `pf_scale` for an unknown MFE, accepted only if every structurally positive table value is in [1e−150, 1e140]; inputs that fail it (and T < 200 K) run the same fills in extended-exponent arithmetic.

**Why a loop over windows is not enough (the original F28 repro).** 60 nt `GUCUGUGAGAUACAGCAGUAUACUAGCAGACAUGCACACACACGCAUGUACUAGCAGCAC`, W = 30, L = 15, u = 4: end 57 plfold 0.1364 (ours 0.13640; mean of independent window folds 0.2016); end 30 0.3215 (ours 0.32155; 0.3287); end 10 0.2862 (ours 0.28616; 0.2934).
The per-window definition above (each window fold = window + its real flanks, hard constraints, mean over windows) reproduces `pfl_fold_up` to 6 digits (end 57 / 44 / 90 spot checks of three sequences), so the oracle's quirk-free semantics are exactly the definition, while the "independent window fold on the bare window" reading differs because the edge stems of a window dangle onto the flanking nucleotides and because every window ensemble is evaluated on the whole sequence.

**Stage B (ViennaRNA 2.7.2, NNDB-precision parameter file, `RNA.pfl_fold_up(seq, u, W, L)` and `RNA.pfl_fold(seq, W, L, 0)`; global temperature set for 20/60 C).**

| Check | Result |
|-------|--------|
| 240 random sequences of 40-300 nt (mean 141 nt, no repeated neighbours), W ∈ {10, 20, 30, 50, 80}, L ∈ {8, 15, 30, 50, W}, u ∈ {1, 2, 4, 7, 14, 30} (one u per sequence, all end positions), 120 at 37 C, 60 at 20 C, 60 at 60 C; 217 802 region probabilities | unpaired: max |Δ| 0.0066 (37 C; 20 C 0.0037; 60 C 0.00016), mean 1.9e-6, 99.94 % of the values <= 1e-3, 220/240 sequences <= 1e-4 |
| same sequences, window-averaged pair probabilities (every pair of `pfl_fold`) | max |Δ| 0.0067 (37 C; 20 C 0.0033; 60 C 0.00021) |
| residual | all maxima sit at the last positions of the sequence = ViennaRNA's `SMOOTH()` end-dangle weighting (RNA-PARTITION-001 §9), identical in origin to the whole-sequence residual 0.0056 |
| `W = L = n` (single window) | equals `CalculateRegionUnpairedProbability` (1e-9, 3 sequences x 14 x n values) and `CalculatePartitionFunction` pair / per-base unpaired probabilities (1e-9, 20/37/60 C) |
| exhaustive enumeration of every window (all pseudoknot-free structures of the window, span <= L, hairpin >= minLoop, scored with `CalculateFreeEnergy` on the window plus two real flank nucleotides per side, mean over the windows) | 44 cases (11 sequences x 37/20/60 C, minLoop 3 and 5; includes `GGGAAACCCUUGGGAAACCC` with repeated neighbours): 1e-9 for every region (u <= 5) and every pair |
| per-window ViennaRNA hard-constraint ratio mean (window + flanks; `hc_add_up`) | equals `pfl_fold_up` to 6 digits on 9 spot checks (it is the same ensemble definition) |

**Residual bisection (2026-12-21)** — brute force over every window (all pseudoknot-free structures with span <= L, hairpin >= 3, window + two real flank nt per side; mean over the windows that contain the pair / u-mer, i.e. the RNAplfold definition), 37 C unless stated, NNDB-precision file, d2:

| Link | Compared | Result |
|------|----------|--------|
| (c) engine | `CalculateWindowedPartition` vs brute force scored with `CalculateFreeEnergy` (31 random small cases n 14-26, W 8-14, L 6-10, u 1-6 at 37 C, 12 more at 20 and 60 C) | max 2.2e-15 -> no defect |
| (b) definition | brute force scored with `RNA.eval_structure` (d2) vs `pfl_fold_up` / `pfl_fold` | 3.6e-5 .. 4.6e-3 without correction; 3.9e-8 (105 cases) once ViennaRNA's own pf-vs-eval gap is added per structure. The gap: Vienna's pf (`params.c` `SMOOTH`, `expdangle5`) weights a pair closing at the last nucleotide with a smoothed dangle5-only term, e.g. -0.01698 kcal/mol relative to `eval_structure`, for exactly those structures (constrained-pf energy minus `eval_structure`, 176 structures of `GACUGUCUGUCUACGAC`: 48 differ, all with a terminal exterior pair, all by the same -0.01698; 0 for every other structure). The same 4.1e-3 appears in the global `fc.pf()` vs exact enumeration of ViennaRNA's own energies, so it is independent of windowing |
| (a) NNDB-only | `CalculateFreeEnergy` - `eval_structure` per structure, all windows | 328 distinct differences (150 random small sequences), 0 unexplained: each is a sum of single-nt-bulge degeneracy (rounded -RT ln k to 0.01), special-C bulge -0.9, special-GU closure -2.2, all-C hairpin |
| chain | ours - `pfl_fold` on sequences with NO NNDB-only structure (150 candidates, per-structure |dE| < 1e-6) | <= 4e-8 for every cell outside the 3' end windows; the largest cell (`GACUGUCUGUCUACGAC`, W 10, L 9: unpaired 0.79072 vs 0.78612, pair (8,16) 0.20928 vs 0.21388) is the 3' SMOOTH term |

Consequence: the windowed residual contains no windowing-definition difference and no engine defect. A windowed unpaired-sum difference seen on sequences with repeated neighbours / GU closures is the NNDB-only terms (e.g. `CUAUGGGGGGUGUUCAG`, W 14, L 8: pair (7,14) 0.481 vs 0.045 because the G-run bulge degeneracy and special terms shift whole structure families).
| performance, Release, n = 1000, W = 80, L = 40, u = 14 | 0.24 s; n = 3000: 0.40 s; n = 1000, W = 200, L = 100, u = 30: 0.50 s; n = 300, W = L = 300: 0.29 s |

Finding while validating: the NNDB special-GU-closure hairpin bonus (`G·U` closing pair preceded by `GG`) reads two nucleotides 5' of the pair; in a window the pair may sit at the window edge, so the loop energies must be evaluated on the whole sequence
(as ViennaRNA does with `S1`) — the exhaustive-enumeration oracle therefore adds TWO flanking nucleotides per side (one flank made `GGGAAACCCUU`, W = 9 differ by 0.008).

Behaviour not available in `pfl_fold_up`: regions with `u > y + 1` are `NaN` / `null` (RNAplfold prints NA); `u > W` is rejected (a region cannot fit in a window); `W < 2` or `L < 2` rejected; `u` is not clamped.
The TargetScan SA path of `MiRnaAnalyzer` (B13) now calls it: `WindowedRegionUnpairedProbability` / `CalculateSiteAccessibility` read `CalculateWindowedUnpairedProbabilities(subsequence, 80, 40, u)[regionEnd][u - 1]` (the `PlfoldUnpairedProbability` override remains for exact TargetScan values); the cross-batch request is done.

### 5.1 Numerical-range and constraint defects (audit iteration 4)

| Case | Before | After | Reference |
|------|--------|-------|-----------|
| `GGUCGCGAAAGCGGGUC`, region 1-2 unpaired, 10 K, ΔG_open | 0.319 (constrained MFE paired the forbidden middle pair of the GGUC/CUGG three-stack) | 15.95 | ViennaRNA `hc_add_up`: −53.51 → −37.56 |
| `GGGGGGGGCGAAAGCCCCCCCC` tiled to 1100 nt, W 1100, L 100 | `InvalidOperationException` (full-window scaled Q ≈ 1e−270) | p(0) 0.0947, p(8) 0.0775, p(1099) 0.8906 | ViennaRNA `probs_window` |
| `G`×498 `GAAA` `C`×498, W = L = 1000, 343.15 K | `InvalidOperationException` | equals the whole-sequence ensemble (max difference 1.2e−14) | `CalculatePartitionFunction` |
| `A`×700 `G`×298 `GAAA` `C`×298, W = L = 600 | `InvalidOperationException` | computed; independent of the A-run length for windows in the common suffix | translation invariance |

Extended-exponent pass vs the public method on 400 random inputs (n ≤ 510, 200-500 K): max difference 1.1e−13.

The whole-sequence routines use the same two passes (they previously retried other `sfact` values and then silently returned the ground state):

| Case | Before | After | Reference |
|------|--------|-------|-----------|
| `A`×700 `G`×298 `GAAA` `C`×298, `CalculatePartitionFunction` | ln Z 1566.262 (= −MFE/RT, P(MFE) = 1) | ln Z 1566.527 | `A` + helix (only the 5'-dangling A matters) |
| `GGGAAACCC`, region 1-3, T = 4.9e−324 K, ΔG_open | NaN | 25.6 = −MFE | ground state |

500 random inputs (n ≤ 460, 200-500 K), extended pass vs public: ln Z 1.2e−15 (relative), P 7.6e−15, ln P_open 1.1e−13 (relative). Normal inputs (n 300-2500) return the same digits as before at the same speed.

### 5.2 Underflow accepted by the double pass (audit iteration 5)

The former acceptance test (all tables ≤ 1e285) could not see a value or product lost to underflow. `h` = 40 random G/C, sequence `A`×f `h` `GAAA` revcomp(`h`) `A`×f, W = n, L = 100, pair (f+20, f+63):

| T (K), f | Before P / unpaired(f+20) | Exact (core with one A per side; extended pass) |
|----------|---------------------------|--------------------------------------------------|
| 310.15, 1160 | 1.08e−19 / 5.5e−24 | 0.999948 / 5.04e−5 |
| 273.15, 420 | 1.45e−26 / 3.6e−32 | 0.999997 / 2.5e−6 |
| 220, 230 | 0 / 1.2e−48 | 1 / 6.2e−9 |

After the fix all three equal the exact values. Stress (flank/helix, random and GC-helix inputs, 200-400 K): 808 windowed cases (485 in doubles), public vs extended max absolute difference 9.3e−14, pair probabilities max relative 4.6e−14; 260 whole-sequence / region cases: ln Z 2.0e−15, P 2.6e−14, ln P_open 2.9e−14.

### 5.3 Cancellation in unpaired probabilities and in the GGUC/CUGG term (audit iteration 5)

| Case | Before | After = region routine `Z_open/Z` |
|------|--------|-----------------------------------|
| 20-bp GC hairpin, W = n, region end 40, length 10, 310.15 K | 0 | 1.56e−25 |
| same, 150 K | 1.7e−65 | 3.66e−113 |
| same, `CalculatePartitionFunction` unpaired(30), 150 K (`1 − ΣP`) | 5.55e−16 | 1.95e−16 |
| `GGUCGAAAGGUC`, T = 5 K, MFE / ensemble free energy | −39.724 / −32.128 | −39.368 / −39.368 (= `CalculateFreeEnergy`, special total in place of the stacks) |

19 732 region values (n ≤ 100, 100-350 K, 6 381 below 1e−13): windowed and whole-sequence vs region routine, max relative difference 2.2e−13.
Against the previous build (random n = 1000-20 000 windowed, n = 300-1500 whole): pair probabilities bit-identical; unpaired values differ by at most 6.4e−12 absolute. The former difference-array residue accumulated along the sequence: at positions 19 000-19 800 of 20 000 (W 80, L 40) the new values equal a local 500-nt computation exactly, the former ones differed by 1.8e−14. ViennaRNA `pfl_fold_up` (60 random sequences, 219 184 values): the same maximum difference before and after (0.5708, the documented parameter / NNDB-only terms).

### 5.4 GGUC/CUGG below its crossover (≈ 45 K)

NNDB replaces the three stacks by the special total; where the total is the less stable value the former MFE (`min` of both) and stem / pseudoknot DPs took the separate stacks, disagreeing with `CalculateFreeEnergy` (−39.724 vs −39.368 at 5 K; pseudoknot helix −94.860858 vs −94.505191). All DPs now exclude the separate-stack path. Brute force over every pseudoknot-free structure scored by `CalculateFreeEnergy`: 2 514 + 4 777 motif-rich sequences (n ≤ 22, 1-310 K), MFE, traceback, window MFE, ln Z, pair and unpaired probabilities (whole and windowed), region opening energy and stem energies, no mismatch. At T ≥ 50 K outputs are bit-identical to the previous build.

## 6. Reproduction

Windowed: `RNA.params_load(nndb.par)`; `RNA.cvar.temperature = T`; `RNA.pfl_fold_up(seq, u, W, L)[end+1][u]` and `{(p.i-1, p.j-1): p.p for p in RNA.pfl_fold(seq, W, L, 0.0)}`; per-window exact: `fold_compound(window + flanks, md(max_bp_span = L))` with `hc_add_up` on the flanks (and region), `exp(-(G_c - G)/kT)` averaged over the windows containing the region.

Whole sequence: 
Oracle scripts (scratchpad, not in the repository): constrained ratio `fc2.hc_add_up(p, RNA.CONSTRAINT_CONTEXT_ALL_LOOPS)` for `p` in the region on a fresh `fold_compound(seq, md)`; `G = fc.pf()[1]`;
`ratio = exp(−(G_c − G)/(0.00198717·T))`; `RNA.pfl_fold_up(seq, u, n, n)[end+1][u]`.
