# Census of weight-6 abelian two-block codes against the QEC Challenge board

Date: 2026-12-08. Branch `claude/focused-planck-j1645f`. Follows `report/ldpc_scope_20261208.md` §2.

- **Code:** `theory/ldpc/`
  - `qcode.c`: C engine;
  - `qlib.py`, `census.py`, `board_filter.py`, `certify_list.py`, `certify_frontier.py`: driver scripts;
  - `dfs_numba.py`, `xcheck.py`, `sat_check.py`: independent checks;
  - `controls.py`: positive controls.
- **Logs:** `logs/ldpc/`.
- **Codes and standalone verifier:** `pub/qldpc/`.

**Tags.** [M] measured here; [P] proved here; [L] literature or board data; [E] estimate.

## 0. Bottom line

1. **Eight codes, not on the QEC Challenge board and not dominated by any board code, have exact distances [M].**
   - All have check weight 6, are two-block (generalized or bivariate bicycle) codes over abelian groups, and are
     connected (not disjoint copies of a smaller code).
   - Their records would be in the board's "unrestricted · w ≤ 6" cell.

   | code | group | A, B | kd²/n | smallest board code with k′ ≥ k, d′ ≥ d, w′ ≤ 6 |
   |---|---|---|---|---|
   | **[[168,4,18]]** | Z₈₄ | A = 1 + x¹⁴ + x⁶⁴, B = 1 + x + x⁴⁷ | 7.71 | [[174,4,18]] |
   | **[[216,8,18]]** | Z₂ × Z₅₄ | A = 1 + y + xy², B = 1 + y³¹ + xy⁴⁴ | 12.00 | [[234,8,18]] |
   | **[[234,4,22]]** | Z₁₁₇ | A = 1 + x¹⁴ + x⁹¹, B = 1 + x² + x⁴³ | 8.27 | [[246,4,22]] |
   | **[[336,14,18]]** | Z₈₄ × Z₂ | A = 1 + x¹⁷ + x⁶⁴y, B = 1 + x⁷¹ + x⁵²y | 13.50 | [[340,16,18]] |
   | **[[270,4,24]]** | Z₁₃₅ | A = 1 + x¹¹ + x⁵⁵, B = 1 + x⁴ + x¹⁰¹ | 8.53 | [[276,4,24]] |
   | **[[306,4,26]]** | Z₃ × Z₅₁ | A = 1 + y + xy³⁶, B = 1 + y¹⁰ + x²y⁴⁰ | 8.84 | [[318,4,26]] |
   | **[[336,6,26]]** | Z₁₆₈ | A = 1 + x⁷³ + x¹²⁰, B = 1 + x + x¹¹⁵ | 12.07 | [[350,6,26]] |
   | **[[378,8,26]]** | Z₃³ × Z₇ | A = 1 + zu + yu³, B = 1 + xu + x²yzu⁵ | 14.31 | [[420,8,26]] |

   - [[378,8,26]] (kd²/n 14.3) and [[336,14,18]] (13.5) have the most practical interest. Both are near or above the
     best weight-6 two-block code known below n = 300, Bicycle Race's non-abelian [[288,16,16]] at 14.2.
   - Seven of the codes would push weight-6 entries off the board's front:

     | code | displaced board entries |
     |---|---|
     | [[168,4,18]] | [[173,4,17]], [[174,4,18]] |
     | [[216,8,18]] | [[234,8,18]] |
     | [[234,4,22]] | [[246,4,22]] |
     | [[270,4,24]] | [[276,4,24]] |
     | [[306,4,26]] | [[318,4,26]] |
     | [[336,6,26]] | [[350,6,26]] |
     | [[378,8,26]] | [[420,8,26]] |
     | [[336,14,18]] | none: it fills a gap (the nearest board code is [[340,16,18]]) |

2. **Every distance is exact, and each lower bound comes from two independently written searches.**
   - **The searches:** `qcode.c` (C) and `dfs_numba.py` (numba) share no code; the numba one also uses its own
     logical basis. Both found no logical of weight d − 1 or less:

     | code | qcode.c | dfs_numba.py |
     |---|---|---|
     | [[168,4,18]] | 1.8·10⁸ nodes | 2.0·10⁸ nodes |
     | [[216,8,18]] | 1.5·10⁸ nodes | 1.9·10⁸ nodes |
     | [[234,4,22]] | 1.7·10¹⁰ nodes, 10 min | 2.0·10¹⁰ nodes, 25 min |
     | [[336,14,18]] | 1.6·10⁸ nodes | 1.6·10⁸ nodes |
     | [[270,4,24]] | 1.5·10¹¹ nodes, 69 min on 2 cores | 1.7·10¹¹ nodes, 4-way split, 65 min |
     | [[306,4,26]] | 1.6·10¹⁰ nodes, 35 min (fractional bound) | 2.2·10¹⁰ nodes, 85 min (fractional bound) |
     | [[336,6,26]] | 1.2·10¹⁰ nodes, 26 min | 1.3·10¹⁰ nodes, 46 min |
     | [[378,8,26]] | 7.2·10⁹ nodes, 20 min | 7.1·10⁹ nodes, 53 min |

     The last three use the fractional-cover pruning bound. Each unsatisfied check t needs a new column, and
     Σ_t 1/m_t ≤ the number of columns still to add, where m_t is the largest number of unsatisfied checks any free
     column of t touches. It was added to both engines independently and validated on every control (same verdicts,
     17–58× fewer nodes).

   - **Upper bound and k:** a weight-d witness logical and k are checked by `xcheck.py`, which shares no code with
     the C library. `pub/qldpc/verify.py` checks them again from the saved matrices, using numpy only.
   - **Controls:**
     - Both searches reproduce [[288,12,18]] exactly (no logical ≤ 17; finds 18).
     - The C engine reproduces [[72,12,6]], [[90,8,10]], [[108,8,10]] and [[144,12,12]].
   - **SAT:** a CaDiCaL cross-check is validated on [[144,12,12]] but did not finish at d = 18 within an hour, so it
     is not counted.

3. **Novelty is relative to the board, not proven relative to the literature [L].**
   - Bicycle Race (Lee, arXiv 2610.13880) exhausted abelian weight-6 two-block codes to n = 300. It kept codes with
     kd²/n ≥ 9 or on its own front, and searched no further than n = 320.
   - [[168,4,18]] and [[234,4,22]] are below that bar. [[336,14,18]] is above n = 320.
   - [[216,8,18]] passes the bar inside the range, so it may sit unreported in that paper's database. Neither the
     database (another GitHub repository, outside this session's scope) nor the board was checked for it beyond the
     board snapshot. It is not in the paper's tables.

4. **The symmetric-code idea did not produce these codes [M].** None has a group-automorphism symmetry beyond
   translations. All come from the unrestricted census.

5. **Open candidates at n ≥ 300 [M, E].**
   - Of the five front cells left after 76,650 rounds of random search, three are now certified records: [[306,4,26]],
     [[336,6,26]] and [[378,8,26]].
   - [[364,6,≤28]] (board needs d > 26) is **not** a record. The C engine at W = 27 found a logical of weight 26
     (6.8·10¹⁰ nodes, 3.5 h; checked independently), although 76,650 rounds of random search had left the bound at 28.
     At this size random-search bounds can overstate the distance by 2 or more.
   - Still open, not attempted (W = 27–29, several hours to days each, and the [[364,6]] outcome suggests their bounds
     are optimistic):
     - [[378,6,≤28]] and [[392,6,≤28]]: no longer dominated, since [[364,6]] failed;
     - [[390,4,≤30]] and [[396,4,≤30]].

6. **Gate (scope §2 step 3): passed, modestly.**
   - The census adds a handful of frontier points where earlier exhaustive searches stopped reporting (a kd²/n bar,
     or n > 320). It does not open a new region.
   - Submitting the codes (a pull request to unitaryfoundation/qldpc-challenge) is the user's decision. It needs
     GitHub access outside this session's repository scope.

7. **Weight 8 adds 35 exact records in the board's w ≤ 8 cell, at n = 104–210 [M]** (§7). Weight 7 adds none (§5).
   - All 35 are in `pub/qldpc/codes.json`, with `check_weight` 8. `verify.py` passes all 43 codes.
     [[210,10,22]] and [[210,6,23]] are provisional until the n ≤ 210 census finishes.
   - Best kd²/n among them: [[180,14,18]] at 25.2, then [[168,12,18]] at 23.1 and [[160,10,18]] at 20.3.
   - Running: exhaustive passes at n = 162–180 (§7).

## 1. Census numbers [M]

- **Scope:** every abelian G with 3 ≤ |G| ≤ 200, 2-groups excluded (for 3+3 supports they give k = 0): 344 groups,
  n ≤ 400.
- **Size:** 1,416,883 pairs (A, B) after the equivalence reductions, all with k > 0 (the filter is exact).
- **Cost:** 2.3 CPU-hours at 60 rounds of random search each.
- **Board snapshot:** 3,727 codes, 1,292 with w ≤ 6, fetched 2026-12-08 from qecchallenge.com
  (`logs/ldpc/board_20261208.json`). Its "unrestricted · w ≤ 6" front had 672 entries, mostly submitted by AI-model
  searches since August.
- **Board filter** (`board_filter.py`): a code survives a stage while its current upper bound is not dominated by a
  board code with w ≤ 6. A tie counts as dominated, and every lowered bound is witness-checked.

| step | codes left |
|---|---|
| undominated on census bounds | 72,494 (214 disconnected, set aside) |
| after 150 rounds | 30,366 |
| after 1,500 rounds | 4,261 |
| after 15,000 rounds | 369 |
| after 60,000 rounds | 215, in 17 cells (below) |

| cell (upper bound) | codes | board needs d > | status |
|---|---|---|---|
| [[168,4,≤18]] | 2 | 16 | **exact 18** |
| [[216,8,≤18]] | 2 | 16 | **exact 18** |
| [[234,4,≤22]] | 2 | 20 | **exact 22** |
| [[240,4,≤22]] | 2 | 20 | dominated by [[234,4,22]] above |
| [[270,4,≤24]] | 3 | 22 | **exact 24** (one representative certified) |
| [[306,4,≤26]] | 2 | 24 | candidate |
| [[336,6,≤26]] | 2 | 24 | candidate |
| [[336,14,≤18]] | 4 | 16 | **exact 18** |
| [[364,6,≤28]] | 1 | 26 | candidate |
| [[378,6,≤28]] | 8 | 26 | dominated by [[364,6,≤28]] if that holds |
| [[378,8,≤26]] | 18 | 24 | candidate |
| [[384,8,≤26]], [[390,8,≤26]], [[396,8,≤26]] | 2, 53, 18 | 24 | dominated by [[378,8,≤26]] if that holds |
| [[390,4,≤30]] | 2 | 28 | candidate |
| [[392,6,≤28]] | 57 | 26 | dominated by [[364,6,≤28]] if that holds |
| [[396,4,≤30]] | 37 | 28 | dominated by [[390,4,≤30]] if that holds |

Disconnected codes (A ∪ B generating a proper subgroup) are disjoint copies of a smaller code. Examples are
[[396,264,2]] = 66 × [[6,4,2]] and [[90,24,4]]. They escape domination only because nobody submitted them, and are
set aside (`logs/ldpc/board_filter_result.json`).

## 2. Method

**Codes.** For a finite abelian group G of order m and supports A, B ⊂ G of size 3, the CSS code has
H_X = [A | B], H_Z = [Bᵀ | Aᵀ] (multiplication in F₂[G]), n = 2m, check weight 6, and k = 2·dim F₂[G]/(A, B). This
is the family of the bivariate bicycle codes of Bravyi et al.

**Equivalences [P].** The following give codes with the same n, k and d:
- translating A and B separately;
- applying one σ ∈ Aut(G) to both A and B;
- swapping A and B.

So A runs over one representative per affine class of 3-sets {0, a, b}. Classes are connected components under
translation re-normalisation and generators of Aut(G): unit scalings, elementary transvections and swaps of equal
cyclic factors. B runs over translation classes in affine classes not before A's. Stabiliser redundancy is kept, which
only repeats work.

**k > 0 filter [P, M].**
- F₂[G] = F₂[G₂] ⊗ F₂[G_odd], and F₂[G₂] is local. So k > 0 iff the images of A and B have a common zero on a
  nontrivial 2-cyclotomic class of characters of G_odd. The zero sets are computed exactly in F_{2^r}.
- Validation:
  - 11,980 random pairs over every abelian group of order ≤ 24, with an independent rank cross-check;
  - 7,000 pairs over orders 45–189, half of them biased to pass the filter.
  - In both, 0 mismatches.

**Distances.**
- **Upper bounds:** random information sets in ker H_Z with Lee–Brickell pairs, each with a witness checked by
  `xcheck.py`.
- **Exact lower bounds:** branch and bound for an X-logical of weight ≤ W (d_X = d_Z for these codes, via inversion
  and the block swap).
  - **Anchors.** The search starts from qubit (L, 0), then from (R, 0) with the left block excluded. Translation
    covers every logical.
  - **Branching.** On the unsatisfied Z-check with the fewest undecided qubits: one branch per undecided qubit, with
    the qubits before it in the check excluded.
  - **Pruning.**
    - |S| + ⌈unsatisfied / 3⌉ > W;
    - a zero-syndrome S that is a stabilizer;
    - S meeting an X-check in more than half its weight.

  Completeness [P]: let c* be a minimum-weight logical of weight ≤ W, translated to contain an anchor.
  - No proper nonempty subset of c* on the path has zero syndrome: it would be a lighter logical, or c* + S would be.
  - c* meets each X-check s in at most |s|/2 qubits, or c* + s would be lighter.
  - Every unsatisfied check of S holds a qubit of c* \ S, and a qubit fixes at most 3 checks, so the weight bound
    never cuts c*.
  - Branching on a check reaches c* through its first qubit there.

## 3. Positive controls [M]

| code | n, k | exact search | result |
|---|---|---|---|
| [[72,12,6]] | reproduced | none ≤ 5; finds 6 | d = 6 |
| [[90,8,10]] | reproduced | none ≤ 9; finds 10 | d = 10 |
| [[108,8,10]] | reproduced | none ≤ 9; finds 10 | d = 10 |
| [[144,12,12]] | reproduced | none ≤ 11; finds 12 (both engines; SAT agrees) | d = 12 |
| [[288,12,18]] | reproduced | none ≤ 17 (both engines, 1.6–1.7·10⁸ nodes); finds 18 | d = 18 |
| [[360,12,24]] | reproduced | not run | random search finds 24 |
| [[756,16,34]] | reproduced | not attempted | random search reaches only 38 (weak above d ≈ 30) |

The census itself rediscovers [[72,12,6]], [[90,8,10]], [[144,12,12]], [[98,6,12]] and [[126,12,10]].

## 4. What would come next

- **Certify the five open candidates** (§1 table): about 5–6 hours each on 4 cores for the d ≤ 26 cells, more for
  d = 28–30. The published tools (QEDist, Cheng–Guo–Pan) are reported to be much faster; no other GitHub repository
  was read from this session.
- **Extend the census** as the scope's gate allows:
  - weight 7–8 (3+4 and 4+4 supports; at 4+4 the trivial character always gives k ≥ 2);
  - |G| up to 500;
  - small non-abelian groups.

  The board is densest exactly there (Bicycle Race and many AI-model submissions), so the yield per CPU-hour is
  expected to fall [E].


## 5. Weight 7 (3 + 4 supports), board cell w ≤ 8 [M]

- **Scope:** `census7.py` covers every abelian G with 30 ≤ |G| ≤ 120 (n ≤ 240) that is not a 2-group: 156 groups and
  8,584,737 codes with k > 0, in 1.9 CPU-hours.
- **k > 0 filter:** validated for 4-sets (4,200 random pairs, 0 mismatches).
- **Screening:** each code got a random search that stops as soon as a logical of weight ≤ T(n, k) appears, where T is
  the best d of a board code with w ≤ 8, n′ ≤ n and k′ ≥ k.
- **Result: no record.**
  - 94 codes survived 400 rounds.
  - 19 of them are disconnected: direct sums of a [[14,6,3]] code ([[98,42,3]] up to [[238,102,3]]).
  - All 75 connected survivors are dominated after at most 3,000 more rounds (`w7_filter.py`).
  - The board's w ≤ 8 front at n ≤ 240 is out of reach for abelian 3 + 4 two-block codes.

## 6. Circuit pilot [M]

- **Circuits** (`circuits.py`): a translation-invariant memory experiment that measures all X-checks, then all
  Z-checks.
  - One ancilla per check, and one CNOT order per check type (12 two-qubit layers per round).
  - stim 1.16.0, uniform circuit-level noise.
- **Exact hook distance** (`hooks.py`): the minimum number of faults that make a logical error, counting single data
  errors plus hook errors. A hook is one ancilla fault spreading to the remaining CNOT targets of its check. The C
  search runs on the augmented column set, one anchor per column type.
- **Gross code [[144,12,12]], every CNOT order:** 720 X-type and 720 Z-type orders.
  - Screen, then exact runs on the survivors, then exact runs at W = 10 on the last 16 candidates.
  - Every order has a hook fault set of weight ≤ 10 in both bases.
  - So no schedule of this class preserves d = 12, and none beats IBM's depth-8 circuit (10).
- **stim's heuristic is not reliable here.** `search_for_undetectable_logical_errors` reported 12 for one of these
  schedules, whose exact hook distance is 8. Heuristic circuit-distance claims, such as the board's "claimed upper
  bound", can overstate a schedule's distance by several.
- **Our codes:** whether some order gives [[168,4,18]] a hook distance ≥ 16 (which would beat the board's
  [[174,4,≤15]] circuit) is running at low priority. Exact hook searches at W ≈ 15–17 for n ≈ 170 take hours per
  order.
- **What it would take:** keeping d_circ = d for these codes will likely need flag qubits or interleaved schedules,
  plus a faster exact circuit-distance method.


## 7. Weight 8 (4 + 4 supports), board cell w ≤ 8 [M]

- **Census** (`census8.py`):
  - Every 4 + 4 code has k ≥ 2, because both supports vanish on the trivial character. So there is no k-filter, and
    2-groups are included.
  - A runs over affine classes of 4-sets; B over translation classes, with the swap reduction.
  - Each code gets an early-stopping random search against the board's w ≤ 8 thresholds.
- **Positive control:** the census contains a [[64,18,8]] code over Z₄ × Z₄ × Z₂ (kd²/n 18.0), the known best
  two-block code at small n.
- **Exhaustive pass, n = 102–120** (16 groups, 12,802,435 codes):
  - 1,618 survivors; 85 disconnected and set aside.
  - All 1,533 connected survivors held through 33,000 more rounds (`w_filter.py`).
  - They reduce to 10 Pareto cells. The top code of each was certified exact by both engines (fractional bound) with
    an independently checked witness. **All ten are board records**:

| code | group | kd²/n | board needs d > | nearest board code with k′ ≥ k, d′ ≥ d (w ≤ 8) | nodes C / numba |
|---|---|---|---|---|---|
| [[104,2,16]] | Z2 × Z2 × Z13 | 4.9 | 15 | [[112,2,16]] (w8) | 2.0e+07 / 2.0e+07 |
| [[112,4,16]] | Z8 × Z7 | 9.1 | 15 | [[120,4,16]] (w8) | 1.5e+07 / 1.6e+07 |
| [[112,14,12]] | Z4 × Z2 × Z7 | 18.0 | 10 | [[120,18,12]] (w8) | 8.8e+04 / 8.9e+04 |
| [[112,18,10]] | Z4 × Z2 × Z7 | 16.1 | 9 | [[120,18,12]] (w8) | 8.6e+03 / 6.5e+03 |
| [[112,42,4]] | Z4 × Z2 × Z7 | 6.0 | 2 | [[128,66,4]] (w8) | 5.8e+02 / 4.8e+01 |
| [[114,6,15]] | Z3 × Z19 | 11.8 | 14 | [[120,6,15]] (w8) | 6.0e+06 / 5.9e+06 |
| [[116,2,17]] | Z2 × Z29 | 5.0 | 16 | [[118,2,17]] (w8) | 7.9e+07 / 7.7e+07 |
| [[120,6,16]] | Z2 × Z2 × Z3 × Z5 | 12.8 | 15 | [[128,6,16]] (w8) | 1.8e+07 / 1.8e+07 |
| [[120,8,15]] | Z4 × Z3 × Z5 | 15.0 | 14 | [[132,8,16]] (w8) | 5.3e+06 / 5.3e+06 |
| [[120,22,10]] | Z2 × Z2 × Z3 × Z5 | 18.3 | 9 | [[128,22,10]] (w8) | 7.2e+03 / 5.4e+03 |

- **Highlights:**
  - [[112,14,12]] reaches kd²/n = 18.0, the value of the [[64,18,8]], at n = 112.
  - [[112,18,10]] (16.1) and [[120,22,10]] (18.3) are close.
- **Context:** Bicycle Race exhausted weight 8 only to n ≤ 100, and these sit just above that.
- **Exhaustive pass, n = 122–140** (22 groups, 25,284,099 codes):
  - 13,754 survivors; 448 disconnected.
  - The 7 Pareto cells were certified directly, with both engines, without the long refinement.
  - All seven beat the board, but two are dominated by our own n ≤ 120 codes: [[126,6,16]] by [[120,6,16]] and
    [[126,8,15]] by [[120,8,15]].
  - **Five new records:** [[124,2,18]] (Z₂ × Z₃₁), [[128,4,17]] (Z₆₄), [[128,8,16]] (Z₃₂ × Z₂), [[136,6,17]]
    (Z₄ × Z₁₇) and [[138,2,19]] (Z₃ × Z₂₃).
  - Caveat: Pareto cells were chosen on census bounds, and only the top 3 codes of each were tried. All seven
    certified at their bounds, so nothing they could have hidden was missed.
- **Exhaustive pass, n = 142–150** (11 groups, 25,491,817 codes):
  - 11,322 survivors; 18 disconnected.
  - `pareto_cells.py` builds the cells: connected survivors, best bound per (n, k), and removal of cells dominated
    by another cell's bound or by our own exact codes. It reproduces the n = 122–140 cells exactly.
  - It also raises each cell's threshold to our own best exact code with n′ ≤ n and k′ ≥ k, since a code at or below
    that level would be dominated by one of ours.
  - Z₇₁ contributes only [[142,2,≤19]] codes, which our [[138,2,19]] dominates.
  - Five Pareto cells: [[144,2,≤20]], [[144,6,≤18]], [[144,8,≤17]], [[148,4,≤19]] and [[150,10,≤17]].
  - **Five new records**, exact by both engines with an independently checked witness:

| code | A, B | kd²/n | board needs d > | nearest board code with k′ ≥ k, d′ ≥ d (w ≤ 8) | nodes C / numba |
|---|---|---|---|---|---|
| [[144,2,20]] | Z₈ × Z₉: A = 1 + y + x + x⁶y³, B = 1 + xy + x²y⁸ + x⁴y³ | 5.6 | 18 (19 with our [[138,2,19]]) | [[160,4,20]] (w8) | 2.4e+09 / 2.5e+09 |
| [[144,6,18]] | Z₄ × Z₂ × Z₃ × Z₃: A = 1 + u + x + xyz, B = 1 + xz + x²yz²u + x³yzu² | 13.5 | 17 | [[156,8,18]] (w8) | 1.7e+08 / 1.7e+08 |
| [[144,8,17]] | Z₄ × Z₂ × Z₉: A = 1 + yz + x + x³z⁶, B = 1 + xz² + x²yz⁴ + x³yz⁸ | 16.1 | 16 | [[154,8,17]] (w8) | 3.5e+07 / 3.8e+07 |
| [[148,4,19]] | Z₂ × Z₃₇: A = 1 + y + xy² + xy¹², B = 1 + y⁴ + xy¹⁰ + xy¹⁹ | 9.8 | 18 | [[160,4,19]] (w8) | 5.2e+08 / 5.5e+08 |
| [[150,10,17]] | Z₃ × Z₂₅: A = 1 + y + y³ + xy¹³, B = 1 + y⁷ + xy²⁴ + x² | 19.3 | 16 | [[168,10,18]] (w8) | 3.1e+07 / 3.1e+07 |

  - [[150,10,17]] (kd²/n 19.3) was our best until [[160,10,18]], below.
  - In the [[148,4]] cell the first code tried had d = 18, which only ties the board; the second reached 19.
  - These dominate all three sampled n = 152 records, which have been removed from the bundle:
    - [[144,2,20]] dominates [[152,2,20]];
    - [[148,4,19]] dominates [[152,4,19]];
    - [[144,6,18]] dominates [[152,6,18]].
  - In the [[144,2]] cell the first code had d = 18. The second held at W = 19 in both engines, about 10 minutes
    each on 4 cores. The fallback cells [[148,2,≤20]] and [[150,2,≤20]] are therefore dominated and were not run.
  - All five Pareto cells of n = 142–150 are settled.
- **Exhaustive pass, n = 152–160** (10 groups, 40,298,333 codes, 6.9 CPU-hours):
  - 39,144 survivors; 77 disconnected. Z₂ × Z₃ × Z₁₃ (n = 156) alone gives 28,637 survivors, but none of them reaches a
    Pareto cell.
  - Six Pareto cells: [[152,4,≤20]], [[154,8,≤18]], [[158,2,≤21]], [[160,6,≤19]], [[160,10,≤18]] and [[160,24,≤10]].
  - **Five new records**, exact by both engines with an independently checked witness:

| code | A, B | kd²/n | board needs d > | nearest board code with k′ ≥ k, d′ ≥ d (w ≤ 8) | nodes C / numba |
|---|---|---|---|---|---|
| [[152,4,20]] | Z₄ × Z₁₉: A = 1 + y + x + x³y¹⁷, B = 1 + y³ + xy¹⁵ + x³y⁵ | 10.5 | 18 (19 with our [[148,4,19]]) | [[160,4,20]] (w8) | 1.8e+09 / 1.8e+09 |
| [[154,8,18]] | Z₇ × Z₁₁: A = 1 + x + x²y + x⁴y⁶, B = 1 + xy³ + x²y⁷ + x⁴y⁴ | 16.8 | 17 | [[156,8,18]] (w8) | 1.2e+08 / 1.2e+08 |
| [[160,6,19]] | Z₁₆ × Z₅: A = 1 + y + x + x⁵y², B = 1 + xy² + x⁷y² + x¹⁴y² | 13.5 | 18 | [[176,6,19]] (w8) | 3.7e+08 / 3.4e+08 |
| [[160,10,18]] | Z₄ × Z₄ × Z₅: A = 1 + y + y²z + x²yz⁴, B = 1 + yz³ + x + x³yz | 20.3 | 16 (17 with our [[150,10,17]]) | [[168,10,18]] (w8) | 1.0e+08 / 1.0e+08 |
| [[160,24,10]] | Z₈ × Z₂ × Z₅: A = 1 + z + x + xyz, B = 1 + z² + x³ + x³yz² | 15.0 | 9 | [[168,28,10]] (w8) | 5.7e+03 / 3.8e+03 |

  - [[160,10,18]] (kd²/n 20.3) was our best until [[168,12,18]], below.
  - In the [[160,6]] cell the first code tried had d = 18, which only ties the board; the second reached 19.
  - [[152,4,20]] was certified after a container restart had stopped the first attempt (about 5 + 7 minutes on 4 cores).
  - [[158,2,≤21]] fails: its three codes have d = 20, 20 and 19, none beating our [[144,2,20]]. The fallback
    [[160,2,≤21]] fails too: its five codes have d = 19 or 20. All six Pareto cells of n = 152–160 are settled.
- **Exhaustive pass, n = 162–170** (10 groups, 41,642,031 codes, 10.8 CPU-hours; 6,809 survivors, 36 disconnected):
  - Seven Pareto cells: [[162,2,≤21]], [[164,2,≤22]], [[168,4,≤21]], [[168,8,≤20]], [[168,12,≤18]], [[168,18,≤16]]
    and [[168,22,≤12]]. Z₂ × Z₄₁ adds only k = 2 codes; its [[164,2,≤22]] hides [[168,2,≤22]].
  - Z₂ × Z₄₁ can only give k ∈ {2, 4} or k ≥ 42 (the nontrivial 2-cyclotomic classes of Z₄₁ have size 20), so the
    n = 168 cells with k ≥ 8 were final before that group finished.
  - **Three new records**, exact by both engines with an independently checked witness:

| code | A, B | kd²/n | board needs d > | nearest board code with k′ ≥ k, d′ ≥ d (w ≤ 8) | nodes C / numba |
|---|---|---|---|---|---|
| [[168,8,20]] | Z₄ × Z₃ × Z₇: A = 1 + z + xyz⁴ + x²yz², B = 1 + yz³ + x²z⁶ + x³z | 19.0 | 18 | [[186,10,20]] (w8) | 1.2e+09 / 1.2e+09 |
| [[168,12,18]] | Z₂ × Z₂ × Z₃ × Z₇: A = 1 + yu + xu³ + xyzu⁶, B = 1 + yu² + xu⁶ + xyz²u⁵ | 23.1 | 16 | [[180,12,18]] (w8) | 7.9e+07 / 7.8e+07 |
| [[168,22,12]] | Z₂ × Z₂ × Z₃ × Z₇: A = 1 + zu + yu + xz, B = 1 + zu³ + yzu⁶ + xyu | 18.9 | 10 | [[178,24,13]] (w8) | 2.9e+04 / 2.8e+04 |

  - [[168,12,18]] (kd²/n 23.1) was our best until [[180,14,18]], below.
  - Its bound held only on the second code tried; the first had d = 14, four below its census bound of 18.
  - [[168,18,≤16]] fails: its one code at the bound has d = 14, which only ties the board.
  - Census bounds at n ≈ 168 and k ≥ 12 can be off by up to 4, so cells need several codes tried.
  - [[168,8,20]] beats the board by 2; its first and only candidate code held at W = 19 in both engines.
  - [[168,4,≤21]] fails: its one code has d = 20, which ties the board and our [[152,4,20]].
  - The k = 2 cells fail. Each needed d ≥ 21 to beat our [[144,2,20]]:
    - [[162,2,≤21]]: three codes, with d = 19, 20 and 18;
    - [[164,2,≤22]]: three codes, each with d = 20.
  - With [[164,2]] failed, [[168,2,≤22]] (board needs d > 21) becomes a Pareto cell; it is not attempted:
    - every k = 2 bound at n ≥ 158 has been 1–3 too high (14 codes, none certified);
    - a W = 21 search at n = 168 costs hours per code.
  - Search cost at these sizes: a [[164,2]] code at W = 21 took about 1–2 hours on 4 cores to find its weight-20
    logical.
  - Earlier runs here were slower than they needed to be. Each background job sat in its own scheduler autogroup,
    so the census's `nice 10` did not apply against the certification jobs. Raising the census autogroups' nice
    value fixed this (/proc/PID/autogroup).
- **Exhaustive passes, n = 172–200** (from n = 182 on, groups are split into 8 saved parts, `census8.py --nparts`):
  - n = 172–180: complete (8 groups, 65,437,568 codes, 197,163 survivors, 25.4 CPU-hours).
  - n = 182–190: complete. n = 192–200 and n = 202–210: running.
  - Refining the finished parts (Z₄ × Z₂₅ parts 0–3, Z₃ × Z₅ × Z₇ part 0) leaves:
    - [[210,10,≤22]]: 2 codes;
    - [[210,8,≤22]]: 42 codes;
    - [[210,6,≤23]]: 13 codes;
    - [[200,4,≤23]]: 182 codes.
    [[200,6]] and [[200,8]] keep no code.
  - **[[210,10,22]] over Z₃ × Z₅ × Z₇**, exact by both engines (W = 21: C 7.2e+09, numba 7.3e+09 nodes) with a
    checked witness. A = 1 + y + y³z + xy³z⁴, B = 1 + y²z³ + xy³z³ + x²y²z⁵.
    - Board needs d > 21; nearest board code [[224,14,22]] (w8); kd²/n 23.0.
    - Provisional: groups at n ≤ 210 are still running, and one could dominate it.
  - [[210,8]] over Z₃ × Z₅ × Z₇ (A = [0,1,10,55], B = [0,2,74,85] as group indices) is exact at d = 22 by both engines
    (7.2e+09 / 7.1e+09 nodes).
    - It beats the board's d = 21, but our own [[210,10,22]] dominates it, so it is not bundled.
    - The cell had been queued before that record existed.
  - **[[210,6,23]] over Z₃ × Z₅ × Z₇**, the first d = 23 weight-8 code certified here. Lower-bound mode at W = 22:
    C 2.7e+10 nodes (1.5 h), numba 2.7e+10 nodes (2.2 h), both with per-part checkpoints; checked witness of weight
    23. A = 1 + z + xz⁴ + xyz³, B = 1 + y²z + x²y + x²y⁴z².
    - The board needs d > 22, and it beats our [[184,6,22]]. Nearest board code [[216,6,23]] (w8); kd²/n 15.1.
    - Provisional, like [[210,10,22]].
  - Queued next: [[200,4,≤23]] (W = 22; it needs d = 23 to beat our [[176,4,22]]).
  - Complete so far:
    - n = 178 (Z₈₉), n = 188 (Z₂ × Z₄₇) and n = 190 (Z₅ × Z₁₉): only k = 2 cells, bounded 1–2 above the board's
      d = 21–22. They are not certified, for the reason given above.
    - n = 180 (Z₂ × Z₃ × Z₃ × Z₅ and Z₂ × Z₉ × Z₅, 25.4M codes, 137,180 survivors).
    - n = 176 (Z₈ × Z₁₁, Z₄ × Z₂ × Z₁₁, Z₂³ × Z₁₁): its only new cells are [[176,4,≤22]] and [[176,6,≤21]].
  - **One new record:** [[180,14,18]] over Z₂ × Z₃ × Z₃ × Z₅, exact by both engines (C 5.8e+07, numba 6.0e+07 nodes)
    with an independently checked witness.
    - A = 1 + z + yu + xyu⁴, B = 1 + zu + y²u⁴ + xy²z²u⁴ (x² = y³ = z³ = u⁵ = 1).
    - Board needs d > 17; nearest board code [[186,14,18]] (w8); kd²/n = 25.2, the highest of any code we have
      certified.
    - It is final:
      - all n = 176 groups are done, and none dominates it;
      - Z₂ × Z₄₃ (n = 172) can only give k ∈ {2, 4} or k ≥ 30;
      - Z₃ × Z₂₉ (n = 174) can only give k ∈ {2, 6} or k ≥ 58.
  - Failures, code by code:
    - [[180,16,≤17]]: d = 16;
    - [[180,12,≤19]]: two codes, both d = 18;
    - [[180,10,≤20]]: five codes, all d = 18;
    - [[176,6,≤21]]: d = 20, which ties our [[168,8,20]].
  - Census-ranked candidates fail:
    - [[172,4,≤21]]: three codes, each d = 20;
    - [[186,16,≤18]]: d = 17;
    - [[184,6,≤22]]: three codes, each d = 20;
    - [[188,4,≤23]]: d ≤ 20, then d ≤ 21.
  - **Refinement step** (`refine_cells.py`):
    - Every connected survivor of a k ≥ 4 cell is re-searched with 20,000 random information sets, stopping as soon
      as a logical of weight ≤ T appears.
    - Validation:
      - it drops every code of the failed [[180,10]], [[180,12]], [[180,16]] and [[176,6]] cells;
      - it drops the three [[184,6]] codes shown above to have d = 20;
      - 200,000 rounds change none of the bounds it keeps.
    - Codes left above the board:
      - [[172,4]]: 16 codes, bound 21;
      - [[176,4]]: 5 codes, bound 22;
      - [[180,6]]: 1 code, bound 21;
      - [[184,6]]: 96 codes, bound 22 for one and 21 for the rest;
      - [[188,4]]: 362 codes, bound 22.
  - **Lower-bound mode** (`cert_open.py`, cell flag "lb"):
    - Both engines search at W = T only. If neither finds a logical of weight ≤ T, the code is a record with
      T + 1 ≤ d ≤ (weight of a checked witness).
    - Test on [[144,8,17]]: T = 16 gives d_lb = d_ub = 17; T = 17 finds the weight-17 logical.
  - **New record from the refined candidates:** [[180,6,21]] over Z₂ × Z₉ × Z₅, exact by both engines with an
    independently checked witness.
    - A = 1 + y + y³z + xy⁷z⁴, B = 1 + y⁴ + xyz + xy⁶z³.
    - W = 20 searches: C 3.5e+09 nodes (11 min), numba 3.7e+09 nodes (17 min).
    - Board needs d > 20; nearest board code [[186,6,21]] (w8); kd²/n 14.7.
  - **Second record from the refined candidates:** [[172,4,21]] over Z₂ × Z₄₃, exact by both engines with an
    independently checked witness.
    - A = 1 + y + y³ + y⁹, B = 1 + y⁵ + xy¹⁶ + xy³⁰.
    - W = 20 searches: C 4.1e+09 nodes, numba 4.2e+09 nodes.
    - Board needs d > 20; nearest board code [[176,4,21]] (w8); kd²/n 10.3.
    - All three census-ranked [[172,4]] codes had d = 20.
  - **Third record from the refined candidates:** [[176,4,22]] over Z₄ × Z₂ × Z₁₁, exact by both engines with an
    independently checked witness.
    - A = 1 + z + yz³ + xz⁴, B = 1 + yz⁴ + xyz⁵ + x²yz⁹.
    - W = 21 searches: C 1.2e+10 nodes (40 min), numba 1.2e+10 nodes (51 min).
    - It beats the board's own [[176,4,21]] (board needs d > 21); nearest board code [[192,4,22]] (w8);
      kd²/n 11.0.
  - **Fourth record from the refined candidates:** [[184,6,22]] over Z₄ × Z₂₃.
    - A = 1 + xy + x²y⁵ + x³y⁸, B = 1 + xy⁵ + x²y²¹ + x³y⁴.
    - Lower-bound mode at W = 20 gave 21 ≤ d ≤ 22. The exact run at W = 21 (C 1.4e+10, numba 1.4e+10 nodes, with
      per-part checkpoints across a container restart) gives d = 22.
    - Board needs d > 20, and it is not dominated by our [[180,6,21]]. Nearest board code [[208,6,22]] (w8);
      kd²/n 15.8.
  - n = 182–190 complete: 48 records (groups or parts), 54.1M codes, 189,969 survivors, 34.5 CPU-hours.
    Z₇ × Z₁₃ (n = 182) adds only k = 2 codes and [[182,8,≤20]] codes, which our [[168,8,20]] dominates.
  - [[188,4]] over Z₂ × Z₄₇ (A = 1 + y + y² + y⁸, B = 1 + y⁴ + xy²² + xy³⁷) is exact at d = 22 by both engines
    (W = 21: C 8.4e+09, numba 8.8e+09 nodes).
    - It beats the board's [[188,4,21]].
    - It is dominated by our [[176,4,22]], which was certified an hour earlier, so it is not added to the bundle.
    - Its cell threshold had been set before that code existed.
  - Not attempted: every k = 2 cell.
- **Sampled pass, n = 122–240** (24 groups, 15 minutes each, `census_w8_sample.jsonl`):
  - Most survivors are k = 2 codes whose bounds sit 1–4 above the board's d = 25 at n ≈ 230. At that size
    random-search bounds are unreliable, and certification costs hours per code.
  - The five cheapest Pareto cells (bound one above the board threshold, d ≤ 20) were certified with `cert_open.py`,
    trying up to three codes per cell (`cert_w8s.log`).
  - **Three records over Z₂ × Z₂ × Z₁₉**, exact by both engines with an independently checked witness. All three
    were later superseded by our own n = 144–148 codes (\*):

| code | A, B (x² = y² = 1, z¹⁹ = 1) | kd²/n | board needs d > | nearest board code with k′ ≥ k, d′ ≥ d (w ≤ 8) | nodes C / numba |
|---|---|---|---|---|---|
| [[152,2,20]]* | A = 1 + z + z³ + yz¹⁶, B = 1 + z⁵ + yz¹¹ + xz⁷ | 5.3 | 19 | [[160,4,20]] (w8) | 1.4e+09 / 1.4e+09 |
| [[152,4,19]]* | A = 1 + z + yz² + yz¹⁶, B = 1 + z⁴ + yz¹² + xyz⁶ | 9.5 | 18 | [[160,4,19]] (w8) | 4.5e+08 / 4.4e+08 |
| [[152,6,18]]* | A = 1 + yz + xz³ + xyz⁸, B = 1 + yz⁴ + xz¹³ + xyz⁵ | 12.8 | 17 | [[156,8,18]] (w8) | 1.2e+08 / 1.2e+08 |

  - \* Superseded by our own [[144,2,20]], [[148,4,19]] and [[144,6,18]] (exhaustive pass, above) and removed from
    the bundle.
  - **Two cells failed, both over Z₉ × Z₃ × Z₃.** All three codes tried in each cell found a lighter logical at the
    first step:
    - [[162,6]]: bound 19, but each code has d = 18, which only ties the board;
    - [[162,10]]: bound 17, but each code has d = 15, below the board's 16.
  - Lesson: at n ≈ 160, census bounds overstated d by 1–2 in two cells out of five.
  - The remaining sampled cells (n = 184–238, d = 21–29) would take hours to days each and are not attempted.
