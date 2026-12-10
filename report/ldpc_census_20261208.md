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

7. **Weight 8 adds 37 exact records in the board's w ≤ 8 cell, at n = 104–210 [M]** (§7). Weight 7 adds none (§5).
   - All 37 are in `pub/qldpc/codes.json`, with `check_weight` 8. `verify.py` passes all 45 bundled codes.
   - Best kd²/n among them: [[180,14,18]] at 25.2, then [[168,12,18]] at 23.1 and [[210,10,22]] at 23.0.
   - Largest distances: [[210,6,23]] and [[200,4,23]]. At high rate, [[210,74,3]].
   - The census is exhaustive for every abelian group at n = 102–190, and at n = 192–210 for Z₄ × Z₂₅ and
     Z₃ × Z₅ × Z₇ only; it stopped there at the user's request. The four records at n ≥ 192 beat every board entry.
     They are provisional only because a code of ours over another group at n ≤ 210 could still dominate them.
   - Every k ≥ 4 candidate the census left above threshold has been certified or refined away. The k = 2 cells from
     n = 158 on are not done.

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
  - weight 7–8 (3+4 and 4+4 supports; at 4+4 the trivial character always gives k ≥ 2). Done since: §5 and §7;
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

### 7.1 Result

- **37 exact records** in the board's "unrestricted · w ≤ 8" cell, at n = 104–210. Each is a connected two-block
  code over an abelian group. None is on the board or dominated by a board code with w ≤ 8. None is dominated by
  another code of ours.
- Every distance is exact:
  - two independent exhaustive searches (C and numba) found no logical of weight d − 1 or less;
  - a weight-d logical was regenerated and checked by `xcheck.py`.
  - The exception is [[210,74,3]]: its k exceeds what the numba search supports (k ≤ 62). Its second check is a
    brute-force pass over all 1- and 2-subsets of the 210 qubits: none lies in ker H_Z, so no logical has weight ≤ 2.
- All 37 are in `pub/qldpc/codes.json`, with `check_weight` 8. `verify.py` checks every bundled code with numpy
  alone.
- Best rate–distance trade-off:
  - [[180,14,18]], kd²/n 25.2;
  - [[168,12,18]], 23.1;
  - [[210,10,22]], 23.0;
  - [[160,10,18]], 20.3.
- Largest distances: [[210,6,23]] and [[200,4,23]].
- At high rate, [[210,74,3]] (A = (1 + x)(1 + y), B = (1 + x)(1 + yz) over Z₃ × Z₅ × Z₇): no board code with
  w ≤ 8, n ≤ 210 and k ≥ 74 has d > 2. The nearest board code is [[216,76,3]].
- **Provisional:** the four records at n ≥ 192 ([[200,4,23]], [[210,6,23]], [[210,10,22]], [[210,74,3]]). Each beats
  every board entry, so its record status against the board is final. But the census covered only 2 of the 23 abelian
  groups at n = 192–210 (§7.2), so a code of ours over another group could still dominate one of them.
- The weight-6 codes of §1 stay records in the w ≤ 6 cell. In the w ≤ 8 cell, four of them ([[168,4,18]],
  [[216,8,18]], [[234,4,22]], [[336,14,18]]) are dominated by the weight-8 codes below.

| code | group | A, B | kd²/n | board needs d > | nearest board code (w ≤ 8) | final search nodes C / numba |
|---|---|---|---|---|---|---|
| [[104,2,16]] | Z₂ × Z₂ × Z₁₃ | A = 1 + z + z² + yz⁴, B = 1 + z³ + yz⁹ + xz² | 4.9 | 15 | [[112,2,16]] | 2.0e+7 / 2.0e+7 |
| [[112,4,16]] | Z₈ × Z₇ | A = 1 + y + x + x³, B = 1 + x + x³y⁴ + x⁴y³ | 9.1 | 15 | [[120,4,16]] | 1.5e+7 / 1.6e+7 |
| [[112,14,12]] | Z₄ × Z₂ × Z₇ | A = 1 + z + yz² + xz⁴, B = 1 + z + xz⁶ + x³yz³ | 18.0 | 10 | [[120,18,12]] | 8.8e+4 / 8.9e+4 |
| [[112,18,10]] | Z₄ × Z₂ × Z₇ | A = 1 + yz + xz² + xyz⁴, B = 1 + yz³ + xyz⁵ + x³yz⁴ | 16.1 | 9 | [[120,18,12]] | 8.6e+3 / 6.5e+3 |
| [[112,42,4]] | Z₄ × Z₂ × Z₇ | A = 1 + z + y + x²z, B = 1 + y + xz + x³z | 6.0 | 2 | [[128,66,4]] | 5.8e+2 / 4.8e+1 |
| [[114,6,15]] | Z₃ × Z₁₉ | A = 1 + y + x + xy⁷, B = 1 + y³ + x²y² + x²y¹⁴ | 11.8 | 14 | [[120,6,15]] | 6.0e+6 / 5.9e+6 |
| [[116,2,17]] | Z₂ × Z₂₉ | A = 1 + y + y⁴ + y¹³, B = 1 + y + y²² + xy²⁰ | 5.0 | 16 | [[118,2,17]] | 7.9e+7 / 7.7e+7 |
| [[120,6,16]] | Z₂ × Z₂ × Z₃ × Z₅ | A = 1 + z + yu + xzu², B = 1 + zu + yu² + xyzu³ | 12.8 | 15 | [[128,6,16]] | 1.8e+7 / 1.8e+7 |
| [[120,8,15]] | Z₄ × Z₃ × Z₅ | A = 1 + y + xz + xyz², B = 1 + yz⁴ + xyz⁴ + x³z | 15.0 | 14 | [[132,8,16]] | 5.3e+6 / 5.3e+6 |
| [[120,22,10]] | Z₂ × Z₂ × Z₃ × Z₅ | A = 1 + yu + xz + xyz²u², B = 1 + yz + xu⁴ + xyz²u³ | 18.3 | 9 | [[128,22,10]] | 7.2e+3 / 5.4e+3 |
| [[124,2,18]] | Z₂ × Z₃₁ | A = 1 + y + y² + xy⁹, B = 1 + y⁸ + y²² + xy² | 5.2 | 17 | [[134,2,18]] | 2.4e+8 / 2.3e+8 |
| [[128,4,17]] | Z₆₄ | A = 1 + x + x² + x⁷, B = 1 + x⁹ + x¹⁹ + x⁴⁴ | 9.0 | 16 | [[132,4,17]] | 4.9e+7 / 4.9e+7 |
| [[128,8,16]] | Z₃₂ × Z₂ | A = 1 + y + x + x¹⁹y, B = 1 + x⁴y + x¹¹ + x¹⁷y | 16.0 | 14 | [[132,8,16]] | 1.3e+7 / 1.3e+7 |
| [[136,6,17]] | Z₄ × Z₁₇ | A = 1 + y + y³ + y¹¹, B = 1 + xy + x²y¹⁴ + x³y⁹ | 12.8 | 16 | [[144,6,17]] | 4.9e+7 / 4.8e+7 |
| [[138,2,19]] | Z₃ × Z₂₃ | A = 1 + y + y³ + xy³, B = 1 + y¹¹ + xy⁶ + x²y¹⁵ | 5.2 | 18 | [[148,2,19]] | 6.7e+8 / 7.2e+8 |
| [[144,2,20]] | Z₈ × Z₉ | A = 1 + y + x + x⁶y³, B = 1 + xy + x²y⁸ + x⁴y³ | 5.6 | 18 | [[160,4,20]] | 2.4e+9 / 2.5e+9 |
| [[144,6,18]] | Z₄ × Z₂ × Z₃ × Z₃ | A = 1 + u + x + xyz, B = 1 + xz + x²yz²u + x³yzu² | 13.5 | 17 | [[156,8,18]] | 1.7e+8 / 1.7e+8 |
| [[144,8,17]] | Z₄ × Z₂ × Z₉ | A = 1 + yz + x + x³z⁶, B = 1 + xz² + x²yz⁴ + x³yz⁸ | 16.1 | 16 | [[154,8,17]] | 3.5e+7 / 3.8e+7 |
| [[148,4,19]] | Z₂ × Z₃₇ | A = 1 + y + xy² + xy¹², B = 1 + y⁴ + xy¹⁰ + xy¹⁹ | 9.8 | 18 | [[160,4,20]] | 5.2e+8 / 5.5e+8 |
| [[150,10,17]] | Z₃ × Z₂₅ | A = 1 + y + y³ + xy¹³, B = 1 + y⁷ + xy²⁴ + x² | 19.3 | 16 | [[168,10,18]] | 3.1e+7 / 3.1e+7 |
| [[152,4,20]] | Z₄ × Z₁₉ | A = 1 + y + x + x³y¹⁷, B = 1 + y³ + xy¹⁵ + x³y⁵ | 10.5 | 18 | [[160,4,20]] | 1.8e+9 / 1.8e+9 |
| [[154,8,18]] | Z₇ × Z₁₁ | A = 1 + x + x²y + x⁴y⁶, B = 1 + xy³ + x²y⁷ + x⁴y⁴ | 16.8 | 17 | [[156,8,18]] | 1.2e+8 / 1.2e+8 |
| [[160,6,19]] | Z₁₆ × Z₅ | A = 1 + y + x + x⁵y², B = 1 + xy² + x⁷y² + x¹⁴y² | 13.5 | 18 | [[176,6,19]] | 3.7e+8 / 3.4e+8 |
| [[160,10,18]] | Z₄ × Z₄ × Z₅ | A = 1 + y + y²z + x²yz⁴, B = 1 + yz³ + x + x³yz | 20.3 | 16 | [[168,10,18]] | 1.0e+8 / 1.0e+8 |
| [[160,24,10]] | Z₈ × Z₂ × Z₅ | A = 1 + z + x + xyz, B = 1 + z² + x³ + x³yz² | 15.0 | 9 | [[168,28,10]] | 5.7e+3 / 3.8e+3 |
| [[168,8,20]] | Z₄ × Z₃ × Z₇ | A = 1 + z + xyz⁴ + x²yz², B = 1 + yz³ + x²z⁶ + x³z | 19.0 | 18 | [[186,10,20]] | 1.2e+9 / 1.2e+9 |
| [[168,12,18]] | Z₂ × Z₂ × Z₃ × Z₇ | A = 1 + yu + xu³ + xyzu⁶, B = 1 + yu² + xu⁶ + xyz²u⁵ | 23.1 | 16 | [[180,12,18]] | 7.9e+7 / 7.8e+7 |
| [[168,22,12]] | Z₂ × Z₂ × Z₃ × Z₇ | A = 1 + zu + yu + xz, B = 1 + zu³ + yzu⁶ + xyu | 18.9 | 10 | [[178,24,13]] | 2.9e+4 / 2.8e+4 |
| [[172,4,21]] | Z₂ × Z₄₃ | A = 1 + y + y³ + y⁹, B = 1 + y⁵ + xy¹⁶ + xy³⁰ | 10.3 | 20 | [[176,4,21]] | 4.1e+9 / 4.2e+9 |
| [[176,4,22]] | Z₄ × Z₂ × Z₁₁ | A = 1 + z + yz³ + xz⁴, B = 1 + yz⁴ + xyz⁵ + x²yz⁹ | 11.0 | 21 | [[192,4,22]] | 1.2e+10 / 1.2e+10 |
| [[180,6,21]] | Z₂ × Z₉ × Z₅ | A = 1 + y + y³z + xy⁷z⁴, B = 1 + y⁴ + xyz + xy⁶z³ | 14.7 | 20 | [[186,6,21]] | 3.5e+9 / 3.7e+9 |
| [[180,14,18]] | Z₂ × Z₃ × Z₃ × Z₅ | A = 1 + z + yu + xyu⁴, B = 1 + zu + y²u⁴ + xy²z²u⁴ | 25.2 | 17 | [[186,14,18]] | 5.8e+7 / 6.0e+7 |
| [[184,6,22]] | Z₄ × Z₂₃ | A = 1 + xy + x²y⁵ + x³y⁸, B = 1 + xy⁵ + x²y²¹ + x³y⁴ | 15.8 | 20 | [[208,6,22]] | 1.4e+10 / 1.4e+10 |
| [[200,4,23]] (provisional) | Z₄ × Z₂₅ | A = 1 + y + y³ + x²y⁹, B = 1 + xy² + x²y¹² + x³y²² | 10.6 | 22 | [[208,4,23]] | 2.4e+10 / 2.4e+10 |
| [[210,6,23]] (provisional) | Z₃ × Z₅ × Z₇ | A = 1 + z + xz⁴ + xyz³, B = 1 + y²z + x²y + x²y⁴z² | 15.1 | 22 | [[216,6,23]] | 2.7e+10 / 2.7e+10 |
| [[210,10,22]] (provisional) | Z₃ × Z₅ × Z₇ | A = 1 + y + y³z + xy³z⁴, B = 1 + y²z³ + xy³z³ + x²y²z⁵ | 23.0 | 21 | [[224,14,22]] | 7.2e+9 / 7.3e+9 |
| [[210,74,3]] (provisional) | Z₃ × Z₅ × Z₇ | A = 1 + y + x + xy, B = 1 + yz + x + xyz | 3.2 | 2 | [[216,76,3]] | 96 / brute force (k > 62) |

Codes certified exact but not bundled, because a later code of ours dominates them:
- [[126,6,16]] and [[126,8,15]], by [[120,6,16]] and [[120,8,15]];
- [[152,2,20]], [[152,4,19]] and [[152,6,18]] (sampled pass), by [[144,2,20]], [[148,4,19]] and [[144,6,18]];
- [[188,4,22]], by [[176,4,22]];
- [[210,8,22]], by [[210,10,22]].

The last two were queued before the code that dominates them was certified.

### 7.2 Coverage

| n | groups searched | codes (A, B pairs) | survivors | worker-hours | status |
|---|---|---|---|---|---|
| 102–120 | 16 / 16 | 12,802,435 | 1,618 | 0.8 | exhaustive |
| 122–140 | 22 / 22 | 25,284,099 | 13,754 | 2.3 | exhaustive |
| 142–150 | 11 / 11 | 25,491,817 | 11,322 | 2.9 | exhaustive |
| 152–160 | 10 / 10 | 40,298,333 | 39,144 | 6.9 | exhaustive |
| 162–170 | 10 / 10 | 41,642,031 | 6,809 | 10.8 | exhaustive |
| 172–180 | 8 / 8 | 65,437,568 | 197,163 | 25.4 | exhaustive |
| 182–190 | 6 / 6 | 54,101,145 | 189,969 | 34.5 | exhaustive |
| 192–210 | 2 / 23 | 49,243,574 | 830,922 | 62.4 | Z₄ × Z₂₅ and Z₃ × Z₅ × Z₇ only, both complete; stopped there at the user's request |

Worker-hours add up each census worker's wall-clock time. They include time the census ceded to certification jobs
running at higher priority: a Z₃ × Z₅ × Z₇ part took 2.2–2.5 h on a free core but 9.3 h while sharing.

Earlier, a sampled pass took 24 groups at n = 122–240 for 15 minutes each (`census_w8_sample.jsonl`). The exhaustive
passes have superseded it.

### 7.3 Pipeline

1. **Census** (`census8.py`):
   - A runs over affine classes of 4-sets and B over translation classes, with the swap reduction.
   - Every 4 + 4 code has k ≥ 2, since both supports vanish on the trivial character, so there is no k-filter.
   - Each code gets a 300-round random information-set search that stops at the board threshold T(n, k).
   - From n = 182 on, each group is split into 8 parts saved separately (`--nparts`), so a container restart loses
     only the parts in progress.
2. **Cells** (`pareto_cells.py`):
   - connected survivors only, with the best bound per (n, k);
   - cells are dropped if dominated by another cell's bound or by one of our exact codes;
   - each cell's threshold is raised to our own best exact code with n′ ≤ n and k′ ≥ k.
3. **Refinement** (`refine_cells.py`, from n = 172 on):
   - Every survivor of a k ≥ 4 cell is re-searched with 20,000 rounds, stopping at the first logical of weight ≤ T.
   - Validation:
     - it drops every code of the cells that later failed certification ([[180,10]], [[180,12]], [[180,16]],
       [[176,6]]), and the three [[184,6]] codes shown to have d = 20;
     - 200,000 rounds changed none of the bounds it kept.
   - Every record found at n ≥ 172 came from a refined candidate:
     - [[172,4,21]], [[176,4,22]], [[180,6,21]], [[184,6,22]], [[200,4,23]], [[210,6,23]], [[210,10,22]] and
       [[210,74,3]];
     - in the [[172,4]], [[180,6]] and [[184,6]] cells, every code the census ranked first had failed.
   - Final sweep: with every threshold raised to our bundled codes, all 3,698 connected k ≥ 4 survivors still above
     threshold (n = 168–210) were refined again. None survives, so no k ≥ 4 candidate is left open at the n searched.
4. **Certification** (`cert_open.py`):
   - C branch and bound (`qcode.c`) and the independent numba search (`dfs_numba.py`), both with the fractional-cover
     bound.
   - Normal mode searches at W = ub − 1 and steps down if it finds a lighter logical.
   - Lower-bound mode (`"lb"`) searches at W = T only. That proves a record (T + 1 ≤ d ≤ checked witness weight) with
     one search when the bound is 2 or more above T. A record with d_lb < d_ub is then pinned by a run at W = d_ub − 1;
     [[184,6,22]] was pinned this way.
   - Every split part of both engines is checkpointed in `logs/ldpc/cert_parts.jsonl` and reused after a restart.
5. **Bundle:** `add_to_bundle_general.py` re-derives k and a weight-d witness. `verify.py` rebuilds H_X and H_Z
   from the group data and checks H_X H_Zᵀ = 0, k and the witness.

### 7.4 What did not work

- **Census bounds are optimistic at large n.**
  - Of 87 weight-8 codes put through certification, 44 are records: the 37 bundled and the 7 dominated ones above.
  - Every one of the other 43 had a lighter logical than its census bound: by 1 for 21 codes, by 2 for 19, by 3 for 2
    and by 4 for 1.
  - The refinement step (§7.3) removed most of this waste from n = 172 on.
- **k = 2 cells were not certified from n = 158 on.** All 14 k = 2 codes tried at n = 158–164 had d ≤ 20, against
  census bounds of 21–22. Searches at W ≥ 21 cost hours per code.
- **Container restarts** came every 1–4 hours. Each lost the jobs in progress until the census was split into saved
  parts and the certification searches checkpointed.
- **CPU priority.** Each background job ran in its own scheduler autogroup, so `nice` on the census did not apply
  against certification. Setting the census autogroups' nice value (`/proc/PID/autogroup`) fixed this. Before the fix,
  certification got about a third of the CPU.

### 7.5 Open

- The other 21 abelian groups at n = 192–210, and every n > 210.
- The k = 2 cells from n = 158 on: about 900,000 survivors still above threshold (before the connectivity filter), 84%
  of them at n = 200–210 with bounds up to 27 against T = 24. All 14 k = 2 codes tried at n = 158–164 failed, so most
  are expected to fail too; each search at W ≥ 21 costs hours.
- Circuit-level distance and logical error rate for these codes (task #9) are not done.
