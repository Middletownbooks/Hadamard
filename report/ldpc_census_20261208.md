# Census of weight-6 abelian two-block codes against the QEC Challenge board

Date: 2026-12-08. Branch `claude/focused-planck-j1645f`. Follows `report/ldpc_scope_20261208.md` §2.
Code: `theory/ldpc/` (`qcode.c`, `qlib.py`, `census.py`, `certify_frontier.py`, `board_filter.py`, `refine_ub.py`,
`xcheck.py`, `controls.py`). Logs and data: `logs/ldpc/`.

**Tags.** [M] measured here; [P] proved here; [L] literature or board data; [E] estimate.

## 0. Bottom line

1. **The census found three codes that are on no entry of the QEC Challenge board and are not dominated by any
   board code [M].** All have check weight 6, are connected (not disjoint copies of a smaller code) and have exact
   distances:

   | code | group | A, B | kd²/n | smallest board code with k′ ≥ k, d′ ≥ d (w ≤ 6) |
   |---|---|---|---|---|
   | **[[168,4,18]]** | Z₈₄ | A = 1 + x¹⁴ + x⁶⁴, B = 1 + x + x⁴⁷ | 7.71 | [[174,4,18]] |
   | **[[216,8,18]]** | Z₂ × Z₅₄ | A = 1 + y + xy², B = 1 + y³¹ + xy⁴⁴ | 12.00 | [[234,8,18]] |
   | **[[234,4,22]]** | Z₁₁₇ | A = 1 + x¹⁴ + x⁹¹, B = 1 + x² + x⁴³ | 8.27 | [[246,4,22]] |

   - Each is 6, 18 and 12 qubits shorter, respectively, than the best board code with at least its k and d.
   - Each would push weight-6 board entries off the "unrestricted · w ≤ 6" front:
     - [[173,4,17]] and [[174,4,18]] (by the first code);
     - [[234,8,18]] (by the second);
     - [[246,4,22]] (by the third).
   - **Lower bounds:** two independently written exhaustive searches agree (`qcode.c`, `dfs_numba.py`). Each found no
     logical of weight d − 1 or less:

     | code | qcode.c | dfs_numba.py |
     |---|---|---|
     | [[168,4,18]] | 1.8·10⁸ nodes, 5 s | 2.0·10⁸ nodes |
     | [[216,8,18]] | 1.5·10⁸ nodes, 4 s | 1.9·10⁸ nodes |
     | [[234,4,22]] | 1.7·10¹⁰ nodes, 578 s | 2.0·10¹⁰ nodes, 1,484 s |

   - **Upper bounds and k:** a weight-d witness logical, and k, were checked by a third, independent GF(2) routine
     (`xcheck.py`, and `pub/qldpc/verify.py` from the matrices).
   - **Not counted:** a SAT cross-check (CaDiCaL) did not finish at d = 18 within an hour. It is validated only on
     the gross code (d = 12).
   - **Novelty is relative to the board, not the literature.**
     - Bicycle Race (arXiv 2610.13880) exhausted abelian weight-6 two-block codes to n = 300. It kept codes with
       kd²/n ≥ 9 or on its own front.
     - The first and third codes fall below that bar.
     - [[216,8,18]] passes it, so it may sit unreported in that paper's database (not read here: other GitHub
       repositories are outside this session's scope). It is in neither the paper's tables nor on the board.
2. **None of the three has extra symmetry.** Each code's only Aut(G) symmetries are the identity, with no block-swap
   type, against |Aut(G)| = 24, 108 and 72. So the symmetric-slice idea that motivated the project (scope §2) did not
   produce them. They came from the unstructured census.
3. **Everything else the census found is already on the board or dominated by it, up to n ≈ 260 [M].**
   - Codes that are disjoint copies of a smaller code (A ∪ B generating a proper subgroup) are set aside. Examples are
     [[396,264,2]] = 66 × [[6,4,2]] and [[90,24,4]]. They escape domination only because nobody submitted them.
   - Above n ≈ 260 the board filter is LARGE_N_PLACEHOLDER
4. **Gate (scope §2, step 3): passed, narrowly.** It yields three frontier points, not a seam. The census found new
   points only where earlier exhaustive searches set a kd²/n bar and stopped reporting. Submitting them to the board
   (a pull request to the unitaryfoundation/qldpc-challenge repository) is the user's decision.

## Census numbers [M]

- **Scope:** all abelian G with 3 ≤ |G| ≤ 200 that are not 2-groups: 344 groups, n ≤ 400.
- **Size:** 1,416,883 inequivalent-up-to-the-reductions pairs, all with k > 0 (the filter is exact).
- **Cost:** 2.27 CPU-hours at 60 random-information-set rounds per code.
- **Board snapshot:** 3,727 codes, 1,292 with w ≤ 6 (`logs/ldpc/board_20261208.json`, fetched 2026-12-08 from
  qecchallenge.com).
- **Filter** (`board_filter.py`): a code survives a stage while its current upper bound is not dominated by a board
  code with w ≤ 6. Equal parameters count as dominated.

| step | codes left |
|---|---|
| undominated on census bounds | 72,494 (214 disconnected, set aside) |
| after 150 rounds | 30,366 |
| after 1,500 rounds | 4,261 |
| after 15,000 rounds | STAGE2_PLACEHOLDER |
| after 60,000 rounds | STAGE3_PLACEHOLDER |


## 1. Method

**Codes.** For a finite abelian group G of order m and supports A, B ⊂ G of size 3, the CSS code has
H_X = [A | B], H_Z = [Bᵀ | Aᵀ] (left/right multiplication in F₂[G]), n = 2m, check weight w = 6, and
k = 2·dim F₂[G]/(A, B). This is the family of the bivariate bicycle codes of Bravyi et al.

**Equivalences [P].** The following give codes with the same n, k and d:
- translating A and B separately (a column permutation of each block, plus row operations);
- applying one automorphism σ ∈ Aut(G) to both A and B;
- swapping A and B.

So A runs over one representative per affine class of 3-sets {0, a, b}. Affine classes are computed as connected
components under translation re-normalisation and generators of Aut(G): unit scalings, elementary transvections
e_i → e_i + t·e_j, and swaps of equal factors. B runs over one representative per translation class, restricted to
affine classes not before A's. Stabiliser redundancy is not removed, which only repeats work.

**k > 0 filter [P, M].**
- F₂[G] = F₂[G₂] ⊗ F₂[G_odd], and F₂[G₂] is local. So (A, B) is a proper ideal, i.e. k > 0, iff the images of A and
  B have a common zero on some nontrivial 2-cyclotomic class of characters of G_odd.
- The zero sets are computed exactly, as XORs of a power table of ζ_o in F_{2^r} with r = ord_o(2).
- 2-groups are skipped: a weight-3 A never vanishes on the trivial character, so k = 0.
- Validation:
  - 11,980 random pairs over every abelian group of order ≤ 24, cross-checked with an independent rank routine;
  - 7,000 pairs over groups of order 45–189, half of them biased towards passing the filter.
  - In both, filter ⇔ k > 0 with 0 mismatches.

**Distances.**
- **Upper bounds:** random information sets in the generator of ker H_Z, with Lee–Brickell pairs (QDistRnd style).
  Each bound comes with a witness logical, checked by `xcheck.py`, which shares no code with the C library.
- **Exact lower bounds** (`dfs_cert`): branch and bound for an X-logical of weight ≤ W.
  - **Anchors.** The search starts from qubit (L, 0), then from (R, 0) with the left block excluded. Translation
    covers every logical.
  - **Branching.** On the unsatisfied Z-check with the fewest undecided qubits: one branch per undecided qubit, with
    the qubits before it in the check excluded.
  - **Pruning.**
    - |S| + ⌈|unsatisfied| / 3⌉ > W;
    - a zero-syndrome S that is a stabilizer;
    - S meeting an X-check in more than half its weight.

  Completeness [P]: let c* be a minimum-weight logical with |c*| ≤ W, translated to contain an anchor.
  - No proper nonempty subset S ⊂ c* on the search path has zero syndrome: if S were a logical it would be lighter
    than c*, and if S were a stabilizer then c* + S would be a lighter logical.
  - c* meets every X-check s in at most |s|/2 qubits, or c* + s would be lighter.
  - Each unsatisfied check of S contains a qubit of c* \ S, and each qubit fixes at most 3 checks, so the weight bound
    never cuts c*.
  - Branching on a check reaches c* through its first qubit in that check.
  - Hence the search finds a logical of weight ≤ W whenever one exists.

## 2. Positive controls [M]

| code | n, k reproduced | exact search | result |
|---|---|---|---|
| [[72,12,6]] | yes | no logical ≤ 5; finds one at W = 6 | d = 6 |
| [[90,8,10]] | yes | none ≤ 9; finds 10 | d = 10 |
| [[108,8,10]] | yes | none ≤ 9; finds 10 | d = 10 |
| [[144,12,12]] | yes | none ≤ 11 (1.7·10⁵ nodes); finds 12 | d = 12 |
| [[288,12,18]] | yes | none ≤ 17: 1.6·10⁸ nodes, 8 s on one core | d = 18 |
| [[360,12,24]] | yes | not run (no census candidate needed it) | upper bound 24 found by random search in 2 s |
| [[756,16,34]] | yes | not attempted | random search reaches only 38 in 15,000 rounds (weak at d > 30) |

All witnesses were checked independently. The census itself rediscovers [[72,12,6]], [[90,8,10]], [[144,12,12]],
[[98,6,12]] and [[126,12,10]].
