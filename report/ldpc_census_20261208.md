# Census of weight-6 abelian two-block codes against the QEC Challenge board

Date: 2026-12-08. Branch `claude/focused-planck-j1645f`. Follows `report/ldpc_scope_20261208.md` §2.
Code: `theory/ldpc/` (`qcode.c`, `qlib.py`, `census.py`, `certify_frontier.py`, `board_filter.py`, `refine_ub.py`,
`xcheck.py`, `controls.py`). Logs and data: `logs/ldpc/`.

**Tags.** [M] measured here; [P] proved here; [L] literature or board data; [E] estimate.

RESULTS_PLACEHOLDER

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
| [[360,12,24]] | yes | CONTROL360_PLACEHOLDER | upper bound 24 found by random search in 2 s |
| [[756,16,34]] | yes | not attempted | random search reaches only 38 in 15,000 rounds (weak at d > 30) |

All witnesses were checked independently. The census itself rediscovers [[72,12,6]], [[90,8,10]], [[144,12,12]],
[[98,6,12]] and [[126,12,10]].
