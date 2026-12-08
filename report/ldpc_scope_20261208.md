# qLDPC distance certification: scope against the current code

Date: 2026-12-08. Branch `claude/focused-planck-j1645f`. Calibration: `theory/ldpc_bb_calib.py`, log
`logs/ldpc/bb_calib_20261208.log`.

**Tags.** [M] measured here; [L] literature, from search-engine summaries only (arXiv and GitHub pages outside this
repository cannot be opened from this session, so figures should be checked against the papers); [E] estimate.

---

## 0. Bottom line

1. **The proposed project has already been done elsewhere [L].** The idea was to certify exact minimum distances of
   qLDPC codes with the repo's symmetry-reduced exact search, on the view that certification was less crowded than
   construction. That view was out of date. Between late October and 4 December 2026 at least four groups published
   working certifiers, and the flagship open case, the Bravyi et al. [[756,16,≤34]] code, is settled at d = 34.
   - **QEDist** (J. Y. Lee, arXiv 2611.21709, open source):
     - tree search using sparse checks, stabilizer equivalence and verified symmetries;
     - certifies [[360,12,24]] and [[756,16,34]]; the weight-33 exclusion for 756 took about 35 min wall time on
       256 partitions;
     - distances up to 20 in seconds on one laptop core, and codes of several thousand qubits;
     - 58 of 65 published distance upper bounds for abelian lifted-product codes shown exact.
   - **Cheng, Guo and Pan** (arXiv 2611.08247): rank-based dynamic programming.
     - Codes up to 31,200 qubits and memory circuits with 800,000 fault mechanisms.
     - The 756 weight-33 check took about 96 h on 134 threads.
     - They found overestimated distances in 10 of 26 recent papers.
   - **Hu and Zhang** (arXiv 2612.06857, 4 December): an LLM agent writes a pruning strategy for each code.
     - 26 of 30 codes settled, 25 of them previously unresolved.
     - 8 published upper bounds improved.
   - **Also:**
     - DistQLDPC (Chen, Lai et al.) had 32 ≤ d ≤ 34 for the 756 code by 31 October;
     - Rowshan and Devitt (arXiv 2609.39395) prove the six standard BB distances up to n = 288 from a decomposition
       d_Z = min(d_A, d_C);
     - An and Yang (arXiv 2610.03214) give Lean-checkable certificates, including [[144,12,12]];
     - a SAT/MaxSAT benchmark study (arXiv 2606.12445).
2. **Recommendation: do not build a certifier.** It would duplicate free tools that are already faster than anything
   the repo could build quickly. If we work in this area at all, QEDist is the verifier.
3. **The one adjacent opening is construction (§2), and it is crowded.** The Unitary Foundation QEC Challenge ranks
   codes on n, k, d and check weight. The repo's distinctive strength, exhaustive search of symmetric slices, earns
   nothing under that ranking. Expected value: modest.

## 1. What the repo has, and what transfers

| need | repo component | transfer |
|---|---|---|
| group-algebra indexing, translations | `theory/abgroup.py`, `AbGroup` | **works as is [M]**: §3 rebuilds seven BB codes |
| GF(2) rank | `abgroup._rank_mod_p(M, 2)` | **works [M]**: 0.2 s at n = 756 (pure Python loop; adequate for n ≤ 1000) |
| automorphism groups, symmetry subgroups, orbits | `AutGroup`, `slice_structure`, `components` | **partial.** `AutGroup` is the direct product of per-component groups, so it is wrong for 2-parts such as Z₄ × Z₂ (the gross code's Z₁₂ × Z₆) and Z₄ × Z₄ (Z₁₂ × Z₁₂). These are exactly the groups of the good BB codes. Needs Aut of a general abelian p-group. `components` (orbits as connected components) is fine. |
| subgroup enumeration (Goursat), non-abelian groups | theory arm, `report/theory_arm_2000_3000.md` §4–5 | reusable for enumerating groups and symmetry subgroups |
| frequency classes, cyclotomy | `slice_structure` (frq), `scripts/b1_cyclotomy.py`, `scripts/cyclo_*` | **limited.** Over F₂ the Fourier splitting (orbits of ×2 on characters) exists only for odd \|G\|, and the coded classes (real characters with −1) are the wrong ones for GF(2). Most good BB codes have even l and m. |
| k-tree joins, staged lifts, Bloom matching | `scripts/kt_join*.py`, `kaggle/` | **does not transfer**: code search is not a sum-to-target problem |
| Gaussian count and cost estimators | `scripts/nbits.py`, `theory/cost*.py` | does not transfer: k is algebraic and d is a minimum |
| CP-SAT and pysat encodings | `*_cpsat.py`, `scripts/wil_sat.py`, `scripts/tmat_sat.py` | not needed; the published tools are better |
| exhaustive-census discipline, positive controls, two independent methods, restart-safe queues | `posctrl/`, `williamson/PREREGISTRATION.md`, `scripts/fable_*.sh` | **transfers fully**; probably the repo's most useful asset here |
| distance | none | QEDist, plus a second independent certifier (Cheng–Guo–Pan or DistQLDPC) for anything claimed as a record |

## 2. The adjacent project, if wanted: symmetric group-algebra codes

**Target: the Unitary Foundation QEC Challenge [L].**
- Launched 30 September 2026; more than 1,500 verified codes from over 40 contributors.
- Submissions are parity checks plus a claimed distance, by pull request. CI runs a "refutation gate" that rejects
  the claim if it finds a lower-weight logical.
- The board is a grid of cells, locality class × check weight. Within a cell a code is a record if no other code beats
  it on all of n, k, d, w.
- A hackathon round counts records at a closing snapshot, for n ≤ 1000, w ≤ 8, d ≤ 40. I did not find its end date.

**Where the repo could add something.** Codes whose polynomials A and B are invariant under a symmetry subgroup
S ≤ Aut(G), with weight 3–4 each (w = 6–8). G is abelian at first, small non-abelian groups later. This is the
Hadamard slice idea aimed at a different target. For codes, extra automorphisms are wanted for their own sake, because
they give fold-transversal and automorphism-based logical gates. An exhaustive census of such slices with certified
distances gives either frontier records or a clean negative result ("no S-invariant code with |G| ≤ N beats …").

**Why the value is modest.**
- **Scoring:** the board ranks on n, k, d and w only, so symmetry earns nothing. Records come only if symmetric
  slices hold codes the unstructured searches missed.
- **Competition [L]:**
  - IBM's LLM-guided evolutionary search (465 codes);
  - MERL's Q-learning search;
  - divisor-driven, coset-based and weight-8 BB searches;
  - the "Bicycle Race" Pareto study of small two-block codes;
  - the hackathon participants.
- **Practical use:** whether a code gets used depends on layout and decoder performance, which the board does not yet
  measure.

**Plan and gates [E].**
1. **One session.**
   - Aut(G) for general abelian p-groups (fixes the gap in §1).
   - A GF(2) code builder on `AbGroup`.
   - Install QEDist.
   - Positive controls: the seven codes of §3 to their published distances.
   - Read the challenge spec and download the current frontier of each cell.
2. **One to two sessions.**
   - Census of S-invariant codes with w = 6, over every abelian G with |G| ≤ 200 and every S with at most about 30
     orbits.
   - Keep codes with k > 0, using rank.
   - Run QEDist on the survivors and compare with the frontier.
3. **Gate.**
   - If step 2 finds no frontier code and nothing new on symmetric codes, stop.
   - Otherwise extend to w = 7–8, |G| ≤ 500 and non-abelian G, with a second certifier for every record.

Steps 1–2 fit this 4-core container. QEDist's reported timings are seconds to minutes per code at d ≤ 20.

## 3. Calibration [M]

`theory/ldpc_bb_calib.py` builds H_X = [A | B] and H_Z = [Bᵀ | Aᵀ] over Z_l × Z_m with `AbGroup` indexing, checks
H_X H_Zᵀ = 0, and computes k = n − rank H_X − rank H_Z with `_rank_mod_p(·, 2)`. Polynomials are those of Bravyi et al.

| code | l × m | A | B | n | k |
|---|---|---|---|---|---|
| [[72,12,6]] | 6 × 6 | x³ + y + y² | y³ + x + x² | 72 | 12 |
| [[90,8,10]] | 15 × 3 | x⁹ + y + y² | 1 + x² + x⁷ | 90 | 8 |
| [[108,8,10]] | 9 × 6 | x³ + y + y² | y³ + x + x² | 108 | 8 |
| [[144,12,12]] | 12 × 6 | x³ + y + y² | y³ + x + x² | 144 | 12 |
| [[288,12,18]] | 12 × 12 | x³ + y² + y⁷ | y³ + x + x² | 288 | 12 |
| [[360,12,24]] | 30 × 6 | x⁹ + y + y² | y³ + x²⁵ + x²⁶ | 360 | 12 |
| [[756,16,34]] | 21 × 18 | x³ + y¹⁰ + y¹⁷ | y⁵ + x³ + x¹⁹ | 756 | 16 |

All seven n and k match. Distances were not computed here; that is what QEDist is for.
