# Where we could be more competitive on the QEC Challenge board

Date: 2026-12-08. Board snapshot `logs/ldpc/board_20261208.json`, plus the page text of qecchallenge.com, fetched today.
Context: `report/ldpc_census_20261208.md`.

**Tags.** [M] measured from the snapshot or our census; [E] estimate.

## 1. What the board ranks

The board keeps four kinds of score:

- **Record star:** Pareto-best on (n, k, d) within a cell. A cell is a locality class × "w ≤ 4 / 6 / 8 / any". Upper-bound
  (d ≤) codes count. This is what our six or seven new codes earn.
- **kd²/n:** a ranking within each cell.
- **g = 4kd²/(nρ²r⁴):** a ranking for codes with a verified layout only.
- **Two further records, independent of the star:**
  - a *circuit record*: Pareto-best on (n, k, d_circ, w), among codes that ship verified syndrome-extraction circuits;
  - an *LER record*: Pareto-best on (n, k, logical error rate), measured by CI with BP-OSD at p = 0.01–0.001.

## 2. Options, cheapest win first

| option | evidence [M] | our fit | effort [E] | verdict |
|---|---|---|---|---|
| **Circuit and LER records** | Only 142 codes have committed circuits. Every circuit or LER entry has n ≤ 125 and d_circ ≤ 4; nothing at d ≥ 5, not even the gross code. | Strong. Seven certified codes with d = 18–26; the published BB depth-8 schedule covers any 3+3 abelian code; our exact search applies unchanged to the circuit's detector error model (minimum-weight undetected error that flips an observable). | 1–2 sessions: circuit builder, stim checks, d_circ bounds, LER at p = 0.005 / 0.002 with BP-OSD on 4 cores. | **Best ratio.** Open questions: whether the hackathon score counts these records, and whether CI can re-measure LER for n ≈ 150–340 circuits. |
| **Record stars at w ≤ 8** (weight 7, 3+4) | Below n ≈ 240, w ≤ 8 thresholds are only 2–4 above w ≤ 6, and certifiable (d ≤ 22). Above n ≈ 240 the front rests on unverified claims (claimed d up to 30–37 where exact codes stop at 24). Bicycle Race exhausted w7/w8 only to n ≤ 100. | Good below n ≈ 240: the census engine extends directly (the k > 0 filter is unchanged for 3+4). | Census for n ≤ 240 about 10–20 CPU-hours; certification minutes per code. | **Second.** Pilot n ≤ 240 first. |
| **kd²/n, w ≤ 6** | Top six entries are 41.3–41.8, within 1% of each other, all from the last 10 days (GPT-6.2, Claude Opus 5.5, Gemini 4). 105 new front points in two weeks. | Poor. Abelian 3+3 codes cap at 13.5 certified (≤ 18 even on loose bounds) for n ≤ 400, against 22.2 on the board. Competing needs a new high-rate family (non-abelian or lifted product). | High, plus a crowded race. | No. |
| **kd²/n, w ≤ 8** | Top 240.7 at n ≈ 1000, unverified; 182 new front points in two weeks. | Poor (same reason). | High. | No. |
| **g** | Leaders 1.84: weight-4, d = 4 planar codes (GPT-6.2, and a GPT/Claude submission on 2 December). Surface code = 1. | None. Our codes have long-range checks (r in the tens, so g ≈ 10⁻³–10⁻⁴), and we have no layout tooling. | New layout-aware search. | No. |
| **More w ≤ 6 record stars at n > 400, low k** | Thresholds d ≥ 28–30. | Weak. Exact certification at d ≥ 28 takes many hours to days on 4 cores, so codes would ship as upper bounds only. | High per record. | No. |

## 3. Recommendation

1. **Circuit and LER pilot.** Build the BB depth-8 syndrome circuit for 3+3 abelian codes. Validate it on the gross code;
   the IBM circuit's d_circ is 10 and QEDist reports 10 too. Then run our seven certified codes. Steps:
   - d_circ: upper bounds from stim, exact from our search on the detector error model;
   - LER: sinter with BP-OSD at p = 0.005 and 0.002;
   - read the board's circuit submission rules first.
2. **Weight-7 pilot** (n ≤ 240) for record stars in the w ≤ 8 cell, with the existing census, filter and certification
   pipeline.
3. Leave kd²/n and g alone unless we add a high-rate family or layout tooling.
