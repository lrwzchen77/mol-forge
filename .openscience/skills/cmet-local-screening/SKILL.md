---
name: cmet-local-screening
description: >
  Evaluate a completed local DiffDock screening run for the CMet 69-compound
  subset (5 active + 64 property-matched decoys) on a MetaX C550 GPU, produce a
  frozen confidence Top-10, ROC-AUC / BEDROC(a=20) / EF metrics, comparison
  against the official MIM reference run, figures, and a Chinese analysis
  report. Use when asked to finish, evaluate, or document the C550 local
  CMet DiffDock screening in this workspace.
license: Apache-2.0 OR CC-BY-4.0
allowed-tools: Bash, Read, Write
---

# CMet local DiffDock screening evaluation

## Context

- Workspace: `ai4s-2027-molecular-screening` (a practice repo for topic 02 of
  the AI4S winter camp 2027).
- This run is a **local DiffDock v1.1 run on MetaX C550** (not a MIM HTTP
  service and not MM/GBSA). Do **not** try to call MIM endpoints.
- Protocol matches the official reference as closely as the local setup allows:
  receptor `data/cmet/receptor.pdb` (4R1Y chain A, ATOM records only),
  library `data/cmet/library.sdf` (69 molecules), DiffDock
  `samples_per_complex=10`, `inference_steps=20`, ESM2 embeddings cached for
  the receptor; confidence comes from the DiffDock confidence model.
- Raw run outputs were synced from the GPU host into
  `results/cmet_local_diffdock/`:
  - `dock_confidence.csv` — one row per molecule:
    `compound_id,best_confidence,n_poses,status,pose_file` (69 rows expected)
  - `run_logs/` — DiffDock run logs (`part1.log`, `part2.log`, `smoke.log`)
  - `poses/<compound_id>/` — rank1 (and optionally all 10) pose SDFs
- Labels / metadata: `data/cmet/manifest.csv`
  (`molecule_id,role,matched_active,ic50_nm,...`, role in {active, decoy}).
- Official reference results (MIM run, 6-decimal confidence):
  `D:/metax/ai4s-winter-camp-2027/topics/02-molecular-screening/examples/remote_results/`
  - `diffdock_active_ranks.csv` (columns: `compound_id,full_rank,best_confidence,ic50_nm`)
  - `screening_metrics.csv`, `top10_initial_vs_final.csv`, `analysis_summary.md`

## Required steps

1. **Integrity checks**
   - Read `dock_confidence.csv`; assert 69 rows, 69 `status=ok`, 69 unique
     compound ids matching `manifest.csv`, every `compound_id` has a pose file,
     `n_poses` 1..10. Record any deviation honestly.
   - Do not modify raw inputs (`data/`, `results/cmet_local_diffdock/poses/`,
     `dock_confidence.csv`). Write new derived files only.
   - Note that local confidence values are stored with 2 decimal places
     (DiffDock file naming), whereas the official MIM run has 6 decimals.

2. **Frozen Top-N triage**
   - Rank all 69 compounds by `best_confidence` descending; break ties by
     `compound_id` ascending. **Do not use labels to rank.**
   - Freeze Top 10 → `results/cmet_local_diffdock/triage_top10.csv` with
     columns `triage_rank,compound_id,role,ic50_nm,best_confidence,n_poses`.
   - Write full ranking → `results/cmet_local_diffdock/triage_all.csv`
     with `triage_rank,compound_id,role,ic50_nm,best_confidence,n_poses,status`.
   - Report: active count in Top 5 and Top 10, and the rank of each of the 5
     actives.

3. **Metrics** (write `results/cmet_local_diffdock/metrics.json`)
   - Positive = `role == active` (5 of 69).
   - `roc_auc`: exact Mann-Whitney U with tie handling (average ranks).
   - `bedroc20`: Truchon & Bayly BEDROC with alpha = 20 (same definition as
     RDKit `CalcBEDROC` / official reference):
     `RIE = (1/n) * sum_{positive i} exp(-alpha * rank_i / N)` with ranks 1..N
     by descending score; `RIE_max` / `RIE_min` from the best / worst possible
     placements; `BEDROC = (RIE - RIE_min) / (RIE_max - RIE_min)`.
   - `ef_0.01`, `ef_0.05`, `ef_0.10`: enrichment factor at 1/5/10% with
     `k = max(1, floor(frac * N))`; `EF = (hits@k / k) / (n_pos / N)`.
   - Compute on the full 69 set; also report the Top-10 subset metrics
     (expected: BEDROC/EF on a 10-compound subset are unstable; state that).
   - Sanity check: if the numbers look impossible (AUC < 0.5 or > 1), fix the
     code — do not hand-adjust numbers.

4. **Comparison with the official reference**
   - Compare the 5 active compounds' local ranks vs `full_rank` in
     `diffdock_active_ranks.csv`; compute Spearman rank correlation of the
     5 active ranks between local and official (n=5, describe qualitatively).
   - Compare Top-5/Top-10 active hit counts and AUC/BEDROC/EF vs the official
     `screening_metrics.csv` (DiffDock confidence, full library: n=69,
     AUC=0.9781, BEDROC=0.7144, EF@5%=9.20).
   - Discuss why absolute confidence values and exact ranks can differ:
     MIM service vs local DiffDock code path, 2-decimal vs 6-decimal storage,
     no fixed random seed in local sampling, single receptor ESM cache, etc.
     Do not claim the local run "reproduces" the official run; call it a
     consistency check on the same subset.

5. **Figures** (write to `results/cmet_local_diffdock/figures/`)
   - `confidence_by_role.svg` (or .png): sorted confidence of all 69
     compounds, actives highlighted, Top-10 threshold marked.
   - `active_rank_comparison.svg` (or .png): local full-library rank vs
     official rank for the 5 actives.
   - Use matplotlib if available in the Python environment; otherwise emit
     clean hand-built SVG with pure Python (no external dependencies needed).
     Figures must have legends, axis labels, and no overlapping text.

6. **Report** — write `docs/cmet_local_diffdock_analysis.md` (Chinese, Markdown)
   Sections:
   1. 结果来源与口径 (host = MetaX C550, local DiffDock v1.1, not MIM; date;
      run protocol; input files and counts; 3-initial smoke run note)
   2. 完整性与冻结规则 (69/69 ok; ranking rule; no label leakage)
   3. 初排结果 (Top 10 table, active ranks, confidence distribution)
   4. 定量指标 (AUC, BEDROC, EF table; compare with official numbers)
   5. 与官方参考对照 (rank table for 5 actives; Spearman; differences and
      caveats)
   6. 结论与限制 (fixed small subset; no MM/GBSA refinement; confidence is a
      pose-quality score, not affinity; not a prospective result)
   7. 产出文件清单
   Include exact numbers from your computed `metrics.json` and tables. If a
   value is uncertain, mark it as uncertain instead of guessing.

7. **Update experiment log**
   - Append a concise section to `docs/实验记录.md` (do not delete existing
     content) titled `## C550 本地 DiffDock 初排（CMet 69 分子，2026-12-23）`
     summarizing commands/protocol, top-5/top-10 hits, AUC/BEDROC, and file
     paths.

## Guardrails

- Never fabricate numbers, file contents, or command outputs. Compute from
  files; if a command fails, report the error and retry or degrade cleanly.
- Do not run DiffDock or MD; this is evaluation/reporting only.
- Keep all outputs inside the workspace (`results/cmet_local_diffdock/`,
  `docs/`). Do not touch `../ai4s-winter-camp-2027`.
- Report back with: integrity summary, top-5/top-10 actives, AUC/BEDROC/EF,
  Spearman vs official, and the list of files written.
