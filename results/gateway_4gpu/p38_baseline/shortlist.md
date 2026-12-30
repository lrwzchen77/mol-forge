# P38 基础测试 - Top 20 shortlist（4-GPU MIM 网关，从头运行）

靶点：P38 MAP kinase alpha（PDB 1OUK chain A）。库：144 化合物（24 active + 120 decoy）；对接/挑选/MD 阶段均未读取标签。

初筛：全库 DiffDock（num_poses=10），按 `best_confidence` 冻结 Top20（`top20.csv`）。

精修：`prepare_complex.py`（am1bcc，UNL）→ OpenMM MIM 异步 NPT MD （2 ns × 3 个独立重复；DCD 每 50 ps 一帧共 40 帧；丢弃前 0.2 ns）→ MM/GBSA（GBn2，solute_dielectric 1.0）→ `pool_replicates.py`。


## 精修排名（pooled MM/GBSA dG，越负越强）

| rank | compound_id | DiffDock conf | pooled dG (kcal/mol) | replicate SEM | spread | n_rep | trusted | replicate means (kcal/mol) |
|---:|---|---:|---:|---:|---:|---:|---|---|
| 1 | BDB16015 | +0.5638 | -55.53 | 0.32 | 1.10 | 3 | yes | rep1=-56.07, rep2=-54.97, rep3=-55.56 |
| 2 | BDB15459 | +0.3425 | -53.65 | 0.34 | 1.14 | 3 | yes | rep1=-53.84, rep2=-54.12, rep3=-52.98 |
| 3 | BDB15413 | +0.6667 | -41.31 | 0.22 | 0.75 | 3 | yes | rep1=-41.39, rep2=-40.90, rep3=-41.65 |
| 4 | BDB16350 | +0.6101 | -40.67 | 0.73 | 2.52 | 3 | yes | rep1=-40.63, rep2=-41.95, rep3=-39.43 |
| 5 | BDB15755 | +0.3704 | -38.06 | 0.73 | 2.50 | 3 | yes | rep1=-37.86, rep2=-39.41, rep3=-36.91 |
| 6 | BDB16333 | +0.6056 | -37.87 | 0.98 | 3.39 | 3 | yes | rep1=-39.51, rep2=-37.99, rep3=-36.12 |
| 7 | BDB16364 | +0.7601 | -37.82 | 1.18 | 3.73 | 3 | yes | rep1=-39.20, rep2=-38.80, rep3=-35.47 |
| 8 | BDB16379 | +0.6445 | -37.62 | 0.65 | 2.22 | 3 | yes | rep1=-38.61, rep2=-36.39, rep3=-37.87 |
| 9 | BDB15765 | +0.6670 | -36.00 | 0.62 | 1.94 | 3 | yes | rep1=-36.69, rep2=-34.75, rep3=-36.55 |
| 10 | BDB15238 | +0.4501 | -35.14 | 0.31 | 0.94 | 3 | yes | rep1=-34.82, rep2=-35.76, rep3=-34.83 |
| 11 | ZINC00519923 | +0.2320 | -34.50 | 0.84 | 2.54 | 3 | yes | rep1=-33.63, rep2=-33.69, rep3=-36.17 |
| 12 | ZINC22129406 | +0.4756 | -34.08 | 0.54 | 1.71 | 3 | yes | rep1=-33.01, rep2=-34.52, rep3=-34.72 |
| 13 | BDB15239 | +0.4139 | -33.60 | 0.49 | 1.66 | 3 | yes | rep1=-34.55, rep2=-32.89, rep3=-33.36 |
| 14 | BDB15759 | +0.4163 | -33.33 | 0.57 | 1.94 | 3 | yes | rep1=-32.28, rep2=-33.49, rep3=-34.22 |
| 15 | BDB15773 | +0.6730 | -45.21 | 2.08 | 6.79 | 3 | NO | rep1=-41.13, rep2=-47.92, rep3=-46.57 |
| 16 | BDB16346 | +0.6463 | -40.66 | 1.70 | 5.54 | 3 | NO | rep1=-39.49, rep2=-44.02, rep3=-38.48 |
| 17 | ZINC01610065 | +0.6547 | -31.41 | 1.83 | 6.14 | 3 | NO | rep1=-27.90, rep2=-32.29, rep3=-34.04 |
| 18 | ZINC24987216 | +0.3950 | -30.33 | 1.96 | 6.61 | 3 | NO | rep1=-33.18, rep2=-26.57, rep3=-31.23 |
| 19 | ZINC04014755 | +0.3310 | -29.40 | 3.18 | 10.87 | 3 | NO | rep1=-24.48, rep2=-35.35, rep3=-28.38 |
| 20 | ZINC07384889 | +0.3354 | -28.31 | 1.71 | 5.90 | 3 | NO | rep1=-31.14, rep2=-25.24, rep3=-28.55 |

## Top 20 candidates as frozen by DiffDock confidence

| rank | compound_id | best_confidence | pose |
|---:|---|---:|---|
| 1 | BDB16364 | +0.7601 | poses/BDB16364/pose_rank1.sdf |
| 2 | BDB15773 | +0.6730 | poses/BDB15773/pose_rank1.sdf |
| 3 | BDB15765 | +0.6670 | poses/BDB15765/pose_rank1.sdf |
| 4 | BDB15413 | +0.6667 | poses/BDB15413/pose_rank1.sdf |
| 5 | ZINC01610065 | +0.6547 | poses/ZINC01610065/pose_rank1.sdf |
| 6 | BDB16346 | +0.6463 | poses/BDB16346/pose_rank1.sdf |
| 7 | BDB16379 | +0.6445 | poses/BDB16379/pose_rank1.sdf |
| 8 | BDB16350 | +0.6101 | poses/BDB16350/pose_rank1.sdf |
| 9 | BDB16333 | +0.6056 | poses/BDB16333/pose_rank1.sdf |
| 10 | BDB16015 | +0.5638 | poses/BDB16015/pose_rank1.sdf |
| 11 | ZINC22129406 | +0.4756 | poses/ZINC22129406/pose_rank1.sdf |
| 12 | BDB15238 | +0.4501 | poses/BDB15238/pose_rank1.sdf |
| 13 | BDB15759 | +0.4163 | poses/BDB15759/pose_rank1.sdf |
| 14 | BDB15239 | +0.4139 | poses/BDB15239/pose_rank1.sdf |
| 15 | ZINC24987216 | +0.3950 | poses/ZINC24987216/pose_rank1.sdf |
| 16 | BDB15755 | +0.3704 | poses/BDB15755/pose_rank1.sdf |
| 17 | BDB15459 | +0.3425 | poses/BDB15459/pose_rank1.sdf |
| 18 | ZINC07384889 | +0.3354 | poses/ZINC07384889/pose_rank1.sdf |
| 19 | ZINC04014755 | +0.3310 | poses/ZINC04014755/pose_rank1.sdf |
| 20 | ZINC00519923 | +0.2320 | poses/ZINC00519923/pose_rank1.sdf |
