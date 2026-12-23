# P38 进阶挑战数据集（DEKOIS 2.0 固定子集）

课题 02 进阶任务的组委会数据集：**24 个活性分子 + 120 个性质匹配 decoy，共 144 个分子**，
靶点为 P38 MAP kinase alpha（MAPK14，UniProt Q16539）。抽样在查看任何预测结果前完成并冻结，
规则与全部哈希见 [sampling_log.md](sampling_log.md)。

## 文件说明

| 文件 | 内容 |
| --- | --- |
| `library.sdf` | 筛选分子库：144 个分子的合并 SDF（前 24 为活性，后 120 为 decoy），供 DiffDock 批量对接 |
| `manifest.csv` | 分子清单：`molecule_id`（BDB/ZINC 原始编号）、`role`（active/decoy）、`matched_active`（decoy 按固定规则分到的活性名）、`ic50_nm`（活性分子的 IC50）、`source` |
| `p38_receptor.pdb` | 受体结构：PDB **1OUK** 链 A（P38 alpha 与抑制剂复合物，2.50 Å），蛋白单链已含极性氢 |
| `p38_crystal_ligand.mol2` | 1OUK 晶体配体，仅用于确定结合位点/网格中心，不参与筛选 |
| `prepare_p38_subset.py` | 固定抽样脚本，可复现 `library.sdf` 与 `manifest.csv` |
| `sampling_log.md` | 数据来源、下载记录、抽样规则、处理日志与全部文件哈希 |

## 使用约定（与课题 README 的进阶任务对应）

1. 对 `library.sdf` 全库做 DiffDock 初排，按 confidence 取 Top 10 并冻结。
2. 后续 MD＋MM/GBSA 精排、初排/精排分层评价均按任务一冻结的统一协议执行。
3. 活性标签以 `manifest.csv` 的 `role` 列为准；不得因预测结果更换分子或调整子集。
4. 若用本数据集出现失败分子（如对接不收敛），记录原因并保留在清单中。

## 备注

- DEKOIS 2.0 全量 P38 集为 40 活性 + 1,200 decoy；本目录是其固定抽样子集，结论不外推全量数据。
- decoy 为计算构建的性质匹配分子（ZINC），不含已知活性；与 DUD-E 一样，富集效果可能偏乐观，解读时需注意。
