# CMet 基础任务结果分析（官方参考运行）

## 1. 结果来源与口径

本目录结果**提取自官方已执行 Notebook** [`../cmet_screening_analysis.ipynb`](../cmet_screening_analysis.ipynb)，对应官方提交 `f37651f`。本次整理未重新运行 DiffDock 或 MD，也不把官方参考运行冒称为本次 C550 实测。

- 数据：CMet 固定子集，5 个活性分子 + 64 个性质匹配 decoy，共 69 个分子；受体为 PDB `4R1Y` chain A。
- 整理后 Notebook SHA256：`88b39eae2ca42c6a11e8cc402a686a4a04221b2a8563e8a231ee265379d88c5e`（仅修正两处初排 Top 5 命中文字，由 3/5 改为 4/5；原始官方提交为 `f37651f`）。
- `library.sdf` SHA256：`6cee4a03848c0207ed30054a1b28a44b52c3af64d1605343cd6c6d2daaf4579c`。
- `receptor.pdb` SHA256：`51464b15a33d855fd90b434d1c36f9007f633411f04be49ceff0e42237980ded`。
- `manifest.csv` SHA256：`535387567c7300bbf45d74609cb7235e57900ef8565056f6b77bfc33e6c86aaf`。

提取脚本：[`../scripts/extract_reference_results.py`](../scripts/extract_reference_results.py)。脚本只解析 Notebook 中已存储的表格与 PNG，不重算科学结果。

## 2. 统一协议

| 环节 | 配置 |
| --- | --- |
| DiffDock | `num_poses=10`、`time_divisions=20`、`steps=18`；受体仅保留 ATOM 记录 |
| 初排 | 仅按 `best_confidence` 降序冻结 Top 10，不使用活性/decoy 标签 |
| 体系准备 | PDBFixer pH 7.0；ff14SB + phosaa14SB；TIP3P-FB；padding 1.0 nm；0.15 M 离子强度 |
| 配体参数 | OpenFF 2.2.0 + AM1-BCC，残基名 `UNL` |
| MD | OpenMM MIM，CUDA 平台；2.0 ns × 3 replicates；20 窗口 × 50,000 步；LangevinMiddle 300 K；PME；HBonds；2 fs 步长 |
| 随机种子 | rep1/2/3 base seed 分别为 `2026121501`、`2026121502`、`2026121503` |
| MM/GBSA | GBn2，`solute_dielectric=1.0`；丢弃首个 0.1 ns 窗口，每条轨迹评估 18 帧 |
| 可信性 | 至少 3 次重复且 replicate spread ≤ 5.0 kcal/mol；否则暂扣 |

## 3. 筛选漏斗

| 阶段 | 数量 | 说明 |
| --- | ---: | --- |
| 全库 DiffDock | 69 | 69/69 成功，0 失败 |
| confidence Top 10 | 10 | 59 个低 confidence 分子未进入精排 |
| 体系准备 | 10 | 10/10 通过最小化能量检查 |
| MD | 30 条轨迹 | 10 化合物 × 3 replicates，共 600 个 0.1 ns 窗口 |
| 可信 MM/GBSA | 8 | 2 个 decoy 因重复间 spread > 5 kcal/mol 暂扣 |
| 最终可信 Top 5 | 5 | 全部为活性分子 |

![筛选漏斗](figures/01_screening_funnel.png)

## 4. 初排层：5 个活性分子全部进入 Top 10

| 活性分子 | 全库初排名次 | best_confidence | IC50 (nM) |
| --- | ---: | ---: | ---: |
| `lig_CHEMBL3402749_500_9` | 2 | 0.309629 | 500 |
| `lig_CHEMBL3402744_300_4` | 3 | 0.229311 | 300 |
| `lig_CHEMBL3402745_200_5` | 4 | 0.177320 | 200 |
| `lig_CHEMBL3402754_40_14` | 5 | 0.061678 | 40 |
| `lig_CHEMBL3402761_1_21` | 8 | -0.077213 | 1 |

5 个活性分子全部进入 Top 10，初排召回率 100%。但 confidence 初排 Top 5 为 **4 个活性 + 1 个 decoy**，不是 5 个活性；排名第 1 的 `C38828909` 是 decoy。

> 文档一致性修正：官方 `examples/README.md` 与 Notebook 的部分结论文字曾写成“初排 Top 5 仅含 3 个活性”。根据官方 Notebook 的完整排名输出，实际为 **4/5**；本目录表格与结论统一按 4/5 记录。

![DiffDock confidence 分布](figures/02_diffdock_confidence.png)

## 5. 精排层：MM/GBSA 与重复性

| 最终可信排名 | 化合物 | 角色 | DiffDock 初排 | MM/GBSA 排名 | pooled ΔG (kcal/mol) | spread | trusted |
| ---: | --- | --- | ---: | ---: | ---: | ---: | --- |
| 1 | `lig_CHEMBL3402761_1_21` | active | 8 | 1 | -46.90 | 2.23 | 是 |
| 2 | `lig_CHEMBL3402754_40_14` | active | 5 | 2 | -40.21 | 1.39 | 是 |
| 3 | `lig_CHEMBL3402745_200_5` | active | 4 | 4 | -39.35 | 1.42 | 是 |
| 4 | `lig_CHEMBL3402749_500_9` | active | 2 | 5 | -39.07 | 0.65 | 是 |
| 5 | `lig_CHEMBL3402744_300_4` | active | 3 | 6 | -38.37 | 0.99 | 是 |
| 6 | `C62900207` | decoy | 10 | 7 | -33.64 | 1.95 | 是 |
| 7 | `C38828909` | decoy | 1 | 9 | -32.51 | 2.68 | 是 |
| 8 | `C59302282` | decoy | 7 | 10 | -23.28 | 1.00 | 是 |
| 暂扣 | `C01334236` | decoy | 9 | 3 | -40.19 | 14.23 | 否 |
| 暂扣 | `C21863890` | decoy | 6 | 8 | -32.66 | 10.84 | 否 |

关键案例：

- **改善案例**：`C38828909` 从 DiffDock 第 1 降至可信 MM/GBSA 第 7，避免 decoy 进入最终 Top 5。
- **改善案例**：`lig_CHEMBL3402761_1_21` 从 DiffDock 第 8 升至 MM/GBSA 第 1。
- **采样不稳案例**：`C01334236` 三次重复 ΔG 为 -45.28、-44.25、-31.05 kcal/mol，spread 14.23 kcal/mol；其 pooled 值虽为 -40.19，但不可信，不能作为可靠候选。
- **采样不稳案例**：`C21863890` 三次重复 ΔG 为 -26.69、-33.75、-37.53 kcal/mol，spread 10.84 kcal/mol，同样暂扣。

![重复间 ΔG 分布](figures/04_mmgbsa_replicates.png)

![代表性化合物逐帧轨迹](figures/05_frame_trajectories.png)

## 6. 定量评估：必须在同一候选池上比较增量

| 信号 | n | ROC-AUC | BEDROC(α=20) | EF@5% |
| --- | ---: | ---: | ---: | ---: |
| DiffDock confidence（全库） | 69 | 0.9781 | 0.7144 | 9.20 |
| DiffDock confidence（Top 10 子集） | 10 | 0.7200 | 0.1353 | 0.00 |
| MM/GBSA pooled ΔG（Top 10 子集） | 10 | 0.8800 | 0.9842 | 2.00 |
| 共识秩融合（Top 10 子集） | 10 | 1.0000 | 1.0000 | 2.00 |
| MM/GBSA pooled ΔG（仅 8 个可信分子） | 8 | 1.0000 | 1.0000 | 1.60 |

在同一 Top 10 子集上，MM/GBSA 相对 DiffDock 的 **ΔAUC = +0.1600**，BEDROC 由 0.1353 提升至 0.9842。全库 AUC 与 Top 10 子集 AUC 的候选池不同，不能把二者之差当作 MD 的增量。

5 个活性分子中，MM/GBSA ΔG 与由 IC50 换算的实验 ΔG 的 Spearman ρ 为 **+0.90**（方向一致，更负表示更强）；DiffDock confidence 与实验 ΔG 呈反向关系。这支持“confidence 是姿势质量信号，不是统一亲和力分数”的解读，但 n=5，不能作统计外推。

![ROC 对比](figures/07_roc_comparison.png)

![实验亲和力趋势](figures/08_affinity_trends.png)

## 7. 结论与适用边界

1. 官方 CMet 参考运行完整复现了两级漏斗：69/69 对接成功，5/5 活性进入 Top 10，最终可信 Top 5 为 5/5 活性。
2. 精排相对初排有可核查的改善：初排 Top 5 为 4/5 活性，最终可信 Top 5 为 5/5；同一 Top 10 子集 ΔAUC = +0.16。
3. 重复性检查不是附属步骤：它识别并暂扣了 2 个能量跨构象状态波动的 decoy，避免了仅凭 pooled 均值产生的假阳性。
4. 结果是**固定小样本上的回顾性计算验证**，不代表 DUD-E 全量数据、其他靶点或前瞻药效；MM/GBSA 未包含构象熵，绝对 ΔG 不等于实验结合自由能。
5. 官方参考运行使用 3 replicates；课题 P38 任务要求至少 2 条独立轨迹。迁移时应冻结协议，并分别报告初排漏检、采样不稳和能量误排，不能只展示最终好排名。

## 8. 文件索引

- `diffdock_active_ranks.csv`：5 个活性分子的全库初排名次。
- `mmgbsa_replicates.csv`：Top 10 × 3 replicates 的 ΔG、帧数、极值与可信性。
- `top10_initial_vs_final.csv`：Top 10 的初排/终排对照与标签。
- `screening_metrics.csv`：全库、Top 10 子集、可信子集与共识融合指标。
- `final_top5.csv`：最终可信 Top 5。
- `figures/`：从 Notebook 提取的 8 张分析图。
