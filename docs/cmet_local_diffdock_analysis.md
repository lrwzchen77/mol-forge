# CMet 69 分子本地 DiffDock 初排：C550 实测结果分析

> 对应课题：[`topics/02-molecular-screening/assignment.md`](../../ai4s-winter-camp-2027/topics/02-molecular-screening/assignment.md) 基础任务（CMet 69 分子）。本报告是 **DiffDock 初排层** 的结果，**不含** OpenMM MD 与 MM/GBSA 精排。

## 1. 结果来源与口径

- **运行日期**：2026-12-23（GMT+8）
- **硬件/环境**：MetaX C550，MACA 3.9.0.29，sGPU 25%（16 GB 显存配额），Python 3.12
- **模型**：DiffDock v1.1 源码本地运行（非 MIM 服务）；score model `best_ema_inference_epoch_model.pt`，confidence model `best_model_epoch75.pt`
- **关键参数**：`samples_per_complex=10`、`inference_steps=20`、ESM2 650M 受体嵌入缓存（285 aa）
- **受体**：4R1Y chain A，`receptor.pdb` 仅保留 `ATOM/TER/END`（4,568 个 ATOM，单链）
- **配体库**：`data/cmet/library.sdf`，69 个分子＝5 个活性 + 64 个性质匹配 decoy
- **运行耗时**：
  - 三分子冒烟（`lig_CHEMBL3402744_300_4`、`lig_CHEMBL3402745_200_5`、`lig_CHEMBL3402749_500_9`）：11:13:39–11:25:10
  - ESM 缓存预计算：生成 `cache/esm_cmet.pt`，形状 `(285, 1280)`
  - 剩余 66 分子全量（2 进程并行，各 33 个）：11:30:12–11:51:20；稳态约 35–47 s/分子
- **原始输出同步**：`results/cmet_local_diffdock/dock_confidence.csv`、`poses/<compound_id>/rank1_confidence*.sdf` 等、`run_logs/{smoke,part1,part2}.log`
- **官方参考对照**（MIM 运行，6 位小数）：`D:/metax/ai4s-winter-camp-2027/topics/02-molecular-screening/examples/remote_results/`（`diffdock_active_ranks.csv`、`screening_metrics.csv`、`top10_initial_vs_final.csv`）
- **可复现脚本**：`scripts/evaluate_cmet_local.py`（评估 → CSV/metrics）、`scripts/make_cmet_local_figures.py`（纯 Python 生成 SVG 图）
- **OpenScience 工作区**：项目技能 `.openscience/skills/cmet-local-screening/SKILL.md` 记录了完整评估步骤；本环境 OpenScience 的 Write 工具受 Windows 文件重命名权限限制（`SetFileInformationByHandle` Win32 error 5），且其账户凭据同步曾出现 502，因此本次评估与报告由主会话直接落盘，工作区仍可用 `openscience run` 复跑。

> 注意：本地 DiffDock 文件名只保留 **2 位小数** confidence（官方 MIM 为 6 位），导致并列；详见 §3 与 §5。

## 2. 完整性与冻结规则

完整性检查（`scripts/evaluate_cmet_local.py` 输出，`metrics.json`）：

| 检查项 | 结果 |
| --- | --- |
| 行数 / manifest 数 | 69 / 69 |
| `status=ok` | 69/69 |
| compound_id 唯一且与 manifest 一致 | 是 |
| 每分子 pose 数 1..10 | 69 个均为 10（`n_poses=10`） |
| 缺失 pose 文件 / 多余目录 | 0 / 0 |
| confidence 并列（ties） | 19 个分子，8 个并列组 |

冻结规则：仅按 `best_confidence` 降序排名；并列时按 `compound_id` 升序（确定性规则，**不读取标签**）。活性/decoy 标签只用于报告与指标计算。

并列组：`-0.11`（rank 5–7，含活性 `2744`）、`-1.07`（rank 24–26，含活性 `2745`）、`-0.84`(2)、`-0.87`(2)、`-1.53`(3)、`-1.75`(2)、`-1.83`(2)、`-2.96`(2)。

## 3. 初排结果

### 3.1 冻结 Top-10

| 排名 | 化合物 | 角色 | IC50 (nM) | best_confidence | poses |
| ---: | --- | --- | ---: | ---: | ---: |
| 1 | C38828909 | decoy | — | 0.62 | 10 |
| 2 | **lig_CHEMBL3402749_500_9** | **active** | 500 | 0.23 | 10 |
| 3 | C32906003 | decoy | — | 0.08 | 10 |
| 4 | **lig_CHEMBL3402761_1_21** | **active** | 1 | -0.06 | 10 |
| 5 | C02960378 | decoy | — | -0.11 | 10 |
| 6 | C19354212 | decoy | — | -0.11 | 10 |
| 7 | **lig_CHEMBL3402744_300_4** | **active** | 300 | -0.11 | 10 |
| 8 | C21863890 | decoy | — | -0.16 | 10 |
| 9 | C09085405 | decoy | — | -0.21 | 10 |
| 10 | C07501294 | decoy | — | -0.34 | 10 |

- **Top-5 活性命中：2/5**（`2749`、`2761`）。第 5–7 名同为 `-0.11`，其中 `2744` 为活性：若并列组按“并列第 5”计入，Top-5 活性为 **2–3/5**（随 tie-break 变化）。
- **Top-10 活性命中：3/10**（`2749` #2、`2761` #4、`2744` #7；第 10 位 `-0.34` 无并列，Top-10 边界稳定）。
- **5 个活性分子的全库秩次**：`2749` #2；`2761` #4；`2744` **#5–#7 并列**（按规则 #7）；`2745` **#24–#26 并列**（按规则 #26）；`2754` #41。
- confidence 分布：全库均值 −1.2991、标准差 0.8781、范围 −4.10～0.62；活性均值 −0.482，decoy 均值 −1.363；Top-10 区间 [0.62, −0.34]。

![confidence 与标签](../results/cmet_local_diffdock/figures/confidence_by_role.svg)

### 3.2 日志中的采样警告

`run_logs/part1.log` 与 `part2.log` 共出现若干 `Batch 1 Inference Iteration k: m / 10 samples failed` 警告（part1 计 69 次、part2 计 123 次，个别复合物一次失败 3/10）。DiffDock 在迭代中丢弃失败样本并继续采样；69 个复合物最终均输出完整 10 个 pose（`n_poses=10`），但这些警告提示单次采样的稳定性有限，与 §5 的波动一致。

## 4. 定量指标

指标定义：活性为正类（5/69）；AUC 为带并列平均秩的 Mann-Whitney U；BEDROC 为 Truchon–Bayly α=20（RIE 用 1..N 秩次，RIE_max/RIE_min 用精确求和）；EF 的 k=max(1, floor(frac·N))。实现已在官方参考秩次上复算校验：BEDROC 复算 0.7144，与官方表 0.7144 一致。

| 指标 | 本地 C550（全库 69） | 官方 MIM（全库 69） | 差值（本地−官方） |
| --- | ---: | ---: | ---: |
| ROC-AUC | 0.8031 | 0.9781 | −0.1750 |
| BEDROC (α=20) | 0.4419 | 0.7144 | −0.2725 |
| EF@1%（k=1，命中 0） | 0.0 | 0.0 | 0.0 |
| EF@5%（k=3，命中 1） | 4.6 | 9.20 | −4.6 |
| EF@10%（k=6，命中 2） | 4.6 | 7.886 | −3.286 |
| Top-10 子集 ROC-AUC | 0.7143 | 0.7200 | −0.0057 |
| Top-10 子集 BEDROC | 0.1195 | 0.1353 | −0.0158 |
| Top-10 子集 EF@5% | 0.0 | 0.0 | 0.0 |

解读：本地初排仍保留正向富集（活性均值显著高于 decoy；全库 AUC 0.80、BEDROC 0.44、EF@5% 4.6），但整体显著弱于官方参考（AUC 0.98、BEDROC 0.71、EF@5% 9.2）。Top-10 子集指标接近官方（AUC 0.7143 vs 0.7200），但两者子集内均仅含 3–5 个活性，不能外推。

## 5. 与官方参考对照

### 5.1 5 个活性分子：本地 vs 官方

| 化合物 | IC50 (nM) | 本地 rank | 本地 confidence | 官方 rank | 官方 confidence | Δrank（本地−官方） |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| lig_CHEMBL3402749_500_9 | 500 | 2 | 0.23 | 2 | 0.309629 | 0 |
| lig_CHEMBL3402744_300_4 | 300 | 7（并列 5–7） | -0.11 | 3 | 0.229311 | +4 |
| lig_CHEMBL3402745_200_5 | 200 | 26（并列 24–26） | -1.07 | 4 | 0.177320 | +22 |
| lig_CHEMBL3402754_40_14 | 40 | 41 | -1.40 | 5 | 0.061678 | +36 |
| lig_CHEMBL3402761_1_21 | 1 | 4 | -0.06 | 8 | -0.077213 | −4 |

- 秩相关（5 个活性）：**Spearman ρ = 0.40**；精确置换检验（5! = 120 种秩排列，双侧）p = 0.45（包含边界时 0.51667）。n=5，仅具方向性参考，**不显著**。
- 4 个活性分子本地排名比官方差（+4 到 +36），仅 `2749` 与官方同为第 2、`2761` 由官方 #8 提前到 #4。
- `2744`、`2745` 的“精确名次”受 2 位小数并列影响，本报告以并列区间表述。

![活性分子排名对照](../results/cmet_local_diffdock/figures/active_rank_comparison.svg)

### 5.2 差异来源（口径与限制）

1. **执行路径不同**：官方为 MIM HTTP 服务封装的 DiffDock（记录 `num_poses=10, time_divisions=20, steps=18`，输出 6 位小数 confidence）；本次为本地 DiffDock v1.1 源码（`samples_per_complex=10, inference_steps=20`），权重相同但推理后端/参数细节与 MIM 版本未逐项核对。
2. **随机性未控制**：本地推理未固定随机种子，单次运行波动较大（典型：`2745` 官方 0.177 → 本地 −1.07；`2754` 官方 0.062 → 本地 −1.40）。这是当前单次结果偏离官方的主要原因，而不是分子层面结论。
3. **confidence 离散化**：本地失败/位姿 confidence 只写入 SDF 文件名的 2 位小数，造成 19 个分子、8 组并列；Top-5 边界（−0.11）与 `2744`、`2745` 的秩次因此不唯一，Top-5 活性在 2/5 与 3/5 之间随并列处理变化。
4. **采样警告**：日志多次出现 `samples failed` 后重采样，说明本次部分复合物的初始采样成功率不足，可能影响 rank1 pose 的 confidence 稳定性。
5. **本次只做初排**：没有 MD 与 MM/GBSA 精排；四舍五入后的 confidence 也不应被当作亲和力绝对值（官方结论同样强调 confidence 是姿势质量信号）。
6. **不能称为“复现官方排名”**：准确表述为“在同一 CMet 69 分子固定子集上完成的一次 C550 本地 DiffDock 初排与一致性核验”。

## 6. 结论与限制

1. C550 本地 DiffDock v1.1 完成了 CMet 69/69 分子的全库初排（每分子 10 个 pose），流程可重复执行（脚本、日志、pose、CSV、metrics 全部留存）。
2. 结果方向正确但强度弱于官方参考：活性平均 confidence（−0.48）高于 decoy（−1.36）；全库 AUC 0.80、BEDROC 0.44、EF@5% 4.6；Top-5 活性 2/5（并列边界可至 3/5）、Top-10 活性 3/10；官方对应为 Top-5 4/5、Top-10 5/5、AUC 0.98、BEDROC 0.71、EF@5% 9.2。
3. 与官方 5 个活性分子的秩一致性弱（ρ=0.40，n=5，p≈0.45）。在未控制随机种子与未修复 2 位小数离散化前，单次本地运行不足以进入精排（Top-10 冻结会漏掉 2 个活性）。
4. 这是固定小样本的回顾性计算验证，不是前瞻性药效结论；MM/GBSA 精排与 P38 任务未在本次执行。
5. **改进建议**：固定随机种子重复 ≥3 次取均值/稳定性分析；保存全精度 confidence（stdout 或内部 tensor）；修复采样失败率偏高的问题；若要完成 02 课完整漏斗，仍需 OpenMM MIM 或本地 OpenMM + AmberTools/OpenFF 环境执行 Top-10 的 MD + MM/GBSA。

## 7. 产出文件清单

| 路径 | 说明 |
| --- | --- |
| `results/cmet_local_diffdock/dock_confidence.csv` | 69 分子 best_confidence / n_poses / status（来自 C550 原始 pose 文件名） |
| `results/cmet_local_diffdock/poses/<id>/` | 每分子 10 个 pose（`rank1_confidence*.sdf` … `rank10_confidence*.sdf` + `rank1.sdf`） |
| `results/cmet_local_diffdock/run_logs/{smoke,part1,part2}.log` | C550 DiffDock 运行日志 |
| `results/cmet_local_diffdock/triage_all.csv` | 69 分子冻结排名 |
| `results/cmet_local_diffdock/triage_top10.csv` | Top-10 冻结列表 |
| `results/cmet_local_diffdock/metrics.json` | 完整性、排名、指标、官方对照、Spearman 精确检验 |
| `results/cmet_local_diffdock/figures/confidence_by_role.svg` | 图 1：confidence 排序与标签 |
| `results/cmet_local_diffdock/figures/active_rank_comparison.svg` | 图 2：5 个活性分子本地 vs 官方排名 |
| `scripts/evaluate_cmet_local.py` | 评估脚本（numpy/pandas，本地复算） |
| `scripts/make_cmet_local_figures.py` | SVG 作图脚本 |
| `.openscience/skills/cmet-local-screening/SKILL.md` | OpenScience 项目技能（评估协议） |
