# 02 课题四卡 MIM 网关验收报告（P38 基线 + BT01/BT02 盲靶点）

## 结论

**验收通过。** 在四卡 MIM 网关（`:30081/v1`，DiffDock + OpenMM 异步 MD）上，P38 基线 144 分子初筛 + Top20 × 3 复本 MD/MM-GBSA，以及两个盲靶点 BT01、BT02 的完整流程**全部跑通，无失败任务**。三套流程合计完成 432 次对接、60 个复合物准备、180 个 MD 复本与 MM-GBSA 计算。

## 环境与执行方式

- 控制端：C550 实例（`root+vm-uj6Po1YN8EkPt2C0`），`/data/p38_work` 为持久工作区；Micromamba 环境 `/data/envs/mmgbsa`（OpenMM 8.6.1、OpenFF Toolkit 0.18.0、RDKit、PDBFixer、AmberTools sqm）。
- 网关：`DIFFDOCK_MIM_BASE_URL` / `OPENMM_MIM_BASE_URL` 指向四卡网关 `:30081/v1`；OpenMM 走异步 `submit` → `jobs/{id}` → `artifacts/<name>` 轮询下载。
- 关键线程设置：`OPENMM_CPU_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1`（C550 仅 4 核配额，默认多线程会造成约 40× 超订阅，prep 单分子耗时从 357 s 降至 173 s）。
- 流程编排：`tmux` 中 `p38_base` 与 `queue` 两个会话；队列脚本检测到 `PIPELINE_DONE p38` 后串行启动 BT01 → BT02，盲靶点使用更新后的 `examples_v2` 脚本（`TOP_N=20`、`MD_REPS=3`、`MD_NS=2.0`、`JOB_TIMEOUT_S=0`）。

## 耗时与完成情况

| 流程 | 对接 (144) | 复合物准备 (20) | MD/MM-GBSA (60 复本) | 总墙钟 | 失败 |
|---|---:|---:|---:|---:|---:|
| P38 基线 | 996 s (16.6 min) | 23 min 37 s | 60/60（含实例的中断停摆与客户端超时重提） | 2026-12-28 15:21 → 12-30 00:45（33 h 24 min，中间停摆约 21 h；有效运行约 12 h） | 0 |
| BT01 | 1246 s (20 min 46 s) | 14 min 31 s | 6 h 25 min 54 s | 2026-12-30 00:46 → 07:47（**7 h 01 min**） | 0 |
| BT02 | 504 s (8 min 24 s) | 18 min 23 s | 4 h 24 min 23 s | 2026-12-30 07:47 → 12:38（**4 h 51 min**） | 0 |

- 盲靶点两个流程的 MD 编排日志均为 `done=60/60 failed=0`，`TIMEOUT=0`、`RETRY=0`；新版 `JOB_TIMEOUT_S=0` 彻底消除了旧版 2 小时客户端超时造成的排队误杀与重复占卡。
- P38 因旧版脚本的 2 小时超时，出现过数次排队误判重提（其中 `ZINC04014755_r2` 的原任务已在网关完成而被重试一遍），是 P38 实际耗时远超「4 卡约 6 小时」预期的主要原因；盲靶点使用新版脚本后耗时恢复正常。
- 队列最终标记：`[queue] ALL_DONE 2026-12-30 12:38:27`。

## P38 基线核对

结果与仓库参考 `topics/02-molecular-screening/examples/p38_baseline/analysis/evaluation.json` 对比：

| 指标 | 本次四卡网关 | 仓库参考 |
|---|---:|---:|
| 全库 DiffDock ROC-AUC / BEDROC(α=20) | 0.7392 / 0.8105 | 0.7323 / 0.8800 |
| 全库 EF@1% / Top20 活性覆盖 | 6.0 / 14/14 | 6.0 / 14/14 |
| Top20 DiffDock ROC-AUC | 0.7976 | 0.9643 |
| Top20 MM/GBSA ROC-AUC / BEDROC | **0.9524 / 1.0000** | 0.8571 / 0.9957 |
| ΔAUC（MM/GBSA − DiffDock Top20） | **+0.1548** | −0.1072 |
| Spearman（MM/GBSA dG vs 实验 ΔG，n=14） | **0.855** | 0.771 |
| 可信复本数 / 最终可信 Top5 活性 | 14/20，5/5 | 10/20，5/5 |

初排 Top20 与参考重合 16/20（差异均为 decoy，14 个活性全部入选），说明同一受体与库的 DiffDock 结果稳定；MM/GBSA 精修本次复本可信率更高、与实验亲和力相关性更强。核心结论完全一致：**最终可信 Top5 均为 5/5 活性**。榜首为 `BDB16015`（IC50 0.078 nM，pooled dG −55.53 kcal/mol）与 `BDB15459`（2.0 nM，−53.65 kcal/mol）。

## 盲靶点交付（Top 5 可信候选）

按 `ranking_all.csv` 中 `trusted=True` 的 pooled MM/GBSA ΔG 排序（越负越强）；跨复本极差超过 5.0 kcal/mol 的条目单列不参与排名。

**BT01**（20 个中 18 个可信，2 个暂缓）

| rank | compound | pooled ΔG (kcal/mol) | SEM | spread |
|---:|---|---:|---:|---:|
| 1 | BT01-0033 | −41.07 | 0.56 | 1.94 |
| 2 | BT01-0028 | −38.09 | 0.44 | 1.42 |
| 3 | BT01-0111 | −37.85 | 0.85 | 2.92 |
| 4 | BT01-0046 | −37.09 | 0.47 | 1.62 |
| 5 | BT01-0109 | −36.85 | 0.36 | 1.22 |

**BT02**（20 个中 14 个可信，6 个暂缓）

| rank | compound | pooled ΔG (kcal/mol) | SEM | spread |
|---:|---|---:|---:|---:|
| 1 | BT02-0034 | −36.16 | 0.57 | 1.95 |
| 2 | BT02-0066 | −35.25 | 1.21 | 4.19 |
| 3 | BT02-0010 | −33.68 | 0.18 | 0.63 |
| 4 | BT02-0030 | −33.26 | 1.22 | 4.03 |
| 5 | BT02-0073 | −31.64 | 0.59 | 1.96 |

注意：BT01 的 DiffDock 初排第 1 名 `BT01-0088`（conf 0.917）经 MD/MM-GBSA 精修后降至第 12 名（−30.43）；BT02 初排第 1 名 `BT02-0098`（conf 0.367）跨复本极差 11.72 kcal/mol 而被判不可信，均体现了精修阶段的纠偏作用。

## 交付物清单

同步自 C550 `/data/p38_work/runs/`，位于 `results/gateway_4gpu/`（38 个结果文件 + 2 个 MD 编排日志，共约 2 MB）：

- `p38_baseline/`：`ranking.csv`、`shortlist.md`、`poses.csv`、`top20.csv`、`logs/timeline.jsonl`、`analysis/{evaluation.json,metrics_summary.csv,labels.csv,top20_evaluation_table.csv}`、`analysis/figures/fig1..fig10.png`
- `BT01/`、`BT02/`：`ranking.csv`、`ranking_all.csv`、`top20_selected.csv`、`final_shortlist.csv`、`poses.csv`、`top20.csv`、`logs/{timeline.jsonl,dock_full.log,prep_topn.log,md_orchestrator.log,pool_final.log}`
- `queue.log`：三套流程的排队与完成记录
