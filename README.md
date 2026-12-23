# AI4S 2027 · 小分子虚拟筛选漏斗复现与验证

本仓库复现并分析「DiffDock 初排 → Top 10 冻结 → OpenMM MD → MM/GBSA 精排」的小分子虚拟筛选流程。基础案例使用 CMet 固定子集（5 活性 + 64 decoy，PDB 4R1Y），进阶案例使用 P38 固定子集（24 活性 + 120 decoy，PDB 1OUK）。

> 当前状态：官方 CMet 参考运行已整理为可核查 CSV 和图表；2026-12-23 在 MetaX C550 上完成 CMet 69 分子**本地 DiffDock 初排**（非 MIM；69/69 成功，Top-5 活性 2/5、Top-10 活性 3/10，AUC 0.8031，BEDROC 0.4419，见 [`docs/cmet_local_diffdock_analysis.md`](docs/cmet_local_diffdock_analysis.md)）。MM/GBSA 精排与 P38 任务待 MIM 服务可用后执行。

## 研究问题与目标

- **基础任务**：在国产 GPU 上跑通 69 分子 CMet 两级筛选，核查初排召回、终排命中与 MD 增量。
- **进阶任务**：把冻结协议迁移到 144 分子 P38，区分初排漏检、采样不稳和能量误排。
- **方法改进（可选）**：比较 Top-N、介电常数或 confidence＋MM/GBSA 秩融合的敏感性与稳定性。

## 开始使用

### 1. 准备官方 skill 与 MIM 服务

```bash
git clone https://github.com/MetaX-MACA/metax-lifescience-toolkit.git
export TOOLKIT_DIR=/path/to/metax-lifescience-toolkit
export DIFFDOCK_MIM_BASE_URL=http://<diffdock-mim-host>:18003
export OPENMM_MIM_BASE_URL=http://<openmm-mim-host>:18007
export HTTP_PY=/path/to/client-env/bin/python
export MMGBSA_PY=/path/to/mmgbsa-env/bin/python
export PATH="$(dirname "$MMGBSA_PY"):$PATH"
```

`HTTP_PY` 需包含 `requests` 与 `openmm`；`MMGBSA_PY` 需包含 `openmm`、`openmmforcefields`、`openff-toolkit`、`pdbfixer`、`rdkit`、`MDAnalysis`，并确保 AmberTools `sqm` 在 `PATH` 中。

### 2. 运行 CMet 基础流程

```bash
export RUN_DIR="$PWD/runs/cmet"
export TOP_N=10 N_REPS=3 N_WINDOWS=20 STEPS_PER_WINDOW=50000
bash scripts/run_cmet_screening.sh
```

脚本会依次执行 MIM 健康检查、69 分子 DiffDock 对接、按 confidence 冻结 Top 10、体系准备、MD、MM/GBSA 与报告生成。默认读取 `data/cmet/`。

### 3. 不启动 Jupyter 查看官方参考结果

```bash
python scripts/extract_reference_results.py
```

该命令仅从 `scripts/cmet_screening_analysis.ipynb` 提取已执行输出，不重跑对接或 MD。结果写入 `results/`。

## 目录说明

```text
.
├── data/cmet/              # 69 分子、受体、清单、抽样与来源记录
├── data/p38/               # 144 分子、受体、清单、抽样与来源记录
├── scripts/
│   ├── run_cmet_screening.sh
│   ├── run_md_windows.py
│   ├── rescore_and_report.py
│   ├── cmet_screening_analysis.ipynb
│   ├── extract_reference_results.py
│   ├── evaluate_cmet_local.py       # C550 本地 DiffDock 初排评估
│   └── make_cmet_local_figures.py   # 纯 Python SVG 作图
├── results/                # 官方参考运行的关键 CSV、8 张图与分析摘要
├── results/cmet_local_diffdock/     # C550 本地 DiffDock 初排（69 分子 × 10 pose、日志、评估产物）
├── docs/实验记录.md
├── docs/cmet_local_diffdock_analysis.md
├── docs/环境与卡点记录.md
├── .openscience/skills/    # OpenScience 项目技能（cmet-local-screening 等）
└── THIRD_PARTY_NOTICES.md
```

## 项目来源

本项目起源于 2027 开源英才冬令营「02 AI制药：小分子药物筛选」。数据与官方基线来自课程仓库 `ccf-ai-infra/ai4s-winter-camp-2027` 的 `topics/02-molecular-screening/`，工作流来自 `MetaX-MACA/metax-lifescience-toolkit`。

## 成员与贡献

| 学员序号 | 成员姓名 | GitLink 账号 | 分工与实际贡献 |
| --- | --- | --- | --- |
| 待填写 | 待填写 | 待填写 | 待填写 |

## 方法与基线

| 阶段 | 方法 | 关键输出 |
| --- | --- | --- |
| 初排 | DiffDock，`num_poses=10`、`time_divisions=20`、`steps=18` | `poses.csv`、最佳姿势 SDF |
| 冻结 | 仅按 `best_confidence` 降序取 Top 10 | `top10.json`、`triage_top10.csv` |
| 精排 | OpenMM MIM，2.0 ns × 3 replicates；MM/GBSA GBn2 | `md_run.json`、`mmgbsa_summary.json`、`ranking.csv` |
| 评估 | ROC-AUC、BEDROC、EF、Spearman、重复性 spread | `evaluation.json`、报告与图表 |

标签只用于排名冻结后的回顾性评估，不参与对接、候选截断或 MD 决策。

## 运行环境

官方参考运行环境：Python 3.10.14、OpenMM MIM 8.0.0（CUDA）、本地 OpenMM 8.2、OpenFF Toolkit 0.18.0、openmmforcefields 0.15.1、RDKit 2026.03.1。实际复现须记录 MACA、驱动、镜像与 Python 环境，不能只写“GPU 可用”。

## 数据与模型

- CMet：5 个 PLBenchmarks 活性分子 + 64 个 DUD-E `met` 性质匹配 decoy；受体 PDB 4R1Y chain A。
- P38：DEKOIS 2.0 固定子集，24 活性 + 120 decoy；受体 PDB 1OUK chain A。
- DiffDock 与 ESM 模型由 MIM 部署提供，本仓库不分发权重。
- 数据来源、抽样规则、许可证与 SHA256 见 `data/*/README.md` 与 `data/*/sampling_log.md`。

## 复现步骤

1. 按「开始使用」配置 skill、MIM 与两个 Python 环境。
2. 核对 `data/cmet/manifest.csv`、`library.sdf`、`receptor.pdb` 的哈希。
3. 运行 `scripts/run_cmet_screening.sh`，保留完整日志与失败记录。
4. 运行分析 Notebook，或使用 `extract_reference_results.py` 查看官方参考证据。
5. P38 复用时将 `DATASET_DIR` 指向 `data/p38`，并按任务要求设置 `N_REPS=2`；不得查看结果后改样本。

## 结果与验证证据

官方 CMet 参考运行：

- 69/69 对接成功；5/5 活性进入 Top 10。
- confidence 初排 Top 5 为 4/5 活性；最终可信 Top 5 为 5/5 活性。
- 同一 Top 10 子集 ROC-AUC 由 0.7200 提升至 0.8800，ΔAUC = +0.1600；BEDROC(α=20) 由 0.1353 提升至 0.9842。
- 2 个 decoy 因 replicate spread > 5 kcal/mol 被暂扣，说明重复性检查会影响最终名单。

详见 [`results/analysis_summary.md`](results/analysis_summary.md)、[`docs/实验记录.md`](docs/实验记录.md)。

C550 本地 DiffDock 初排（2026-12-23，非 MIM，单次运行）：

- MetaX C550 本地 DiffDock v1.1（`samples_per_complex=10`、`inference_steps=20`）完成 69/69 对接，每分子 10 poses。
- 冻结规则仅按 `best_confidence` 降序（并列按 compound_id 升序）；本地 confidence 仅 2 位小数，出现 8 组共 19 分子并列（Top-5 边界 `-0.11` 三分子并列）。
- Top-5 活性 2/5、Top-10 活性 3/10；全库 ROC-AUC 0.8031、BEDROC(α=20) 0.4419、EF@5% 4.6（官方参考：0.9781 / 0.7144 / 9.20）。
- 5 个活性分子与官方秩次 Spearman ρ=0.40（n=5，精确置换 p=0.45，不显著）；单次本地运行随机性明显。
- 未执行 MM/GBSA 精排与 P38；完整口径、对照与限制见 [`docs/cmet_local_diffdock_analysis.md`](docs/cmet_local_diffdock_analysis.md)。

### GPU 实测记录

| 实验或配置 | GPU | 精度 | 输入规模 | 耗时 | 峰值显存 | 质量指标 | 日志 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 官方 CMet 参考运行 | 单卡 MetaX GPU | mixed | 69 分子对接；Top 10 × 3 × 2 ns | 全流程约 9.3 h，其中 MD 约 8.3 h | Notebook 未记录 | 初排 5/5 召回；可信 Top 5 5/5 活性 | 官方 Notebook |
| C550 本地 DiffDock 初排 | MetaX C550（sGPU 25% / 16 GB） | 默认推理（未量化） | 69 分子 × 10 poses | 冒烟 11.5 min + 全量 21.1 min（2 进程并行，稳态 35–47 s/分子） | 未采集峰值（sGPU 配额 16 GB） | 69/69 成功；Top-5 2/5、Top-10 3/10；AUC 0.8031；BEDROC 0.4419 | `results/cmet_local_diffdock/run_logs/` |

> 官方参考运行未记录峰值显存；C550 本地初排未采集峰值显存（仅记录 sGPU 配额），不填写推测值。

### Agent 工具与调用记录

| 科研步骤 | 工具/入口 | 输入与输出 | 记录 | 失败处理 |
| --- | --- | --- | --- | --- |
| 全库对接 | `batch_diffdock.py` + DiffDock MIM | SDF/PDB → poses CSV/SDF | 官方 Notebook | 保留失败分子，不用标签替换 |
| MD | `run_md_windows.py` + OpenMM MIM | solvated PDB/XML → 窗口 PDB | 官方 Notebook | 断点续跑，核对 CUDA 平台 |
| 重打分 | `compute_mmgbsa.py`、`pool_replicates.py` | 轨迹 → ΔG/排名 | 官方 Notebook | spread 超阈值暂扣 |
| 证据整理 | `extract_reference_results.py` | Notebook → CSV/PNG | 本仓库 `results/` | 仅提取，不重算科学结果 |
| 本地全库初排（C550） | 本地 DiffDock v1.1（SSH 到 C550，双进程） | `library.sdf`/`receptor.pdb` → 69×10 poses + confidence CSV | `results/cmet_local_diffdock/run_logs/` | `samples failed` 由 DiffDock 继续采样；最终 69/69、10 poses |
| 初排评估与作图 | OpenScience 工作区（`.openscience/skills/cmet-local-screening`）+ `evaluate_cmet_local.py`、`make_cmet_local_figures.py` | confidence CSV + manifest + 官方参考 → triage/metrics/SVG | `results/cmet_local_diffdock/metrics.json` | OpenScience CLI 遇 Write 工具 Win32 error 5 与云端凭据同步 502，评估/报告由主会话直接落盘 |

### 组内复现与展示

- 复现人：待填写。
- 复现版本：待填写实际 commit。
- 当前展示材料：`results/figures/` 与 `results/analysis_summary.md`。

## 局限与后续计划

- 当前结果是固定小样本的回顾性计算验证，不代表全量 DUD-E/DEKOIS 或前瞻药效。
- MM/GBSA 未包含构象熵，绝对 ΔG 不等于实验结合自由能。
- 官方参考运行不是本轮 C550 独立复现；需在 MIM 可用后补本机日志、峰值显存与 P38 结果。
- C550 本地初排仅单次运行且未固定随机种子；confidence 只保留 2 位小数（19 分子并列），Top-5 活性在 2/5–3/5 间受 tie-break 影响；与官方秩一致性不显著（ρ=0.40, n=5, p≈0.45），不能作为复现官方排名的证据。
- 下一步优先：固定种子重复本地初排并保存全精度 confidence；随后完成 Top-10 的 MM/GBSA 精排与 P38 全库初排，再考虑 Top-N 或介电常数敏感性分析。

## 许可证与引用

原创代码与文档采用 MulanPSL-2.0，见 [LICENSE](LICENSE)。第三方数据、模型与脚本按原有许可使用，详见 [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md)。
