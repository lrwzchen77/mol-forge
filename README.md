# AI4S 2027 · 小分子虚拟筛选漏斗复现与验证

本仓库复现并分析「DiffDock 初排 → Top 10 冻结 → OpenMM MD → MM/GBSA 精排」的小分子虚拟筛选流程。基础案例使用 CMet 固定子集（5 活性 + 64 decoy，PDB 4R1Y），进阶案例使用 P38 固定子集（24 活性 + 120 decoy，PDB 1OUK）。

> 当前状态：官方 CMet 已执行结果已整理为可核查 CSV 和图表；本轮未重新运行 C550。P38 全库对接与两条独立轨迹的精排待 MIM 服务可用后执行。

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
│   └── extract_reference_results.py
├── results/                # 官方参考运行的关键 CSV、8 张图与分析摘要
├── docs/实验记录.md
├── docs/环境与卡点记录.md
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

### GPU 实测记录

| 实验或配置 | GPU | 精度 | 输入规模 | 耗时 | 峰值显存 | 质量指标 | 日志 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 官方 CMet 参考运行 | 单卡 MetaX GPU | mixed | 69 分子对接；Top 10 × 3 × 2 ns | 全流程约 9.3 h，其中 MD 约 8.3 h | Notebook 未记录 | 初排 5/5 召回；可信 Top 5 5/5 活性 | 官方 Notebook |

> 本轮未获取本机峰值显存或独立复现耗时，不填写推测值。

### Agent 工具与调用记录

| 科研步骤 | 工具/入口 | 输入与输出 | 记录 | 失败处理 |
| --- | --- | --- | --- | --- |
| 全库对接 | `batch_diffdock.py` + DiffDock MIM | SDF/PDB → poses CSV/SDF | 官方 Notebook | 保留失败分子，不用标签替换 |
| MD | `run_md_windows.py` + OpenMM MIM | solvated PDB/XML → 窗口 PDB | 官方 Notebook | 断点续跑，核对 CUDA 平台 |
| 重打分 | `compute_mmgbsa.py`、`pool_replicates.py` | 轨迹 → ΔG/排名 | 官方 Notebook | spread 超阈值暂扣 |
| 证据整理 | `extract_reference_results.py` | Notebook → CSV/PNG | 本仓库 `results/` | 仅提取，不重算科学结果 |

### 组内复现与展示

- 复现人：待填写。
- 复现版本：待填写实际 commit。
- 当前展示材料：`results/figures/` 与 `results/analysis_summary.md`。

## 局限与后续计划

- 当前结果是固定小样本的回顾性计算验证，不代表全量 DUD-E/DEKOIS 或前瞻药效。
- MM/GBSA 未包含构象熵，绝对 ΔG 不等于实验结合自由能。
- 官方参考运行不是本轮 C550 独立复现；需在 MIM 可用后补本机日志、峰值显存与 P38 结果。
- 下一步优先完成 P38 全库初排与 Top 10 双重复精排，再考虑 Top-N 或介电常数敏感性分析。

## 许可证与引用

原创代码与文档采用 MulanPSL-2.0，见 [LICENSE](LICENSE)。第三方数据、模型与脚本按原有许可使用，详见 [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md)。
