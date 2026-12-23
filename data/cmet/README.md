# CMet 基础案例数据集（5 活性 + 64 decoy）

课题 02 基础任务的 CMet（c-Met / HGFR）固定筛选子集：
**5 个活性分子 + 64 个 DUD-E `met` decoy，共 69 个分子**，以及受体结构 **PDB 4R1Y**。
活性分子与受体整理自已跑通流程的输入（源目录 `~/cmet_2026-12-14`）；64 个 decoy
从 DUD-E `met` 全量 decoy 池中按固定性质匹配规则与随机种子抽取，规则、来源与全部
哈希见 [sampling_log.md](sampling_log.md)。

## 文件说明

| 文件 | 内容 |
| --- | --- |
| `library.sdf` | 筛选分子库：69 个分子的合并 SDF（前 5 为活性，后 64 为 decoy，均含显式氢与 `role`/`ic50_nm` 标签），供 DiffDock 批量对接 |
| `manifest.csv` | 分子清单：`molecule_id`、`role`（active/decoy）、`matched_active`、`ic50_nm`、理化性质（MW、cLogP、HBD、HBA、RotB、电荷）与 `source` |
| `actives/*.sdf` | 5 个活性分子的 3D 构象（Schrodinger Suite 2022-3 LigPrep/Epik + Glide 输出），保留 Glide 评分等原始属性字段 |
| `decoys/*.sdf` | 64 个 decoy 的独立 3D 构象（RDKit ETKDGv3 + MMFF94s，固定种子生成） |
| `receptor.pdb` | 受体结构：PDB **4R1Y** 链 A（c-Met 与哒嗪酮类抑制剂复合物，2.00 Å），Maestro 导出，含 ACE/NME 末端封端与 3 个结晶水；晶体配体已移除 |
| `prepare_cmet_subset.py` | 固定抽样与 3D 构象生成脚本，可复现 `decoys/`、`library.sdf` 与 `manifest.csv` |
| `sampling_log.md` | decoy 来源（Zenodo 14865257，CC-BY-4.0）、抽样规则、质量检查与文件哈希 |
| `raw/plb/ligands.yml` | 活性分子元数据：ChEMBL 编号、IC50（nM）、显式氢 SMILES、文献 DOI |
| `raw/plb/ligands.sdf` | 5 个活性分子的合并 SDF（LigPrep/Glide 输出，名称与结构一致） |
| `raw/plb/protein.pdb` | 与 `receptor.pdb` 完全相同的受体文件（SHA256 一致） |

## 活性分子清单

IC50 取自 Dorsch et al. (2015)（[DOI: 10.1016/j.bmcl.2015.02.002](https://doi.org/10.1016/j.bmcl.2015.02.002)）。
Glide gscore 为源数据中附带的参考对接分数，仅供对照，不等于 DiffDock confidence。

| `molecule_id` | IC50 (nM) | Glide gscore | 文件 SHA256（修正后） |
| --- | --- | --- | --- |
| `lig_CHEMBL3402761_1_21` | 1 | -8.76 | `70da8e3d40eb8f243def571b0837febbeb1fd3a88d1e72dc42ecb78f24895c04` |
| `lig_CHEMBL3402754_40_14` | 40 | -8.99 | `35354e125ec7371162d42be636487e1d7ca1224d99c4449e13271e23f3643325` |
| `lig_CHEMBL3402745_200_5` | 200 | -10.91 | `4e2faf9ab7dc058f1a15fa59e703834dd232f5261198f7c605e95c056527eaf7` |
| `lig_CHEMBL3402744_300_4` | 300 | -10.71 | `3dfc8ecd90d949749c1936d9aa2829316022610d2f61f50c1024d836bdce5815` |
| `lig_CHEMBL3402749_500_9` | 500 | -8.38 | `fa205dc8a0e4aa80c04baf5684489a7044d779eb737d5bf63ee1ae3f9d6dd0fe` |

受体与原始合并文件 SHA256：

```
155ec32941a9082dbdbbfde460ff97c88d4fe7e100e9a9577edb5a9e7b6467ae  receptor.pdb
155ec32941a9082dbdbbfde460ff97c88d4fe7e100e9a9577edb5a9e7b6467ae  raw/plb/protein.pdb
b57cd55063680f4c377a58f28f64b5d4ff17731633e7732fa7f4a30ba945b882  raw/plb/ligands.sdf
20fc4d9a813aada4c8a392083cea994a8ffe973400c632cfab2d2c7bda3d0a4b  raw/plb/ligands.yml
52b4a7ffea9e6d2729c25c80d11c3edf0cf4a83861b5ab6e4bafcade02e5f1fe  library.sdf
535387567c7300bbf45d74609cb7235e57900ef8565056f6b77bfc33e6c86aaf  manifest.csv
```

> **关于子集构成**：5 个活性分子来自 2015 年文献，晚于 DUD-E 的构建时间（基于 ChEMBL12），
> 因此 64 个 decoy 是从 DUD-E `met` 全量 11,250 个 decoy 中按这 5 个活性分子的理化性质
> 匹配后固定抽取的（候选池 998 个，最高 Tanimoto 相似度 0.287），并非复刻预先存在的
> 69 分子子集；首次使用请完整跑一遍基础流程验证筛选表现。

## 入库修正说明

源目录 `actives/*.sdf` 的文件名（及 SDF 首行 `_Name`）与实际 3D 结构存在循环错位
（如原 `lig_CHEMBL3402761_1_21.sdf` 内的结构实为 `lig_CHEMBL3402749_500_9`）。
入库时已按 `raw/plb/ligands.yml` 中的 SMILES 逐一核对 3D 结构，修正文件名与 `_Name`；
原子坐标及全部 Glide/Epik 属性字段均未改动，`raw/plb/` 与 `receptor.pdb` 保持原样。

## 使用约定（与课题 README 的基础任务对应）

1. 对 `library.sdf` 全库（69 分子）运行 DiffDock 初排，按 confidence 取 Top 10 并冻结。
2. `actives/*.sdf` 附带 Glide/Epik 属性字段，`library.sdf` 附带 `role`/`ic50_nm` 标签；若下游工具对 SDF 字段敏感，可仅提取坐标与 `_Name` 生成纯净输入。
3. 受体 PDB 已含极性氢与末端封端，并保留 3 个结晶水；DiffDock/MD 前是否去水、补原子或重新加氢，按任务一冻结的统一协议执行并记录。
