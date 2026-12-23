# CMet 基础案例子集：decoy 来源与抽样日志

本目录是课题 02「AI制药：小分子药物筛选」基础任务的固定数据集（5 活性 + 64 decoy = 69 分子）。
抽样规则在查看任何预测结果之前确定并冻结；抽样脚本见 `prepare_cmet_subset.py`，
分子清单见 `manifest.csv`。

## 数据来源

| 内容 | 来源 | 许可／引用 |
| --- | --- | --- |
| 活性分子（5 个）与受体（4R1Y） | 已跑通流程的固定输入 `~/cmet_2026-12-14`；化合物与晶体结构来自 Dorsch et al. (2015) | [DOI: 10.1016/j.bmcl.2015.02.002](https://doi.org/10.1016/j.bmcl.2015.02.002)；[PDB 4R1Y](https://doi.org/10.2210/pdb4R1Y/pdb) |
| decoy 池（11,250 个） | DUD-E `met` 全量 decoy，取自 iScore 的 DUD-E 镜像 [Zenodo 14865257](https://zenodo.org/records/14865257)（`DUD-E_prepared.zip` 内的 `Decoys_prepared/met.smi`） | [CC-BY-4.0](https://creativecommons.org/licenses/by/4.0/)；Mysinger et al. (2012), [DOI: 10.1021/jm300687e](https://doi.org/10.1021/jm300687e) |

获取日期：2026-12-15。DUD-E 官网 `dude.docking.org` 连接超时、经典 DUD `dud.docking.org`
返回 503、DUDE-Z（`dudez.docking.org`）未收录 `met` 靶点，因此改用上述 Zenodo 镜像。
镜像压缩包（34.1 MB，保存在本机 `~/dud-benchmark/data/tars/`）与解冻后的 decoy 池
（不入库，位于 `../../data/raw/cmet/`）SHA256：

```
98c2184600c6bb8d39b8342a413010b730ebc677d6d82ecea4abd1ea975ea2b2  DUD-E_prepared_iscore.zip
fd011bedee8284bfd25918cba3bf1a3616d1a682c9215dce2751738f107bf933  met_decoys_full.smi  (11,250 个 decoy)
```

**版本差异说明**：DUD-E 基于 ChEMBL12（2012）构建，而本目录的 5 个活性分子来自 2015 年
发表的哒嗪酮系列，不在 DUD-E `met` 的 166 个活性分子名单中。因此本数据集的 decoy 是从
DUD-E `met` 全量 decoy 池中按这 5 个活性分子的理化性质匹配后抽取的，并非复刻某个
预先存在的 69 分子官方子集；学员复现后应重新跑一遍流程验证筛选表现。

## 固定子集抽样规则（冻结）

1. **活性分子**：`actives/` 下 5 个分子（文件名与 `_Name` 已按结构核对修正），全部为中性。
2. **性质匹配过滤**：以 5 个活性分子的性质极值构建区间——
   - 形式电荷：0（与活性分子一致；同时剔除多片段与无法解析的分子）
   - 分子量 MW：[351.3, 514.6] Da（活性分子范围 ±20 Da）
   - cLogP：[2.50, 4.70]（活性分子范围 ±0.5）
   - 氢键供体 HBD：[0, 1]；氢键受体 HBA：[4, 10]（±1）；可旋转键 RotB：[3, 9]（±1）
   - 同一规范化 SMILES 仅保留一次

   11,250 个原始 decoy 经上述条件过滤后剩 **998** 个唯一候选。
3. **固定抽样**：998 个候选按 decoy 编号（`C...`）字典序升序排序，用 `random.Random(2027)`
   执行 Fisher-Yates 洗牌，取前 **64** 个。
4. **matched_active 分配**：按标准化（z-score）MW、cLogP、HBD、HBA、RotB、TPSA 的欧氏距离，
   将每个 decoy 分配给最近的活性分子（各活性分到 1–35 个不等，仅作记录，不影响全库排序）。
5. **3D 构象生成**：对 64 个 decoy 用 RDKit `ETKDGv3`（`randomSeed=2027`）嵌入构象，
   再用 `MMFF94s` 优化（最多 500 步），保留显式氢；64 个分子全部成功，无 UFF 回退或失败。

## 交付文件校验（SHA256）

```
52b4a7ffea9e6d2729c25c80d11c3edf0cf4a83861b5ab6e4bafcade02e5f1fe  library.sdf      (5 活性 + 64 decoy = 69 分子)
535387567c7300bbf45d74609cb7235e57900ef8565056f6b77bfc33e6c86aaf  manifest.csv
00e75797a91e7c04a33cb2fbb2a202bd05414ebf9154b14d5e60bbefb8e3c76b  decoys/*.sdf 合并哈希（按文件名排序后拼接各文件 sha256sum 输出再求 sha256）
```

## 质量检查记录（RDKit 2024.03.2）

- `library.sdf` 共 69 个分子，全部可解析，前 5 个为活性分子，后 64 个为 decoy；
  分子名与 `manifest.csv` 的 `molecule_id` 一一对应，无重复。
- 64 个 decoy 均为中性：MW 372.5–512.6 Da（中位 475.0）；cLogP 2.6–4.7（中位 3.8）；
  HBA 4–10（中位 7）；RotB 3–9（中位 5）。
- 候选池 998 个 decoy 与 5 个活性分子的 Morgan 指纹（radius=2, 2048 bits）
  最高 Tanimoto 相似度为 **0.287**，无潜在活性类似物混入。
- 连续运行两次 `prepare_cmet_subset.py`，`library.sdf`、`manifest.csv` 及全部
  `decoys/*.sdf` 的 SHA256 完全一致。

## 复现

```bash
cd topics/02-molecular-screening/materials/cmet
python3 prepare_cmet_subset.py   # 需 rdkit、numpy；重新生成 decoys/、library.sdf 与 manifest.csv
```
