# P38 进阶挑战固定子集：来源与处理日志

本目录是课题 02「AI制药：小分子药物筛选」进阶任务的组委会固定数据集。
抽样规则在查看任何预测结果之前确定并冻结；抽样脚本与规则见
`prepare_p38_subset.py`，分子清单见 `manifest.csv`。

## 数据来源

| 内容 | 来源 | 获取日期 |
| --- | --- | --- |
| 活性分子（40 个） | DEKOIS 2.0 `ligands/P38-alpha.sdf.gz`（[下载页](https://uni-tuebingen.de/fakultaeten/mathematisch-naturwissenschaftliche-fakultaet/fachbereiche/pharmaziebiochemie/teilbereich-pharmazie-pharmazeutisches-institut/pharmazeutische-chemie/prof-dr-f-boeckler/dekois/)，ligands.zip） | 2026-12-14 |
| decoy（1200 个） | DEKOIS 2.0 `P38-alpha_Celling-v1.12_decoyset.sdf.gz`（同上，decoys part 2，H–P 分卷） | 2026-12-14 |
| 受体结构 | [DEKOIS2.0 for KarmaDock（Zenodo 8131256）](https://zenodo.org/records/8131256) 的 `DEKOIS2/p38-alpha/protein/`（受体随 DEKOIS 基准套件分发，原始 PDB 编号 **1OUK**） | 2026-12-14 |

原始下载压缩包（不入库，位于 `../../data/downloads/`）SHA256：

```
99bfbeabc9e1b256c3fe7bb5b4276c67f9f913fb44a35cfadc560c10ea7e8b31  decoys_part_2.zip   (DEKOIS 官方, 39.2 MB)
f80567a89d7ec3ef3d04ad3f6089230c5a02dd0f61f2e32f3addbd0f58696019  ligands.zip         (DEKOIS 官方, 2.8 MB)
b5be05498d52fa01b167706be45ba0721b99494bb1aeba3e92f38ddf3f54333a  DEKOIS2_karmadock.zip (Zenodo, 89.5 MB)
```

解冻后的全量原始文件（不入库，位于 `../../data/raw/p38/`）SHA256：

```
2440dfedccb259e9be62a7c6df22058972bccfefb6c913094a5393123e633daa  dekois_p38_actives_full.sdf  (40 分子)
d4e1fce4eff9d4a121aca3300334aa180d92f590ce8d1904c255ca1d04551432  dekois_p38_decoys_full.sdf   (1200 分子)
```

## 受体信息

- 原始 PDB 编号：**1OUK**（P38 MAP kinase alpha 与 2-吡啶基咪唑抑制剂复合物，2.50 Å）。
- 链：单链 A（残基 GLU 4 – PRO 351，5590 个原子，Maestro 导出，已含极性氢）。
- 晶体配体：已从受体文件中分离，随套件提供 `p38_crystal_ligand.mol2`（分子名 1OUK），仅作结合位点参考，不参与筛选。
- 处理：受体 PDB 原样分发，未做进一步加工；DiffDock/MD 所需的具体准备（去水、加氢、补缺失原子等）由学员按任务一冻结的统一协议完成并记录。

## 固定子集抽样规则（冻结）

1. **活性分子**：40 个活性按分子名（BindingDB ID）字典序升序排序，取前 **24** 个。
2. **decoy**：1200 个 decoy（ZINC ID）按分子名字典序升序排序后，用 `random.Random(2027)` 执行
   Fisher-Yates 洗牌（洗牌实现不依赖 Python 内部 `list.sort` 之外的随机源），按洗牌后顺序
   依次发给 24 个活性分子，每个活性分 **5** 个，共 **120** 个；分在同一活性名下的 decoy
   记录在 `manifest.csv` 的 `matched_active` 列。
3. 抽样只使用分子名与固定种子，不使用任何结构预测或对接结果信息。

## 交付文件校验（SHA256）

```
f5463dbbe091c23dbcaabf6818d3d555a1d9611335dd9c163087cbcf9106b956  library.sdf                  (24 活性 + 120 decoy = 144 分子)
2f9df1ee49400c44b24f127714e86fa5da4faae7f59c3fd33ed3b1d7334f8ec2  manifest.csv
08a39c7620de970ad95f8fcc2b7eb6fe8db601991e04c902249e44870ecfb332  p38_receptor.pdb             (链 A, 1OUK)
fc1b5561bbeac6d378b8f1631204ae637733460d0ce20bf65cd88571ba5f7df5  p38_crystal_ligand.mol2      (1OUK 晶体配体, 参考用)
```

## 质量检查记录（RDKit 2024.03.2）

- 144 个分子全部可解析，无重复分子名，无多片段结构。
- 重原子数 19–37（中位 26）；分子量 251–507 Da（中位 358）。
- 形式电荷分布：中性 127、+1 价 15、−1 价 2。
- 活性/decoy 名单无重叠（BDB 系与 ZINC 系 ID 天然区分，抽样脚本含断言）。

## 复现

```bash
cd topics/02-molecular-screening/materials/p38
python3 prepare_p38_subset.py   # 需 rdkit；重新生成 library.sdf 与 manifest.csv
```

重复运行得到的 `library.sdf` SHA256 应为
`f5463dbbe091c23dbcaabf6818d3d555a1d9611335dd9c163087cbcf9106b956`。
