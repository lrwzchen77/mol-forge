# 第三方材料与许可记录

本仓库新增的原创代码及相关文档采用木兰宽松许可证第 2 版（MulanPSL-2.0），完整条款见 [LICENSE](LICENSE)。第三方材料按各自许可证或使用条款处理，不因收录到本仓库而变更许可。

使用第三方代码、讲义、图片、数据、模型或其他材料时，在下表逐项登记。直接分发的材料需保留原有版权、许可证及免责声明；只提供外部链接时注明获取和使用条件。无法确认共享权限的材料先提供合法来源入口，不复制上传。

| 材料／组件名称 | 类型与版本 | 官方来源链接 | 许可证／使用条款 | 使用方式及仓库位置 | 应保留的声明／引用 |
| --- | --- | --- | --- | --- | --- |
| MetaX LifeScience Toolkit | `hit-screening-diffdock-mmgbsa`、`mmgbsa-binding-affinity`、DiffDock/OpenMM MIM skills | https://github.com/MetaX-MACA/metax-lifescience-toolkit | 代码 Apache-2.0；skills/文档 CC-BY-4.0（以各目录 LICENSE 为准） | 运行脚本位于 `scripts/`，部分路径按本仓库布局调整；项目 skills 原样收录于 `.openscience/skills/{diffdock-mim,hit-screening-diffdock-mmgbsa,mmgbsa-binding-affinity}/` | 保留上游版权与 NOTICE；引用 MetaX-MACA/metax-lifescience-toolkit |
| CMet 活性分子与 4R1Y 受体 | 5 个 PLBenchmarks 活性分子；PDB 4R1Y | https://doi.org/10.1016/j.bmcl.2015.02.002 ；https://doi.org/10.2210/pdb4R1Y/pdb | 按论文、PDB 与 PLBenchmarks 原始条款使用 | `data/cmet/` | 引用 Dorsch et al. (2015) 与 PDB 4R1Y |
| DUD-E `met` decoy | Zenodo 14865257 镜像，固定抽取 64 个 | https://zenodo.org/records/14865257 | CC-BY-4.0；仅研究使用，具体以来源条款为准 | `data/cmet/decoys/`、`library.sdf` | 引用 Mysinger et al. (2012), DOI 10.1021/jm300687e；保留抽样日志 |
| DEKOIS 2.0 P38 | 24 活性 + 120 decoy 固定子集；PDB 1OUK | https://uni-tuebingen.de/.../dekois/ ；https://zenodo.org/records/8131256 | 按 DEKOIS 官方与 Zenodo 原始条款使用；公开再分发前需复核 | `data/p38/` | 引用 DEKOIS 2.0 与原始 PDB 1OUK；保留抽样日志 |
| DiffDock / ESM 模型权重 | DiffDock-L v1.1 与 ESM2 权重 | https://github.com/gcorso/DiffDock | 权重不随本仓库分发；由 MIM 部署按上游条款提供 | 仅通过 MIM 服务调用 | 部署时保留上游模型许可与引用 |
| OpenMM / OpenFF / AmberTools | MD 与 MM/GBSA 依赖 | https://openmm.org/ ；https://openff.org/ ；https://ambermd.org/ | 各组件原有开源许可 | 环境依赖，不在仓库分发二进制 | 在环境中保留对应许可证 |

补充依赖文件（如 `requirements.txt`、`pyproject.toml` 或锁文件）时记录实际版本；本表重点注明直接引入、修改或再分发的第三方内容，以及数据和模型的特殊使用条件。表中无条目时仍须检查实际使用的材料，不能据此推断其可自由分发。
