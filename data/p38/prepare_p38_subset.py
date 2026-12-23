#!/usr/bin/env python3
"""从 DEKOIS 2.0 P38-alpha 全量数据集中按固定规则抽取进阶挑战固定子集（24 活性 + 120 decoy）。

抽样规则（在查看任何预测结果之前确定并冻结）：
1. 活性分子：将 40 个活性分子按分子名（BindingDB ID）字典序升序排序，取前 24 个。
2. decoy：将 1200 个 decoy（ZINC ID）按分子名字典序升序排序后，用
   random.Random(2027) 做 Fisher-Yates 洗牌，按洗牌后的顺序依次分给 24 个活性分子，
   每个活性分子分 5 个，共 120 个；同一活性分到的 decoy 记录在其名下（matched_active）。

输入（DEKOIS 2.0 原始文件，见 sampling_log.md 的下载记录）：
- actives_full.sdf  : 40 个活性分子
- decoys_full.sdf   : 1200 个 decoy

输出（本目录下）：
- library.sdf       : 144 个分子的合并 SDF（活性在前，decoy 在后）
- manifest.csv      : 每个分子的编号、角色、来源、哈希、性质
"""

import csv
import hashlib
import random
import sys
from pathlib import Path

from rdkit import Chem
from rdkit import RDLogger

RDLogger.DisableLog("rdApp.*")

SEED = 2027
N_ACTIVE = 24
DECOYS_PER_ACTIVE = 5

RAW = Path(__file__).resolve().parent.parent.parent / "data" / "raw" / "p38"
OUT = Path(__file__).resolve().parent

ACTIVES_FULL = RAW / "dekois_p38_actives_full.sdf"
DECOYS_FULL = RAW / "dekois_p38_decoys_full.sdf"


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_sdf(path: Path):
    suppl = Chem.SDMolSupplier(str(path), removeHs=False, sanitize=True)
    mols = []
    for mol in suppl:
        if mol is None:
            raise ValueError(f"{path} 中存在无法解析的分子")
        name = mol.GetProp("_Name").strip()
        mols.append((name, mol))
    return mols


def main():
    actives_all = load_sdf(ACTIVES_FULL)
    decoys_all = load_sdf(DECOYS_FULL)
    assert len(actives_all) == 40, f"活性分子数应为 40，实际 {len(actives_all)}"
    assert len(decoys_all) == 1200, f"decoy 数应为 1200，实际 {len(decoys_all)}"

    # 固定规则 1：活性分子按名字典序取前 24
    actives_all.sort(key=lambda x: x[0])
    actives = actives_all[:N_ACTIVE]

    # 固定规则 2：decoy 排序后用固定种子洗牌，依次发牌
    decoys_all.sort(key=lambda x: x[0])
    shuffled = [name for name, _ in decoys_all]
    rng = random.Random(SEED)
    for i in range(len(shuffled) - 1, 0, -1):
        j = rng.randrange(i + 1)
        shuffled[i], shuffled[j] = shuffled[j], shuffled[i]
    decoy_pool = dict(decoys_all)
    dealt = {}  # decoy name -> matched active
    pos = 0
    for active_name, _ in actives:
        for k in range(DECOYS_PER_ACTIVE):
            d = shuffled[pos]
            dealt[d] = active_name
            pos += 1
    selected_decoys = shuffled[: pos]

    # 活性与 decoy 不应重名；decoy 之间不应重复
    active_names = {n for n, _ in actives}
    assert not (active_names & set(selected_decoys)), "活性与 decoy 名单重叠"
    assert len(set(selected_decoys)) == len(selected_decoys), "decoy 名单内部重复"

    # 写合并 SDF 与清单
    writer = Chem.SDWriter(str(OUT / "library.sdf"))
    rows = []
    for name, mol in actives:
        writer.write(mol)
        rows.append({
            "molecule_id": name,
            "role": "active",
            "matched_active": "",
            "ic50_nm": mol.GetProp("IC50_in_nM").strip()
            if mol.HasProp("IC50_in_nM") else "",
            "source": "DEKOIS 2.0 P38-alpha ligands (BindingDB)",
        })
    for name in selected_decoys:
        mol = decoy_pool[name]
        writer.write(mol)
        rows.append({
            "molecule_id": name,
            "role": "decoy",
            "matched_active": dealt[name],
            "ic50_nm": "",
            "source": "DEKOIS 2.0 P38-alpha decoyset (ZINC)",
        })
    writer.close()

    lib_hash = sha256(OUT / "library.sdf")
    with open(OUT / "manifest.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=[
            "molecule_id", "role", "matched_active", "ic50_nm", "source"])
        w.writeheader()
        w.writerows(rows)

    n_act = sum(1 for r in rows if r["role"] == "active")
    n_dec = sum(1 for r in rows if r["role"] == "decoy")
    print(f"活性 {n_act} + decoy {n_dec} = {len(rows)} 分子")
    print(f"library.sdf sha256: {lib_hash}")
    print(f"活性名单: {', '.join(n for n, _ in actives)}")
    for active_name, _ in actives:
        ds = [d for d, a in dealt.items() if a == active_name]
        print(f"  {active_name}: {', '.join(sorted(ds))}")


if __name__ == "__main__":
    sys.exit(main())
