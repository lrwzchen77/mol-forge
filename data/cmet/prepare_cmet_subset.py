#!/usr/bin/env python3
"""从 DUD-E met 全量 decoy 池中按固定规则抽取 CMet 基础案例子集（5 活性 + 64 decoy）。

抽样规则（在查看任何预测结果之前确定并冻结）：
1. 活性分子：使用本目录 actives/ 下已修正名称的 5 个活性分子（按文件名排序）。
2. decoy 性质匹配：以 5 个活性分子的理化性质区间构建过滤条件——
   形式电荷为 0（与全部活性分子一致）、分子量 ±20 Da、cLogP ±0.5、
   HBD 在活性分子范围内、HBA 与可旋转键数在活性分子范围 ±1 内；
   仅保留 RDKit 可解析、单片段、规范化 SMILES 唯一的 decoy。
3. 固定抽样：将候选 decoy 按编号（C...）字典序升序排序，用
   random.Random(2027) 做 Fisher-Yates 洗牌，取前 64 个。
4. matched_active：按标准化理化性质（MW、cLogP、HBD、HBA、RotB、TPSA）
   的欧氏距离，将每个 decoy 归入最近的活性分子。
5. 3D 构象：对抽中的 decoy 用 RDKit ETKDGv3（randomSeed=2027）嵌入构象，
   优先用 MMFF94s 优化（无参数时回退 UFF），保留显式氢写入 SDF。

输入：
- actives/*.sdf                  : 5 个活性分子（见 README.md 的入库修正说明）
- ../../../data/raw/cmet/met_decoys_full.smi : DUD-E met 全量 decoy（11,250 个）

输出（本目录下）：
- decoys/<decoy_id>.sdf : 64 个 decoy 的独立 3D SDF
- library.sdf           : 69 个分子的合并 SDF（前 5 为活性，后 64 为 decoy）
- manifest.csv          : 每个分子的编号、角色、匹配活性、IC50、性质与来源
"""

import csv
import hashlib
import random
import sys
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit import RDLogger
from rdkit.Chem import AllChem, Descriptors, rdMolDescriptors

RDLogger.DisableLog("rdApp.*")

SEED = 2027
N_DECOYS = 64
MW_TOL = 20.0
LOGP_TOL = 0.5
COUNT_TOL = 1

OUT = Path(__file__).resolve().parent
RAW = OUT.parent.parent / "data" / "raw" / "cmet" / "met_decoys_full.smi"
DECOYS_DIR = OUT / "decoys"


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def mol_features(mol: Chem.Mol) -> dict:
    return {
        "mw": Descriptors.MolWt(mol),
        "clogp": Descriptors.MolLogP(mol),
        "hbd": rdMolDescriptors.CalcNumHBD(mol),
        "hba": rdMolDescriptors.CalcNumHBA(mol),
        "rotb": rdMolDescriptors.CalcNumRotatableBonds(mol),
        "tpsa": rdMolDescriptors.CalcTPSA(mol),
        "charge": Chem.GetFormalCharge(mol),
    }


def load_actives():
    actives = []
    for sdf in sorted((OUT / "actives").glob("*.sdf")):
        mols = [m for m in Chem.SDMolSupplier(str(sdf), removeHs=False) if m is not None]
        assert len(mols) == 1, f"{sdf} 应只含 1 个分子"
        mol = Chem.RemoveHs(mols[0])
        name = sdf.stem
        assert mol.GetProp("_Name") == name
        ic50 = name.rsplit("_", 2)[1]
        actives.append((name, ic50, mols[0], mol_features(mol)))
    assert len(actives) == 5, f"活性分子数应为 5，实际 {len(actives)}"
    return actives


def filter_decoy_pool(actives):
    charges = {f["charge"] for _, _, _, f in actives}
    assert len(charges) == 1, "5 个活性分子形式电荷应一致"
    charge = charges.pop()
    mw_lo = min(f["mw"] for _, _, _, f in actives) - MW_TOL
    mw_hi = max(f["mw"] for _, _, _, f in actives) + MW_TOL
    lp_lo = min(f["clogp"] for _, _, _, f in actives) - LOGP_TOL
    lp_hi = max(f["clogp"] for _, _, _, f in actives) + LOGP_TOL
    hbd_lo = min(f["hbd"] for _, _, _, f in actives)
    hbd_hi = max(f["hbd"] for _, _, _, f in actives)
    hba_lo = min(f["hba"] for _, _, _, f in actives) - COUNT_TOL
    hba_hi = max(f["hba"] for _, _, _, f in actives) + COUNT_TOL
    rot_lo = min(f["rotb"] for _, _, _, f in actives) - COUNT_TOL
    rot_hi = max(f["rotb"] for _, _, _, f in actives) + COUNT_TOL

    pool, seen = [], set()
    n_total = 0
    for line in RAW.read_text().splitlines():
        if not line.strip():
            continue
        n_total += 1
        smi, decoy_id = line.split()
        mol = Chem.MolFromSmiles(smi)
        if mol is None or len(Chem.GetMolFrags(mol)) != 1:
            continue
        canon = Chem.MolToSmiles(mol)
        if canon in seen:
            continue
        feat = mol_features(mol)
        if feat["charge"] != charge:
            continue
        if not (mw_lo <= feat["mw"] <= mw_hi and lp_lo <= feat["clogp"] <= lp_hi):
            continue
        if not (hbd_lo <= feat["hbd"] <= hbd_hi):
            continue
        if not (hba_lo <= feat["hba"] <= hba_hi and rot_lo <= feat["rotb"] <= rot_hi):
            continue
        seen.add(canon)
        pool.append((decoy_id, mol, feat))
    pool.sort(key=lambda x: x[0])
    return n_total, pool, (mw_lo, mw_hi, lp_lo, lp_hi, hbd_lo, hbd_hi, hba_lo, hba_hi, rot_lo, rot_hi)


def assign_matched_active(decoy_feat, actives):
    keys = ["mw", "clogp", "hbd", "hba", "rotb", "tpsa"]
    mat = np.array([[f[k] for k in keys] for _, _, _, f in actives], dtype=float)
    mean, std = mat.mean(axis=0), mat.std(axis=0)
    std[std == 0] = 1.0
    dvec = (np.array([decoy_feat[k] for k in keys]) - mean) / std
    dists = np.linalg.norm((mat - mean) / std - dvec, axis=1)
    return actives[int(np.argmin(dists))][0]


def embed_3d(mol: Chem.Mol):
    work = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = SEED
    if AllChem.EmbedMolecule(work, params) != 0:
        raise RuntimeError("ETKDGv3 构象嵌入失败")
    try:
        if AllChem.MMFFHasAllMoleculeParams(work):
            AllChem.MMFFOptimizeMolecule(work, mmffVariant="MMFF94s", maxIters=500)
            return work, "ETKDGv3+MMFF94s"
        AllChem.UFFOptimizeMolecule(work, maxIters=500)
        return work, "ETKDGv3+UFF"
    except Exception:
        return work, "ETKDGv3(unoptimized)"


def main():
    assert RAW.exists(), f"缺少原始 decoy 文件: {RAW}"
    actives = load_actives()
    n_total, pool, bounds = filter_decoy_pool(actives)
    assert len(pool) >= N_DECOYS, f"候选池不足: {len(pool)}"

    shuffled = list(pool)
    rng = random.Random(SEED)
    for i in range(len(shuffled) - 1, 0, -1):
        j = rng.randrange(i + 1)
        shuffled[i], shuffled[j] = shuffled[j], shuffled[i]
    selected = shuffled[:N_DECOYS]
    assert len({d for d, _, _ in selected}) == N_DECOYS

    DECOYS_DIR.mkdir(exist_ok=True)
    for old in DECOYS_DIR.glob("*.sdf"):
        old.unlink()

    rows = []
    lib_writer = Chem.SDWriter(str(OUT / "library.sdf"))
    for name, ic50, mol, feat in actives:
        lib_mol = Chem.Mol(mol)
        lib_mol.SetProp("_Name", name)
        lib_mol.SetProp("role", "active")
        lib_mol.SetProp("ic50_nm", ic50)
        lib_writer.write(lib_mol)
        rows.append({
            "molecule_id": name,
            "role": "active",
            "matched_active": "",
            "ic50_nm": ic50,
            **{k: f"{feat[k]:.2f}" if isinstance(feat[k], float) else feat[k]
               for k in ("mw", "clogp", "hbd", "hba", "rotb", "charge")},
            "source": "Dorsch et al. 2015 (PMID 25736998) / PLB",
        })

    method_counts = {}
    for decoy_id, mol, feat in selected:
        mol3d, method = embed_3d(mol)
        method_counts[method] = method_counts.get(method, 0) + 1
        matched = assign_matched_active(feat, actives)
        mol3d.SetProp("_Name", decoy_id)
        decoy_path = DECOYS_DIR / f"{decoy_id}.sdf"
        w = Chem.SDWriter(str(decoy_path))
        w.write(mol3d)
        w.close()
        lib_mol = Chem.Mol(mol3d)
        lib_mol.SetProp("role", "decoy")
        lib_mol.SetProp("matched_active", matched)
        lib_mol.SetProp("ic50_nm", "")
        lib_writer.write(lib_mol)
        rows.append({
            "molecule_id": decoy_id,
            "role": "decoy",
            "matched_active": matched,
            "ic50_nm": "",
            **{k: f"{feat[k]:.2f}" if isinstance(feat[k], float) else feat[k]
               for k in ("mw", "clogp", "hbd", "hba", "rotb", "charge")},
            "source": "DUD-E met decoys (Zenodo 14865257, CC-BY-4.0)",
        })
    lib_writer.close()

    with open(OUT / "manifest.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=[
            "molecule_id", "role", "matched_active", "ic50_nm",
            "mw", "clogp", "hbd", "hba", "rotb", "charge", "source"])
        w.writeheader()
        w.writerows(rows)

    print(f"原始 decoy {n_total} 个 -> 性质匹配候选 {len(pool)} 个 -> 抽取 {N_DECOYS} 个")
    print(f"活性 {len(actives)} + decoy {len(selected)} = {len(rows)} 分子")
    print(f"性质过滤区间: MW [{bounds[0]:.1f}, {bounds[1]:.1f}], "
          f"cLogP [{bounds[2]:.2f}, {bounds[3]:.2f}], "
          f"HBD [{bounds[4]}, {bounds[5]}], HBA [{bounds[6]}, {bounds[7]}], "
          f"RotB [{bounds[8]}, {bounds[9]}]")
    print(f"3D 构象方法统计: {method_counts}")
    print(f"library.sdf sha256: {sha256(OUT / 'library.sdf')}")
    print(f"manifest.csv sha256: {sha256(OUT / 'manifest.csv')}")
    for name, ic50, _, _ in actives:
        ds = sorted(r["molecule_id"] for r in rows if r["matched_active"] == name)
        print(f"  {name} (IC50={ic50} nM): {len(ds)} decoys -> {', '.join(ds)}")


if __name__ == "__main__":
    sys.exit(main())
