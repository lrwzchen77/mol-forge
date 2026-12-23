import csv
import json
import os
import subprocess
import time
from concurrent.futures import ThreadPoolExecutor
from datetime import date
from pathlib import Path

RUN_DIR = Path(os.environ.get("RUN_DIR", Path(__file__).resolve().parents[1] / "runs/cmet"))
TOOLKIT = Path(os.environ["TOOLKIT_DIR"])
MMGBSA_DIR = TOOLKIT / "workflows/small_molecule_drug_design/mmgbsa-binding-affinity/scripts"
TOP_N = int(os.environ.get("TOP_N", "10"))
N_REPS = int(os.environ.get("N_REPS", "3"))
N_WINDOWS = int(os.environ.get("N_WINDOWS", "20"))
WORKERS = int(os.environ.get("SCORE_WORKERS", "4"))
PY = os.environ.get("MMGBSA_PY", "python3")
ENV = dict(os.environ, OMP_NUM_THREADS="1")


def run_one_rescore(task):
    cid, rep = task
    comp_dir = RUN_DIR / "compounds" / cid
    rep_dir = comp_dir / f"rep{rep}"
    skip_windows = max(1, N_WINDOWS // 10)
    frames = [rep_dir / "frames" / f"window_{w:02d}.pdb" for w in range(skip_windows + 1, N_WINDOWS + 1)]
    for f in frames:
        if not f.exists():
            raise FileNotFoundError(f"Missing frame: {f}")
    summary_path = rep_dir / "mmgbsa_summary.json"
    if summary_path.exists():
        print(f"[{cid} rep{rep}] already scored, skipping", flush=True)
        return
    log_path = rep_dir / "mmgbsa.log"
    cmd = [
        PY, str(MMGBSA_DIR / "compute_mmgbsa.py"),
        "--topology", str(comp_dir / "complex_solvated.pdb"),
        "--trajectory", *[str(f) for f in frames],
        "--ligand_sdf", str(comp_dir / "ligand.sdf"),
        "--ligand_resname", "UNL",
        "--skip_ns", "0",
        "--stride", "1",
        "--solute_dielectric", "1.0",
        "--charge_method", "am1bcc",
        "--platform", "CPU",
        "--output_dir", str(rep_dir),
    ]
    t0 = time.time()
    with open(log_path, "w") as logf:
        subprocess.run(cmd, env=ENV, stdout=logf, stderr=subprocess.STDOUT, check=True)
    print(f"[{cid} rep{rep}] scored in {time.time() - t0:.1f}s", flush=True)


def main():
    compounds = json.loads((RUN_DIR / f"top{TOP_N}.json").read_text())
    tasks = [(cid, rep) for cid in compounds for rep in range(1, N_REPS + 1)]
    with ThreadPoolExecutor(max_workers=WORKERS) as ex:
        list(ex.map(run_one_rescore, tasks))

    ranking_path = RUN_DIR / "ranking.csv"
    subprocess.run(
        [PY, str(MMGBSA_DIR / "pool_replicates.py"), "--results_root", str(RUN_DIR / "compounds"), "--output", str(ranking_path)],
        env=ENV, check=True,
    )

    poses = {}
    with open(RUN_DIR / "poses.csv") as f:
        for row in csv.DictReader(f):
            poses[row["compound_id"]] = float(row["best_confidence"])

    with open(ranking_path) as f:
        rows = list(csv.DictReader(f))

    report_lines = [
        f"# c-Met (4R1Y) 筛选简报：DiffDock + MM/GBSA Top {TOP_N}",
        "",
        f"日期：{date.today().isoformat()}",
        "",
        "## 筛选漏斗",
        "",
        "- 全库化合物：69（DiffDock `num_poses=10`）",
        f"- 初排规则：仅按 DiffDock `best_confidence` 降序冻结 Top {TOP_N}（未使用任何活性/decoy 标签）",
        "- 体系准备：`prepare_complex.py`（ff14SB + phosaa14SB，TIP3P-FB，OpenFF 2.2.0 + AM1-BCC，pH 7.0）",
        f"- MD：OpenMM MIM（CUDA），2.0 ns × {N_REPS} replicates / 化合物（不同随机种子），NVT LangevinMiddle 300 K，PME，HBonds，2 fs 步长",
        f"- MM/GBSA：GBn2（solute_dielectric=1.0），丢弃首个平衡窗口，每 replicate 评估 {N_WINDOWS - max(1, N_WINDOWS // 10)} 帧",
        "- 汇总：`pool_replicates.py`（默认 spread ≤ 5.0 kcal/mol 且 n ≥ 3 视为 trusted）",
        "",
        f"## Top {TOP_N} 结果（按 pooled MM/GBSA ΔG 排序）",
        "",
        "| MM/GBSA 排名 | 化合物 | DiffDock best_conf | DiffDock 初排 | pooled ΔG (kcal/mol) | replicates ΔG | replicate spread | trusted |",
        "|---|---|---|---|---|---|---|---|",
    ]
    shortlist_lines = [
        f"# c-Met 候选分子 Shortlist（Top {TOP_N} MM/GBSA 复筛）",
        "",
        f"冻结规则：全库 DiffDock 对接后按 best_confidence 取 Top {TOP_N}，再经 2.0 ns × {N_REPS} replicates MD + MM/GBSA 重排。",
        "",
        "| 排名 | 化合物 | MM/GBSA ΔG (kcal/mol) | DiffDock best_conf | trusted |",
        "|---|---|---|---|---|",
    ]
    for idx, r in enumerate(rows, 1):
        cid = r["compound"]
        conf = poses[cid]
        conf_rank = sorted(compounds, key=lambda c: -poses[c]).index(cid) + 1
        spread = r["replicate_spread_kcal_mol"] or "n/a"
        trusted = r["trusted"]
        report_lines.append(
            f"| {idx} | `{cid}` | {conf:.3f} | {conf_rank} | {r['dG_pooled_mean_kcal_mol']} | {r['replicate_means_kcal_mol']} | {spread} | {trusted} |"
        )
        shortlist_lines.append(
            f"| {idx} | `{cid}` | {r['dG_pooled_mean_kcal_mol']} | {conf:.3f} | {trusted} |"
        )

    report_lines += [
        "",
        "## 说明与局限",
        "",
        "- 单轨迹 MM/GBSA 未包含构象熵项，仅适用于同系列分子的相对排序，绝对 ΔG 不等于实验亲和力。",
        "- MIM 同步接口无 barostat 字段，MD 在 NVT 系综下进行；生产轨迹以分块窗口末帧 PDB 记录（每窗口重新赋速）。",
        "- 标签未参与对接、初排或 MD 决策；如需 ROC-AUC / EF 等回顾性评估，可在冻结排名后单独进行。",
        "",
    ]
    shortlist_lines += [
        "",
        "完整协议、provenance 与各 replicate 明细见同目录 `report.md` 与 `ranking.csv`。",
        "",
    ]
    (RUN_DIR / "report.md").write_text("\n".join(report_lines), encoding="utf-8")
    (RUN_DIR / "shortlist.md").write_text("\n".join(shortlist_lines), encoding="utf-8")
    print(f"Wrote {RUN_DIR / 'report.md'} and {RUN_DIR / 'shortlist.md'}", flush=True)


if __name__ == "__main__":
    main()
