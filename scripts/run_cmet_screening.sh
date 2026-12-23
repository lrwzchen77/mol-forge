#!/usr/bin/env bash
# CMet 基础任务端到端复现：DiffDock 全库对接 → 冻结 Top N → 体系准备 → OpenMM MIM MD → MM/GBSA → 汇总
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
DATASET_DIR="${DATASET_DIR:-${SCRIPT_DIR}/../data/cmet}"
RUN_DIR="${RUN_DIR:-${SCRIPT_DIR}/runs/cmet}"
TOOLKIT_DIR="${TOOLKIT_DIR:?请设置 TOOLKIT_DIR 指向 metax-lifescience-toolkit 仓库路径}"
DIFFDOCK_MIM_BASE_URL="${DIFFDOCK_MIM_BASE_URL:-http://<diffdock-mim-host>:18003}"
OPENMM_MIM_BASE_URL="${OPENMM_MIM_BASE_URL:-http://<openmm-mim-host>:18007}"

# HTTP_PY 需含 requests/openmm；MMGBSA_PY 需含 openmm/openff-toolkit/pdbfixer/MDAnalysis 及 AmberTools sqm
HTTP_PY="${HTTP_PY:-python3}"
MMGBSA_PY="${MMGBSA_PY:-python3}"
TOP_N="${TOP_N:-10}"
N_REPS="${N_REPS:-3}"
N_WINDOWS="${N_WINDOWS:-20}"
STEPS_PER_WINDOW="${STEPS_PER_WINDOW:-50000}"

export DIFFDOCK_MIM_BASE_URL OPENMM_MIM_BASE_URL RUN_DIR TOOLKIT_DIR TOP_N N_REPS N_WINDOWS STEPS_PER_WINDOW MMGBSA_PY

DOCK_SCRIPT="${TOOLKIT_DIR}/workflows/small_molecule_drug_design/hit-screening-diffdock-mmgbsa/scripts/batch_diffdock.py"
PREP_SCRIPT="${TOOLKIT_DIR}/workflows/small_molecule_drug_design/mmgbsa-binding-affinity/scripts/prepare_complex.py"

echo "[0/5] 检查 MIM 健康状态..."
curl -fsS "${DIFFDOCK_MIM_BASE_URL}/v1/health/ready"
echo
curl -fsS "${OPENMM_MIM_BASE_URL}/v1/health/ready"
echo

echo "[1/5] 准备输入并运行全库 DiffDock 对接..."
mkdir -p "${RUN_DIR}/library" "${RUN_DIR}/poses" "${RUN_DIR}/compounds"
cp "${DATASET_DIR}/library.sdf" "${DATASET_DIR}/receptor.pdb" "${DATASET_DIR}/manifest.csv" "${RUN_DIR}/library/"
"${HTTP_PY}" "${DOCK_SCRIPT}" \
  --receptor "${RUN_DIR}/library/receptor.pdb" \
  --library "${RUN_DIR}/library/library.sdf" \
  --outdir "${RUN_DIR}/poses" \
  --num_poses 10 | tee "${RUN_DIR}/dock_full.log"

echo "[2/5] 仅按 best_confidence 冻结 Top ${TOP_N}（不读取标签）..."
"${HTTP_PY}" - <<'EOF'
import csv, json, os
from pathlib import Path
run_dir = Path(os.environ["RUN_DIR"])
top_n = int(os.environ["TOP_N"])
with open(run_dir / "poses.csv") as f:
    rows = list(csv.DictReader(f))
failed = [r for r in rows if r["status"] != "ok"]
if failed:
    raise SystemExit(f"Docking failed for {len(failed)} compounds; aborting: {[r['compound_id'] for r in failed]}")
top = sorted(rows, key=lambda r: float(r["best_confidence"]), reverse=True)[:top_n]
(run_dir / f"top{top_n}.json").write_text(json.dumps([r["compound_id"] for r in top], indent=2))
with open(run_dir / f"triage_top{top_n}.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=["triage_rank", "compound_id", "best_confidence", "best_pose_file"])
    w.writeheader()
    for i, r in enumerate(top, 1):
        w.writerow({"triage_rank": i, "compound_id": r["compound_id"], "best_confidence": r["best_confidence"], "best_pose_file": r["best_pose_file"]})
print("Frozen Top", top_n, ":", [r["compound_id"] for r in top])
EOF

echo "[3/5] 串行准备 Top ${TOP_N} 体系（已有有效 prep_report.json 则跳过）..."
export PATH="$(dirname "${MMGBSA_PY}"):${PATH}"
export OMP_NUM_THREADS=8
while read -r cid; do
  comp_dir="${RUN_DIR}/compounds/${cid}"
  if [ -f "${comp_dir}/prep_report.json" ] && [ -f "${comp_dir}/explicit_system.xml" ]; then
    echo "  ${cid}: 已有准备结果，跳过"
    continue
  fi
  echo "  ${cid}: 运行 prepare_complex.py"
  "${MMGBSA_PY}" -u "${PREP_SCRIPT}" \
    --protein_pdb "${RUN_DIR}/library/receptor.pdb" \
    --ligand_sdf "${RUN_DIR}/poses/${cid}/pose_rank1.sdf" \
    --ligand_resname UNL \
    --charge_method am1bcc \
    --output_dir "${comp_dir}" 2>&1 | tee "${comp_dir}/prep.log"
done < <("${HTTP_PY}" -c "import json,os; print('\n'.join(json.load(open(os.path.join(os.environ['RUN_DIR'], f\"top{os.environ['TOP_N']}.json\")))))")

echo "[4/5] 运行 OpenMM MIM MD（每化合物 ${N_WINDOWS} 窗口 × ${STEPS_PER_WINDOW} 步 × ${N_REPS} replicates，支持断点续跑）..."
OMP_NUM_THREADS=4 "${HTTP_PY}" -u "${SCRIPT_DIR}/run_md_windows.py" | tee "${RUN_DIR}/md_full.log"

echo "[5/5] 运行 MM/GBSA 重打分、pool_replicates.py 与简报生成..."
OMP_NUM_THREADS=1 "${MMGBSA_PY}" -u "${SCRIPT_DIR}/rescore_and_report.py" | tee "${RUN_DIR}/rescore_report.log"

echo "完成。结果见 ${RUN_DIR}/ranking.csv、shortlist.md、report.md；分析 notebook：${SCRIPT_DIR}/cmet_screening_analysis.ipynb"
