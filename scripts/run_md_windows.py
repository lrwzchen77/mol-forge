import json
import os
import time
from pathlib import Path

import openmm.app as app
import requests

BASE_URL = os.environ.get("OPENMM_MIM_BASE_URL", "http://<openmm-mim-host>:18007").rstrip("/")
ROUTE = "/biology/openmm/md/simulate"
RUN_DIR = Path(os.environ.get("RUN_DIR", Path(__file__).resolve().parents[1] / "runs/cmet"))
TOOLKIT = Path(os.environ["TOOLKIT_DIR"])
SW = TOOLKIT / "workflows/small_molecule_drug_design/mmgbsa-binding-affinity/software"
TOP_N = int(os.environ.get("TOP_N", "10"))
N_REPS = int(os.environ.get("N_REPS", "3"))
N_WINDOWS = int(os.environ.get("N_WINDOWS", "20"))
STEPS_PER_WINDOW = int(os.environ.get("STEPS_PER_WINDOW", "50000"))
STEP_SIZE_PS = float(os.environ.get("STEP_SIZE_PS", "0.002"))
BASE_SEED = int(os.environ.get("BASE_SEED", "2026121500"))
OMM_DATA = Path(app.__file__).resolve().parent / "data"


def write_json_atomic(path: Path, data: dict) -> None:
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(data, indent=2), encoding="utf-8")
    tmp.replace(path)


def main():
    compounds = json.loads((RUN_DIR / f"top{TOP_N}.json").read_text())
    for cid in compounds:
        comp_dir = RUN_DIR / "compounds" / cid
        xml_files = [
            SW / "ff14SB.xml",
            SW / "phosaa14SB.xml",
            OMM_DATA / "amber14/tip3pfb.xml",
            comp_dir / "ligand.xml",
        ]
        forcefield_xmls = [p.read_text(encoding="utf-8") for p in xml_files]

        for rep in range(1, N_REPS + 1):
            rep_dir = comp_dir / f"rep{rep}"
            frames_dir = rep_dir / "frames"
            frames_dir.mkdir(parents=True, exist_ok=True)
            base_seed = BASE_SEED + rep * 1000
            run_record = {
                "compound_id": cid,
                "replicate": rep,
                "endpoint": BASE_URL + ROUTE,
                "mode": "chunked_windows_final_pdb",
                "n_windows": N_WINDOWS,
                "steps_per_window": STEPS_PER_WINDOW,
                "total_steps": N_WINDOWS * STEPS_PER_WINDOW,
                "total_ns": N_WINDOWS * STEPS_PER_WINDOW * STEP_SIZE_PS / 1000.0,
                "step_size_ps": STEP_SIZE_PS,
                "ensemble": "NVT (MIM API has no barostat field)",
                "integrator": "LangevinMiddle",
                "temperature_K": 300.0,
                "nonbonded_method": "PME",
                "constraints": "HBonds",
                "precision": "mixed",
                "base_seed": base_seed,
                "windows": [],
            }
            record_path = rep_dir / "md_run.json"
            if record_path.exists():
                prev = json.loads(record_path.read_text())
                run_record["windows"] = prev.get("windows", [])

            structure_text = (comp_dir / "complex_solvated.pdb").read_text(encoding="utf-8")
            t_rep = time.time()
            for w in range(1, N_WINDOWS + 1):
                frame_path = frames_dir / f"window_{w:02d}.pdb"
                if frame_path.exists() and frame_path.stat().st_size > 100000:
                    structure_text = frame_path.read_text(encoding="utf-8")
                    if not any(x["window"] == w for x in run_record["windows"]):
                        run_record["windows"].append({"window": w, "seed": base_seed + w, "resumed_existing": True})
                    continue

                seed = base_seed + w
                payload = {
                    "structure": {"format": "pdb", "content": structure_text},
                    "forcefield_xmls": forcefield_xmls,
                    "platform_name": "CUDA",
                    "precision": "mixed",
                    "integrator": "LangevinMiddle",
                    "temperature_K": 300.0,
                    "friction_coeff_ps": 1.0,
                    "step_size_ps": STEP_SIZE_PS,
                    "nonbonded_method": "PME",
                    "constraints": "HBonds",
                    "minimize_energy": True,
                    "minimize_max_iterations": 500,
                    "set_velocities_to_temperature": True,
                    "random_seed": seed,
                    "steps": STEPS_PER_WINDOW,
                    "output_format": "pdb",
                }
                t0 = time.time()
                last_exc = None
                for attempt in range(1, 4):
                    try:
                        resp = requests.post(BASE_URL + ROUTE, json=payload, timeout=1200)
                        resp.raise_for_status()
                        data = resp.json()
                        break
                    except Exception as exc:
                        last_exc = exc
                        print(f"[{cid}] rep{rep} window {w:02d} attempt {attempt} failed: {exc}", flush=True)
                        time.sleep(10 * attempt)
                else:
                    raise RuntimeError(f"{cid} rep{rep} window {w} failed after 3 attempts: {last_exc}")
                wall = time.time() - t0
                platform = data["runtime"]["platform_name"]
                if platform != "CUDA":
                    raise RuntimeError(f"Expected CUDA platform, got {platform}")
                pdb_text = data.get("final_structure_pdb")
                if not pdb_text:
                    raise RuntimeError(f"{cid} rep{rep} window {w} returned no final_structure_pdb")
                tmp_pdb = frame_path.with_suffix(".pdb.tmp")
                tmp_pdb.write_text(pdb_text, encoding="utf-8")
                tmp_pdb.replace(frame_path)
                structure_text = pdb_text
                win_info = {
                    "window": w,
                    "seed": seed,
                    "platform_name": platform,
                    "simulation": data["simulation"],
                    "state": data["state"],
                    "warnings": data.get("warnings", []),
                    "wall_seconds": round(wall, 2),
                    "frame_file": str(frame_path),
                }
                run_record["windows"] = [x for x in run_record["windows"] if x["window"] != w] + [win_info]
                write_json_atomic(record_path, run_record)
                print(
                    f"[{cid}] rep{rep} window {w:02d}/{N_WINDOWS}: {wall:.1f}s, "
                    f"T={data['state']['temperature_K']:.1f} K, "
                    f"E_pot={data['state']['potential_energy_kj_mol']:.1f} kJ/mol",
                    flush=True,
                )
            run_record["wall_seconds_total"] = round(time.time() - t_rep, 1)
            write_json_atomic(record_path, run_record)
            print(f"[{cid}] rep{rep} COMPLETE ({run_record['wall_seconds_total']:.0f}s)", flush=True)

    print("ALL_MD_WINDOWS_DONE", flush=True)


if __name__ == "__main__":
    main()
