#!/usr/bin/env python3
"""CMet local DiffDock screening evaluation (skill: cmet-local-screening).

Reads the synced C550 run outputs (dock_confidence.csv), the CMet manifest,
and the official MIM reference CSVs. Computes integrity checks, frozen
confidence ranking, ROC-AUC / BEDROC(alpha=20) / EF metrics, and the
rank comparison for the five active compounds. Writes:

  results/cmet_local_diffdock/triage_all.csv
  results/cmet_local_diffdock/triage_top10.csv
  results/cmet_local_diffdock/metrics.json

Evaluation only: never runs DiffDock/MD and never calls any MIM service.
Dependencies: Python 3 + numpy + pandas only.
"""
import itertools
import json
import math
import os
from datetime import datetime

import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RUN = os.path.join(ROOT, "results", "cmet_local_diffdock")
DATA = os.path.join(ROOT, "data", "cmet")
OFFICIAL_CANDIDATES = [
    os.path.join(os.path.dirname(ROOT), "ai4s-winter-camp-2027", "topics",
                 "02-molecular-screening", "examples", "remote_results"),
    os.path.join("D:" + os.sep, "metax", "ai4s-winter-camp-2027", "topics",
                 "02-molecular-screening", "examples", "remote_results"),
]
OFFICIAL = next((p for p in OFFICIAL_CANDIDATES if os.path.isdir(p)), OFFICIAL_CANDIDATES[0])

# ------------------------------------------------------------------ load
conf = pd.read_csv(os.path.join(RUN, "dock_confidence.csv"))
conf["best_confidence"] = conf["best_confidence"].astype(float)
conf["n_poses"] = conf["n_poses"].astype(int)
man = pd.read_csv(os.path.join(DATA, "manifest.csv"))
off = pd.read_csv(os.path.join(OFFICIAL, "diffdock_active_ranks.csv"))
off_metrics = pd.read_csv(os.path.join(OFFICIAL, "screening_metrics.csv"))
off_top10 = pd.read_csv(os.path.join(OFFICIAL, "top10_initial_vs_final.csv"))

# ------------------------------------------------------- integrity checks
ids_conf = set(conf["compound_id"])
ids_man = set(man["molecule_id"])
missing_pose = []
for cid, pose in zip(conf["compound_id"], conf["pose_file"]):
    if not isinstance(pose, str) or pose == "":
        missing_pose.append(cid)
    elif not os.path.exists(os.path.join(RUN, "poses", pose)):
        missing_pose.append(cid)
extra_dirs = sorted(set(os.listdir(os.path.join(RUN, "poses"))) - ids_conf)
integrity = {
    "n_rows": int(len(conf)),
    "n_manifest": int(len(man)),
    "n_status_ok": int((conf["status"] == "ok").sum()),
    "unique_compound_ids": bool(conf["compound_id"].is_unique),
    "compound_ids_match_manifest": bool(ids_conf == ids_man),
    "n_poses_out_of_1_to_10": int((~conf["n_poses"].between(1, 10)).sum()),
    "n_poses_not_equal_10": int((conf["n_poses"] != 10).sum()),
    "n_missing_pose_files": len(missing_pose),
    "missing_pose_ids": missing_pose,
    "n_pose_dirs_not_in_conf": len(extra_dirs),
    "n_confidence_ties": int(conf["best_confidence"].duplicated(keep=False).sum()),
    "status_counts": {str(k): int(v) for k, v in conf["status"].value_counts().items()},
}

# ------------------------------------------- labels (reporting only!) + ranking
meta = man.set_index("molecule_id")
df = conf.copy()
df["role"] = df["compound_id"].map(meta["role"])
df["ic50_nm"] = df["compound_id"].map(meta["ic50_nm"])
assert df["role"].notna().all(), "role lookup failed"

# Sort STRICTLY by score (and id for ties); labels are never used here.
df["_cid"] = df["compound_id"].astype(str)
df = df.sort_values(["best_confidence", "_cid"], ascending=[False, True],
                    kind="mergesort").drop(columns="_cid").reset_index(drop=True)
df.insert(0, "triage_rank", np.arange(1, len(df) + 1))

triage_all = df[["triage_rank", "compound_id", "role", "ic50_nm",
                 "best_confidence", "n_poses", "status"]].copy()
triage_all.to_csv(os.path.join(RUN, "triage_all.csv"), index=False)

top10 = df.head(10)[["triage_rank", "compound_id", "role", "ic50_nm",
                     "best_confidence", "n_poses"]].copy()
top10.to_csv(os.path.join(RUN, "triage_top10.csv"), index=False)

ranks_of_actives = {r["compound_id"]: int(r["triage_rank"])
                    for _, r in df.iterrows() if r["role"] == "active"}
hits_top5 = int(df.head(5)["role"].eq("active").sum())
hits_top10 = int(df.head(10)["role"].eq("active").sum())

# ------------------------------------------------------------- metrics
def roc_auc_mw(scores, labels):
    """Exact Mann-Whitney U AUC with average ranks for ties."""
    scores = np.asarray(scores, float)
    labels = np.asarray(labels).astype(int)
    n_pos = int((labels == 1).sum())
    n_neg = int((labels == 0).sum())
    order = np.argsort(scores, kind="mergesort")
    s = scores[order]
    ranks = np.empty(len(s), float)
    i = 0
    while i < len(s):
        j = i
        while j + 1 < len(s) and s[j + 1] == s[i]:
            j += 1
        ranks[order[i:j + 1]] = 0.5 * (i + j) + 1.0
        i = j + 1
    u = ranks[labels == 1].sum() - n_pos * (n_pos + 1) / 2.0
    return float(u / (n_pos * n_neg))


def bedroc(scores, labels, alpha=20.0):
    """Truchon & Bayly BEDROC (alpha=20) with exact RIE_max / RIE_min sums.

    Verified against the official reference: full-library DiffDock confidence
    (actives at ranks 2,3,4,5,8 of 69) gives BEDROC = 0.7144.
    """
    scores = np.asarray(scores, float)
    labels = np.asarray(labels).astype(int)
    n = len(scores)
    n_pos = int(labels.sum())
    order = np.argsort(-scores, kind="mergesort")
    ranks = np.empty(n, int)
    ranks[order] = np.arange(1, n + 1)  # 1..N, descending score
    rie = float(np.exp(-alpha * ranks[labels == 1] / n).sum() / n_pos)
    rie_max = float(np.exp(-alpha * np.arange(1, n_pos + 1) / n).sum() / n_pos)
    rie_min = float(np.exp(-alpha * np.arange(n - n_pos + 1, n + 1) / n).sum() / n_pos)
    return (rie - rie_min) / (rie_max - rie_min), rie, rie_max, rie_min


def ef_at(scores, labels, frac):
    scores = np.asarray(scores, float)
    labels = np.asarray(labels).astype(int)
    n = len(scores)
    n_pos = int(labels.sum())
    k = max(1, int(math.floor(frac * n)))
    order = np.argsort(-scores, kind="mergesort")
    hits = int(labels[order[:k]].sum())
    return (hits / k) / (n_pos / n), hits, k


def metric_set(scores, labels):
    auc = roc_auc_mw(scores, labels)
    b, rie, riemax, riemin = bedroc(scores, labels, 20.0)
    out = {"roc_auc": round(auc, 4), "bedroc_a20": round(b, 4)}
    for frac in (0.01, 0.05, 0.10):
        v, hits, k = ef_at(scores, labels, frac)
        out[f"ef_{frac:g}"] = round(v, 4)
        out[f"hits_at_{frac:g}"] = {"k": k, "hits": hits}
    return out


labels69 = (df["role"] == "active").astype(int).values
scores69 = df["best_confidence"].values
full_metrics = metric_set(scores69, labels69)

t10 = df.head(10)
top10_metrics = metric_set(t10["best_confidence"].values,
                           (t10["role"] == "active").astype(int).values)

# Official-reference sanity check of the metric implementations:
# reconstruct BEDROC for the official full-library actives (ranks 2,3,4,5,8 of 69)
sanity_scores = np.array([-r for r in range(1, 70)], float)
sanity_labels = np.zeros(69, int)
for r in off["full_rank"].astype(int):
    sanity_labels[r - 1] = 1
sanity_bedroc = bedroc(sanity_scores, sanity_labels, 20.0)[0]

metrics = {
    "analysis": "CMet 69-compound local DiffDock (MetaX C550) confidence triage",
    "generated": datetime.now().strftime("%Y-%m-%d %H:%M:%S"),
    "definition": {
        "positive": "role == active (manifest.csv)",
        "ranking": "best_confidence descending; ties broken by compound_id ascending; labels never used",
        "roc_auc": "Mann-Whitney U with average ranks (tie handling)",
        "bedroc_a20": "Truchon & Bayly alpha=20; RIE with ranks 1..N; RIE_max/RIE_min by exact sums",
        "ef_x": "k = max(1, floor(frac * N)); EF = (hits@k / k) / (n_pos / N)",
        "confidence_precision": "local DiffDock confidence stored to 2 decimals (file name)",
    },
    "n_total": int(len(df)),
    "n_actives": int(len(labels69[labels69 == 1])),
    "n_decoys": int(len(labels69) - labels69.sum()),
    "integrity": integrity,
    "ranking": {
        "hits_top5": hits_top5,
        "hits_top10": hits_top10,
        "active_ranks": dict(sorted(ranks_of_actives.items(), key=lambda kv: kv[1])),
        "confidence_mean": round(float(df["best_confidence"].mean()), 4),
        "confidence_std": round(float(df["best_confidence"].std(ddof=1)), 4),
        "active_confidence_mean": round(float(df[df["role"] == "active"]["best_confidence"].mean()), 4),
        "decoy_confidence_mean": round(float(df[df["role"] == "decoy"]["best_confidence"].mean()), 4),
        "top10_confidence_range": [round(float(t10["best_confidence"].max()), 2),
                                   round(float(t10["best_confidence"].min()), 2)],
    },
    "full_library": full_metrics,
    "top10_subset": top10_metrics,
    "metric_sanity_check_official": {
        "bedroc_a20_recomputed_from_official_ranks": round(float(sanity_bedroc), 4),
        "bedroc_a20_reported_in_official_screening_metrics": float(off_metrics.iloc[0]["bedroc_a20"]),
    },
}

# ------------------------------------------- comparison with official run
offsub = off.set_index("compound_id")
cmp_rows = []
for cid in sorted(ranks_of_actives, key=lambda c: int(offsub.loc[c, "full_rank"])):
    local_rank = ranks_of_actives[cid]
    off_rank = int(offsub.loc[cid, "full_rank"])
    cmp_rows.append({
        "compound_id": cid,
        "ic50_nm": (None if pd.isna(meta.loc[cid, "ic50_nm"]) else float(meta.loc[cid, "ic50_nm"])),
        "local_rank": local_rank,
        "local_confidence": round(float(df.loc[df["compound_id"] == cid, "best_confidence"].iloc[0]), 2),
        "official_rank": off_rank,
        "official_confidence": float(offsub.loc[cid, "best_confidence"]),
        "rank_delta_local_minus_official": local_rank - off_rank,
    })


def spearman(x, y):
    rx = pd.Series(x).rank().values.astype(float)
    ry = pd.Series(y).rank().values.astype(float)
    rx -= rx.mean()
    ry -= ry.mean()
    return float((rx * ry).sum() / math.sqrt((rx ** 2).sum() * (ry ** 2).sum()))


rho = spearman([r["local_rank"] for r in cmp_rows], [r["official_rank"] for r in cmp_rows])
null = [spearman(list(range(5)), list(p)) for p in itertools.permutations(range(5))]
abs_obs = abs(rho)
p_two = sum(1 for v in null if abs(v) > abs_obs + 1e-12) / len(null)
p_two_incl = sum(1 for v in null if abs(v) >= abs_obs - 1e-12) / len(null)

off_row = off_metrics.iloc[0]
metrics["official_reference"] = {
    "diffdock_full_library": {
        "n": int(off_row["n"]),
        "n_active": int(off_row["n_active"]),
        "roc_auc": float(off_row["roc_auc"]),
        "bedroc_a20": float(off_row["bedroc_a20"]),
        "ef_0.01": float(off_row["ef_0.01"]),
        "ef_0.05": float(off_row["ef_0.05"]),
        "ef_0.1": float(off_row["ef_0.1"]),
    },
    "active_rank_comparison": cmp_rows,
    "spearman_rho_local_vs_official_n5": {
        "rho": round(rho, 4),
        "n": 5,
        "exact_two_sided_p": round(p_two, 5),
        "exact_two_sided_p_inclusive": round(p_two_incl, 5),
        "note": "exact permutation null over 5! = 120 rank orderings; n=5, directional only",
    },
    "official_top10_active_hits": int((off_top10["role"] == "活性").sum()),
}

with open(os.path.join(RUN, "metrics.json"), "w", encoding="utf-8") as f:
    json.dump(metrics, f, ensure_ascii=False, indent=2)

print(json.dumps({
    "integrity": integrity,
    "hits_top5": hits_top5,
    "hits_top10": hits_top10,
    "active_ranks": metrics["ranking"]["active_ranks"],
    "full_metrics": full_metrics,
    "top10_metrics": top10_metrics,
    "bedroc_sanity": metrics["metric_sanity_check_official"],
    "comparison": cmp_rows,
    "spearman": metrics["official_reference"]["spearman_rho_local_vs_official_n5"],
    "conf_mean": metrics["ranking"]["confidence_mean"],
    "conf_std": metrics["ranking"]["confidence_std"],
}, ensure_ascii=False, indent=2))
