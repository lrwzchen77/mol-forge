#!/usr/bin/env python3
"""Generate SVG figures for the CMet local DiffDock screening evaluation.

Reads results/cmet_local_diffdock/{triage_all.csv,metrics.json} and writes:
  results/cmet_local_diffdock/figures/confidence_by_role.svg
  results/cmet_local_diffdock/figures/active_rank_comparison.svg
Pure Python + numpy/pandas; no matplotlib needed.
"""
import json
import os
from xml.sax.saxutils import escape

import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RUN = os.path.join(ROOT, "results", "cmet_local_diffdock")
FIGS = os.path.join(RUN, "figures")
os.makedirs(FIGS, exist_ok=True)

df = pd.read_csv(os.path.join(RUN, "triage_all.csv"))
metrics = json.load(open(os.path.join(RUN, "metrics.json"), encoding="utf-8"))

FONT = "'Microsoft YaHei','PingFang SC','Noto Sans CJK SC',sans-serif"
RED = "#d93025"
GREY = "#8a9099"
BLUE = "#1a73e8"
ORANGE = "#e37400"
LIGHT_RED = "#fce8e6"
GRID = "#e6e8eb"
INK = "#202124"


def svg_open(w, h):
    return (f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" '
            f'viewBox="0 0 {w} {h}" font-family="{FONT}">'
            f'<rect width="{w}" height="{h}" fill="#ffffff"/>')


# ---------------------------------------------------------- figure 1
W, H = 980, 500
ML, MR, MT, MB = 78, 128, 58, 62
pw, ph = W - ML - MR, H - MT - MB


def xmap(rank):
    return ML + (rank - 1) / (len(df) - 1) * pw


def ymap(v, ymin=-4.3, ymax=1.0):
    return MT + (ymax - v) / (ymax - ymin) * ph


out = [svg_open(W, H)]
out.append(f'<text x="{ML}" y="30" font-size="18" font-weight="700" fill="{INK}">'
           f'CMet 69 分子 · 本地 C550 DiffDock confidence 与标签</text>')
out.append(f'<text x="{ML}" y="48" font-size="12" fill="#5f6368">'
           f'按 best_confidence 降序排列；虚线为 Top-10 截断；红色为活性分子（5），灰色为 decoy（64）</text>')

for v in [1.0, 0.5, 0.0, -0.5, -1.0, -1.5, -2.0, -2.5, -3.0, -3.5, -4.0]:
    y = ymap(v)
    out.append(f'<line x1="{ML}" y1="{y:.1f}" x2="{ML+pw}" y2="{y:.1f}" stroke="{GRID}" stroke-width="1"/>')
    out.append(f'<text x="{ML-10}" y="{y+4:.1f}" font-size="11" fill="#5f6368" text-anchor="end">{v:g}</text>')

xt = xmap(10)
out.append(f'<rect x="{ML}" y="{MT}" width="{xt-ML:.1f}" height="{ph}" fill="{LIGHT_RED}" opacity="0.55"/>')
out.append(f'<line x1="{xt:.1f}" y1="{MT}" x2="{xt:.1f}" y2="{MT+ph}" stroke="{RED}" stroke-width="1.4" stroke-dasharray="5,4"/>')
out.append(f'<text x="{xt+6:.1f}" y="{MT+16}" font-size="11" fill="{RED}">Top-10 截断</text>')
out.append(f'<text x="{xt+6:.1f}" y="{MT+30}" font-size="11" fill="{RED}">（rank 10, -0.34）</text>')

for _, r in df[df["role"] != "active"].iterrows():
    x, y = xmap(int(r["triage_rank"])), ymap(float(r["best_confidence"]))
    out.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.0" fill="{GREY}" opacity="0.78"/>')
for _, r in df[df["role"] == "active"].iterrows():
    x, y = xmap(int(r["triage_rank"])), ymap(float(r["best_confidence"]))
    out.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="6.2" fill="{RED}" stroke="#ffffff" stroke-width="1.5"/>')

# manual non-overlapping label placement: (dx, dy, anchor, text)
ann = {
    "lig_CHEMBL3402749_500_9": (10, -10, "start", "#2 CHEMBL2749"),
    "lig_CHEMBL3402761_1_21": (-4, -12, "end", "#4 CHEMBL2761"),
    "lig_CHEMBL3402744_300_4": (10, 18, "start", "#7 CHEMBL2744"),
    "lig_CHEMBL3402745_200_5": (10, -10, "start", "#26 CHEMBL2745"),
    "lig_CHEMBL3402754_40_14": (10, -10, "start", "#41 CHEMBL2754"),
}
for _, r in df[df["role"] == "active"].iterrows():
    cid = r["compound_id"]
    rank = int(r["triage_rank"])
    if cid == "lig_CHEMBL3402749_500_9" and abs(xmap(rank) - ML) < 0:
        pass
    x, y = xmap(rank), ymap(float(r["best_confidence"]))
    dx, dy, anchor, text = ann[cid]
    # keep text inside the plot box
    tx = min(max(x + dx, ML + 4), ML + pw + MR - 100)
    out.append(f'<text x="{tx:.1f}" y="{y+dy:.1f}" font-size="10.5" fill="{INK}" '
               f'text-anchor="{anchor}">{escape(text)}</text>')

out.append(f'<line x1="{ML}" y1="{MT+ph}" x2="{ML+pw}" y2="{MT+ph}" stroke="#9aa0a6" stroke-width="1.2"/>')
out.append(f'<line x1="{ML}" y1="{MT}" x2="{ML}" y2="{MT+ph}" stroke="#9aa0a6" stroke-width="1.2"/>')
for r in [1, 10, 20, 30, 40, 50, 60, 69]:
    x = xmap(r)
    out.append(f'<line x1="{x:.1f}" y1="{MT+ph}" x2="{x:.1f}" y2="{MT+ph+5}" stroke="#9aa0a6"/>')
    out.append(f'<text x="{x:.1f}" y="{MT+ph+20}" font-size="11" fill="#5f6368" text-anchor="middle">{r}</text>')
out.append(f'<text x="{ML+pw/2:.1f}" y="{H-20}" font-size="13" fill="{INK}" text-anchor="middle">'
           f'按 best_confidence 降序的秩次（1–69）</text>')
out.append(f'<text x="22" y="{MT+ph/2:.1f}" font-size="13" fill="{INK}" text-anchor="middle" '
           f'transform="rotate(-90 22 {MT+ph/2:.1f})">DiffDock confidence</text>')

lx, ly = ML + pw + 14, MT + 6
out.append(f'<rect x="{lx}" y="{ly}" width="114" height="92" rx="6" fill="#ffffff" stroke="#dadce0"/>')
out.append(f'<circle cx="{lx+15}" cy="{ly+19}" r="5.5" fill="{RED}"/>'
           f'<text x="{lx+27}" y="{ly+23}" font-size="11" fill="{INK}">活性 (n=5)</text>')
out.append(f'<circle cx="{lx+15}" cy="{ly+40}" r="3.5" fill="{GREY}"/>'
           f'<text x="{lx+27}" y="{ly+44}" font-size="11" fill="{INK}">decoy (n=64)</text>')
out.append(f'<line x1="{lx+6}" y1="{ly+61}" x2="{lx+23}" y2="{ly+61}" stroke="{RED}" stroke-width="1.4" stroke-dasharray="5,4"/>'
           f'<text x="{lx+27}" y="{ly+65}" font-size="11" fill="{INK}">Top-10 截断</text>')
out.append(f'<text x="{lx+10}" y="{ly+84}" font-size="9.5" fill="#5f6368">浅红区 = Top-10</text>')
out.append("</svg>")
open(os.path.join(FIGS, "confidence_by_role.svg"), "w", encoding="utf-8").write("\n".join(out))

# ---------------------------------------------------------- figure 2
comp = sorted(metrics["official_reference"]["active_rank_comparison"],
              key=lambda r: r["official_rank"])
W2, H2 = 960, 450
ML2, MR2, MT2, MB2 = 300, 50, 108, 86
pw2, ph2 = W2 - ML2 - MR2, H2 - MT2 - MB2
xmax_rank = 46


def xr(v):
    return ML2 + (v - 1) / (xmax_rank - 1) * pw2


out2 = [svg_open(W2, H2)]
out2.append(f'<text x="30" y="28" font-size="18" font-weight="700" fill="{INK}">'
            f'5 个活性分子：本地 C550 vs 官方 MIM 的 DiffDock 全库排名</text>')
out2.append(f'<text x="30" y="48" font-size="11.5" fill="#5f6368">'
            f'横轴为 69 分子全库秩次（越小越好，截断显示至 46）；Spearman ρ = '
            f'{metrics["official_reference"]["spearman_rho_local_vs_official_n5"]["rho"]}'
            f'（n=5，仅方向性参考）</text>')
# legend under the subtitle
out2.append(f'<circle cx="42" cy="68" r="5.5" fill="{ORANGE}"/>'
            f'<text x="52" y="72" font-size="11" fill="{INK}">官方 MIM 参考排名</text>')
out2.append(f'<circle cx="182" cy="68" r="5.5" fill="{BLUE}"/>'
            f'<text x="192" y="72" font-size="11" fill="{INK}">本地 C550 排名</text>')

for v in [1, 5, 10, 15, 20, 25, 30, 35, 40, 45]:
    x = xr(v)
    out2.append(f'<line x1="{x:.1f}" y1="{MT2}" x2="{x:.1f}" y2="{MT2+ph2}" stroke="{GRID}" stroke-width="1"/>')
    out2.append(f'<text x="{x:.1f}" y="{MT2+ph2+20}" font-size="11" fill="#5f6368" text-anchor="middle">{v}</text>')

for i, r in enumerate(comp):
    y = MT2 + (i + 0.5) / len(comp) * ph2
    cid = r["compound_id"].replace("lig_", "")
    out2.append(f'<text x="{ML2-14}" y="{y+4:.1f}" font-size="11.5" fill="{INK}" text-anchor="end">{escape(cid)}</text>')
    xl, xo = xr(r["local_rank"]), xr(r["official_rank"])
    close = abs(xl - xo) < 28
    if not close:
        out2.append(f'<line x1="{xo:.1f}" y1="{y:.1f}" x2="{xl:.1f}" y2="{y:.1f}" stroke="#bdc1c6" stroke-width="2.2"/>')
    # markers: orange = official, blue = local (smaller when co-located so both remain visible)
    out2.append(f'<circle cx="{xo:.1f}" cy="{y:.1f}" r="{6.8 if close else 6.3}" fill="{ORANGE}" stroke="#ffffff" stroke-width="1.4"/>')
    out2.append(f'<circle cx="{xl:.1f}" cy="{y:.1f}" r="{4.2 if close else 6.3}" fill="{BLUE}" stroke="#ffffff" stroke-width="1.4"/>')
    if close:
        out2.append(f'<text x="{(xl+xo)/2:.1f}" y="{y-14:.1f}" font-size="10.5" fill="{INK}" '
                    f'text-anchor="middle">官方 #{r["official_rank"]} / 本地 #{r["local_rank"]}</text>')
    else:
        # official rank label above the orange marker, local rank label below the blue marker
        out2.append(f'<text x="{xo:.1f}" y="{y-11:.1f}" font-size="10.5" fill="{ORANGE}" '
                    f'text-anchor="middle">官方 #{r["official_rank"]}</text>')
        out2.append(f'<text x="{xl:.1f}" y="{y+20:.1f}" font-size="10.5" fill="{BLUE}" '
                    f'text-anchor="middle">本地 #{r["local_rank"]}</text>')

out2.append(f'<line x1="{ML2}" y1="{MT2+ph2}" x2="{ML2+pw2}" y2="{MT2+ph2}" stroke="#9aa0a6" stroke-width="1.2"/>')
out2.append(f'<text x="{ML2+pw2/2:.1f}" y="{H2-20}" font-size="13" fill="{INK}" text-anchor="middle">'
            f'全库排名（1 = confidence 最高）</text>')
out2.append("</svg>")
open(os.path.join(FIGS, "active_rank_comparison.svg"), "w", encoding="utf-8").write("\n".join(out2))

print("wrote", os.path.join(FIGS, "confidence_by_role.svg"))
print("wrote", os.path.join(FIGS, "active_rank_comparison.svg"))
