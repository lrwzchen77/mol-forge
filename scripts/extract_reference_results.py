#!/usr/bin/env python3
"""Extract auditable tables and figures from the official executed CMet notebook.

This script does not rerun docking or MD. It only unpacks evidence already stored
in ``cmet_screening_analysis.ipynb`` so the results can be reviewed without a
Jupyter environment.
"""

from __future__ import annotations

import argparse
import base64
import csv
import json
from html.parser import HTMLParser
from pathlib import Path


class DataFrameParser(HTMLParser):
    """Parse the first pandas ``table.dataframe`` from an HTML fragment."""

    def __init__(self) -> None:
        super().__init__(convert_charrefs=True)
        self.in_table = False
        self.in_row = False
        self.in_cell = False
        self.cell_text: list[str] = []
        self.rows: list[list[str]] = []
        self.current_row: list[str] = []

    def handle_starttag(self, tag: str, attrs: list[tuple[str, str | None]]) -> None:
        attrs_dict = dict(attrs)
        if tag == "table" and "dataframe" in (attrs_dict.get("class") or "").split():
            self.in_table = True
        elif self.in_table and tag == "tr":
            self.in_row = True
            self.current_row = []
        elif self.in_row and tag in {"th", "td"}:
            self.in_cell = True
            self.cell_text = []

    def handle_data(self, data: str) -> None:
        if self.in_cell:
            self.cell_text.append(data)

    def handle_endtag(self, tag: str) -> None:
        if self.in_table and tag in {"th", "td"} and self.in_cell:
            self.current_row.append("".join(self.cell_text).strip())
            self.in_cell = False
        elif self.in_table and tag == "tr" and self.in_row:
            self.rows.append(self.current_row)
            self.in_row = False
        elif tag == "table" and self.in_table:
            self.in_table = False


# Notebook cell/output positions are pinned to the official reference notebook.
# Values are kept as displayed in that notebook; no scientific result is recomputed.
TABLES = {
    (8, 2): "diffdock_active_ranks.csv",
    (11, 1): "mmgbsa_replicates.csv",
    (14, 0): "top10_initial_vs_final.csv",
    (18, 0): "screening_metrics.csv",
    (22, 2): "final_top5.csv",
}

FIGURES = {
    (6, 0): "01_screening_funnel.png",
    (8, 0): "02_diffdock_confidence.png",
    (9, 0): "03_diffdock_roc.png",
    (11, 0): "04_mmgbsa_replicates.png",
    (12, 0): "05_frame_trajectories.png",
    (15, 0): "06_rank_changes.png",
    (19, 0): "07_roc_comparison.png",
    (20, 0): "08_affinity_trends.png",
}


def write_table(html: str, destination: Path) -> None:
    parser = DataFrameParser()
    parser.feed(html)
    if not parser.rows:
        raise ValueError(f"No dataframe table found for {destination.name}")
    header = parser.rows[0]
    # Pandas HTML includes a leading unnamed index column; drop it.
    if header and header[0] == "":
        header = header[1:]
        rows = [row[1:] for row in parser.rows[1:]]
    else:
        rows = parser.rows[1:]
    with destination.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(header)
        writer.writerows(rows)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--notebook",
        type=Path,
        default=Path(__file__).resolve().with_name("cmet_screening_analysis.ipynb"),
    )
    parser.add_argument(
        "--outdir",
        type=Path,
        default=Path(__file__).resolve().parents[1] / "results",
    )
    args = parser.parse_args()

    notebook = json.loads(args.notebook.read_text(encoding="utf-8"))
    cells = notebook["cells"]
    args.outdir.mkdir(parents=True, exist_ok=True)
    figure_dir = args.outdir / "figures"
    figure_dir.mkdir(parents=True, exist_ok=True)

    for (cell_idx, output_idx), filename in TABLES.items():
        output = cells[cell_idx]["outputs"][output_idx]
        html = "".join(output["data"]["text/html"])
        write_table(html, args.outdir / filename)
        print(f"wrote {args.outdir / filename}")

    for (cell_idx, output_idx), filename in FIGURES.items():
        output = cells[cell_idx]["outputs"][output_idx]
        png = base64.b64decode("".join(output["data"]["image/png"]))
        destination = figure_dir / filename
        destination.write_bytes(png)
        print(f"wrote {destination} ({len(png)} bytes)")


if __name__ == "__main__":
    main()
