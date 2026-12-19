"""Study design at a glance: which patient has which marrow sample, BCR data, response group and
therapeutic score. Shows the sample (patient x timepoint) vs covariate structure used by MrVI.
Output: figures/study_design.png, results/sample_inventory.csv
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import FIG, RES, load_sample_meta  # noqa: E402


def main():
    meta = load_sample_meta()
    qc = pd.read_csv(RES / "qc" / "qc_per_sample.csv", index_col=0)
    bcr = pd.read_csv(RES / "bcr" / "bcr_sample_stats.csv", index_col=0)
    inv = meta.join(qc[["cells_after"]]).join(bcr[["n_bcr_cells"]])
    inv["n_bcr_cells"] = inv["n_bcr_cells"].fillna(0).astype(int)
    inv.to_csv(RES / "sample_inventory.csv")

    pts = meta.drop_duplicates("patient").set_index("patient")
    order = sorted(pts.index, key=lambda p: (pts.loc[p, "condition"] == "HD", pts.loc[p, "response_group"],
                                             -np.nan_to_num(pts.loc[p, "therapeutic_score"], nan=-9)))
    cols = ["baseline", "3M", "6M", "HD"]
    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(11, 9), gridspec_kw={"width_ratios": [3, 1.3]}, sharey=True)
    rc = {"good": "#08519c", "poor": "#a50f15", "NA": "#969696", "HD": "#2ca02c"}
    for i, p in enumerate(order):
        for j, tp in enumerate(cols):
            s = f"{p}_{tp}" if tp != "HD" else None
            if tp == "HD":
                hit = inv[(inv.patient == p) & (inv.condition == "HD")]
            else:
                hit = inv.loc[[s]] if s in inv.index else inv.iloc[0:0]
            if len(hit):
                r = hit.iloc[0]
                ax.scatter(j, i, s=260, color=rc[str(r.response_group)], alpha=.9)
                ax.text(j, i, f"{int(r.cells_after / 1000)}k", ha="center", va="center", fontsize=6.5, color="w")
                if r.n_bcr_cells >= 100:
                    ax.text(j + .22, i, f"BCR {r.n_bcr_cells}", va="center", fontsize=6.5)
                else:
                    ax.text(j + .22, i, "no BCR", va="center", fontsize=6.5, color="#b00")
        r = pts.loc[p]
        lab = f"{p}  6M:{r.resp_6m}  3M:{r.resp_3m}" if r.condition == "SAA" else f"{p}  healthy donor"
        ax.text(-0.45, i, lab, ha="right", va="center", fontsize=7.5)
        if np.isfinite(r.therapeutic_score):
            ax2.barh(i, r.therapeutic_score, color=rc[str(r.response_group)])
    ax.set_xticks(range(len(cols)), cols)
    ax.set_xlim(-0.5, len(cols) - 0.2)
    ax.set_yticks([])
    ax.invert_yaxis()
    ax.set_title("Bone marrow scRNA-seq samples (cells after QC) and BCR data")
    for side in ("left", "right", "top"):
        ax.spines[side].set_visible(False)
    ax2.set_xlabel("therapeutic score\n(6M change in blood-count score)")
    ax2.set_title("response")
    from matplotlib.patches import Patch
    ax2.legend(handles=[Patch(color=rc["good"], label="CR / strong PR (n=9)"),
                        Patch(color=rc["poor"], label="NR / weak PR (n=7)"),
                        Patch(color=rc["NA"], label="off study / not scored"),
                        Patch(color=rc["HD"], label="healthy donor")], fontsize=7, loc="lower right")
    fig.tight_layout()
    fig.savefig(FIG / "study_design.png", dpi=140, bbox_inches="tight")
    print(inv.groupby(["condition", "timepoint"]).size())


if __name__ == "__main__":
    main()
