"""Generate a portfolio figure from the archived aggregate CV metrics only."""
from pathlib import Path
import csv
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

root = Path(__file__).resolve().parents[1]
with (root / "results/campus_refinement_metrics.csv").open() as f:
    rows = sorted(csv.DictReader(f), key=lambda r: float(r["RMSE"]), reverse=True)
names = [r["model"] for r in rows]
values = [float(r["RMSE"]) for r in rows]
colors = ["#D58B35" if r["external_data"] == "TRUE" else "#197E84" for r in rows]
fig, ax = plt.subplots(figsize=(9, 4.8), layout="constrained")
bars = ax.barh(names, values, color=colors, height=.65)
ax.bar_label(bars, fmt="%.2f", padding=5, fontsize=10)
ax.set_xlim(0, 7)
ax.set_xlabel("Held-out-date RMSE (µg/m³); lower is better")
ax.set_title("Campus PM₂.₅ prediction: final validation comparison", loc="left", fontweight="bold")
ax.spines[["left", "top", "right"]].set_visible(False)
ax.tick_params(axis="y", length=0)
ax.grid(axis="x", alpha=.15)
ax.set_axisbelow(True)
ax.legend(handles=[Patch(color="#197E84", label="Provided predictors only"),
                   Patch(color="#D58B35", label="External ambient measurements")],
          loc="lower center", bbox_to_anchor=(.5, -0.28), frameon=False, ncol=2)
fig.savefig(root / "assets/figures/campus_final_cv.png", dpi=180, bbox_inches="tight")
