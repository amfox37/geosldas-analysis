"""Figures for docs/viirs_j1_aqua_update.md. Runs locally from the committed report outputs (no run data needed).

update_1_water_added.png  net snow water added, six configurations; values as stated in viirs_transition_report.md
update_2_j1_minus_j2.png  the "mean SCF difference" panel cut from J1J2_1_maps.png
update_3_skill.png        skill differences between configurations, from C_skill_contrasts.csv (stations) and
                          IMS_skill_contrasts_fixed.csv (IMS only from this flip-corrected file)
"""
from pathlib import Path
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from PIL import Image

FIG = Path(__file__).resolve().parents[2] / "docs" / "viirs_transition_report_figures"
MODIS, VIIRS = "#5b4ea0", "#d9580b"
# kg m-2 per snow year, mean 2023-24 to 2025-26, DA minus open loop (viirs_transition_report.md, "Aqua-only and J1-only")
BARS = [("Terra", 75, MODIS, 0), ("Aqua", 74, MODIS, 1), ("Terra+Aqua", 124, MODIS, 2),
        ("J2", 74, VIIRS, 3.6), ("J1", 84, VIIRS, 4.6), ("J1+J2", 88, VIIRS, 5.6)]

fig, ax = plt.subplots(figsize=(8.0, 4.0))
for name, v, colour, x in BARS:
    ax.bar(x, v, width=0.72, color=colour)
    ax.text(x, v + 2, f"{v}", ha="center", va="bottom", fontsize=12)
ax.set_xticks([b[3] for b in BARS], [b[0] for b in BARS], fontsize=11)
for x, label, colour in ((1.0, "MODIS", MODIS), (4.6, "VIIRS", VIIRS)):
    ax.text(x, -0.14, label, transform=ax.get_xaxis_transform(), ha="center", va="top", fontsize=12,
            fontweight="bold", color=colour)
ax.set_ylim(0, 140); ax.set_ylabel("kg m$^{-2}$ per snow year", fontsize=11)
ax.set_title("Net snow water added by assimilation, Aug 2023 - Jul 2026", fontsize=12.5)
ax.spines[["top", "right"]].set_visible(False)
ax.yaxis.grid(True, color="0.9"); ax.set_axisbelow(True)
fig.tight_layout()
fig.savefig(FIG / "update_1_water_added.png", dpi=180); plt.close(fig)

maps = Image.open(FIG / "J1J2_1_maps.png")
w, h = maps.size
maps.crop((int(0.535 * w), int(0.068 * h), int(0.925 * w), int(0.528 * h))).save(FIG / "update_2_j1_minus_j2.png")

# ---------------- update_3: skill ----------------
st = pd.read_csv(FIG / "C_skill_contrasts.csv")
ims = pd.read_csv(FIG / "IMS_skill_contrasts_fixed.csv").assign(dataset="IMS")
sk = pd.concat([st[st.dataset != "IMS"], ims], ignore_index=True)
sk = sk[(sk.season == "ALL") | sk.season.isna()]

def get(dataset, metric, contrast, window):
    r = sk[(sk.dataset == dataset) & (sk.metric == metric) & (sk.contrast == contrast) & (sk.window == window)]
    if len(r) != 1:
        raise ValueError(f"{len(r)} rows for {dataset} {metric} {contrast} {window}")
    return r.iloc[0]

# (row label, contrast, +1 if the option named second in the label is the first term of the contrast, else -1)
ROWS = [("Aqua vs J1", "C5 A_control-A_to_J1", -1),                # Aqua - J1
        ("J2 vs J1", "C8 A_to_J1-T_to_J2 (post)", +1),             # J1 - J2
        ("J2 vs J1+J2", "C4a T_to_J2-TA_to_J1J2 (post)", -1),      # J2 - J1+J2
        ("J1 vs J1+J2", "C9 A_to_J1-TA_to_J1J2 (post)", -1)]       # J1 - J1+J2
# (dataset, metric, title, unit, factor, +1 if higher is better, -1 if lower is better)
PANELS = [("IMS", "accuracy", "IMS snow-cover accuracy", "percentage points", 100.0, +1),
          ("snotel_SWE", "rmse", "SNOTEL snow water equivalent error", "RMSE, mm", 1.0, -1),
          ("snotel_SNWD", "rmse", "SNOTEL snow depth error", "RMSE, mm", 1.0, -1),
          ("ghcn_SNWD", "rmse", "GHCN snow depth error", "RMSE, mm", 1.0, -1)]
YEARS = [("SY4", "2023-24", "#9ecae1"), ("SY5", "2024-25", "#4292c6"), ("SY6", "2025-26", "#08519c")]

fig, axes = plt.subplots(2, 2, figsize=(10.0, 6.8), sharey=True)
for ax, (ds, metric, title, unit, factor, higher) in zip(axes.flat, PANELS):
    # gain from assimilating at all: the Terra+Aqua-then-J1+J2 run minus the open loop, six years
    # (as in decision_brief_figures.py)
    gain = get(ds, metric, "C0 TA_to_J1J2-OL", "SY1-6").delta * factor * higher
    for i, (label, contrast, second_is_first) in enumerate(ROWS):
        # benefit of the second-named option; "higher" turns a difference into "better"
        sign = factor * higher * second_is_first
        for k, (sy, _, colour) in enumerate(YEARS):
            ax.plot(get(ds, metric, contrast, sy).delta * sign, i + 0.17 * (k - 1), "o", color=colour, ms=5, zorder=3)
        p = get(ds, metric, contrast, "SY4-6")
        value = p.delta * sign
        lo, hi = sorted([p.ci_lo * sign, p.ci_hi * sign])
        ax.errorbar(value, i, xerr=[[value - lo], [hi - value]], fmt="s", color="k", ms=6, capsize=3.5, zorder=4)
        print(f"{ds:11s} {label:12s} benefit of second {value:+.3f} [{lo:+.3f}, {hi:+.3f}]  {100 * value / gain:+.0f}% of gain {gain:.2f}")
    ax.axvline(0, color="0.4", lw=1); ax.grid(axis="x", color="0.9"); ax.set_axisbelow(True)
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_title(f"{title}\nfor scale: assimilating snow cover gains {gain:.2f} {'points' if ds == 'IMS' else 'mm'}", fontsize=10)
    ax.set_xlabel(f"how much better the second one is ({unit})", fontsize=9)
    xmax = max(abs(v) for v in ax.get_xlim())
    ax.set_xlim(-xmax, xmax)
axes[0, 0].set_yticks(range(len(ROWS)), [r[0] for r in ROWS], fontsize=10)
axes[0, 0].set_ylim(len(ROWS) - 0.5, -0.5)
handles = [plt.Line2D([], [], marker="s", ls="-", color="k", label="Aug 2023 - Jul 2026, 95% range")]
handles += [plt.Line2D([], [], marker="o", ls="", color=c, label=lab) for _, lab, c in YEARS]
fig.legend(handles=handles, loc="lower center", ncol=4, fontsize=9, frameon=False)
fig.suptitle("Right of zero: the option named second is better", fontsize=12, fontweight="bold")
fig.tight_layout(rect=[0, 0.05, 1, 0.98])
fig.savefig(FIG / "update_3_skill.png", dpi=160); plt.close(fig)
