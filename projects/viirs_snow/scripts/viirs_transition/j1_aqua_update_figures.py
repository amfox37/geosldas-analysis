"""Figures for docs/viirs_j1_aqua_update.md. Runs locally from the committed report outputs (no run data needed).

update_1_water_added.png  net snow water added, six configurations; values as stated in viirs_transition_report.md
update_2_j1_minus_j2.png  the "mean SCF difference" panel cut from J1J2_1_maps.png
"""
from pathlib import Path
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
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
