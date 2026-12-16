#!/usr/bin/env python3
"""Phase 1 figure: (a) extra error variance of flagged obs from Metop-B/C pairs, by f class;
(b) per-calendar-month climatology shift (all minus mask-4-clear), 0.25 deg. -> figs/phase1.png"""
import os, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import cartopy.crs as ccrs
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
r = np.load(f'{HERE}/phase1_results.npz'); c = np.load(f'{HERE}/phase1_climshift.npz'); z = np.load(f'{HERE}/results.npz')
INK, INK2, GRID = '#1f1f1f', '#5c5c5c', '#d9d9d9'; BLUE, ORANGE = '#257de0', '#f47230'
plt.rcParams.update({'axes.edgecolor': GRID, 'axes.labelcolor': INK, 'xtick.color': INK2, 'ytick.color': INK2,
                     'axes.titlecolor': INK, 'font.size': 9})
FB = ['f<0.05', '0.05-0.2', '0.2-0.5', '0.5-0.8', '≥0.8']
fig = plt.figure(figsize=(14, 4.6), dpi=130)
ax = fig.add_subplot(1, 2, 1)
for g, col, lab, dx in (('CM', BLUE, 'mask 4 (value 5)', -0.08), ('CD', ORANGE, 'degraded = mask 1 clear (value 2)', 0.08)):
    x, med, q1, q3 = [], [], [], []
    for i in range(5):
        k = f'dv_{g}_{i}'
        if k in r.files and r[k].size >= 30:
            v = r[k]; x.append(i + dx); med.append(np.median(v)); q1.append(np.percentile(v, 25)); q3.append(np.percentile(v, 75))
    med = np.array(med)
    ax.errorbar(x, med, yerr=[med - np.array(q1), np.array(q3) - med], fmt='o', ms=7, color=col, ecolor=col, elinewidth=1.5, capsize=0)
    ax.annotate(lab, (x[-1], med[-1]), xytext=(8, 0), textcoords='offset points', va='center', fontsize=8.5, color=INK)
ax.axhline(0, color=INK2, lw=0.8)
ax.set_xticks(range(5)); ax.set_xticklabels(FB); ax.set_xlim(-0.4, 5.6)
ax.set_xlabel('location class by 2015-23 mask-4 frequency f'); ax.set_ylabel('extra error variance vs clean obs, (%sat)²')
ax.set_title('Metop-B/C pairs (40-60 min apart), H121 2020-24: median and IQR over locations\n'
             '(clean-clean mean squared difference ≈ 80-100 (%sat)²)', loc='left', fontsize=9.5)
ax.grid(color=GRID, lw=0.5); ax.set_axisbelow(True)
# map
lat, lon = z['lat'], z['lon']; s = c['shift']
ok = np.isfinite(lat) & np.isfinite(s)
res = 0.25; ny, nx = int(180 / res), int(360 / res)
i = np.clip(((lat[ok] + 90) / res).astype(int), 0, ny - 1); j = np.clip(((lon[ok] + 180) / res).astype(int), 0, nx - 1)
a = np.zeros((ny, nx)); b = np.zeros((ny, nx)); np.add.at(a, (i, j), s[ok]); np.add.at(b, (i, j), 1)
g = np.where(b > 0, a / np.maximum(b, 1), np.nan)
div = LinearSegmentedColormap.from_list('div', ['#a8382d', '#ec4647', '#f4a6a6', '#efefef', '#9dc8f7', '#338ced', '#1757ac'])
div.set_bad('#ffffff')
ax2 = fig.add_subplot(1, 2, 2, projection=ccrs.PlateCarree())
h = ax2.imshow(g, origin='lower', extent=[-180, 180, -90, 90], cmap=div, vmin=-5, vmax=5, interpolation='nearest', transform=ccrs.PlateCarree())
ax2.coastlines(linewidth=0.4, color=INK2); ax2.set_extent([-180, 180, -60, 85], crs=ccrs.PlateCarree())
ax2.set_title('Climatology shift if mask-4 obs are kept (all minus mask-4-clear),\nper calendar month, H121 2020-24, 0.25° mean', loc='left', fontsize=9.5)
cb = fig.colorbar(h, ax=ax2, orientation='horizontal', fraction=0.05, pad=0.06, aspect=40, extend='both')
cb.set_label('mean SSM shift, % saturation (red = drier)'); cb.outline.set_edgecolor(GRID)
fig.tight_layout(); fig.savefig(f'{HERE}/figs/phase1.png', facecolor='white', bbox_inches='tight'); print('wrote figs/phase1.png')
