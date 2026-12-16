#!/usr/bin/env python3
"""Figures for the static RFI mask analysis, from ../results.npz (analyze.py).

figs/f_hist.png          N-weighted histogram of f (2015-23, B+C, N>=100)
figs/f_map_global.png    f gridded to 0.25 deg (sum K / sum N over qualifying pts) + f>THR mask fraction
figs/f_map_zooms.png     native 12.5 km points, hotspot zooms
figs/drift.png           2D hist f(B 2016-18) vs f(B 2022-24), and f(B) vs f(C) 2020-24
figs/drift_switchers.png map of points switching class at f=0.5
figs/seasonality.png     monthly 2024 hit rate + FA per threshold
figs/h139_removed.png    monthly removed fraction H139 (static) vs H121 2024 (real mask 4)
figs/h139_maps.png       1-deg removed fraction: H139 2025-26 static mask vs H121 2024 real mask 4
Colours follow analysis_h139_bsflag/bsflag_maps.py (single-hue blue ramp, PlateCarree).
"""
import os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, LogNorm
import cartopy.crs as ccrs

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FIG = os.path.join(HERE, 'figs'); os.makedirs(FIG, exist_ok=True)
z = np.load(os.path.join(HERE, 'results.npz'))
RAMP = ['#cce3fd', '#9dc8f7', '#6aabf1', '#338ced', '#2370cd', '#1757ac', '#0e3d7e']
cmap = LinearSegmentedColormap.from_list('seqblue', RAMP); cmap.set_bad('#ffffff')
cmap2 = LinearSegmentedColormap.from_list('seqblue0', ['#ffffff'] + RAMP)
INK, INK2, GRID = '#1f1f1f', '#5c5c5c', '#d9d9d9'
BLUE, ORANGE, RED = '#257de0', '#f47230', '#ec4647'
THR_COL = {0.1: '#b6d5f8', 0.2: '#84b9f3', 0.3: '#338ced', 0.5: '#1b64be', 0.7: '#0e3d7e'}
THRS = [0.1, 0.2, 0.3, 0.5, 0.7]
proj = ccrs.PlateCarree()
lat, lon = z['lat'], z['lon']
f, N, K = z['f_build'], z['N_build'], z['K_build']
THR = float(z['THR'])
plt.rcParams.update({'axes.edgecolor': GRID, 'axes.labelcolor': INK, 'xtick.color': INK2, 'ytick.color': INK2,
                     'axes.titlecolor': INK, 'font.size': 9})


def style(ax):
    for s in ax.spines.values():
        s.set_edgecolor(GRID)
    ax.grid(color=GRID, linewidth=0.5); ax.set_axisbelow(True)


def grid_ratio(num, den, res, minden=1):
    ok = np.isfinite(lat) & (den > 0)
    i = np.clip(((lat[ok] + 90) / res).astype(int), 0, int(180 / res) - 1)
    j = np.clip(((lon[ok] + 180) / res).astype(int), 0, int(360 / res) - 1)
    a = np.zeros((int(180 / res), int(360 / res))); b = a.copy()
    np.add.at(a, (i, j), num[ok]); np.add.at(b, (i, j), den[ok])
    return np.where(b >= minden, a / np.maximum(b, 1), np.nan)


def mapax(fig, pos, title, extent=(-180, 180, -60, 85)):
    ax = fig.add_subplot(*pos, projection=proj)
    ax.coastlines(linewidth=0.4, color=INK2); ax.set_extent(extent, crs=proj)
    ax.set_title(title, fontsize=9.5, loc='left')
    return ax


def cbar(fig, h, axes, label, **kw):
    cb = fig.colorbar(h, ax=axes, orientation='horizontal', fraction=0.04, pad=0.05, aspect=50, **kw)
    cb.set_label(label, fontsize=8.5); cb.outline.set_edgecolor(GRID); cb.ax.tick_params(labelsize=8)


q = np.isfinite(f)
# ---- histogram
fig, axs = plt.subplots(1, 2, figsize=(11, 3.6), dpi=130)
e = z['edges']; c = 0.5 * (e[1:] + e[:-1])
for ax, h, lab in ((axs[0], z['hist'], '% of build obs (N-weighted)'), (axs[1], z['hist_pts'], '% of locations')):
    ax.bar(c, 100 * h / h.sum(), width=0.018, color=BLUE)
    ax.set_xlabel('f = K/N per location (2015-23, Metop-B+C, pop A, N ≥ 100)'); ax.set_ylabel(lab); style(ax)
    for t in (0.2, 0.3, 0.5, 0.7):
        ax.axvline(t, color=INK2, lw=0.8, ls=':')
axs[1].set_yscale('log'); axs[1].set_ylabel('% of locations (log)')
axs[0].set_title('Fraction of obs with mask 4 set, per location_id', loc='left')
fig.tight_layout(); fig.savefig(os.path.join(FIG, 'f_hist.png'), facecolor='white'); plt.close(fig)

# ---- global maps
fig = plt.figure(figsize=(14, 4.2), dpi=130)
fq = np.where(q, 1, 0)
a1 = mapax(fig, (1, 2, 1), 'f (sum K / sum N over locations with N ≥ 100), 0.25° cells')
h = a1.imshow(grid_ratio(np.where(q, K, 0), np.where(q, N, 0), 0.25), origin='lower', extent=[-180, 180, -90, 90],
              cmap=cmap, vmin=0, vmax=1, interpolation='nearest', transform=proj)
a2 = mapax(fig, (1, 2, 2), f'fraction of locations with f > {THR} (static mask), 0.25° cells')
a2.imshow(grid_ratio((f > THR).astype(float), fq.astype(float), 0.25), origin='lower', extent=[-180, 180, -90, 90],
          cmap=cmap, vmin=0, vmax=1, interpolation='nearest', transform=proj)
cbar(fig, h, [a1, a2], 'fraction (white: no qualifying location)')
fig.suptitle('H121 backscatter40_flag mask 4, Metop-B 2015-23 + Metop-C 2019-23, pop A', x=0.06, y=0.83, ha='left', fontsize=11)
fig.savefig(os.path.join(FIG, 'f_map_global.png'), bbox_inches='tight', facecolor='white'); plt.close(fig)

# ---- zooms (native points)
ZOOMS = [('Europe', (-11, 32, 35, 60)), ('Eastern US', (-100, -66, 25, 49)), ('Eastern China', (100, 125, 20, 42)),
         ('India / Pakistan', (66, 92, 8, 35)), ('Nile / Middle East', (25, 60, 13, 40)), ('SE South America', (-62, -34, -35, -10))]
fig = plt.figure(figsize=(14, 8.4), dpi=130); axes = []
for p, (name, ex) in enumerate(ZOOMS):
    ax = mapax(fig, (2, 3, p + 1), name, extent=ex)
    m = q & (lon >= ex[0]) & (lon <= ex[1]) & (lat >= ex[2]) & (lat <= ex[3])
    o = np.argsort(f[m])
    h = ax.scatter(lon[m][o], lat[m][o], c=f[m][o], s=3.0, marker='s', lw=0, cmap=cmap, vmin=0, vmax=1, transform=proj)
    ax.coastlines(linewidth=0.4, color=INK2)
    axes.append(ax)
cbar(fig, h, axes, 'f per 12.5 km location (2015-23, B+C, N ≥ 100)')
fig.savefig(os.path.join(FIG, 'f_map_zooms.png'), bbox_inches='tight', facecolor='white'); plt.close(fig)

# ---- drift / satellite 2D hists
fig, axs = plt.subplots(1, 2, figsize=(10.5, 4.6), dpi=130)
for ax, x, y, xl, yl in ((axs[0], z['f_early'], z['f_late'], 'f Metop-B 2016-18', 'f Metop-B 2022-24'),
                         (axs[1], z['f_B2024'], z['f_C2024'], 'f Metop-B 2020-24', 'f Metop-C 2020-24')):
    m = np.isfinite(x) & np.isfinite(y)
    hh, xe, ye = np.histogram2d(x[m], y[m], bins=50, range=[[0, 1], [0, 1]])
    im = ax.imshow(hh.T, origin='lower', extent=[0, 1, 0, 1], cmap=cmap, norm=LogNorm(vmin=1, vmax=hh.max()))
    ax.plot([0, 1], [0, 1], color=INK2, lw=0.7, ls='--')
    ax.axvline(0.5, color=INK2, lw=0.6, ls=':'); ax.axhline(0.5, color=INK2, lw=0.6, ls=':')
    r = np.corrcoef(x[m], y[m])[0, 1]
    ax.set_xlabel(xl); ax.set_ylabel(yl); ax.set_title(f'{m.sum()} locations (N ≥ 100 in both), r = {r:.3f}', loc='left')
    for s in ax.spines.values():
        s.set_edgecolor(GRID)
cb = fig.colorbar(im, ax=axs, fraction=0.03, pad=0.02); cb.set_label('locations per bin (log)'); cb.outline.set_edgecolor(GRID)
fig.savefig(os.path.join(FIG, 'drift.png'), bbox_inches='tight', facecolor='white'); plt.close(fig)

# ---- switchers map
fe, fl = z['f_early'], z['f_late']; m = np.isfinite(fe) & np.isfinite(fl)
on = m & (fe <= 0.5) & (fl > 0.5); off = m & (fe > 0.5) & (fl <= 0.5); keep = m & (fe > 0.5) & (fl > 0.5)
fig = plt.figure(figsize=(14, 6.2), dpi=130)
ax = mapax(fig, (1, 1, 1), f'Metop-B locations by class at f = 0.5, 2016-18 → 2022-24   '
           f'(kept {keep.sum()}, switched on {on.sum()}, switched off {off.sum()})')
ax.scatter(lon[keep], lat[keep], s=0.3, c='#b6d5f8', lw=0, transform=proj, label=f'masked in both ({keep.sum()})')
ax.scatter(lon[off], lat[off], s=1.2, c=BLUE, lw=0, transform=proj, label=f'switched off: > 0.5 → ≤ 0.5 ({off.sum()})')
ax.scatter(lon[on], lat[on], s=1.2, c=RED, lw=0, transform=proj, label=f'switched on: ≤ 0.5 → > 0.5 ({on.sum()})')
lg = ax.legend(loc='lower left', markerscale=8, frameon=True, fontsize=8.5); lg.get_frame().set_edgecolor(GRID)
fig.savefig(os.path.join(FIG, 'drift_switchers.png'), bbox_inches='tight', facecolor='white'); plt.close(fig)

# ---- seasonality
mo = z['monthly2024']
fig, axs = plt.subplots(1, 2, figsize=(11, 3.8), dpi=130)
for i, t in enumerate(THRS):
    for k, ax in ((2, axs[0]), (3, axs[1])):
        ax.plot(mo[:, 0], mo[:, k + 2 * i], color=THR_COL[t], lw=2, marker='o', ms=4)
        ax.annotate(f'f > {t}', (12, mo[-1, k + 2 * i]), xytext=(4, 0), textcoords='offset points',
                    va='center', fontsize=8, color=INK)
for ax, yl in ((axs[0], 'hit rate'), (axs[1], 'false-alarm fraction')):
    ax.set_xlim(0.7, 13.6); ax.set_xticks(range(1, 13)); ax.set_xlabel('month of 2024'); ax.set_ylabel(yl); style(ax)
    ax.set_ylim(0, 1)
axs[0].set_title('Static 2015-23 masks on H121 2024 (B+C, pop A)', loc='left')
fig.tight_layout(); fig.savefig(os.path.join(FIG, 'seasonality.png'), facecolor='white'); plt.close(fig)

# ---- H139 removed fraction per month
m6 = z['monthly_h139']   # cols: mth, [H139 b static A,R], [H139 c static A,R], [H121 b real A,R], [H121 c real A,R], [H121 b static A,R]
fig, axs = plt.subplots(1, 2, figsize=(11, 3.8), dpi=130, sharey=True)
for ax, off_, pname in ((axs[0], 0, 'pop A'), (axs[1], 1, 'pop R (full reader QC)')):
    series = [('H139 B, static mask', 1, BLUE, '-'), ('H139 C, static mask', 3, BLUE, '--'),
              ('H121 2024 B, real mask 4', 5, ORANGE, '-'), ('H121 2024 C, real mask 4', 7, ORANGE, '--')]
    for lab, col, colr, ls in series:
        ax.plot(m6[:, 0], 100 * m6[:, col + off_], color=colr, ls=ls, lw=2, label=lab)
    ax.set_xticks(range(1, 13)); ax.set_xlabel('calendar month (H139: 2025 + 2026 pooled)'); style(ax)
    ax.set_title(pname, loc='left')
axs[0].set_ylabel('% of obs removed'); axs[0].set_ylim(bottom=0)
lg = axs[1].legend(fontsize=8, frameon=True); lg.get_frame().set_edgecolor(GRID)
fig.suptitle(f'Obs removed: static mask f > {THR} on H139 vs real mask 4 on H121 2024', x=0.06, ha='left', fontsize=10.5)
fig.tight_layout(); fig.savefig(os.path.join(FIG, 'h139_removed.png'), facecolor='white'); plt.close(fig)

# ---- H139 maps
mask = (f > THR)
N139 = z['N_h139'].astype(float); N24 = z['N_h121_2024'].astype(float); K24 = z['K_h121_2024'].astype(float)
fig = plt.figure(figsize=(14, 4.2), dpi=130)
a1 = mapax(fig, (1, 2, 1), f'H139 2025-26 (B+C): fraction of obs removed by static mask f > {THR}\n'
           f'overall {100*N139[mask].sum()/N139.sum():.2f}%')
h = a1.imshow(grid_ratio(np.where(mask, N139, 0), N139, 1.0, 20), origin='lower', extent=[-180, 180, -90, 90],
              cmap=cmap, vmin=0, vmax=1, interpolation='nearest', transform=proj)
a2 = mapax(fig, (1, 2, 2), f'H121 2024 (B+C): fraction of obs with real mask 4 set\noverall {100*K24.sum()/N24.sum():.2f}%')
a2.imshow(grid_ratio(K24, N24, 1.0, 20), origin='lower', extent=[-180, 180, -90, 90],
          cmap=cmap, vmin=0, vmax=1, interpolation='nearest', transform=proj)
cbar(fig, h, [a1, a2], 'fraction of pop-A obs in 1° cell removed (white: < 20 obs)')
fig.savefig(os.path.join(FIG, 'h139_maps.png'), bbox_inches='tight', facecolor='white'); plt.close(fig)
print('wrote figs to', FIG)
