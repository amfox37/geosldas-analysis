#!/usr/bin/env python3
"""
Report for j1j2_disagree.py: where and why VIIRS J1 (VJ110C1) gives more snow than J2 (VJ210C1), 2023-08 .. 2026-07.

Reads <project>/output/j1j2_disagree/acc_*.npz and daily_*.csv. Writes to docs/viirs_transition_report_figures/:
  J1J2_summary.md          numbers (auto-generated)
  J1J2_1_maps.png          0.5 deg maps, Northern Hemisphere: snow-call asymmetry, mean SCF difference,
                           coverage asymmetry on snowy cells, mean Clear_Index difference
  J1J2_2_clear_index.png   disagreement by cloudiness (min Clear_Index) and by Clear_Index difference
  J1J2_3_monthly.png       monthly series, Northern Hemisphere north of 30N
Sign convention everywhere: J1 - J2 (red = J1 higher / more snow, blue = J2 higher).
"""

import glob
from pathlib import Path

import cartopy.crs as ccrs
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm  # noqa: E402

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[1]
IN = PROJECT / 'output' / 'j1j2_disagree'
FIG = PROJECT / 'docs' / 'viirs_transition_report_figures'

C1, C2 = '#257de0', '#f47230'                     # categorical slots 1-2 (J2 blue, J1 orange in line/bar charts)
TEXT2 = '#666666'
DIV = LinearSegmentedColormap.from_list('j1j2', ['#0f4a96', '#519ced', '#efefef', '#f28c8c', '#b3211f'])
DIV.set_bad((0, 0, 0, 0))
MIN_N = 200                                       # min both-snowy cell-days per 0.5 deg box to draw it
REASONS = ['cloudy (Clear_Index <= 20)', 'Snow_Cover > 100 (night, no decision, fill)', 'Clear_Index flag > 100',
           'Basic_QA not 0 or 3']


def load():
    files = sorted(glob.glob(str(IN / 'acc_*.npz')))
    acc = None
    for f in files:
        z = dict(np.load(f))
        acc = z if acc is None else {k: acc[k] + z[k] for k in acc}
    daily = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(str(IN / 'daily_*.csv')))], ignore_index=True)
    return acc, daily, [Path(f).stem[4:] for f in files]


def ratio(a, b, mask):
    out = np.full(a.shape, np.nan)
    out[mask] = a[mask] / b[mask]
    return out


def maps(acc):
    n = acc['n_bs']
    ok = n >= MIN_N
    cov_den = n + acc['k1only_snow'] + acc['k2only_snow']
    panels = [
        ('Snow-call asymmetry: (J1-only snow - J2-only snow) / both-snowy cells, %',
         100 * ratio(acc['j1only'] - acc['j2only'], n, ok), 4.0),
        ('Mean SCF difference J1 - J2 on both-snowy cells', ratio(acc['sum_ds'], n, ok), 0.04),
        ('Snowy coverage asymmetry: (J1-only kept - J2-only kept, SCF > 0) / snowy cells, %',
         100 * ratio(acc['k1only_snow'] - acc['k2only_snow'], cov_den, ok), 6.0),
        ('Mean Clear_Index difference J1 - J2 on both-snowy cells (percentage points)', ratio(acc['sum_dci'], n, ok), 6.0),
    ]
    lon = np.arange(-180, 180, 0.5) + 0.25
    lat = 90 - 0.25 - 0.5 * np.arange(360)
    proj = ccrs.NorthPolarStereo(central_longitude=-45)
    fig, axs = plt.subplots(2, 2, figsize=(11, 10.5), subplot_kw=dict(projection=proj))
    for ax, (title, val, lim) in zip(axs.flat, panels):
        ax.set_extent([-180, 180, 30, 90], ccrs.PlateCarree())
        im = ax.pcolormesh(lon, lat, np.ma.masked_invalid(val), cmap=DIV, norm=TwoSlopeNorm(0, -lim, lim),
                           transform=ccrs.PlateCarree(), shading='nearest', rasterized=True)
        ax.coastlines(resolution='50m', linewidth=0.4, color='#555555')
        ax.set_title(title, fontsize=8.5)
        cb = fig.colorbar(im, ax=ax, orientation='horizontal', fraction=0.045, pad=0.03, extend='both')
        cb.ax.tick_params(labelsize=7)
    fig.suptitle('VIIRS J1 (NOAA-20) vs J2 (NOAA-21), 2023-08 to 2026-07, run QC. Red = J1 higher, blue = J2 higher. '
                 f'Boxes with < {MIN_N} cell-days blank.', fontsize=9)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    fig.savefig(FIG / 'J1J2_1_maps.png', dpi=130)
    plt.close(fig)


def ci_fig(acc):
    cb, db = acc['ci_bins'], acc['dci_bins']
    ci_lab = ['21-40', '41-60', '61-80', '81-99', '100']
    fig, axs = plt.subplots(1, 2, figsize=(11, 4))
    x = np.arange(len(ci_lab))
    w = 0.38
    axs[0].bar(x - w / 2 - 0.01, 100 * cb[:, 1] / cb[:, 0], w, color=C2, label='J1 says snow, J2 not')
    axs[0].bar(x + w / 2 + 0.01, 100 * cb[:, 2] / cb[:, 0], w, color=C1, label='J2 says snow, J1 not')
    axs[0].set_xticks(x, [f'{lab}\n({cb[i, 0] / 1e6:.0f}M)' for i, lab in enumerate(ci_lab)])
    axs[0].set_xlabel('min(Clear_Index J1, J2), % of cell clear (cell-days)')
    axs[0].set_ylabel('% of both-snowy cell-days (threshold SCF 0.55)')
    axs[0].legend(frameon=False, fontsize=8)
    # by Clear_Index difference: inner bins only (edges -85..85 -> centres -80..80)
    cen = np.arange(-80, 81, 10)
    inner = db[1:-1]
    keep = inner[:, 0] >= 1e5
    axs[1].plot(cen[keep], inner[keep, 3] / inner[keep, 0], color=C2, lw=2, marker='o', ms=5)
    axs[1].axhline(0, color='#bbbbbb', lw=0.8)
    axs[1].axvline(0, color='#bbbbbb', lw=0.8)
    axs[1].set_xlabel('Clear_Index J1 - J2 (percentage points; > 0: J1 sees the cell clearer)')
    axs[1].set_ylabel('mean SCF J1 - J2')
    axs[1].set_title('SCF difference vs Clear_Index difference (bins with >= 100k cell-days)', fontsize=9)
    axs[0].set_title('Snow / no-snow disagreement by cloudiness', fontsize=9)
    fig.tight_layout()
    fig.savefig(FIG / 'J1J2_2_clear_index.png', dpi=130)
    plt.close(fig)


def monthly(daily):
    d = daily[daily.lat0 >= 30].copy()
    d['month'] = pd.to_datetime(d.day).dt.to_period('M').dt.to_timestamp()
    g = d.groupby('month')[['n_bs', 'j1only', 'j2only', 'sum_ds', 'k1only_snow', 'k2only_snow']].sum()
    g = g[g.n_bs >= 1e5]
    fig, axs = plt.subplots(3, 1, figsize=(10, 8), sharex=True)
    axs[0].plot(g.index, 100 * g.j1only / g.n_bs, color=C2, lw=2, marker='o', ms=4, label='J1 says snow, J2 not')
    axs[0].plot(g.index, 100 * g.j2only / g.n_bs, color=C1, lw=2, marker='o', ms=4, label='J2 says snow, J1 not')
    axs[0].set_ylabel('% of both-snowy cell-days')
    axs[0].legend(frameon=False, fontsize=8)
    axs[1].plot(g.index, g.sum_ds / g.n_bs, color=C2, lw=2, marker='o', ms=4)
    axs[1].axhline(0, color='#bbbbbb', lw=0.8)
    axs[1].set_ylabel('mean SCF J1 - J2')
    axs[2].plot(g.index, g.k1only_snow / 1e6, color=C2, lw=2, marker='o', ms=4, label='kept by J1 only (SCF > 0)')
    axs[2].plot(g.index, g.k2only_snow / 1e6, color=C1, lw=2, marker='o', ms=4, label='kept by J2 only (SCF > 0)')
    axs[2].set_ylabel('snowy cell-days (M)')
    axs[2].legend(frameon=False, fontsize=8)
    for ax in axs:
        ax.grid(axis='y', color='#eeeeee', lw=0.8)
        ax.spines[['top', 'right']].set_visible(False)
    axs[0].set_title('J1 vs J2 by month, north of 30N (months with >= 100k both-snowy cell-days)', fontsize=9)
    fig.tight_layout()
    fig.savefig(FIG / 'J1J2_3_monthly.png', dpi=130)
    plt.close(fig)
    return g


def summary(acc, daily, months, g):
    n, a1, a2 = acc['n_bs'].sum(), acc['j1only'].sum(), acc['j2only'].sum()
    md = ['# VIIRS J1 vs J2: where and why J1 gives more snow (auto-generated by `j1j2_disagree_report.py`)', '',
          f'Months: {months[0]} to {months[-1]} ({len(months)}), {int(acc["ndays"])} days with both files. Cell level, '
          '0.05 deg CMG, run QC (Snow_Cover <= 100, 20 < Clear_Index <= 100, Basic_QA 0 or 3). "Both-snowy" = kept by '
          'both, SCF > 0 in at least one.', '',
          '## Totals (global)', '',
          '| quantity | value |', '|---|---|',
          f'| both-snowy cell-days | {n / 1e6:.1f} M |',
          f'| J1 >= 0.55, J2 < 0.55 | {a1 / 1e6:.2f} M ({100 * a1 / n:.2f}%) |',
          f'| J2 >= 0.55, J1 < 0.55 | {a2 / 1e6:.2f} M ({100 * a2 / n:.2f}%) |',
          f'| ratio J1-only / J2-only | {a1 / a2:.2f} |',
          f'| mean SCF J1 - J2 (both-snowy) | {acc["sum_ds"].sum() / n:+.4f} |',
          f'| mean Clear_Index J1 - J2 (both-snowy) | {acc["sum_dci"].sum() / n:+.2f} |',
          f'| kept by J1 only / J2 only, any SCF | {acc["k1only"].sum() / 1e6:.1f} M / {acc["k2only"].sum() / 1e6:.1f} M '
          f'(ratio {acc["k1only"].sum() / acc["k2only"].sum():.2f}) |',
          f'| kept by J1 only / J2 only, SCF > 0 | {acc["k1only_snow"].sum() / 1e6:.2f} M / '
          f'{acc["k2only_snow"].sum() / 1e6:.2f} M (ratio {acc["k1only_snow"].sum() / acc["k2only_snow"].sum():.2f}) |',
          '', '## Why the other satellite rejected a cell that one satellite kept', '',
          '| kept by | kept SCF | ' + ' | '.join(REASONS) + ' |', '|---' * (2 + len(REASONS)) + '|']
    for sat, nm in enumerate(('J1 (J2 rejected)', 'J2 (J1 rejected)')):
        for sn, lab in enumerate(('= 0', '> 0')):
            r = acc['reasons'][sat, sn]
            md.append(f'| {nm} | {lab} | ' + ' | '.join(f'{100 * v / r.sum():.1f}%' for v in r) + f' |')
    cb = acc['ci_bins']
    md += ['', '## By cloudiness: min(Clear_Index J1, J2) on both-snowy cells', '',
           '| min Clear_Index | cell-days (M) | J1-only snow % | J2-only snow % | ratio | mean SCF J1 - J2 |',
           '|---|---|---|---|---|---|']
    for lab, r in zip(['21-40', '41-60', '61-80', '81-99', '100'], cb):
        md.append(f'| {lab} | {r[0] / 1e6:.1f} | {100 * r[1] / r[0]:.2f} | {100 * r[2] / r[0]:.2f} | {r[1] / r[2]:.2f} | '
                  f'{r[3] / r[0]:+.4f} |')
    d = daily.copy()
    md += ['', '## By latitude band (all months)', '',
           '| band | both-snowy (M) | J1-only snow % | J2-only snow % | ratio | mean SCF J1 - J2 | snowy kept J1 only / J2 only |',
           '|---|---|---|---|---|---|---|']
    for lat0, r in d.groupby('lat0')[['n_bs', 'j1only', 'j2only', 'sum_ds', 'k1only_snow', 'k2only_snow']].sum().iterrows():
        if r.n_bs < 1e5:
            continue
        md.append(f'| {lat0}..{lat0 + 10} | {r.n_bs / 1e6:.1f} | {100 * r.j1only / r.n_bs:.2f} | {100 * r.j2only / r.n_bs:.2f} | '
                  f'{r.j1only / max(r.j2only, 1):.2f} | {r.sum_ds / r.n_bs:+.4f} | {r.k1only_snow / max(r.k2only_snow, 1):.2f} |')
    md += ['', '## Monthly, north of 30N', '', '| month | both-snowy (M) | J1-only % | J2-only % | mean SCF J1 - J2 | '
           'snowy kept J1 only / J2 only |', '|---|---|---|---|---|---|']
    for t, r in g.iterrows():
        md.append(f'| {t:%Y-%m} | {r.n_bs / 1e6:.1f} | {100 * r.j1only / r.n_bs:.2f} | {100 * r.j2only / r.n_bs:.2f} | '
                  f'{r.sum_ds / r.n_bs:+.4f} | {r.k1only_snow / max(r.k2only_snow, 1):.2f} |')
    md += ['', 'Figures: `J1J2_1_maps.png`, `J1J2_2_clear_index.png`, `J1J2_3_monthly.png`.']
    (FIG / 'J1J2_summary.md').write_text('\n'.join(md) + '\n')
    print('\n'.join(md))


def main():
    acc, daily, months = load()
    maps(acc)
    ci_fig(acc)
    g = monthly(daily)
    summary(acc, daily, months, g)


if __name__ == '__main__':
    main()
