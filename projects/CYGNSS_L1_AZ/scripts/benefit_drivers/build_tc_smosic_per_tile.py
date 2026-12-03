#!/usr/bin/env python3
"""Per-tile SMOS-IC triple collocation (and SMOS-IC IV) table for the CYGNSS L1 AZ arms.

Same setup as tc_iv_per_tile.csv (built by _build_tc_iv_per_tile.py on Discover, in
cygl1_operator_test/benefit_drivers/), but the TC primary is SMOS-IC instead of SMAP L3:
triplet (smosic, model, ascat_h121), runs OL / L1_filt275 / L3, 2020-01-01..2022-12-31,
annual, Nmin = 20, r2_floor = 0.001.  IV: smosic, lag 2, Nmin = 100.

Loading and deltas come from iv_tc_az_maps.py (load_tile_map, tc_file, load_tc, iv_file,
load_iv, clamp01, compare_tc / compare_iv with use_mask=False), so the definitions and the
sign convention (positive = arm better) are the same as in tc_iv_per_tile.csv.  The script
stops if any TC file's metadata differs from that setup.  It only reads the step4 npz files and
the existing table, and writes one CSV.

Run on Discover:
  /usr/local/other/GEOSpyD/25.3.1-0/2025-10-07/envs/py3.13/bin/python3 -I \\
      projects/CYGNSS_L1_AZ/scripts/benefit_drivers/build_tc_smosic_per_tile.py
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

SCRIPTS = Path(__file__).resolve().parents[1]
PROJ = SCRIPTS.parent
sys.path.insert(0, str(SCRIPTS))
import iv_tc_az_maps as M  # noqa: E402

PRIMARY = "smosic"
SECONDARY = "ascat_h121"
START, END, SEASON, TC_NMIN, R2_FLOOR = "20200101", "20221231", "annual", 20, 0.001
IV_LAG, IV_NMIN = 2, 100
RUNS = ("OL", "L1_filt275", "L3")
LABEL = {"OL": "OL", "L1_filt275": "L1", "L3": "L3"}
TILE_COLS = ["tile_axis_index", "tile_id", "idx0", "i_indg", "j_indg", "com_lon", "com_lat",
             "n_l1_obs", "in_l1_mask"]
DEFAULT_OUT = PROJ / "docs/iv_tc_az_figures/tc_smosic_per_tile.csv"
DEFAULT_SMAP_TABLE = Path("/discover/nobackup/projects/land_da/cygl1_operator_test/benefit_drivers/"
                          "tc_iv_per_tile.csv")


def check_tc_metadata(path: Path) -> dict:
    """Print and check the TC file's setup; raise if it differs from the SMAP-table setup."""
    with np.load(path, allow_pickle=True) as z:
        meta = {"source_names": tuple(str(s) for s in z["source_names"]),
                "start_date": str(z["start_date"]), "end_date": str(z["end_date"]),
                "season": str(z["season"]), "Nmin": int(z["Nmin"]), "r2_floor": float(z["r2_floor"]),
                "primary_climatology_window_days": int(z["primary_climatology_window_days"]),
                "primary_climatology_min_count": int(z["primary_climatology_min_count"]),
                "paired_days": int(z["paired_days"]), "missing_days": int(z["missing_days"])}
    print(f"{path}\n  {meta}")
    assert meta["source_names"] == (PRIMARY, "model", SECONDARY), meta["source_names"]
    assert (meta["start_date"], meta["end_date"]) == (START, END), (meta["start_date"], meta["end_date"])
    assert meta["season"] == SEASON, meta["season"]
    assert meta["Nmin"] == TC_NMIN, meta["Nmin"]
    assert meta["r2_floor"] == R2_FLOOR, meta["r2_floor"]
    return meta


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--root", type=Path, default=M.DEFAULT_ROOT, help="iv_tc output root (step4_tc, step4_iv)")
    p.add_argument("--smap-table", type=Path, default=DEFAULT_SMAP_TABLE,
                   help="existing SMAP-triplet tc_iv_per_tile.csv, used to check the tile rows")
    p.add_argument("--out", type=Path, default=DEFAULT_OUT)
    a = p.parse_args(argv)

    tm = M.load_tile_map()
    assert len(tm) == 909 and tm.idx0.nunique() == 909

    tc = {}
    for run in RUNS:
        path = M.tc_file(a.root, run, START, END, primary=PRIMARY, secondary=SECONDARY,
                         season=SEASON, nmin=TC_NMIN)
        check_tc_metadata(path)
        tc[run] = M.load_tc(path, tm)
        assert tc[run].attrs["names"] == (PRIMARY, "model", SECONDARY)

    iv = {}
    for run in RUNS:
        path = M.iv_file(a.root, PRIMARY, run, START, END, lag=IV_LAG, nmin=IV_NMIN)
        if path.exists():
            iv[run] = M.load_iv(path, tm)
            print(f"{path}\n  Nmin={iv[run].attrs['Nmin']}")
        else:
            print(f"missing IV file: {path}")
    have_iv = len(iv) == len(RUNS)

    out = tm[TILE_COLS].copy()
    for run in RUNS:
        lab, d = LABEL[run], tc[run]
        assert (d.tile_axis_index.to_numpy() == out.tile_axis_index.to_numpy()).all()
        out[f"tc_N_{lab}"] = d.N
        out[f"tc_R2mod_{lab}"] = M.clamp01(d.r2_mod)
        out[f"tc_sigma2mod_{lab}"] = d.sig2_mod
        out[f"tc_R2_smosic_{lab}"] = M.clamp01(d.r2_pri)
        out[f"tc_sigma2_smosic_{lab}"] = d.sig2_pri
        out[f"tc_R2_ascatH121_{lab}"] = M.clamp01(d.r2_sec)
        out[f"tc_sigma2_ascatH121_{lab}"] = d.sig2_sec

    cmp = {arm: M.compare_tc(tc["OL"], tc[arm], tm, use_mask=False) for arm in ("L1_filt275", "L3")}
    cmp13 = M.compare_tc(tc["L3"], tc["L1_filt275"], tm, use_mask=False)
    out["d_tc_R2mod_L1_minus_OL"] = cmp["L1_filt275"].d_r2
    out["d_tc_R2mod_L3_minus_OL"] = cmp["L3"].d_r2
    out["d_tc_R2mod_L1_minus_L3"] = cmp13.d_r2
    out["d_tc_pctSigma2inv_L1_minus_OL"] = cmp["L1_filt275"].pct_sig2_inv
    out["d_tc_pctSigma2inv_L3_minus_OL"] = cmp["L3"].pct_sig2_inv

    if have_iv:
        for run in RUNS:
            lab, d = LABEL[run], iv[run]
            assert (d.tile_axis_index.to_numpy() == out.tile_axis_index.to_numpy()).all()
            out[f"iv_N_smosic_{lab}"] = d.N
            out[f"iv_R_smosic_{lab}"] = d.R
        for arm in ("L1_filt275", "L3"):
            _, dr = M.compare_iv(iv["OL"], iv[arm], tm, use_mask=False)
            out[f"d_iv_R_smosic_{LABEL[arm]}_minus_OL"] = dr

    # Rows must line up with the SMAP-triplet table so the two can be swapped in fig_sat.
    ref = pd.read_csv(a.smap_table)
    assert len(out) == len(ref) == 909
    for col in ("tile_axis_index", "tile_id"):
        assert (out[col].to_numpy() == ref[col].to_numpy()).all(), f"{col} differs from {a.smap_table}"
    for col in ("com_lon", "com_lat"):
        assert np.allclose(out[col].to_numpy(), ref[col].to_numpy(), rtol=0, atol=1e-6), \
            f"{col} differs from {a.smap_table}"

    a.out.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(a.out, index=False)
    print(f"\nwrote {a.out}  shape={out.shape}")

    # Domain means over the in_l1_mask tiles, SMOS table next to the SMAP table.
    mask_s, mask_r = out.in_l1_mask.to_numpy(bool), ref.in_l1_mask.to_numpy(bool)
    print(f"\nin_l1_mask tiles: {mask_s.sum()}")
    print(f"{'column':28s} {'SMOS mean':>10s} {'SMOS n':>7s} {'SMAP mean':>10s} {'SMAP n':>7s}")
    for col in ("d_tc_R2mod_L1_minus_OL", "d_tc_R2mod_L3_minus_OL", "d_tc_R2mod_L1_minus_L3",
                "d_tc_pctSigma2inv_L1_minus_OL", "d_tc_pctSigma2inv_L3_minus_OL"):
        s, r = out.loc[mask_s, col], ref.loc[mask_r, col]
        print(f"{col:28s} {s.mean():10.4f} {s.notna().sum():7d} {r.mean():10.4f} {r.notna().sum():7d}")
    if have_iv:
        for lab in ("L1", "L3"):
            s = out.loc[mask_s, f"d_iv_R_smosic_{lab}_minus_OL"]
            print(f"d_iv_R_smosic_{lab}_minus_OL{'':6s} {s.mean():10.4f} {s.notna().sum():7d}")


if __name__ == "__main__":
    main()
