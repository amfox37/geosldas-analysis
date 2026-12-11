# CYGNSS L1 O-F stats from AZ OL (OLv8_M36_AZ_fixedop), 2020-2022
Scripts: extract_l1.py (ens_avg ObsFcstAna -> l1_obs.npz; file species idx 13 = CYGNSS_L1, errstd 3.0, old numbering),
stats_l1.py (-> stats_report.txt), implied_after_clim.py (leave-one-year-out pentad clim -> implied_after_clim.txt).
Domain is AZ box only (29-40N, -118..-106), so bands are 29-33 / 33-36.5 / 36.5-40N, not tropics/extratropics.
Run: python3 -I extract_l1.py <ens_avg> l1_obs.npz 13 ; python3 -I stats_l1.py l1_obs.npz 3.0

compare_scaling_file.py / _meanonly.py: apply the real scaling file (z-score or mean-only) to the OL obs, recompute O-F stats.
Key results (2026-12-11): raw implied err 4.04 dB; z-score 3.11 (std O-F 3.32); mean-only 3.18 (3.38; north band worse);
errstd 3.0 matches overall but implied err is ~2.2-2.8 dB Dec-Jan/Apr-Jun/Nov vs 4-5 dB Jul/Oct/Feb-Mar 2022.
l1_obs.npz (32 MB extracted obs table) is NOT in git; regenerate with extract_l1.py (~30 s).
