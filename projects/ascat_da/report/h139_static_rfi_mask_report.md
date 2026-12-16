# H139's broken mask 4: can a static RFI mask replace it, and what does dropping it cost?

*2026-12-16, analysis on Discover. Working dir:
`/discover/nobackup/projects/land_da/ASCAT_SSM_CDR/analysis_h139_rfi_mask/`.
Scripts: [`../scripts/h139_rfi_mask/`](../scripts/h139_rfi_mask/). All tables:
[`h139_static_rfi_mask_results.txt`](h139_static_rfi_mask_results.txt) (part 1) and
[`h139_rfi_phase1_results.txt`](h139_rfi_phase1_results.txt) (part 2).*

"Mask N" means `backscatter40_flag` flag_masks value N. Mask 4 is `sigma0_noise_out_of_limits`; mask 1 is
`sigma0_usable`.

## Recommendation

1. **Drop the mask-4 test** in the GEOSldas H SAF reader.
   - For H139 it rejects every obs.
   - In H121, the obs it removed are as good as the clean ones (part 2).
   - Either drop it everywhere, or only when `software_version` is `warp_nrt 2.7.0`. The second option keeps
     H121 runs reproducible, and the test comes back automatically with H SAF's fixed processor.
2. **Add a mask-1 (`sigma0_usable`) test**, as H SAF recommend.
   - It removes the H121 "slightly degraded" obs, which have ~45 % larger errors (about 4 % of H121 obs).
   - It changes nothing in H139 for now.
3. **Don't build a static RFI mask from H121.** It doesn't reproduce mask 4 (part 1), and it isn't needed.
4. **Rerun 2025+ runs** after the reader fix. Plan to move to the reprocessed CDR (~Jan/Feb 2027) and rebuild
   the scaling then.

**Known cost of not having a mask-4 filter in 2025–26:** a dry climatology offset of at most ~0.1 SD, at the ~4 %
of locations that are RFI hotspots.

## Background

H SAF replied on 2026-12-16:
- In H139 (ICDR, `warp_nrt 2.7.0`) and NRT since Jan 2025, masks 2 and 4 carry no information. They are set on
  every obs with valid backscatter, because of a bug in the resampling step.
- Mask 1 and `processing_flag` are correct.
- The existing files won't be corrected.
- Recommended QC: ignore masks 2 and 4, and screen on mask 1 plus `processing_flag` mask 2.
- A processor fix is due ~Jan 2027 and a full CDR reprocessing ~Jan/Feb 2027.

In H121 (CDR, `warp_nrt 2.2.4`), mask 4 is a real noise/RFI screen.

The GEOSldas reader (`develop`) tests three flags: `surface_flag & 1`, `processing_flag & 3` and
`backscatter40_flag & 4`. It does **not** test mask 1. Because of the mask-4 test, it currently gets no ASCAT obs
at all from 2025 on.

## Part 1: a static location mask from H121

**Question:** flag the `location_id`s where H121 sets mask 4 often. Does that static mask reproduce the per-obs
mask 4 well enough to apply it to H139?

### Verdict: not usable

- **No threshold works.** None reaches both ≥ ~80 % hits and ≤ ~20 % false alarms on held-out data, and the
  drift test fails badly.
- **The flag is tied to places.** Metop-B and Metop-C agree almost perfectly (r = 0.999), and the maps show
  sidelobe "spokes" around point sources. Both point to ground-based RFI.
- **But it is not static in time.** The mask-4 rate grew every year, from 1.7 % of obs in 2015 to 12.1 % in
  2024. Locations switch on and almost never off, so any mask built from the past misses a growing share of
  current flags.

### Data and method

**Files.** Every hourly H SAF swath file was read from the GMAO ops tree
(`gmao_ops/obs/reanalysis/land/ASCAT/metop_{b,c}`), with no read errors:

| product | satellite | period | files |
|---|---|---|---|
| H121 | Metop-B | 2015–2024 | 87,382 |
| H121 | Metop-C | 2019-04 – 2024 (its first data) | 50,204 |
| H139 | Metop-B + Metop-C | 2025-01 – 2026-12-09 | 33,383 |

Metop-A was not used. All H121 files are `warp_nrt 2.2.4.post1.dev18`; all H139 files are `warp_nrt 2.7.0`.

**Counts.** For each `location_id` (12.5 km grid) I counted `N`, the obs in the population, and `K`, those of
them with mask 4 set. The counts are kept per satellite-month and per orbit direction.

**Populations:**

| name | definition |
|---|---|
| pop A | SSM valid; `processing_flag & 3 == 0`; not open water; `backscatter40_flag` not fill and mask 1 set |
| pop R | pop A plus the rest of the reader QC except mask 4: wetland < 10 %, topo < 10 %, subsurface < 5 %, sensitivity > 1 dB |

*Correction:* both pops require mask 1 set, which the reader doesn't test. So they leave out the H121 "slightly
degraded" obs: ~6 % of reader-QC obs, ~10 % at hotspots. H139 is not affected, because there mask 1 is set on all
reader-QC obs. This doesn't change the verdict, but the hit and false-alarm numbers below apply to the mask-1-set
subset. Part 2 uses the reader's real population.

**Mask.** f = K/N per location over a build period. A location is masked when f > threshold.

**Grid check.** The grids match. For each `location_id`, lat/lon agree across both products to within 9e-6°.
All 843,275 H139 land locations also appear in H121. In the QC population, H139 sets masks 2 and 4 on
100.000 % of obs, which confirms the H SAF statement.

**Orbit and geometry variables.** Both products have `as_des_pass` and `swath_indicator`. There are no per-beam
variables.

### f per location (build period 2015–23, Metop-B + Metop-C)

f is a continuum, not two clean groups. Weighted by obs count:

| f range | share of obs |
|---|---|
| < 0.05 | 81 % |
| 0.05 – 0.2 | 9 % |
| 0.2 – 0.8 | 9 % |
| > 0.8 | < 1 % |

Every location has ≥ 367 obs over 2015–23, so a minimum count of N ≥ 50, 100 or 200 doesn't change the mask.

![f histogram](h139_rfi_f_hist.png)

**Where mask 4 is set.** Hotspots: central Europe, eastern US and Texas, California, Mexico, the Middle East,
eastern China, SE Brazil and Buenos Aires.

![global f map](h139_rfi_f_map_global.png)

**Point-source pattern.** At native 12.5 km resolution, f forms radial spokes around point sources (Middle
East, India, SE Brazil, Texas). That is the signature of a strong ground emitter seen through the antenna
sidelobes along the beam azimuths.

![zooms](h139_rfi_f_map_zooms.png)

| threshold | masked locations | % of build obs on mask | % of build mask-4 obs on mask |
|---|---|---|---|
| f > 0.1 | 132,122 | 14.8 | 88.5 |
| f > 0.2 | 87,647 | 9.9 | 76.3 |
| f > 0.3 | 59,560 | 6.8 | 63.6 |
| f > 0.5 | 31,037 | 3.6 | 42.2 |
| f > 0.7 | 12,296 | 1.5 | 20.2 |

### Test on held-out data (H121 2024)

The mask is built from 2015–23 and applied to 2024 (Metop-B + Metop-C, pop A). The real mask 4 flags 12.1 % of
2024 obs.

| threshold | hit rate | false alarms | removed by static mask | in-sample 2024 mask (hit / FA) |
|---|---|---|---|---|
| f > 0.1 | 0.688 | 0.414 | 14.2 % | 0.949 / 0.522 |
| f > 0.2 | 0.528 | 0.323 | 9.5 % | 0.890 / 0.437 |
| f > 0.3 | 0.402 | 0.249 | 6.5 % | 0.821 / 0.370 |
| f > 0.5 | 0.242 | 0.139 | 3.4 % | 0.641 / 0.245 |
| f > 0.7 | 0.103 | 0.074 | 1.3 % | 0.443 / 0.142 |

- **Definitions.** Hit rate = 2024 mask-4 obs on masked locations / all 2024 mask-4 obs. False alarms = 2024
  obs on masked locations with mask 4 clear / all 2024 obs on masked locations.
- **Satellites and population.** Metop-B and Metop-C agree to within 0.006. Pop R is slightly better (+0.02
  hits, −0.03 false alarms).
- **Recent build period.** This is the closest stand-in for "build from 2024, apply to 2025". A 2023-only mask
  gives 0.85 / 0.48 at f > 0.1 and 0.46 / 0.20 at f > 0.5. That is better, but it still fails.
- **Upper bound.** Even a mask built from 2024 itself and applied to 2024 can't reach 80 % hits with 20 %
  false alarms. Within a single year, about a third of mask 4 isn't tied to a location.
- **Asc/desc masks** help a little: at f > 0.3, 0.40 / 0.25 becomes 0.44 / 0.23.

### Stability

**Drift (fails).**
- Year by year, the Metop-B mask-4 rate was 1.7, 2.7, 3.3, 4.4, 4.8, 5.6, 7.3, 8.0, 9.4 and 12.1 % for 2015
  through 2024.
- From 2016–18 to 2022–24 at f = 0.5, 47,880 locations switched on and only 3 switched off; 16,330 stayed
  masked.
- A mask built from 2016–18 catches only 17 % of the 2022–24 flags.

**Satellite consistency (excellent).** For 2020–24, Metop-B and Metop-C give r = 0.999, with overall rates of
8.5 % and 8.3 %. Mask 4 belongs to the place and the time, not to the instrument.

![drift and satellite consistency](h139_rfi_drift.png)

**Where new flags appeared.** The newly switched-on locations ring and extend the old hotspots, and add new
regions: eastern China, Mexico, Colombia, Java, Japan and Argentina.

![switchers](h139_rfi_drift_switchers.png)

**Seasonality.** No month fails outright. The hit rate is flat through 2024. False alarms are lowest in
Aug–Sep and highest in Dec–Feb.

![seasonality](h139_rfi_seasonality.png)

### Applied to H139 (2025–26), f > 0.5

- **Removed fraction.** The static mask removes 3.6 % of H139 obs (4.3 % pop R). This is steady across
  satellites, years and months (3.3–3.9 %). The real mask 4 removed 11–13 % of H121 obs in 2024 (pop R
  11–16 %).

![H139 removed fraction](h139_rfi_h139_removed.png)

![H139 maps](h139_rfi_h139_maps.png)

- **Noise check.**
  - Metric: per location, the RMS of the differences between consecutive SSM obs.
  - Comparison: masked against unmasked locations in the same 1° cell.
  - Result: the median ratio is 1.00 (IQR 0.95–1.05), in both H139 and H121 2024.
  - Caveat: the spokes are often wider than 1°, so the unmasked neighbours may be affected too.
  - Earlier finding: obs with mask 4 set were no worse against an open-loop model (test 4 in
    `ASCAT_SSM_CDR/analysis_h139_bsflag/`).

### Part 1 takeaways

- A static location mask from H121 is not a good proxy for mask 4 in 2025–26. With the false-alarm limit met
  (f > 0.5), it catches only ~24 % of the flags. With most of the flags caught (f > 0.1), it removes ~40 % clean
  obs. And either way it falls further behind every year.
- No mask file was produced. The per-location counts for every satellite-month are saved on Discover (`counts/`
  in the working dir), so any period or threshold can be recomputed in seconds.

## Part 2: what does it cost to drop the mask-4 filter?

The question is whether the obs H121 flags with mask 4 are actually worse. If they aren't, H139 without a
mask-4 filter loses nothing. I also scored the "slightly degraded" obs, which are what H SAF's mask-1 test
would remove.

### Data and method

**Data.** H121 2020–24 and H139 2025–26, Metop-B and C, every hourly file (job 59752612, 7.5 min).

**Population.** The reader's actual QC minus the `backscatter40_flag` test, with no mask-1 requirement.

**H121 obs classes** by `backscatter40_flag` value. All H139 obs (value 7 or 15) can't be classified.

| class | value | share of obs, 2020 → 2024 |
|---|---|---|
| clean | 1 | 90.7 → 80.1 % |
| degraded (mask 2 set, mask 1 clear) | 2 | 3.5 → 5.0 % |
| mask 4 | 5 | 5.7 → 12.7 % |
| degraded + mask 4 | 6 | 0.2 → 2.2 % |

**Metop-B/C pairs.** These are the main test: the same `location_id` seen by both satellites 40–60 min apart,
in the same pass direction. d = SSM(B) − SSM(C).
- At the same location, MSD(clean–flagged) − MSD(clean–clean) = σ²(flagged) − σ²(clean). This is the extra
  error variance of the flagged class.
- [d(B flagged, C clean) − d(B clean, C flagged)] / 2 = the bias of flagged obs against clean obs. The B/C
  offset cancels.

**Climatology shift.** Per location and calendar month (which mimics pentad z-score scaling): the SSM mean from
all obs minus the mean from mask-4-clear obs. The second is what the reader keeps today, and what the scaling
statistics were built from.

### Results

![phase 1](h139_rfi_phase1.png)

**Error (pairs, median over locations, by 2015–23 mask-4 frequency f):**

| flagged class | extra error variance | error SD vs clean | bias vs clean |
|---|---|---|---|
| mask 4 | −1 to +3 (%sat)² | 0.98–1.05 | ~0 (−0.1 to +0.2 %sat) |
| degraded (mask 1 clear) | +43 to +52 (%sat)² | ~1.45 | +0.1 to +1.3 %sat |

The clean–clean mean squared difference is ~80–100 (%sat)², for reference.
- **Mask-4 obs are no noisier and not biased** in any f class.
- **Degraded obs are clearly worse.**

**Same location, same month.**
- Mask-4 obs are 0.5–1.6 %sat drier than clean obs, but their within-month SD is no larger.
- The pairs show no bias, so this is probably about which obs get sampled (asc/desc mix, timing within the
  month), not an obs error.

**Climatology shift if mask-4 obs are kept:**

| f | share of land locations | share of obs mask 4 rejects | mean shift (%sat) | in SSM SD units |
|---|---|---|---|---|
| < 0.05 | ~80 % | 1 % | 0.00 | 0.00 |
| 0.05–0.2 | 9 % | 21 % | −0.17 | −0.01 |
| 0.2–0.5 | 7 % | 45 % | −0.48 | −0.02 |
| 0.5–0.8 | 3 % | 77 % | −1.34 | −0.06 |
| ≥ 0.8 | 0.7 % | 91 % | −2.06 | −0.09 |

- The SSM SD changes by < 2 %, except at f ≥ 0.8 (−6 %).
- The largest shifts are in the southeastern US and parts of Europe (map above).

**H139 against H121 at the same locations.**
- The B/C pair RMS difference is ~20 % lower in H139: 8.6–8.8 %sat, against 10.2–11.1 %sat in H121 2024.
- It's lower by the same amount at hotspots and elsewhere, so nothing points to hotspot-specific degradation in
  H139.

### Caveats

- **Persistent errors:** pairs can't see an RFI error that stays constant at a location for years. Per-location,
  per-pentad z-score scaling absorbs that kind of error anyway.
- **Correlated errors:** flagged–flagged pairs could share correlated RFI errors. Clean–flagged pairs aren't
  affected by that, and they also show nothing.
- **Earlier model check:** this agrees with the earlier comparison against an open-loop model (test 4 in
  `ASCAT_SSM_CDR/analysis_h139_bsflag/`). There, dropping mask-4 obs lowered agreement with the model.
- **Not yet done:** in-situ (ISMN) checks at hotspot stations, triple collocation, and paired DA runs. These are
  optional confirmations; a DA run is mainly worth doing to test the mask-1 change.
