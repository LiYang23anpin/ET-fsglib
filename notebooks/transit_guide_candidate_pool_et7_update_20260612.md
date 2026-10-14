# ET7 Transit Guide Candidate Pool Update And Frame-0 Validation
# Liyang 6.16 updated
## Scope

This archive records the 2026-06-12 update that switches ET7 transit guide reference-star construction from live Gaia shard queries to a pre-built candidate-pool CSV, and the 2026-06-14 follow-up update that adds a persistent projected-cache layer for the CSV workflow, while keeping the observed-star extraction, matching, and attitude-solving algorithms unchanged.

Updated files:

- `examples3/run_transit_guide_joint_multiframe_pool_et7.py`
- `fsglib/pipeline/run_guide_init.py`
- `fsglib/ephemeris/pipeline.py`
- `examples3/transit_guide_et7_pool.yaml`

Candidate pool used in this update:

- `/home/liyang/ETguider/gaia_dr3_19mag/catalog/guide_transit_subcatalogs/transit_guide_candidate_no_neighbor20_Glt14.csv`

Detector-id mapping configured in YAML:

- `guide_left -> transit_guide_0`
- `guide_top -> transit_guide_1`
- `guide_right -> transit_guide_2`
- `guide_bottom -> transit_guide_3`

## What Changed

### Reference-star source

When `guide_init.reference_candidate_pool_csv` is configured, the guide pipeline now supports three effective reference-source modes:

1. `et_coord_query`: query Gaia shards directly from `et_coord`.
2. `candidate_pool_csv_runtime_projection`: load the stored CSV and reproject every needed row at runtime.
3. `candidate_pool_projected_cache`: load a previously projected cache file and reuse stored `xpix/ypix` and inertial LOS vectors directly.

For the persistent projected-cache mode, the pipeline now:

1. Checks whether a projected-cache CSV and matching meta JSON already exist.
2. Verifies that the cache metadata still matches the current raw CSV, detector map, `target_epoch`, and key `et_coord` inputs.
3. Reuses the projected cache directly when metadata matches.
4. Automatically rebuilds the projected cache once when it is missing or stale.
5. Stores `xpix/ypix` and `los_inertial_x/y/z` in the cache so matching and attitude setup can reuse them without recomputing sky projection or direction vectors.

When no projected cache is available, the runtime CSV path still behaves as before:

1. Loads the stored candidate-pool CSV.
2. Selects the detector-specific subset using `guide_init.reference_candidate_pool_detector_map`.
3. Propagates RA/Dec with the existing astrometry helper in `fsglib/ephemeris/pipeline.py`.
4. Reprojects the candidate stars into the ET guide detector using `transformer.sky_to_focal(...)`.
5. Applies the same magnitude cut, preselect, isolation, and top-k logic already used by the existing guide-reference selection path.
6. Builds the same `ReferenceStar` objects consumed by the current matcher and solver.

### What did not change

The following logic was intentionally left unchanged:

- image preprocessing and saturation masking
- observed-star extraction from ET images
- predicted-position/local-pyramid matching
- attitude top-k selection logic
- attitude solve and robust rejection

## Persistent Projected Cache

### Cache files

Default projected-cache outputs for the current candidate pool:

- `/home/liyang/ETguider/gaia_dr3_19mag/catalog/guide_transit_subcatalogs/transit_guide_candidate_no_neighbor20_Glt14__projected_cache.csv`
- `/home/liyang/ETguider/gaia_dr3_19mag/catalog/guide_transit_subcatalogs/transit_guide_candidate_no_neighbor20_Glt14__projected_cache.csv.meta.json`

Measured file size after building the current cache:

- projected-cache CSV: about `800 KB`
- meta JSON: about `1.6 KB`

### What is stored

The projected-cache CSV stores at least:

- `source_id`
- `runtime_detector_id`
- `source_detector_id`
- `catalog_detector_id`
- `ra_deg`
- `dec_deg`
- `g_mean_mag`
- `xpix`
- `ypix`
- `los_inertial_x`
- `los_inertial_y`
- `los_inertial_z`
- `target_epoch`

The meta JSON stores the rebuild key inputs, including:

- raw candidate-pool CSV path, size, and mtime
- detector-id map
- runtime detector list
- `target_epoch`
- key `et_coord` settings
- key ephemeris settings

### Rebuild policy

The projected cache is designed as a persistent local product, not a short-lived temporary cache.

The pipeline reuses it directly when metadata matches, and rebuilds it only when one of the checked inputs changes, such as:

- the raw candidate-pool CSV file
- `guide_init.reference_candidate_pool_detector_map`
- `guide_init.target_epoch`
- key `et_coord` configuration fields

## Runtime Comparison

The table below summarizes the three practical reference-star source modes for this workflow.

| mode | single-frame time | note | calling file | extra derived storage |
| --- | ---: | --- | --- | ---: |
| Gaia live query | about `231.43 s` | direct `et_coord` query; value inferred from exact stage timings because the long full benchmark was stopped before completion | `examples2/run_transit_guide_joint_multiframe_pool_et7.py` | `0` |
| CSV runtime projection | about `534.73 s` | loads CSV and reprojects stars at runtime; value inferred from exact stage timings | `examples3/run_transit_guide_joint_multiframe_pool_et7.py` | `0` persistent derived storage |
| projected-cache reuse | `227.18 s` | reuses persistent projected cache with stored LOS vectors; measured full single-frame steady-state runtime | `examples3/run_transit_guide_joint_multiframe_pool_et7.py` | about `801.6 KB` |

Notes:

- The `projected-cache reuse` value is a direct end-to-end measurement on frame 0 of the requested dataset.
- The `Gaia live query` value is inferred as `227.18 + (4.266 - 0.016) ≈ 231.43 s` using exact measured reference-build stage timings.
- The `CSV runtime projection` value is inferred as `227.18 + (307.57 - 0.016) ≈ 534.73 s` using exact measured reference-build stage timings.
- The first-ever projected-cache build is a one-time cost. The measured reference-build cost for that first build was `307.57 s`.

### Measured reference-build timings

- Gaia live query reference build: `4.266 s`
- CSV runtime projection reference build, first build: `307.57 s`
- projected-cache reuse reference build: `0.016 s` to `0.021 s`

### Interpretation

After the projected-cache optimization, the steady-state CSV workflow is effectively back to the same order of magnitude as the original Gaia-query workflow.

Under the current measurements, projected-cache reuse is slightly faster than Gaia live query by about `4.25 s` in the reference-build stage, and by about `1.8%` in inferred end-to-end single-frame runtime.

## Repro Commands

### One-click single-frame run

```bash
cd /home/liyang/ET7/ET-fsglib && /home/liyang/anaconda3/envs/py311/bin/python examples3/run_transit_guide_joint_multiframe_pool_et7.py --guide_config examples3/transit_guide_et7_pool.yaml --suffixes 01 --dataset_parent /home/liyang/ET7/Results/Transit/Simulation99m/tran_60frm_Opt50_QE70_psd0p06 --dataset_name_template 'transit_full_{suffix}' --n_frames 60 --frame_start_end 0,0 --output_root /home/liyang/ET7/Results/Transit/AttitudeAlgorithm/tran_60frm_Opt50_QE70_psd0p06_candidatepool_test
```

### One-click cache inspection

```bash
ls -lh /home/liyang/ETguider/gaia_dr3_19mag/catalog/guide_transit_subcatalogs/transit_guide_candidate_no_neighbor20_Glt14__projected_cache.csv /home/liyang/ETguider/gaia_dr3_19mag/catalog/guide_transit_subcatalogs/transit_guide_candidate_no_neighbor20_Glt14__projected_cache.csv.meta.json
```

### Saved outputs from the validation run

- Result JSON: `/home/liyang/ET7/Results/Transit/AttitudeAlgorithm/tran_60frm_Opt50_QE70_psd0p06_candidatepool_test/transit_att_01/joint_multiframe/tran_suffix_01_result_joint_f0000.json`
- Run summary: `/home/liyang/ET7/Results/Transit/AttitudeAlgorithm/tran_60frm_Opt50_QE70_psd0p06_candidatepool_test/run_summary_20260612_100925.json`
- Extra CSV-membership / detector audit summary: `/home/liyang/ET7/ET-fsglib/outputs/candidate_pool_test_summary_frame0.json`

## Validation Dataset

- Dataset root: `/home/liyang/ET7/Results/Transit/Simulation99m/tran_60frm_Opt50_QE70_psd0p06/transit_full_01`
- Frame index: `0`
- Python environment: `/home/liyang/anaconda3/envs/py311/bin/python`

## Frame-0 Validation Results

### Overall outcome

- reference catalog mode: `candidate_pool_projected_cache`
- total reference stars used for matching: `1000`
- total matches before attitude filtering: `599`
- total matches after attitude top-k filtering: `398`
- stars retained by final solver after robust rejection: `394`
- solution valid: `false`
- solution quality: `DEGRADED / NORMAL_4D`
- residual RMS: `1.620385548699153 arcsec`
- robust-rejection count: `4`

The `394` solver stars are smaller than the `398` attitude-filtered matches because the attitude solver rejected 4 measurements during robust validation.

### CSV membership checks

The detector audit summary stored in `/home/liyang/ET7/ET-fsglib/outputs/candidate_pool_test_summary_frame0.json` confirms:

- all reference catalog IDs are in the configured candidate-pool CSV
- all matching catalog IDs are in the configured candidate-pool CSV
- all attitude-matching catalog IDs are in the configured candidate-pool CSV
- the same is true detector-by-detector inside each mapped `transit_guide_*` CSV subset

### Per-detector summary

| detector | CSV input rows | projected rows | preselected | isolated | final reference | matches | attitude matches | extracted candidates | selected observed | saturated pixels | saturation guard pixels | artifact-mask rejected candidates |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| guide_left | 985 | 853 | 350 | 340 | 250 | 192 | 100 | 318 | 300 | 101 | 1245 | 16 |
| guide_top | 558 | 498 | 350 | 348 | 250 | 208 | 100 | 333 | 300 | 17 | 225 | 2 |
| guide_right | 685 | 497 | 350 | 338 | 250 | 101 | 100 | 309 | 300 | 64 | 979 | 17 |
| guide_bottom | 1938 | 1590 | 350 | 346 | 250 | 98 | 98 | 274 | 274 | 262 | 3642 | 58 |

Notes:

- `matches` means matched pairs before the attitude top-k filter.
- `attitude matches` means matched pairs after the current `attitude_topk_per_detector=100` filter.
- `artifact-mask rejected candidates` is an observed-side diagnostic derived by re-running extraction with artifact-overlap rejection disabled while keeping the same preprocessed frame. Under the current configuration this is dominated by saturation-related masks (`saturated` and `saturation_guard`), so it is the practical count of candidates screened out by saturation-related artifact rejection.

### Additional matching facts from the saved result JSON

- matching used `predicted_position_and_local_pyramid`
- `num_reference_stars` reported by matcher debug: `1000`
- `num_observed_input` reported by pyramid debug: `1174`
- final per-detector matches before attitude filtering:
  - `guide_left: 192`
  - `guide_top: 208`
  - `guide_right: 101`
  - `guide_bottom: 98`
- final per-detector matches after attitude filtering:
  - `guide_left: 100`
  - `guide_top: 100`
  - `guide_right: 100`
  - `guide_bottom: 98`

The reason the first three detectors drop to exactly 100 stars is the current configuration:

- `guide_init.attitude_topk_per_detector = 100`

The saved `attitude_filter` block shows:

- bright-star exclusion count: `0`
- top-k exclusion count: `201`
- excluded-by-topk per detector:
  - `guide_left: 92`
  - `guide_top: 108`
  - `guide_right: 1`
  - `guide_bottom: 0`

## Current Algorithm Steps In `examples3/run_transit_guide_joint_multiframe_pool_et7.py`

This section describes the current runtime flow after the candidate-pool update.

### 1. Load and merge configuration

The script loads:

- `configs/base.yaml`
- `examples3/transit_guide_et7_pool.yaml`

Then it applies CLI overrides and cluster-mount path fallback.

Important guide configuration fields for this workflow:

- `guide_init.reference_candidate_pool_csv`
- `guide_init.reference_candidate_pool_detector_map`
- `guide_init.catalog_g_mag_max`
- `guide_init.reference_preselect_topk_per_detector`
- `guide_init.reference_isolation_radius_pix`
- `guide_init.reference_topk_per_detector`
- `guide_init.attitude_topk_per_detector`
- `detector.saturation_value`

### 2. Build ET geometry and detector mapping

At `TransitGuideJointRunner` initialization time, the script:

1. Loads ET registry and transformer.
2. Builds the exact focal-plane geometry adapter.
3. Loads calibration products.
4. Resolves the detector batch directories under the dataset root.
5. Builds `sim_to_detector_map` for each detector so simulated frame coordinates can be shifted into ET detector pixel coordinates.

### 3. Build reference stars for matching

The script calls `_build_reference_stars_for_matching(...)`.

For each detector:

1. If `reference_candidate_pool_csv` is configured, first check whether a matching projected-cache file already exists.
2. If the projected cache exists and metadata matches, load the detector-specific projected-cache subset directly.
3. If the projected cache is missing or stale, rebuild it from the raw CSV by projecting the detector-specific candidate rows with `transformer.sky_to_focal(...)`, then save the persistent cache to disk.
4. Reuse the stored `xpix/ypix` and `los_inertial_x/y/z` values from the projected cache when building `ReferenceStar` objects.
5. Apply magnitude limit `catalog_g_mag_max`.
6. Sort by `g_mean_mag` from bright to faint.
7. Apply `reference_preselect_topk_per_detector`.
8. Apply pixel-space isolation filtering with `reference_isolation_radius_pix`.
9. Apply final `reference_topk_per_detector`.
10. Convert the survivors into `ReferenceStar` objects.

If `reference_candidate_pool_csv` is not configured, this same function falls back to the old `query_detector_sources(...)` path.

### 4. Build observed stars from the ET images

For the requested frame index, `_build_observed_stars(...)` runs per detector:

1. Load the NPZ frame.
2. Run `preprocess_frame(...)`.
3. Apply ADC clipping and generate the `saturated` and `saturation_guard` masks.
4. Run `extract_stars(...)` on the preprocessed image.
5. Reject candidates that overlap artifact masks when `extract.reject_artifact_mask_overlap=true`.
6. Apply `max_observed_per_detector` to cap the observed-star list used downstream.
7. Convert the surviving candidates into `ObservedStar` objects after mapping simulated pixel positions into ET pixel positions.

This is the stage where saturation-related masks remove observed-side candidates before matching.

### 5. Run matching

The script creates a `MatchingContext` and calls `match_stars(...)`.

Under the current configuration, the selected algorithm is:

- `predicted_position_and_local_pyramid`

For the validated frame, all 599 matches came from the predicted-position / local-pyramid path, with no triangle fallback used.

### 6. Filter matches for attitude solving

The script calls `_filter_matching_for_attitude(...)`.

This stage does not change the matching algorithm. It only trims the matched list that goes into the solver:

1. Optionally remove too-bright references using `attitude_exclude_bright_g_mag_min`.
2. Sort remaining matches per detector by reference `mag_g`.
3. Keep at most `attitude_topk_per_detector` per detector.

In this validation run:

- no stars were excluded by `attitude_exclude_bright_g_mag_min`
- 201 stars were dropped only because of `attitude_topk_per_detector=100`

### 7. Solve attitude

The script sends the filtered matches into `solve_attitude(...)`.

The solver then performs:

1. nominal attitude estimation
2. residual evaluation
3. robust outlier rejection according to the configured solver policy

For this frame:

- 398 stars entered the solver
- 4 were rejected during robust validation
- 394 remained in the final solution

### 8. Produce diagnostics and outputs

The script finally computes:

- guide error audit
- error budget ledger
- detector statistics
- meta block recording the reference-star source and configuration

And writes:

- result JSON
- detailed audit JSON
- detailed error-budget JSON

## Interpretation Of The Current Frame-0 Test

1. The candidate-pool switch is working as intended.
   All reference stars and all matched stars used by the frame-0 run are confirmed to come from the configured CSV pool.

2. The reference-pool construction is not the current bottleneck.
   Every detector had enough projected CSV candidates to satisfy the configured `reference_preselect_topk_per_detector=350`, and every detector kept the final `250` references used for matching.

3. The observed-side star count is still detector-limited by saturation and artifact masking.
   `guide_bottom` is the most saturation-affected detector in this frame, with the largest saturation-mask footprint and the largest count of candidates screened out by saturation-related artifact masks.

4. The current invalid final solution is not caused by missing CSV coverage.
   CSV membership passed for all reference and matched stars. The frame still finished as `DEGRADED / NORMAL_4D`, so any remaining quality issue lies downstream in the observed-side data quality, match geometry, or solver validation, not in candidate-pool provenance.

## Where To Change The CSV Input

The current raw candidate-pool CSV path is configured in:

- `examples3/transit_guide_et7_pool.yaml`

The field to edit is:

- `guide_init.reference_candidate_pool_csv`

Optional custom projected-cache output path:

- add `guide_init.reference_candidate_pool_projected_cache_csv` if you want the persistent projected cache to be written somewhere other than the default `__projected_cache.csv` sibling path.

## How To Manually Check Whether A Matching Projected Cache Already Exists

### 1. Check the persistent files directly

Look for these two files:

- `/home/liyang/ETguider/gaia_dr3_19mag/catalog/guide_transit_subcatalogs/transit_guide_candidate_no_neighbor20_Glt14__projected_cache.csv`
- `/home/liyang/ETguider/gaia_dr3_19mag/catalog/guide_transit_subcatalogs/transit_guide_candidate_no_neighbor20_Glt14__projected_cache.csv.meta.json`

### 2. Check the result JSON metadata after a run

The result JSON meta block now records:

- `reference_catalog_mode`
- `reference_candidate_pool_projected_cache_csv`
- `reference_candidate_pool_cache_status_by_detector`

Typical cache-status values are:

- `reused`
- `created_or_rebuilt`

### 3. Check whether the cache still matches the current input

The meta JSON records the rebuild key inputs, so if you changed the raw CSV, detector map, or `target_epoch`, the pipeline will rebuild automatically on the next run.

## 中文简要步骤概括

1. 在 `examples3/transit_guide_et7_pool.yaml` 里设置 `guide_init.reference_candidate_pool_csv`，指向你要使用的候选星表。
2. 首次运行 `examples3/run_transit_guide_joint_multiframe_pool_et7.py` 时，程序会自动检查是否已有匹配的 projected cache。
3. 如果没有，程序会自动从原始 CSV 生成一份长期保存的 projected cache，并同时保存投影坐标和参考星方向向量。
4. 之后再次运行同样配置时，程序会直接复用 projected cache，不再重复投影原始星表。
5. 如果原始 CSV、detector map、`target_epoch` 或关键 `et_coord` 条件变了，程序会自动重建 projected cache。
6. 解算时不需要你手工切换逻辑；只要配置不变，程序会自动优先使用已有 cache。
7. 如果你想手工检查 cache 是否存在，可以直接看 `__projected_cache.csv` 和 `__projected_cache.csv.meta.json` 这两个文件是否已经生成。
