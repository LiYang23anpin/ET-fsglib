from __future__ import annotations

from datetime import datetime
from functools import lru_cache
import hashlib
import json
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from astropy.table import Table

from fsglib.attitude.solver import solve_attitude
from fsglib.common.coords import radec_to_unit_vector
from fsglib.common.io import load_npz_frame
from fsglib.common.types import AttitudeSolveInput, MatchingContext, ObservedStar
from fsglib.ephemeris.guide_geometry import build_exact_focalplane_geometry_adapter
from fsglib.ephemeris.pipeline import (
    project_tabular_catalog_rows_to_detector,
    reference_weight_from_magnitudes,
)
from fsglib.ephemeris.types import ReferenceStar
from fsglib.extract.pipeline import extract_stars
from fsglib.match.pipeline import match_stars
from fsglib.pipeline.convert import (
    observed_weight_from_sigma,
    propagate_centroid_covariance,
)
from fsglib.pipeline.error_budget import build_error_budget_ledger
from fsglib.pipeline.guide_error_audit import compute_guide_error_audit
from fsglib.preprocess.calibration import load_calibration_products
from fsglib.preprocess.pipeline import preprocess_frame


def _load_et_coord(cfg: dict) -> tuple[Any, Any, Any, Any]:
    et_cfg = cfg["et_coord"]
    src_dir = Path(et_cfg["src_dir"]).expanduser().resolve()
    if str(src_dir) not in sys.path:
        sys.path.insert(0, str(src_dir))

    from et_coord import ETCoordConfig, GaiaCatalog, GaiaSourceFilter, Transformer, load_registry

    data_dir = Path(et_cfg["data_dir"]).expanduser().resolve()
    config_factory = et_cfg.get("config_factory")
    coord_config = ETCoordConfig() if config_factory is None else getattr(ETCoordConfig, str(config_factory))()
    if "strict_validation" in et_cfg:
        coord_config.strict_validation = bool(et_cfg["strict_validation"])
    registry = load_registry(data_dir, coord_config)
    transformer = Transformer(registry)
    catalog = GaiaCatalog(
        Path(et_cfg["gaia_root_dir"]).expanduser().resolve(),
        cache_size=int(et_cfg.get("gaia_cache_size", 8)),
    )
    return registry, transformer, catalog, GaiaSourceFilter


def _guide_entries(cfg: dict) -> list[dict]:
    entries = cfg.get("guide_init", {}).get("detector_batches", [])
    if not entries:
        raise ValueError("guide_init.detector_batches is empty")
    return entries


@lru_cache(maxsize=4)
def _read_reference_candidate_pool_csv(csv_path: str) -> pd.DataFrame:
    return pd.read_csv(csv_path)


def _reference_candidate_pool_path(cfg: dict) -> Path | None:
    value = cfg.get("guide_init", {}).get("reference_candidate_pool_csv")
    if value is None:
        return None
    text = str(value).strip()
    if not text:
        return None
    return Path(text).expanduser().resolve()


def _reference_catalog_mode(cfg: dict) -> str:
    return "candidate_pool_projected_cache" if _reference_candidate_pool_path(cfg) is not None else "et_coord_query"


def _reference_candidate_pool_detector_map(cfg: dict) -> dict[str, str]:
    mapping = cfg.get("guide_init", {}).get("reference_candidate_pool_detector_map") or {}
    return {str(key): str(value) for key, value in mapping.items()}


def _reference_candidate_pool_projected_cache_path(cfg: dict) -> Path | None:
    raw_csv_path = _reference_candidate_pool_path(cfg)
    if raw_csv_path is None:
        return None
    configured = cfg.get("guide_init", {}).get("reference_candidate_pool_projected_cache_csv")
    if configured is not None and str(configured).strip():
        return Path(str(configured)).expanduser().resolve()
    return raw_csv_path.with_name(f"{raw_csv_path.stem}__projected_cache.csv")


def _reference_candidate_pool_projected_cache_meta_path(cfg: dict) -> Path | None:
    cache_path = _reference_candidate_pool_projected_cache_path(cfg)
    if cache_path is None:
        return None
    return Path(f"{cache_path}.meta.json")


def _reference_candidate_pool_projected_cache_columns() -> list[str]:
    return [
        "source_id",
        "runtime_detector_id",
        "source_detector_id",
        "catalog_detector_id",
        "ra_deg",
        "dec_deg",
        "g_mean_mag",
        "xpix",
        "ypix",
        "geometric_ra_deg",
        "geometric_dec_deg",
        "los_inertial_x",
        "los_inertial_y",
        "los_inertial_z",
        "observer_astrometry_applied",
        "annual_parallax_applied",
        "velocity_aberration_applied",
        "observer_state_model",
        "observer_epoch_jyear",
        "astrometry_source",
        "target_epoch",
    ]


def _reference_candidate_pool_projected_cache_inputs(cfg: dict, *, target_epoch: float) -> dict:
    raw_csv_path = _reference_candidate_pool_path(cfg)
    if raw_csv_path is None:
        raise ValueError("guide_init.reference_candidate_pool_csv is required for projected cache")
    raw_stat = raw_csv_path.stat()
    et_cfg = cfg.get("et_coord", {})
    eph_cfg = cfg.get("ephemeris", {})
    cache_inputs = {
        "cache_schema_version": 1,
        "raw_csv_path": str(raw_csv_path),
        "raw_csv_size_bytes": int(raw_stat.st_size),
        "raw_csv_mtime_ns": int(raw_stat.st_mtime_ns),
        "target_epoch": float(target_epoch),
        "reference_candidate_pool_detector_map": _reference_candidate_pool_detector_map(cfg),
        "runtime_detector_ids": [str(entry["detector_id"]) for entry in _guide_entries(cfg)],
        "et_coord": {
            "data_dir": str(et_cfg.get("data_dir", "")),
            "config_factory": et_cfg.get("config_factory"),
            "strict_validation": bool(et_cfg.get("strict_validation", True)),
        },
        "ephemeris": {
            "enable_proper_motion": bool(eph_cfg.get("enable_proper_motion", False)),
            "reference_epoch_default": eph_cfg.get("reference_epoch_default"),
        },
    }
    if bool(eph_cfg.get("enable_annual_parallax", False)) or bool(eph_cfg.get("enable_dva", False)):
        # 新增：observer_astrometry 会改变投影坐标和LOS，必须写入cache key避免复用旧cache。
        cache_inputs["cache_schema_version"] = 2
        cache_inputs["ephemeris"].update(
            {
                "enable_annual_parallax": bool(eph_cfg.get("enable_annual_parallax", False)),
                "enable_dva": bool(eph_cfg.get("enable_dva", False)),
                "observer_state_model": eph_cfg.get("observer_state_model"),
                "observer_epoch_jyear": eph_cfg.get("observer_epoch_jyear"),
                "simple_l2_orbit": eph_cfg.get("simple_l2_orbit", {}) or {},
            }
        )
    return cache_inputs


def _reference_candidate_pool_projected_cache_expected_meta(cfg: dict, *, target_epoch: float) -> dict:
    cache_inputs = _reference_candidate_pool_projected_cache_inputs(cfg, target_epoch=target_epoch)
    cache_key = hashlib.sha256(
        json.dumps(cache_inputs, sort_keys=True, ensure_ascii=True).encode("utf-8")
    ).hexdigest()
    return {
        "cache_schema_version": int(cache_inputs["cache_schema_version"]),
        "cache_key": cache_key,
        "cache_inputs": cache_inputs,
    }


@lru_cache(maxsize=4)
def _read_reference_candidate_pool_projected_cache_csv(csv_path: str) -> pd.DataFrame:
    return pd.read_csv(
        csv_path,
        dtype={
            "runtime_detector_id": "string",
            "source_detector_id": "string",
            "catalog_detector_id": "string",
            "astrometry_source": "string",
        },
    )


def _build_reference_los_inertial(row, ra_deg: float, dec_deg: float) -> np.ndarray:
    los_x = getattr(row, "los_inertial_x", None)
    los_y = getattr(row, "los_inertial_y", None)
    los_z = getattr(row, "los_inertial_z", None)
    try:
        los = np.array([float(los_x), float(los_y), float(los_z)], dtype=np.float64)
    except (TypeError, ValueError):
        los = None
    if los is not None and np.all(np.isfinite(los)):
        return los
    return radec_to_unit_vector(ra_deg, dec_deg)


def _build_reference_candidate_pool_projected_cache(
    cfg: dict,
    transformer,
    *,
    target_epoch: float,
) -> tuple[pd.DataFrame, dict]:
    pool = _load_reference_candidate_pool(cfg)
    if pool is None:
        return pd.DataFrame(columns=_reference_candidate_pool_projected_cache_columns()), {}

    detector_ids = pool["detector_id"].astype(str)
    projected_frames: list[pd.DataFrame] = []
    per_detector_stats: dict[str, dict[str, int | str]] = {}

    for entry in _guide_entries(cfg):
        runtime_detector_id = str(entry["detector_id"])
        source_detector_id = _reference_candidate_pool_source_detector_id(cfg, runtime_detector_id)
        detector_rows = pool.loc[detector_ids == source_detector_id].copy()
        projected_rows = project_tabular_catalog_rows_to_detector(
            detector_rows.to_dict("records"),
            detector_id=runtime_detector_id,
            transformer=transformer,
            cfg=cfg,
            target_epoch=target_epoch,
        )
        cache_rows: list[dict[str, Any]] = []
        for row in projected_rows:
            astrometry_meta = row.get("astrometry_meta") or {}
            geometric_ra = row.get("propagated_ra_deg")
            geometric_dec = row.get("propagated_dec_deg")
            if geometric_ra is None:
                geometric_ra = row["ra_deg"]
            if geometric_dec is None:
                geometric_dec = row["dec_deg"]
            # 新增：缓存的ra/dec与LOS均为投影时使用的apparent方向，geometric_*保留传播后的几何方向便于审计。
            los_inertial = radec_to_unit_vector(float(row["ra_deg"]), float(row["dec_deg"]))
            cache_rows.append(
                {
                    "source_id": int(row["source_id"]),
                    "runtime_detector_id": runtime_detector_id,
                    "source_detector_id": source_detector_id,
                    "catalog_detector_id": str(row.get("catalog_detector_id")),
                    "ra_deg": float(row["ra_deg"]),
                    "dec_deg": float(row["dec_deg"]),
                    "g_mean_mag": row.get("g_mean_mag"),
                    "xpix": float(row["xpix"]),
                    "ypix": float(row["ypix"]),
                    "geometric_ra_deg": float(geometric_ra),
                    "geometric_dec_deg": float(geometric_dec),
                    "los_inertial_x": float(los_inertial[0]),
                    "los_inertial_y": float(los_inertial[1]),
                    "los_inertial_z": float(los_inertial[2]),
                    "observer_astrometry_applied": bool(
                        astrometry_meta.get("observer_astrometry_applied", False)
                    ),
                    "annual_parallax_applied": bool(
                        astrometry_meta.get("annual_parallax_applied", False)
                    ),
                    "velocity_aberration_applied": bool(
                        astrometry_meta.get("velocity_aberration_applied", False)
                    ),
                    "observer_state_model": astrometry_meta.get("observer_state_model"),
                    "observer_epoch_jyear": astrometry_meta.get("observer_epoch_jyear"),
                    "astrometry_source": str(row.get("astrometry_source", "candidate_pool_projected_cache")),
                    "target_epoch": float(target_epoch),
                }
            )
        projected_frames.append(
            pd.DataFrame.from_records(cache_rows, columns=_reference_candidate_pool_projected_cache_columns())
        )
        per_detector_stats[runtime_detector_id] = {
            "source_detector_id": source_detector_id,
            "input_rows": int(len(detector_rows)),
            "projected_rows": int(len(cache_rows)),
        }

    if projected_frames:
        projected_pool = pd.concat(projected_frames, ignore_index=True)
    else:
        projected_pool = pd.DataFrame(columns=_reference_candidate_pool_projected_cache_columns())

    cache_meta = _reference_candidate_pool_projected_cache_expected_meta(cfg, target_epoch=target_epoch)
    cache_meta.update(
        {
            "cache_built_at_utc": datetime.utcnow().isoformat(timespec="seconds") + "Z",
            "cache_row_count": int(len(projected_pool)),
            "per_detector": per_detector_stats,
        }
    )
    return projected_pool, cache_meta


def _load_or_build_reference_candidate_pool_projected_cache(
    cfg: dict,
    transformer,
    *,
    target_epoch: float,
) -> tuple[pd.DataFrame | None, dict]:
    cache_csv_path = _reference_candidate_pool_projected_cache_path(cfg)
    cache_meta_path = _reference_candidate_pool_projected_cache_meta_path(cfg)
    if cache_csv_path is None or cache_meta_path is None:
        return None, {"reference_candidate_pool_cache_status": "disabled"}

    expected_meta = _reference_candidate_pool_projected_cache_expected_meta(cfg, target_epoch=target_epoch)
    if cache_csv_path.exists() and cache_meta_path.exists():
        try:
            stored_meta = json.loads(cache_meta_path.read_text(encoding="utf-8"))
            if stored_meta.get("cache_key") == expected_meta["cache_key"]:
                frame = _read_reference_candidate_pool_projected_cache_csv(str(cache_csv_path)).copy()
                stored_meta = dict(stored_meta)
                stored_meta["reference_candidate_pool_cache_status"] = "reused"
                stored_meta["reference_candidate_pool_projected_cache_csv"] = str(cache_csv_path)
                stored_meta["reference_candidate_pool_projected_cache_meta_json"] = str(cache_meta_path)
                return frame, stored_meta
        except (OSError, json.JSONDecodeError, ValueError):
            pass

    projected_pool, cache_meta = _build_reference_candidate_pool_projected_cache(
        cfg,
        transformer,
        target_epoch=target_epoch,
    )
    cache_csv_path.parent.mkdir(parents=True, exist_ok=True)
    projected_pool.to_csv(cache_csv_path, index=False)
    cache_meta_path.write_text(
        json.dumps(cache_meta, indent=2, sort_keys=True),
        encoding="utf-8",
    )
    _read_reference_candidate_pool_projected_cache_csv.cache_clear()
    cache_meta = dict(cache_meta)
    cache_meta["reference_candidate_pool_cache_status"] = "created_or_rebuilt"
    cache_meta["reference_candidate_pool_projected_cache_csv"] = str(cache_csv_path)
    cache_meta["reference_candidate_pool_projected_cache_meta_json"] = str(cache_meta_path)
    return projected_pool.copy(), cache_meta


def _reference_candidate_pool_source_detector_id(cfg: dict, detector_id: str) -> str:
    mapping = _reference_candidate_pool_detector_map(cfg)
    if not mapping:
        raise ValueError(
            "guide_init.reference_candidate_pool_detector_map is required when "
            "guide_init.reference_candidate_pool_csv is configured"
        )
    if detector_id not in mapping:
        raise ValueError(
            f"guide_init.reference_candidate_pool_detector_map is missing detector {detector_id!r}"
        )
    return str(mapping[detector_id])


def _candidate_pool_required_columns() -> tuple[str, ...]:
    return (
        "source_id",
        "ra",
        "dec",
        "phot_g_mean_mag",
        "detector_id",
    )


def _load_reference_candidate_pool(cfg: dict) -> pd.DataFrame | None:
    csv_path = _reference_candidate_pool_path(cfg)
    if csv_path is None:
        return None
    frame = _read_reference_candidate_pool_csv(str(csv_path)).copy()
    missing = [column for column in _candidate_pool_required_columns() if column not in frame.columns]
    if missing:
        raise ValueError(
            "guide_init.reference_candidate_pool_csv is missing required columns: "
            + ", ".join(missing)
        )
    return frame


def _apply_reference_magnitude_limits(
    frame: pd.DataFrame,
    g_mag_min: float | None,
    g_mag_max: float | None,
) -> pd.DataFrame:
    selected = frame.copy()
    if "g_mean_mag" not in selected.columns:
        return selected
    if g_mag_min is not None:
        selected = selected.loc[selected["g_mean_mag"] >= float(g_mag_min)]
    if g_mag_max is not None:
        selected = selected.loc[selected["g_mean_mag"] <= float(g_mag_max)]
    return selected.copy()


def _candidate_pool_reference_frame_for_detector(
    cfg: dict,
    transformer,
    detector_id: str,
    *,
    target_epoch: float,
) -> tuple[pd.DataFrame | None, dict]:
    projected_pool, cache_meta = _load_or_build_reference_candidate_pool_projected_cache(
        cfg,
        transformer,
        target_epoch=target_epoch,
    )
    if projected_pool is None:
        return None, {"reference_catalog_mode": "et_coord_query"}
    source_detector_id = _reference_candidate_pool_source_detector_id(cfg, detector_id)
    frame = projected_pool.loc[
        projected_pool["runtime_detector_id"].astype(str) == str(detector_id)
    ].copy()
    per_detector_meta = (cache_meta.get("per_detector") or {}).get(detector_id, {})
    return frame, {
        "reference_catalog_mode": "candidate_pool_projected_cache",
        "reference_candidate_pool_csv": (
            None if _reference_candidate_pool_path(cfg) is None else str(_reference_candidate_pool_path(cfg))
        ),
        "reference_candidate_pool_projected_cache_csv": cache_meta.get(
            "reference_candidate_pool_projected_cache_csv"
        ),
        "reference_candidate_pool_projected_cache_meta_json": cache_meta.get(
            "reference_candidate_pool_projected_cache_meta_json"
        ),
        "reference_candidate_pool_cache_status": cache_meta.get("reference_candidate_pool_cache_status"),
        "reference_candidate_pool_cache_key": cache_meta.get("cache_key"),
        "reference_candidate_pool_source_detector_id": source_detector_id,
        "reference_candidate_pool_input_rows": int(per_detector_meta.get("input_rows", len(frame))),
        "reference_candidate_pool_projected_rows": int(
            per_detector_meta.get("projected_rows", len(frame))
        ),
    }


def _frame_path(batch_path: Path, frame_index: int) -> Path:
    frame_paths = sorted((batch_path / "frames").glob("*.npz"))
    if frame_index < 0 or frame_index >= len(frame_paths):
        raise IndexError(
            f"frame_index={frame_index} out of range for {batch_path}; "
            f"available frames={len(frame_paths)}"
        )
    return frame_paths[frame_index]


def _image_center_from_run_meta(batch_path: Path) -> float:
    run_meta = json.loads((batch_path / "run_meta.json").read_text(encoding="utf-8"))
    width = int(run_meta["detector_width_pix"])
    return (width - 1) / 2.0


def _load_run_meta(batch_path: Path) -> dict:
    return json.loads((batch_path / "run_meta.json").read_text(encoding="utf-8"))


def _fit_sim_to_et_affine(batch_path: Path, detector_id: str, transformer) -> dict:
    table = Table.read(batch_path / "stars.ecsv")
    image_center = _image_center_from_run_meta(batch_path)

    sim_xy: list[list[float]] = []
    et_xy: list[list[float]] = []

    for row in table:
        sim_x = float(row["x0"]) + image_center
        sim_y = float(row["y0"]) + image_center
        mapped = transformer.sky_to_focal(ra=float(row["RA"]), dec=float(row["Dec"]))
        if mapped.status != "ok" or mapped.detector_id != detector_id:
            continue
        if mapped.xpix is None or mapped.ypix is None:
            continue
        sim_xy.append([sim_x, sim_y, 1.0])
        et_xy.append([float(mapped.xpix), float(mapped.ypix)])

    if len(sim_xy) < 3:
        raise RuntimeError(
            f"Not enough calibration stars to fit affine bridge for {detector_id} in {batch_path}"
        )

    sim_arr = np.asarray(sim_xy, dtype=np.float64)
    et_arr = np.asarray(et_xy, dtype=np.float64)
    x_coeffs, *_ = np.linalg.lstsq(sim_arr, et_arr[:, 0], rcond=None)
    y_coeffs, *_ = np.linalg.lstsq(sim_arr, et_arr[:, 1], rcond=None)

    fit_x = sim_arr @ x_coeffs
    fit_y = sim_arr @ y_coeffs
    residual = np.hypot(fit_x - et_arr[:, 0], fit_y - et_arr[:, 1])
    return {
        "kind": "affine",
        "x_coeffs": x_coeffs,
        "y_coeffs": y_coeffs,
        "num_fit_stars": int(sim_arr.shape[0]),
        "fit_rms_pix": float(np.sqrt(np.mean(np.square(residual)))),
        "fit_max_pix": float(np.max(residual)),
    }


def _build_sim_to_detector_map(batch_path: Path, detector_id: str, transformer) -> dict:
    run_meta = _load_run_meta(batch_path)
    schema_version = int(run_meta.get("frame_truth_schema_version", 1))
    image_center = _image_center_from_run_meta(batch_path)
    center_x = run_meta.get("guide_query_target_center_xpix_shifted")
    center_y = run_meta.get("guide_query_target_center_ypix_shifted")

    if schema_version >= 2 and center_x is not None and center_y is not None:
        offset_x = float(center_x) - image_center
        offset_y = float(center_y) - image_center
        return {
            "kind": "offset",
            "schema_version": schema_version,
            "offset_x_pix": offset_x,
            "offset_y_pix": offset_y,
            "image_center_pix": image_center,
            "guide_query_target_center_xpix": float(center_x),
            "guide_query_target_center_ypix": float(center_y),
        }

    affine = _fit_sim_to_et_affine(batch_path, detector_id, transformer)
    affine["schema_version"] = schema_version
    affine["image_center_pix"] = image_center
    return affine


def _apply_sim_to_detector_map(x_pix: float, y_pix: float, mapping: dict) -> tuple[float, float]:
    if mapping["kind"] == "offset":
        return (
            float(x_pix) + float(mapping["offset_x_pix"]),
            float(y_pix) + float(mapping["offset_y_pix"]),
        )

    sample = np.array([float(x_pix), float(y_pix), 1.0], dtype=np.float64)
    x_et = float(sample @ mapping["x_coeffs"])
    y_et = float(sample @ mapping["y_coeffs"])
    return x_et, y_et


def _apply_sim_to_detector_covariance(cov_pix, mapping: dict):
    if cov_pix is None:
        return None
    cov = np.asarray(cov_pix, dtype=np.float64)
    if cov.shape != (2, 2) or not np.all(np.isfinite(cov)):
        return None
    if mapping["kind"] == "offset":
        return cov
    transform = np.array(
        [
            [float(mapping["x_coeffs"][0]), float(mapping["x_coeffs"][1])],
            [float(mapping["y_coeffs"][0]), float(mapping["y_coeffs"][1])],
        ],
        dtype=np.float64,
    )
    return transform @ cov @ transform.T


def _select_candidates_for_attitude(candidates: list, cfg: dict) -> list:
    max_per_detector = cfg.get("guide_init", {}).get("max_observed_per_detector")
    if max_per_detector is None:
        return candidates

    limit = int(max_per_detector)
    if limit <= 0 or len(candidates) <= limit:
        return candidates

    return sorted(
        candidates,
        key=lambda candidate: (
            float(candidate.snr),
            float(candidate.flux),
            -float(candidate.area),
        ),
        reverse=True,
    )[:limit]


def _build_observed_stars(
    cfg: dict,
    transformer,
    sim_to_detector_map: dict[str, dict],
    geometry_adapter,
    calib: dict | None = None,
) -> tuple[list[ObservedStar], dict, dict]:
    calib = {} if calib is None else calib
    dataset_root = Path(cfg["guide_init"]["dataset_root"]).expanduser().resolve()
    frame_index = int(cfg["guide_init"].get("frame_index", 0))
    observed: list[ObservedStar] = []
    detector_stats: dict[str, dict] = {}
    detector_contexts: dict[str, dict] = {}

    for entry in _guide_entries(cfg):
        detector_id = str(entry["detector_id"])
        batch_name = str(entry["batch_name"])
        batch_path = dataset_root / batch_name
        frame_path = _frame_path(batch_path, frame_index)

        raw = load_npz_frame(str(frame_path), detector_id=detector_id)
        pre = preprocess_frame(raw, calib=calib, cfg=cfg)
        all_candidates = extract_stars(pre, cfg=cfg)
        candidates = _select_candidates_for_attitude(all_candidates, cfg=cfg)

        detector_stats[detector_id] = {
            "batch_name": batch_name,
            "frame_path": str(frame_path),
            "num_candidates_raw": len(all_candidates),
            "num_candidates_selected": len(candidates),
        }
        detector_contexts[detector_id] = {
            "batch_path": str(batch_path),
            "frame_path": str(frame_path),
            "raw": raw,
            "preprocessed": pre,
            "all_candidates": all_candidates,
            "selected_candidates": candidates,
            "num_candidates_raw": len(all_candidates),
            "num_candidates_selected": len(candidates),
        }

        mapping = sim_to_detector_map[detector_id]
        for candidate in candidates:
            x_et, y_et = _apply_sim_to_detector_map(candidate.x, candidate.y, mapping)
            centroid_cov_pix = _apply_sim_to_detector_covariance(
                getattr(candidate, "centroid_cov_pix", None),
                mapping,
            )
            transformed = geometry_adapter.pixel_to_focal(detector_id, x_et, y_et)
            los_cov_body, sigma_angle_arcsec = propagate_centroid_covariance(
                geometry_adapter,
                detector_id,
                x_et,
                y_et,
                centroid_cov_pix,
                cfg,
            )
            weight, weight_flags = observed_weight_from_sigma(
                candidate.snr,
                sigma_angle_arcsec,
                cfg,
            )
            observed.append(
                ObservedStar(
                    detector_id=detector_id,
                    source_id=f"{detector_id}:{candidate.source_id}",
                    x=x_et,
                    y=y_et,
                    los_body=geometry_adapter.pixel_to_body_los(detector_id, x_et, y_et),
                    flux=candidate.flux,
                    snr=candidate.snr,
                    weight=weight,
                    centroid_cov_pix=centroid_cov_pix,
                    los_cov_body=los_cov_body,
                    sigma_angle_arcsec=sigma_angle_arcsec,
                    flags={
                        **candidate.flags,
                        **weight_flags,
                        "sigma_angle_arcsec": sigma_angle_arcsec,
                        "sim_x_pix": float(candidate.x),
                        "sim_y_pix": float(candidate.y),
                        "et_x_pix": x_et,
                        "et_y_pix": y_et,
                        "focal_x_mm": float(transformed.x_mm),
                        "focal_y_mm": float(transformed.y_mm),
                        "field_x_deg": float(transformed.field_x_deg),
                        "field_y_deg": float(transformed.field_y_deg),
                    },
                )
            )

    return observed, detector_stats, detector_contexts


def _build_reference_stars(
    cfg: dict,
    registry,
    catalog,
    GaiaSourceFilter,
    transformer=None,
) -> tuple[list[ReferenceStar], dict]:
    guide_cfg = cfg["guide_init"]
    g_mag_min = guide_cfg.get("catalog_g_mag_min")
    if g_mag_min is not None:
        g_mag_min = float(g_mag_min)
    g_mag_max = float(guide_cfg["catalog_g_mag_max"])
    topk = int(guide_cfg["reference_topk_per_detector"])
    preselect_topk = int(guide_cfg.get("reference_preselect_topk_per_detector", topk))
    isolation_radius_pix = guide_cfg.get("reference_isolation_radius_pix")
    if isolation_radius_pix is not None:
        isolation_radius_pix = float(isolation_radius_pix)
    target_epoch = float(guide_cfg.get("target_epoch", 2000.0))

    from et_coord import query_detector_sources

    reference: list[ReferenceStar] = []
    per_detector_stats: dict[str, dict] = {}

    filter_kwargs = {"g_mean_mag_max": g_mag_max}
    if g_mag_min is not None:
        filter_kwargs["g_mean_mag_min"] = g_mag_min
    filters = GaiaSourceFilter(**filter_kwargs)
    for entry in _guide_entries(cfg):
        detector_id = str(entry["detector_id"])
        reference_source_meta = {"reference_catalog_mode": "et_coord_query"}
        frame = None
        if _reference_candidate_pool_path(cfg) is not None:
            if transformer is None:
                raise ValueError("transformer is required when using guide_init.reference_candidate_pool_csv")
            frame, reference_source_meta = _candidate_pool_reference_frame_for_detector(
                cfg,
                transformer,
                detector_id,
                target_epoch=target_epoch,
            )
        if frame is None:
            frame = query_detector_sources(
                registry,
                catalog,
                detector_id,
                filters=filters,
                include_coords=("pixel",),
                target_epoch=target_epoch,
            )

        frame = _apply_reference_magnitude_limits(frame, g_mag_min, g_mag_max)
        frame = frame.sort_values("g_mean_mag", ascending=True)
        frame = frame.head(preselect_topk).copy()

        num_preselected = int(len(frame))
        num_isolated = num_preselected
        if isolation_radius_pix is not None and isolation_radius_pix > 0.0 and num_preselected > 1:
            coords = frame[["xpix", "ypix"]].to_numpy(dtype=np.float64)
            dx = coords[:, 0][:, None] - coords[:, 0][None, :]
            dy = coords[:, 1][:, None] - coords[:, 1][None, :]
            dist2 = (dx * dx) + (dy * dy)
            np.fill_diagonal(dist2, np.inf)
            nearest_dist = np.sqrt(np.min(dist2, axis=1))
            frame = frame.loc[nearest_dist > isolation_radius_pix].copy()
            num_isolated = int(len(frame))

        frame = frame.head(topk)
        per_detector_stats[detector_id] = {
            "num_reference_stars": int(len(frame)),
            "num_reference_preselected": num_preselected,
            "num_reference_isolated": num_isolated,
            "catalog_g_mag_min": g_mag_min,
            "catalog_g_mag_max": g_mag_max,
            "topk": topk,
            "preselect_topk": preselect_topk,
            "isolation_radius_pix": isolation_radius_pix,
            **reference_source_meta,
        }
        for row in frame.itertuples(index=False):
            mag_g = float(row.g_mean_mag)
            weight_hint, weight_meta = reference_weight_from_magnitudes(
                mag_g=mag_g,
                mag_kp=None,
            )
            ra_deg = float(row.ra_deg)
            dec_deg = float(row.dec_deg)
            reference_meta = {
                "ra_deg": ra_deg,
                "dec_deg": dec_deg,
                "propagated_ra_deg": ra_deg,
                "propagated_dec_deg": dec_deg,
                "target_epoch": target_epoch,
            }
            reference_meta["astrometry_source"] = str(
                getattr(row, "astrometry_source", reference_source_meta["reference_catalog_mode"])
            )
            reference.append(
                ReferenceStar(
                    catalog_id=int(row.source_id),
                    time_s=0.0,
                    los_inertial=_build_reference_los_inertial(row, ra_deg, dec_deg),
                    mag_g=mag_g,
                    detector_ids_visible=[detector_id],
                    predicted_xy={detector_id: (float(row.xpix), float(row.ypix))},
                    predicted_valid={detector_id: True},
                    weight_hint=weight_hint,
                    meta={
                        **reference_meta,
                        **weight_meta,
                    },
                )
            )
    return reference, per_detector_stats


def run_guide_first_frame_init(cfg: dict, *, include_debug_context: bool = False) -> dict:
    registry, transformer, catalog, GaiaSourceFilter = _load_et_coord(cfg)
    geometry_adapter = build_exact_focalplane_geometry_adapter(cfg, registry, transformer)
    calib = load_calibration_products(cfg)

    sim_to_detector_map: dict[str, dict] = {}
    dataset_root = Path(cfg["guide_init"]["dataset_root"]).expanduser().resolve()
    for entry in _guide_entries(cfg):
        detector_id = str(entry["detector_id"])
        batch_path = dataset_root / str(entry["batch_name"])
        sim_to_detector_map[detector_id] = _build_sim_to_detector_map(batch_path, detector_id, transformer)

    observed, detector_stats, detector_contexts = _build_observed_stars(
        cfg,
        transformer,
        sim_to_detector_map,
        geometry_adapter,
        calib,
    )
    reference, reference_stats = _build_reference_stars(
        cfg,
        registry,
        catalog,
        GaiaSourceFilter,
        transformer,
    )

    match_ctx = MatchingContext(
        mode="init",
        time_s=0.0,
        observed_stars=observed,
        prior_attitude_q=None,
        detector_layout=cfg.get("layout", {}),
        optical_model=cfg.get("layout", {}),
        matching_cfg=cfg.get("match", {}),
        reference_stars=reference,
    )
    matching = match_stars(match_ctx, reference, cfg)
    solution = solve_attitude(
        AttitudeSolveInput(
            time_s=0.0,
            matched_stars=matching.matched,
            prior_q_ib=None,
            mode="init",
            solver_cfg=cfg["attitude"],
        ),
        cfg,
    )
    error_audit = compute_guide_error_audit(
        cfg,
        transformer,
        sim_to_detector_map,
        geometry_adapter,
        detector_contexts,
        observed,
        matching,
        solution,
    )
    error_budget = build_error_budget_ledger(
        raw=None,
        preprocessed=None,
        candidates=[],
        observed=observed,
        matching=matching,
        solution=solution,
        evaluation=None,
        dataset_ctx=None,
        cfg=cfg,
        detector_contexts=detector_contexts,
    )

    matched_per_detector: dict[str, int] = {}
    for matched_star in matching.matched:
        key = str(matched_star.detector_id)
        matched_per_detector[key] = matched_per_detector.get(key, 0) + 1

    for detector_id, stats in detector_stats.items():
        reference_detector_stats = reference_stats[detector_id]
        stats["num_matched"] = matched_per_detector.get(detector_id, 0)
        stats["sim_to_detector_kind"] = sim_to_detector_map[detector_id]["kind"]
        stats["schema_version"] = sim_to_detector_map[detector_id]["schema_version"]
        if sim_to_detector_map[detector_id]["kind"] == "offset":
            stats["offset_x_pix"] = sim_to_detector_map[detector_id]["offset_x_pix"]
            stats["offset_y_pix"] = sim_to_detector_map[detector_id]["offset_y_pix"]
        else:
            stats["affine_fit_rms_pix"] = sim_to_detector_map[detector_id]["fit_rms_pix"]
            stats["affine_fit_max_pix"] = sim_to_detector_map[detector_id]["fit_max_pix"]
            stats["num_affine_fit_stars"] = sim_to_detector_map[detector_id]["num_fit_stars"]
        stats["num_reference_stars"] = reference_detector_stats["num_reference_stars"]
        stats["num_reference_preselected"] = reference_detector_stats["num_reference_preselected"]
        stats["num_reference_isolated"] = reference_detector_stats["num_reference_isolated"]
        stats["reference_preselect_topk"] = reference_detector_stats["preselect_topk"]
        stats["reference_isolation_radius_pix"] = reference_detector_stats["isolation_radius_pix"]

    geometry_payload = geometry_adapter.serialize()
    result = {
        "solution": solution,
        "matching": matching,
        "observed_count": len(observed),
        "reference_count": len(reference),
        "detector_stats": detector_stats,
        "sim_to_detector_map": {
            detector_id: (
                {
                    "kind": "offset",
                    "schema_version": int(mapping["schema_version"]),
                    "offset_x_pix": float(mapping["offset_x_pix"]),
                    "offset_y_pix": float(mapping["offset_y_pix"]),
                    "image_center_pix": float(mapping["image_center_pix"]),
                    "guide_query_target_center_xpix": float(mapping["guide_query_target_center_xpix"]),
                    "guide_query_target_center_ypix": float(mapping["guide_query_target_center_ypix"]),
                }
                if mapping["kind"] == "offset"
                else {
                    "kind": "affine",
                    "schema_version": int(mapping["schema_version"]),
                    "image_center_pix": float(mapping["image_center_pix"]),
                    "x_coeffs": [float(value) for value in mapping["x_coeffs"]],
                    "y_coeffs": [float(value) for value in mapping["y_coeffs"]],
                    "num_fit_stars": int(mapping["num_fit_stars"]),
                    "fit_rms_pix": float(mapping["fit_rms_pix"]),
                    "fit_max_pix": float(mapping["fit_max_pix"]),
                }
            )
            for detector_id, mapping in sim_to_detector_map.items()
        },
        "geometry_adapter": geometry_payload,
        "error_audit": error_audit,
        "error_budget": error_budget.to_dict(),
        "meta": {
            "dataset_root": str(dataset_root),
            "frame_index": int(cfg["guide_init"].get("frame_index", 0)),
            "los_geometry_mode": str(cfg["guide_init"].get("los_geometry_mode", "exact_et_focalplane")),
            "reference_topk_per_detector": int(cfg["guide_init"]["reference_topk_per_detector"]),
            "reference_preselect_topk_per_detector": int(
                cfg["guide_init"].get(
                    "reference_preselect_topk_per_detector",
                    cfg["guide_init"]["reference_topk_per_detector"],
                )
            ),
            "reference_isolation_radius_pix": (
                None
                if cfg["guide_init"].get("reference_isolation_radius_pix") is None
                else float(cfg["guide_init"]["reference_isolation_radius_pix"])
            ),
            "catalog_g_mag_min": (
                None
                if cfg["guide_init"].get("catalog_g_mag_min") is None
                else float(cfg["guide_init"]["catalog_g_mag_min"])
            ),
            "catalog_g_mag_max": float(cfg["guide_init"]["catalog_g_mag_max"]),
            "max_observed_per_detector": int(cfg["guide_init"].get("max_observed_per_detector", 0)),
            "reference_catalog_mode": _reference_catalog_mode(cfg),
            "reference_candidate_pool_csv": (
                None
                if _reference_candidate_pool_path(cfg) is None
                else str(_reference_candidate_pool_path(cfg))
            ),
            "reference_candidate_pool_detector_map": _reference_candidate_pool_detector_map(cfg),
        },
    }
    if include_debug_context:
        result["debug_context"] = {
            "detectors": {
                detector_id: {
                    "raw": context["raw"],
                    "preprocessed": context["preprocessed"],
                    "image": context["raw"].image,
                    "preprocessed_image": context["preprocessed"].image,
                    "frame_path": context["frame_path"],
                    "batch_path": context["batch_path"],
                    "all_candidates": context.get("all_candidates", []),
                    "selected_candidates": context.get("selected_candidates", []),
                    "num_candidates_raw": context["num_candidates_raw"],
                    "num_candidates_selected": context["num_candidates_selected"],
                }
                for detector_id, context in detector_contexts.items()
            },
            "observed_stars": observed,
            "reference_stars": reference,
        }

    return result
