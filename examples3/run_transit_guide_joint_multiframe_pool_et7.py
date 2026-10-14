#!/usr/bin/env python3

"""
先确认yaml文件中的attitude_exclude_bright_g_mag_min是否是你实际的magnitude cutoff，如果是的话就直接用以下命令跑；如果不是的话请先修改guide_pool.yaml里guide_init.attitude_exclude_bright_g_mag_min的值，或者直接在命令行覆盖它。

 python ./examples3/run_transit_guide_joint_multiframe_pool_et7.py --suffixes 01 --n_frames 60 --dataset_parent /home/liyang/ET7/Results/Transit/Simulation/guide_100frame_et7_psd1x --dataset_name_template 'transit_full_{suffix}' --output_root /home/liyang/ET7/Results/Transit/AttitudeAlgorithm/guide_100frame_et7_psd1x_att2

Update:
1. 用固定的预存星表作为参考星进行匹配与姿态解算（详细内容见/home/liyang/ET7/ET-fsglib/notebooks/transit_guide_candidate_pool_et7_update_20260612.md）。投影到焦平面的预存星表可复现，见/home/liyang/ET7/ET-fsglib/notebooks/candidate_cache_catalog_review.ipynb。因为观测星远多于400（目前是350*4），故取出的观测星数目仍然是400，且不再使用观测星的亮度来筛选参考星。参考星端实际比观测到的星要少很多，因为预剔除了双星、变星、双峰、有测量误差的星和有blend污染或20角秒内有16等以上邻居的星。所以在匹配中，需使用更严格的匹配门限以减少误匹配。
2. 分别测试了在匹配中使用selected_strategy=local_pyramid和photometric_rank_weight=0.2，但解算结果并没有比不适用有任何提升。详细分析见/home/liyang/ET7/ET-fsglib/notebooks/driftoff_jitori_result_comparison.ipynb和/home/liyang/ET7/ET-fsglib/notebooks/local_pyramid_matching_comparison_report.ipynb。
# 更新了参考星表，以Gaia DR3 19mag为基础，去掉了有邻近星（邻近星定义为在 10pix 内有其他亮于16等星的星）的候选导星，剩下的重新做projected cache作为参考星表。四片总共4166导星候选。
# 增加了photutils分支用于星点检测，见 extract.backend = photutils。photutils分支使用detect_sources/deblend_sources/SourceCatalog。
# python ./examples3/run_transit_guide_joint_multiframe_pool_et7.py --suffixes 01 --n_frames 50 --dataset_parent /home/liyang/ET7/Results/Transit/Simulation_NOdrift/Defocus_m005_nojit_qe68 --output_root /home/liyang/ET7/Results/Transit/AttitudeAlgorithm_nojit/Defocus_m05_nojit_qe68_att_phot4 --extract_backend photutils
"""

from __future__ import annotations

import argparse
import copy
import json
import sys
from datetime import datetime
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import yaml
from scipy import ndimage


REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from fsglib.attitude.solver import solve_attitude
from fsglib.common.coords import radec_to_unit_vector
from fsglib.common.types import AttitudeSolveInput, MatchingContext, MatchingResult
from fsglib.ephemeris.guide_geometry import build_exact_focalplane_geometry_adapter
from fsglib.ephemeris.pipeline import reference_weight_from_magnitudes
from fsglib.ephemeris.types import ReferenceStar
from fsglib.extract.quality import BLEND_MULTIPEAK_LIKELIHOOD_KEY
from fsglib.match.pipeline import match_stars
from fsglib.pipeline.error_budget import build_error_budget_ledger
from fsglib.pipeline.guide_error_audit import compute_guide_error_audit
from fsglib.pipeline.run_guide_init import (
    _build_reference_los_inertial,
    _build_observed_stars,
    _build_sim_to_detector_map,
    _candidate_pool_reference_frame_for_detector,
    _guide_entries,
    _reference_candidate_pool_detector_map,
    _reference_candidate_pool_path,
    _reference_candidate_pool_projected_cache_path,
    _reference_catalog_mode,
    _apply_reference_magnitude_limits,
)
from fsglib.preprocess.calibration import load_calibration_products


DEFAULT_BASE_CONFIG = "configs/base.yaml"
DEFAULT_GUIDE_CONFIG = "examples3/transit_guide_et7_pool.yaml"
CLUSTER_PREFIX = "/cluster/home/liyang/"
MOUNT_PREFIX = "/home/liyang/cluster_mount/"
LOCAL_PATH_PREFIX_REPLACEMENTS = (
    ("/cluster/home/liyang/cluster_ET7/", "/home/liyang/ET7/"),
    ("/home/liyang/cluster_mount/cluster_ET7/", "/home/liyang/ET7/"),
    ("/cluster/home/liyang/Transit/", "/home/liyang/ET7/Results/Transit/"),
    ("/home/liyang/cluster_mount/Transit/", "/home/liyang/ET7/Results/Transit/"),
)


def _deep_update(base: dict, override: dict | None) -> dict:
    merged = dict(base)
    if not override:
        return merged
    for key, value in override.items():
        if isinstance(value, dict) and isinstance(merged.get(key), dict):
            merged[key] = _deep_update(merged[key], value)
        else:
            merged[key] = value
    return merged


def _resolve_config_path(value: str | Path) -> Path:
    path = Path(value).expanduser()
    if path.is_absolute():
        return path
    return REPO_ROOT / path


def _cluster_mount_fallback_value(value: str) -> str:
    for old_prefix, new_prefix in LOCAL_PATH_PREFIX_REPLACEMENTS:
        if value.startswith(old_prefix):
            local_value = new_prefix + value[len(old_prefix) :]
            local_path = Path(local_value)
            if local_path.exists() or local_path.parent.exists():
                return str(local_path)

    if not value.startswith(CLUSTER_PREFIX):
        return value
    original = Path(value)
    if original.exists():
        return value
    mounted = Path(MOUNT_PREFIX) / value[len(CLUSTER_PREFIX) :]
    if mounted.exists() or mounted.parent.exists():
        return str(mounted)
    return value


def _apply_cluster_mount_fallback(obj):
    if isinstance(obj, dict):
        return {key: _apply_cluster_mount_fallback(value) for key, value in obj.items()}
    if isinstance(obj, list):
        return [_apply_cluster_mount_fallback(value) for value in obj]
    if isinstance(obj, str):
        return _cluster_mount_fallback_value(obj)
    return obj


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


def _parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Run ET7 transit guide matching and attitude solve on pooled datasets"
    )
    parser.add_argument("--base_config", default=DEFAULT_BASE_CONFIG)
    parser.add_argument("--guide_config", default=DEFAULT_GUIDE_CONFIG)
    parser.add_argument("--suffixes", type=str, default=None)
    parser.add_argument("--suffix_start_end", type=str, default=None)
    parser.add_argument("--n_frames", type=int, default=None)
    parser.add_argument("--frame_start_end", type=str, default=None)
    parser.add_argument("--output_root", type=str, default=None)
    parser.add_argument("--dataset_parent", type=str, default=None)
    parser.add_argument("--dataset_name_template", type=str, default=None)
    parser.add_argument("--mag_lim_min", type=float, default=None)
    parser.add_argument("--saturation_value", type=float, default=None)
    parser.add_argument("--match_algorithm", type=str, default=None)
    parser.add_argument("--extract_backend", choices=["hysteresis", "photutils"], default=None)
    parser.add_argument(
        "--max_observed_per_detector",
        type=int,
        default=None,
        help="<=0 disables the observed-star cap; omit to use YAML",
    )
    return parser.parse_args()


def _normalize_suffix(value: object) -> str:
    text = str(value).strip()
    if text.isdigit():
        return f"{int(text):02d}"
    return text


def _parse_suffix_start_end(value: object) -> tuple[int, int]:
    if isinstance(value, str):
        parts = [part.strip() for part in value.split(",")]
    elif isinstance(value, (list, tuple)):
        parts = [str(part).strip() for part in value]
    else:
        raise ValueError("suffix_start_end must be a string like '0,10' or a 2-item list")
    if len(parts) != 2:
        raise ValueError("suffix_start_end must contain exactly two integers")
    suffix_start = int(parts[0])
    suffix_end = int(parts[1])
    if suffix_end < suffix_start:
        raise ValueError("suffix_start_end end must be >= start")
    return suffix_start, suffix_end


def _parse_frame_start_end(value: object) -> tuple[int, int]:
    if isinstance(value, str):
        parts = [part.strip() for part in value.split(",")]
    elif isinstance(value, (list, tuple)):
        parts = [str(part).strip() for part in value]
    else:
        raise ValueError("frame_start_end must be a string like '44,59' or a 2-item list")
    if len(parts) != 2:
        raise ValueError("frame_start_end must contain exactly two integers")
    frame_start = int(parts[0])
    frame_end = int(parts[1])
    if frame_start < 0:
        raise ValueError("frame_start_end start must be >= 0")
    if frame_end < frame_start:
        raise ValueError("frame_start_end end must be >= start")
    return frame_start, frame_end


def _build_suffixes(pool_cfg: dict, default_suffixes: list[str] | None = None) -> tuple[list[str], str]:
    configured_suffixes = pool_cfg.get("suffixes")
    configured_start_end = pool_cfg.get("suffix_start_end")
    has_configured_suffixes = configured_suffixes is not None
    has_start_end = configured_start_end is not None

    if has_configured_suffixes and has_start_end:
        raise ValueError("guide_pool.suffixes and guide_pool.suffix_start_end cannot both be set")

    selected: list[str] = []
    source_parts: list[str] = []
    if has_configured_suffixes:
        if isinstance(configured_suffixes, str):
            configured_suffixes = [part.strip() for part in configured_suffixes.split(",") if part.strip()]
        selected.extend(_normalize_suffix(suffix) for suffix in configured_suffixes)
        source_parts.append("guide_pool.suffixes")

    if has_start_end:
        suffix_start, suffix_end = _parse_suffix_start_end(configured_start_end)
        selected.extend(f"{index:02d}" for index in range(suffix_start, suffix_end + 1))
        source_parts.append("guide_pool.suffix_start_end")

    if not selected and default_suffixes:
        selected.extend(_normalize_suffix(suffix) for suffix in default_suffixes)
        source_parts.append("script_default_suffixes")

    if not selected:
        raise ValueError("No suffixes to process. Set guide_pool.suffixes or guide_pool.suffix_start_end")
    return sorted(set(selected)), " + ".join(source_parts)


def _render_output_filename(
    template: str,
    *,
    output_name_prefix: str,
    suffix: str,
    frame_index: int,
    dataset_name: str,
) -> str:
    return template.format(
        output_name_prefix=output_name_prefix,
        suffix=suffix,
        frame_index=frame_index,
        dataset=dataset_name,
    )


def _build_summary_filename(pool_cfg: dict, run_timestamp: str) -> str:
    template = pool_cfg.get("summary_filename_template")
    if template is not None:
        return str(template).format(run_timestamp=run_timestamp)
    legacy = str(pool_cfg.get("summary_filename", "run_summary.json"))
    if "{run_timestamp}" in legacy:
        return legacy.format(run_timestamp=run_timestamp)
    legacy_path = Path(legacy)
    return f"{legacy_path.stem or 'run_summary'}_{run_timestamp}{legacy_path.suffix or '.json'}"


def _json_default(value):
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, np.integer):
        return int(value)
    if isinstance(value, np.floating):
        return float(value)
    if isinstance(value, np.bool_):
        return bool(value)
    if isinstance(value, Path):
        return str(value)
    if hasattr(value, "tolist"):
        return value.tolist()
    raise TypeError(f"Object of type {type(value).__name__} is not JSON serializable")


def _count_mask_regions(mask: np.ndarray | None) -> int:
    if mask is None:
        return 0
    mask_array = np.asarray(mask, dtype=bool)
    if mask_array.size == 0 or not np.any(mask_array):
        return 0
    _, num = ndimage.label(mask_array, structure=np.ones((3, 3), dtype=bool))
    return int(num)


def _load_config(args: argparse.Namespace) -> dict:
    base_path = _resolve_config_path(args.base_config)
    guide_path = _resolve_config_path(args.guide_config)
    cfg = yaml.safe_load(base_path.read_text(encoding="utf-8")) or {}
    cfg = _deep_update(cfg, yaml.safe_load(guide_path.read_text(encoding="utf-8")) or {})
    cfg = _apply_cluster_mount_fallback(cfg)

    cfg.setdefault("project", {})["mode"] = "init"
    cfg.setdefault("guide_pool", {})
    cfg.setdefault("guide_init", {})
    cfg.setdefault("detector", {})
    cfg.setdefault("preprocess", {})
    cfg.setdefault("extract", {})
    cfg.setdefault("match", {})
    cfg.setdefault("attitude", {})

    if args.suffixes is not None:
        cfg["guide_pool"]["suffixes"] = args.suffixes
        cfg["guide_pool"]["suffix_start_end"] = None
    elif args.suffix_start_end is not None:
        cfg["guide_pool"]["suffix_start_end"] = args.suffix_start_end
        cfg["guide_pool"]["suffixes"] = None
    if args.n_frames is not None:
        if args.n_frames < 1:
            raise ValueError("--n_frames must be a positive integer")
        cfg["guide_pool"]["n_frames"] = args.n_frames
    if args.frame_start_end is not None:
        cfg["guide_pool"]["frame_start_end"] = args.frame_start_end
    if args.output_root is not None:
        cfg["guide_pool"]["output_root"] = args.output_root
    if args.dataset_parent is not None:
        cfg["guide_pool"]["dataset_parent"] = args.dataset_parent
    if args.dataset_name_template is not None:
        cfg["guide_pool"]["dataset_name_template"] = args.dataset_name_template
    if args.mag_lim_min is not None:
        cfg["guide_init"]["attitude_exclude_bright_g_mag_min"] = args.mag_lim_min
    if args.saturation_value is not None:
        cfg["detector"]["saturation_value"] = args.saturation_value
    if args.match_algorithm is not None:
        cfg["match"]["algorithm"] = args.match_algorithm
    if args.extract_backend is not None:
        cfg["extract"]["backend"] = args.extract_backend
    if args.max_observed_per_detector is not None:
        cfg["guide_init"]["max_observed_per_detector"] = (
            None if args.max_observed_per_detector <= 0 else int(args.max_observed_per_detector)
        )

    cfg["match"].setdefault("mode", "init")
    cfg["match"].setdefault("algorithm", "predicted_position_and_local_pyramid")
    cfg["guide_init"].setdefault("attitude_exclude_bright_g_mag_min", cfg["guide_init"].get("catalog_g_mag_min"))
    return cfg


def _apply_reference_isolation(frame: pd.DataFrame, radius_pix: float | None) -> tuple[pd.DataFrame, int]:
    num_input = int(len(frame))
    if radius_pix is None or radius_pix <= 0.0 or num_input <= 1:
        return frame.copy(), num_input
    coords = frame[["xpix", "ypix"]].to_numpy(dtype=np.float64)
    dx = coords[:, 0][:, None] - coords[:, 0][None, :]
    dy = coords[:, 1][:, None] - coords[:, 1][None, :]
    dist2 = (dx * dx) + (dy * dy)
    np.fill_diagonal(dist2, np.inf)
    nearest_dist = np.sqrt(np.min(dist2, axis=1))
    isolated = frame.loc[nearest_dist > radius_pix].copy()
    return isolated, int(len(isolated))


def _build_reference_stars_for_matching(
    cfg: dict,
    registry,
    catalog,
    GaiaSourceFilter,
    transformer,
) -> tuple[list[ReferenceStar], dict]:
    guide_cfg = cfg["guide_init"]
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
    filters = GaiaSourceFilter(g_mean_mag_max=g_mag_max)

    for entry in _guide_entries(cfg):
        detector_id = str(entry["detector_id"])
        reference_source_meta = {"reference_catalog_mode": "et_coord_query"}
        frame = None
        if _reference_candidate_pool_path(cfg) is not None:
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
        frame = _apply_reference_magnitude_limits(frame, None, g_mag_max)
        frame = frame.sort_values("g_mean_mag", ascending=True)
        if preselect_topk > 0:
            frame = frame.head(preselect_topk).copy()
        else:
            frame = frame.copy()
        num_preselected = int(len(frame))

        frame, num_isolated = _apply_reference_isolation(frame, isolation_radius_pix)
        selected = frame.head(topk).copy()

        per_detector_stats[detector_id] = {
            "num_reference_stars": int(len(selected)),
            "num_reference_preselected": num_preselected,
            "num_reference_isolated": num_isolated,
            "catalog_g_mag_min_query": None,
            "catalog_g_mag_max": g_mag_max,
            "topk": topk,
            "preselect_topk": preselect_topk,
            "isolation_radius_pix": isolation_radius_pix,
            **reference_source_meta,
        }

        for row in selected.itertuples(index=False):
            mag_g = float(row.g_mean_mag)
            weight_hint, weight_meta = reference_weight_from_magnitudes(mag_g=mag_g, mag_kp=None)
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


def _resolve_detector_batches(cfg: dict, dataset_root: Path) -> list[dict]:
    guide_cfg = cfg["guide_init"]
    allow_missing = bool(guide_cfg.get("allow_missing_detector_batches", True))
    resolved: list[dict] = []
    for batch_index, entry in enumerate(_guide_entries(cfg)):
        detector_id = str(entry["detector_id"])
        batch_name = str(entry["batch_name"])
        batch_path = dataset_root / batch_name
        if batch_path.exists():
            resolved.append(dict(entry))
            continue

        candidates = sorted(dataset_root.glob(f"batch{batch_index}_*"))
        candidates = [
            path
            for path in candidates
            if path.is_dir() and (path / "run_meta.json").exists() and (path / "frames").is_dir()
        ]
        if candidates:
            patched = dict(entry)
            patched["batch_name"] = candidates[0].name
            print(
                f"[WARN] {dataset_root.name}: detector {detector_id} batch_name "
                f"{batch_name!r} not found; using {patched['batch_name']!r}"
            )
            resolved.append(patched)
            continue

        message = f"{dataset_root}: missing detector {detector_id} batch {batch_name!r}"
        if not allow_missing:
            raise FileNotFoundError(message)
        print(f"[WARN] {message}; skipped")

    if not resolved:
        raise FileNotFoundError(f"No usable detector batches found under {dataset_root}")
    return resolved


def _reference_lookup(reference_stars: list[ReferenceStar]) -> tuple[dict, dict]:
    by_detector_catalog = {}
    by_catalog = {}
    for ref in reference_stars:
        by_catalog[int(ref.catalog_id)] = ref
        for detector_id in ref.detector_ids_visible:
            by_detector_catalog[(str(detector_id), int(ref.catalog_id))] = ref
    return by_detector_catalog, by_catalog


def _filter_matching_for_attitude(
    matching: MatchingResult,
    observed_stars,
    reference_stars: list[ReferenceStar],
    cfg: dict,
) -> tuple[MatchingResult, dict]:
    attitude_mag_min = cfg["guide_init"].get("attitude_exclude_bright_g_mag_min")
    if attitude_mag_min is not None:
        attitude_mag_min = float(attitude_mag_min)
    attitude_topk = cfg["guide_init"].get("attitude_topk_per_detector")
    if attitude_topk is None:
        attitude_topk = int(cfg["guide_init"].get("reference_topk_per_detector", 0) or 0)
    else:
        attitude_topk = int(attitude_topk)
    attitude_max_blend = cfg["guide_init"].get("attitude_max_blend_multipeak_likelihood")
    if attitude_max_blend is not None:
        attitude_max_blend = float(attitude_max_blend)
    by_detector_catalog, by_catalog = _reference_lookup(reference_stars)

    per_detector_candidates: dict[str, list[dict]] = {}
    detector_order: list[str] = []
    excluded_bright = []
    excluded_blend_multipeak = []
    for order_idx, matched_star in enumerate(matching.matched):
        detector_id = str(matched_star.detector_id)
        if detector_id not in per_detector_candidates:
            per_detector_candidates[detector_id] = []
            detector_order.append(detector_id)

        ref = by_detector_catalog.get((str(matched_star.detector_id), int(matched_star.catalog_id)))
        if ref is None:
            ref = by_catalog.get(int(matched_star.catalog_id))
        mag_g = None if ref is None else ref.mag_g
        if attitude_mag_min is not None and mag_g is not None and float(mag_g) < attitude_mag_min:
            excluded_bright.append(
                {
                    "detector_id": matched_star.detector_id,
                    "source_id": matched_star.source_id,
                    "catalog_id": int(matched_star.catalog_id),
                    "mag_g": float(mag_g),
                    "limit": attitude_mag_min,
                }
            )
            continue

        blend_likelihood = matched_star.flags.get(BLEND_MULTIPEAK_LIKELIHOOD_KEY)
        if attitude_max_blend is not None and blend_likelihood is not None and float(blend_likelihood) > attitude_max_blend:
            excluded_blend_multipeak.append(
                {
                    "detector_id": matched_star.detector_id,
                    "source_id": matched_star.source_id,
                    "catalog_id": int(matched_star.catalog_id),
                    "blend_multipeak_likelihood": float(blend_likelihood),
                    "limit": attitude_max_blend,
                }
            )
            continue

        sort_mag = np.inf if mag_g is None else float(mag_g)
        per_detector_candidates[detector_id].append(
            {
                "matched_star": matched_star,
                "sort_mag": sort_mag,
                "order_idx": int(order_idx),
            }
        )

    kept = []
    excluded_by_topk = []
    excluded_by_topk_per_detector = {}
    for detector_id in detector_order:
        candidates = per_detector_candidates.get(detector_id, [])
        candidates.sort(key=lambda item: (item["sort_mag"], item["order_idx"]))
        if attitude_topk <= 0 or len(candidates) <= attitude_topk:
            selected = candidates
            dropped = []
        else:
            selected = candidates[:attitude_topk]
            dropped = candidates[attitude_topk:]

        kept.extend(item["matched_star"] for item in selected)
        excluded_by_topk_per_detector[detector_id] = int(len(dropped))
        for item in dropped:
            dropped_star = item["matched_star"]
            excluded_by_topk.append(
                {
                    "detector_id": dropped_star.detector_id,
                    "source_id": dropped_star.source_id,
                    "catalog_id": int(dropped_star.catalog_id),
                    "mag_g": None if np.isinf(item["sort_mag"]) else float(item["sort_mag"]),
                    "limit": int(attitude_topk),
                }
            )

    matched_source_ids = {star.source_id for star in kept}
    matched_catalog_ids = {int(star.catalog_id) for star in kept}
    debug = copy.deepcopy(matching.debug)
    summary = {
        "attitude_exclude_bright_g_mag_min": attitude_mag_min,
        "attitude_topk_per_detector": int(attitude_topk),
        "attitude_max_blend_multipeak_likelihood": attitude_max_blend,
        "num_matches_for_matching": int(len(matching.matched)),
        "num_matches_for_attitude": int(len(kept)),
        "excluded_bright_reference_count": int(len(excluded_bright)),
        "excluded_bright_reference_records": excluded_bright[:200],
        "excluded_bright_reference_records_truncated": int(max(len(excluded_bright) - 200, 0)),
        "excluded_blend_multipeak_count": int(len(excluded_blend_multipeak)),
        "excluded_blend_multipeak_records": excluded_blend_multipeak[:200],
        "excluded_blend_multipeak_records_truncated": int(max(len(excluded_blend_multipeak) - 200, 0)),
        "excluded_by_topk_count": int(len(excluded_by_topk)),
        "excluded_by_topk_per_detector": excluded_by_topk_per_detector,
        "excluded_by_topk_records": excluded_by_topk[:200],
        "excluded_by_topk_records_truncated": int(max(len(excluded_by_topk) - 200, 0)),
    }
    debug["attitude_filter"] = summary

    return (
        MatchingResult(
            matched=kept,
            unmatched_observed_ids=[star.source_id for star in observed_stars if star.source_id not in matched_source_ids],
            unmatched_catalog_ids=[
                int(ref.catalog_id) for ref in reference_stars if int(ref.catalog_id) not in matched_catalog_ids
            ],
            mode=matching.mode,
            success=len(kept) >= int(cfg["match"].get("validate_min_support", 3)),
            score=float(len(kept)),
            debug=debug,
        ),
        summary,
    )


def _matched_per_detector(matched) -> dict[str, int]:
    counts: dict[str, int] = {}
    for star in matched:
        key = str(star.detector_id)
        counts[key] = counts.get(key, 0) + 1
    return counts


class TransitGuideJointRunner:
    def __init__(self, cfg: dict):
        self.cfg = cfg
        self.dataset_root = Path(cfg["guide_init"]["dataset_root"]).expanduser().resolve()
        self.cfg["guide_init"]["detector_batches"] = _resolve_detector_batches(self.cfg, self.dataset_root)
        self.registry, self.transformer, self.catalog, self.GaiaSourceFilter = _load_et_coord(cfg)
        self.geometry_adapter = build_exact_focalplane_geometry_adapter(cfg, self.registry, self.transformer)
        self.calib = load_calibration_products(cfg)
        self.sim_to_detector_map: dict[str, dict] = {}
        for entry in _guide_entries(cfg):
            detector_id = str(entry["detector_id"])
            batch_path = self.dataset_root / str(entry["batch_name"])
            self.sim_to_detector_map[detector_id] = _build_sim_to_detector_map(
                batch_path,
                detector_id,
                self.transformer,
            )
        self.reference, self.reference_stats = _build_reference_stars_for_matching(
            cfg,
            self.registry,
            self.catalog,
            self.GaiaSourceFilter,
            self.transformer,
        )

    def run_frame(self, frame_index: int) -> dict:
        self.cfg["guide_init"]["frame_index"] = int(frame_index)
        observed, detector_stats, detector_contexts = _build_observed_stars(
            self.cfg,
            self.transformer,
            self.sim_to_detector_map,
            self.geometry_adapter,
            self.calib,
        )

        match_ctx = MatchingContext(
            mode="init",
            time_s=0.0,
            observed_stars=observed,
            prior_attitude_q=None,
            detector_layout=self.cfg.get("layout", {}),
            optical_model=self.cfg.get("layout", {}),
            matching_cfg=self.cfg.get("match", {}),
            reference_stars=self.reference,
        )
        matching = match_stars(match_ctx, self.reference, self.cfg)
        matching_for_attitude, attitude_filter = _filter_matching_for_attitude(
            matching,
            observed,
            self.reference,
            self.cfg,
        )
        solution = solve_attitude(
            AttitudeSolveInput(
                time_s=0.0,
                matched_stars=matching_for_attitude.matched,
                prior_q_ib=None,
                mode="init",
                solver_cfg=self.cfg["attitude"],
            ),
            self.cfg,
        )
        error_audit = compute_guide_error_audit(
            self.cfg,
            self.transformer,
            self.sim_to_detector_map,
            self.geometry_adapter,
            detector_contexts,
            observed,
            matching_for_attitude,
            solution,
        )
        error_budget = build_error_budget_ledger(
            raw=None,
            preprocessed=None,
            candidates=[],
            observed=observed,
            matching=matching_for_attitude,
            solution=solution,
            evaluation=None,
            dataset_ctx=None,
            cfg=self.cfg,
            detector_contexts=detector_contexts,
        )

        full_counts = _matched_per_detector(matching.matched)
        attitude_counts = _matched_per_detector(matching_for_attitude.matched)
        for detector_id, stats in detector_stats.items():
            reference_detector_stats = self.reference_stats[detector_id]
            context = detector_contexts[detector_id]
            pre = context["preprocessed"]
            artifact_counts = pre.preprocess_meta.get("artifact_counts", {})
            saturated_mask = (getattr(pre, "artifact_masks", {}) or {}).get("saturated")
            saturation_guard = (getattr(pre, "artifact_masks", {}) or {}).get("saturation_guard")
            stats["num_matched"] = attitude_counts.get(detector_id, 0)
            stats["num_matched_for_matching"] = full_counts.get(detector_id, 0)
            stats["num_matched_for_attitude"] = attitude_counts.get(detector_id, 0)
            stats["num_saturated_pixels"] = int(artifact_counts.get("saturated", 0))
            stats["num_saturation_guard_pixels"] = int(artifact_counts.get("saturation_guard", 0))
            stats["num_saturated_mask_regions"] = _count_mask_regions(saturated_mask)
            stats["num_saturation_guard_regions"] = _count_mask_regions(saturation_guard)
            stats["sim_to_detector_kind"] = self.sim_to_detector_map[detector_id]["kind"]
            stats["schema_version"] = self.sim_to_detector_map[detector_id]["schema_version"]
            if self.sim_to_detector_map[detector_id]["kind"] == "offset":
                stats["offset_x_pix"] = self.sim_to_detector_map[detector_id]["offset_x_pix"]
                stats["offset_y_pix"] = self.sim_to_detector_map[detector_id]["offset_y_pix"]
            else:
                stats["affine_fit_rms_pix"] = self.sim_to_detector_map[detector_id]["fit_rms_pix"]
                stats["affine_fit_max_pix"] = self.sim_to_detector_map[detector_id]["fit_max_pix"]
                stats["num_affine_fit_stars"] = self.sim_to_detector_map[detector_id]["num_fit_stars"]
            stats["num_reference_stars"] = reference_detector_stats["num_reference_stars"]
            stats["num_reference_preselected"] = reference_detector_stats["num_reference_preselected"]
            stats["num_reference_isolated"] = reference_detector_stats["num_reference_isolated"]
            stats["reference_preselect_topk"] = reference_detector_stats["preselect_topk"]
            stats["reference_isolation_radius_pix"] = reference_detector_stats["isolation_radius_pix"]

        geometry_payload = self.geometry_adapter.serialize()
        return {
            "solution": solution,
            "matching": matching,
            "matching_for_attitude": matching_for_attitude,
            "attitude_filter": attitude_filter,
            "observed_count": len(observed),
            "reference_count": len(self.reference),
            "detector_stats": detector_stats,
            "sim_to_detector_map": self._serialized_sim_to_detector_map(),
            "geometry_adapter": geometry_payload,
            "geometry_model": geometry_payload,
            "body_model": geometry_payload,
            "error_audit": error_audit,
            "error_budget": error_budget.to_dict(),
            "meta": self._meta(frame_index),
        }

    def _serialized_sim_to_detector_map(self) -> dict:
        payload = {}
        for detector_id, mapping in self.sim_to_detector_map.items():
            if mapping["kind"] == "offset":
                payload[detector_id] = {
                    "kind": "offset",
                    "schema_version": int(mapping["schema_version"]),
                    "offset_x_pix": float(mapping["offset_x_pix"]),
                    "offset_y_pix": float(mapping["offset_y_pix"]),
                    "image_center_pix": float(mapping["image_center_pix"]),
                    "guide_query_target_center_xpix": float(mapping["guide_query_target_center_xpix"]),
                    "guide_query_target_center_ypix": float(mapping["guide_query_target_center_ypix"]),
                }
            else:
                payload[detector_id] = {
                    "kind": "affine",
                    "schema_version": int(mapping["schema_version"]),
                    "image_center_pix": float(mapping["image_center_pix"]),
                    "x_coeffs": [float(value) for value in mapping["x_coeffs"]],
                    "y_coeffs": [float(value) for value in mapping["y_coeffs"]],
                    "num_fit_stars": int(mapping["num_fit_stars"]),
                    "fit_rms_pix": float(mapping["fit_rms_pix"]),
                    "fit_max_pix": float(mapping["fit_max_pix"]),
                }
        return payload

    def _meta(self, frame_index: int) -> dict:
        guide_cfg = self.cfg["guide_init"]
        attitude_topk = guide_cfg.get("attitude_topk_per_detector")
        if attitude_topk is None:
            attitude_topk = int(guide_cfg["reference_topk_per_detector"])
        else:
            attitude_topk = int(attitude_topk)
        reference_modes = sorted(
            {
                str(stats.get("reference_catalog_mode", _reference_catalog_mode(self.cfg)))
                for stats in self.reference_stats.values()
            }
        )
        cache_status_by_detector = {
            detector_id: stats.get("reference_candidate_pool_cache_status")
            for detector_id, stats in self.reference_stats.items()
            if stats.get("reference_candidate_pool_cache_status") is not None
        }
        return {
            "dataset_root": str(self.dataset_root),
            "frame_index": int(frame_index),
            "algorithm_script": str(Path(__file__).resolve()),
            "los_geometry_mode": str(guide_cfg.get("los_geometry_mode", "exact_et_focalplane")),
            "match_algorithm": self.cfg["match"].get("algorithm"),
            "detector_saturation_value": float(self.cfg.get("detector", {}).get("saturation_value", np.nan)),
            "saturation_policy": "et7_mask_reject_before_matching",
            "reference_catalog_mode": (
                reference_modes[0] if len(reference_modes) == 1 else reference_modes
            ),
            "reference_candidate_pool_csv": (
                None
                if _reference_candidate_pool_path(self.cfg) is None
                else str(_reference_candidate_pool_path(self.cfg))
            ),
            "reference_candidate_pool_projected_cache_csv": (
                None
                if _reference_candidate_pool_projected_cache_path(self.cfg) is None
                else str(_reference_candidate_pool_projected_cache_path(self.cfg))
            ),
            "reference_candidate_pool_detector_map": _reference_candidate_pool_detector_map(self.cfg),
            "reference_candidate_pool_cache_status_by_detector": cache_status_by_detector,
            "attitude_exclude_bright_g_mag_min": (
                None
                if guide_cfg.get("attitude_exclude_bright_g_mag_min") is None
                else float(guide_cfg["attitude_exclude_bright_g_mag_min"])
            ),
            "attitude_max_blend_multipeak_likelihood": (
                None
                if guide_cfg.get("attitude_max_blend_multipeak_likelihood") is None
                else float(guide_cfg["attitude_max_blend_multipeak_likelihood"])
            ),
            "catalog_g_mag_min_query": None,
            "catalog_g_mag_max": float(guide_cfg["catalog_g_mag_max"]),
            "reference_topk_per_detector": int(guide_cfg["reference_topk_per_detector"]),
            "reference_preselect_topk_per_detector": int(
                guide_cfg.get(
                    "reference_preselect_topk_per_detector",
                    guide_cfg["reference_topk_per_detector"],
                )
            ),
            "attitude_topk_per_detector": int(attitude_topk),
            "reference_isolation_radius_pix": (
                None
                if guide_cfg.get("reference_isolation_radius_pix") is None
                else float(guide_cfg["reference_isolation_radius_pix"])
            ),
            "max_observed_per_detector": guide_cfg.get("max_observed_per_detector"),
        }


def _solution_payload(solution) -> dict:
    return {
        "valid": bool(solution.valid),
        "quality_flag": solution.quality_flag,
        "degraded_level": solution.degraded_level,
        "active_detector_ids": list(solution.active_detector_ids),
        "num_matched": int(solution.num_matched),
        "num_rejected": int(solution.num_rejected),
        "residual_rms_arcsec": float(solution.residual_rms_arcsec),
        "residual_max_arcsec": float(solution.residual_max_arcsec),
        "q_ib": [float(value) for value in solution.q_ib],
    }


def _matching_payload(matching: MatchingResult) -> dict:
    return {
        "success": bool(matching.success),
        "score": float(matching.score),
        "num_matched": int(len(matching.matched)),
        "debug": matching.debug,
    }


def _audit_summary(error_audit: dict) -> dict:
    if not error_audit.get("enabled", False):
        return {"enabled": False}
    return {
        "enabled": True,
        "truth_match_radius_pix": float(error_audit["truth_match_radius_pix"]),
        "summary": error_audit["summary"],
        "per_detector": error_audit["per_detector"],
        "selected_without_truth_count": int(len(error_audit["selected_without_truth"])),
    }


def _result_payload(result: dict, audit_path: Path, budget_path: Path) -> dict:
    return {
        "solution": _solution_payload(result["solution"]),
        "matching": _matching_payload(result["matching"]),
        "matching_for_attitude": _matching_payload(result["matching_for_attitude"]),
        "attitude_filter": result["attitude_filter"],
        "observed_count": int(result["observed_count"]),
        "reference_count": int(result["reference_count"]),
        "detector_stats": result["detector_stats"],
        "sim_to_detector_map": result["sim_to_detector_map"],
        "geometry_adapter": result["geometry_adapter"],
        "geometry_model": result["geometry_model"],
        "body_model": result["body_model"],
        "error_audit": _audit_summary(result["error_audit"]),
        "error_audit_detail_path": str(audit_path),
        "error_budget": result["error_budget"],
        "error_budget_detail_path": str(budget_path),
        "meta": result["meta"],
    }


def main() -> None:
    args = _parse_args()
    cfg = _load_config(args)
    pool_cfg = cfg["guide_pool"]
    run_timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")

    dataset_parent = Path(pool_cfg["dataset_parent"]).expanduser()
    dataset_name_template = pool_cfg.get("dataset_name_template", "transit_full_{suffix}")
    default_suffixes = pool_cfg.get("default_suffixes", ["01"])
    suffixes, suffix_source = _build_suffixes(pool_cfg, default_suffixes=default_suffixes)
    n_frames = int(pool_cfg.get("n_frames", 100))
    frame_start_end = pool_cfg.get("frame_start_end")
    if frame_start_end is None:
        frame_start = 0
        frame_end = n_frames - 1
    else:
        frame_start, frame_end = _parse_frame_start_end(frame_start_end)
        if frame_end >= n_frames:
            raise ValueError(
                f"frame_start_end end={frame_end} exceeds n_frames-1={n_frames - 1}"
            )
    output_root = Path(pool_cfg["output_root"]).expanduser()
    output_subdir_template = pool_cfg.get("output_subdir_template", "transit_att_{suffix}")
    output_leaf_dir = pool_cfg.get("output_leaf_dir", "joint_multiframe")
    output_name_prefix = pool_cfg.get("output_name_prefix", "transit_att_et7_suffix")
    result_filename_template = pool_cfg.get(
        "result_filename_template",
        "{output_name_prefix}_{suffix}_result_joint_f{frame_index:04d}.json",
    )
    audit_filename_template = pool_cfg.get(
        "audit_filename_template",
        "{output_name_prefix}_{suffix}_error_audit_joint_f{frame_index:04d}.json",
    )
    budget_filename_template = pool_cfg.get(
        "budget_filename_template",
        "{output_name_prefix}_{suffix}_error_budget_joint_f{frame_index:04d}.json",
    )
    summary_filename = _build_summary_filename(pool_cfg, run_timestamp)

    first_suffix = suffixes[0]
    first_dataset_name = dataset_name_template.format(suffix=first_suffix)
    first_output_dir = output_root / output_subdir_template.format(
        suffix=first_suffix,
        dataset=first_dataset_name,
    ) / output_leaf_dir
    print("=" * 80)
    print("[PRECHECK] ET7 transit guide pool settings")
    print(f"- dataset_parent: {dataset_parent}")
    print(f"- dataset_name_template: {dataset_name_template}")
    print(f"- suffix_source: {suffix_source}")
    print(f"- suffixes ({len(suffixes)}): {suffixes}")
    print(f"- n_frames: {n_frames}")
    print(f"- frame_range: {frame_start}-{frame_end}")
    print(f"- extract_backend: {cfg['extract'].get('backend', 'hysteresis')}")
    print(f"- match_algorithm: {cfg['match'].get('algorithm')}")
    print(f"- detector.saturation_value: {cfg.get('detector', {}).get('saturation_value')}")
    print(f"- attitude_exclude_bright_g_mag_min: {cfg['guide_init'].get('attitude_exclude_bright_g_mag_min')}")
    print(f"- attitude_max_blend_multipeak_likelihood: {cfg['guide_init'].get('attitude_max_blend_multipeak_likelihood')}")
    print(f"- reference_catalog_mode: {_reference_catalog_mode(cfg)}")
    print(f"- reference_candidate_pool_csv: {_reference_candidate_pool_path(cfg)}")
    print(f"- reference_candidate_pool_detector_map: {_reference_candidate_pool_detector_map(cfg)}")
    print(f"- output_result_example: {(first_output_dir / _render_output_filename(result_filename_template, output_name_prefix=output_name_prefix, suffix=first_suffix, frame_index=frame_start, dataset_name=first_dataset_name)).resolve()}")
    print(f"- output_summary: {(output_root / summary_filename).resolve()}")
    print("=" * 80)

    run_summary: list[dict] = []
    for suffix in suffixes:
        dataset_name = dataset_name_template.format(suffix=suffix)
        dataset_root = dataset_parent / dataset_name
        output_dir = output_root / output_subdir_template.format(suffix=suffix, dataset=dataset_name) / output_leaf_dir
        output_dir.mkdir(parents=True, exist_ok=True)

        if not dataset_root.exists():
            print(f"[SKIP] Dataset not found: {dataset_root}")
            run_summary.append(
                {
                    "dataset": dataset_name,
                    "status": "skipped_missing_dataset",
                    "dataset_root": str(dataset_root),
                    "output_dir": str(output_dir),
                }
            )
            continue

        print(f"[RUN ] Dataset: {dataset_root}")
        dataset_cfg = copy.deepcopy(cfg)
        dataset_cfg["guide_init"]["dataset_root"] = str(dataset_root)
        dataset_ok = True
        dataset_fail_reason = ""
        try:
            runner = TransitGuideJointRunner(dataset_cfg)
        except Exception as exc:  # noqa: BLE001
            dataset_ok = False
            dataset_fail_reason = f"init error={exc}"
            print(f"[FAIL] {dataset_name}: {dataset_fail_reason}")
            run_summary.append(
                {
                    "dataset": dataset_name,
                    "status": "failed",
                    "dataset_root": str(dataset_root),
                    "output_dir": str(output_dir),
                    "reason": dataset_fail_reason,
                }
            )
            continue

        for frame_index in range(frame_start, frame_end + 1):
            try:
                result = runner.run_frame(frame_index)
            except Exception as exc:  # noqa: BLE001
                dataset_ok = False
                dataset_fail_reason = f"frame={frame_index}, error={exc}"
                print(f"[FAIL] {dataset_name}: {dataset_fail_reason}")
                break

            output_name = _render_output_filename(
                result_filename_template,
                output_name_prefix=output_name_prefix,
                suffix=suffix,
                frame_index=frame_index,
                dataset_name=dataset_name,
            )
            audit_name = _render_output_filename(
                audit_filename_template,
                output_name_prefix=output_name_prefix,
                suffix=suffix,
                frame_index=frame_index,
                dataset_name=dataset_name,
            )
            budget_name = _render_output_filename(
                budget_filename_template,
                output_name_prefix=output_name_prefix,
                suffix=suffix,
                frame_index=frame_index,
                dataset_name=dataset_name,
            )
            output_path = output_dir / output_name
            audit_path = output_dir / audit_name
            budget_path = output_dir / budget_name
            payload = _result_payload(result, audit_path, budget_path)

            output_path.write_text(json.dumps(payload, indent=2, default=_json_default), encoding="utf-8")
            audit_path.write_text(json.dumps(result["error_audit"], indent=2, default=_json_default), encoding="utf-8")
            budget_path.write_text(json.dumps(result["error_budget"], indent=2, default=_json_default), encoding="utf-8")

            solution = result["solution"]
            matching = result["matching"]
            matching_for_attitude = result["matching_for_attitude"]
            print(
                f"[ OK ] {dataset_name}, frame={frame_index}, "
                f"match={len(matching.matched)}, attitude_match={len(matching_for_attitude.matched)}, "
                f"valid={solution.valid}, saved={output_path}"
            )

        run_summary.append(
            {
                "dataset": dataset_name,
                "status": "ok" if dataset_ok else "failed",
                "dataset_root": str(dataset_root),
                "output_dir": str(output_dir),
                "reason": dataset_fail_reason,
            }
        )

    summary_path = output_root / summary_filename
    summary_path.parent.mkdir(parents=True, exist_ok=True)
    summary_path.write_text(json.dumps(run_summary, indent=2, ensure_ascii=False), encoding="utf-8")

    print("=" * 80)
    print(f"All done. Summary saved to: {summary_path}")
    for item in run_summary:
        msg = f"- {item['dataset']}: {item['status']}"
        if item.get("reason"):
            msg += f" ({item['reason']})"
        print(msg)


if __name__ == "__main__":
    main()