#!/usr/bin/env python3

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path
from typing import Any

import numpy as np
import yaml


REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from fsglib.attitude.solver import solve_attitude
from fsglib.common.coords import radec_to_unit_vector
from fsglib.common.types import MatchedStar
from fsglib.ephemeris.guide_geometry import build_exact_focalplane_geometry_adapter
from fsglib.pipeline.convert import observed_weight_from_sigma, propagate_centroid_covariance
from fsglib.pipeline.guide_error_audit import _rotation_error_components

from examples2.run_transit_guide_joint_multiframe_pool_et7 import (
    _apply_cluster_mount_fallback,
    _deep_update,
    _load_et_coord,
    _resolve_config_path,
)


DEFAULT_BASE_CONFIG = "configs/base.yaml"
DEFAULT_GUIDE_CONFIG = "examples2/transit_guide_et7_pool.yaml"
DEFAULT_QE65_ROOT = "/home/liyang/ET7/Results/Transit/AttitudeAlgorithm/tran_60frm_opt50_qe65_mag99_att"
DEFAULT_QE68_ROOT = "/home/liyang/ET7/Results/Transit/AttitudeAlgorithm/tran_60frm_opt50_qe68_mag99_att"


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Recompute joint attitude on the intersection of matched stars shared by two runs."
        )
    )
    parser.add_argument("--base-config", default=DEFAULT_BASE_CONFIG)
    parser.add_argument("--guide-config", default=DEFAULT_GUIDE_CONFIG)
    parser.add_argument("--qe65-root", default=DEFAULT_QE65_ROOT)
    parser.add_argument("--qe68-root", default=DEFAULT_QE68_ROOT)
    parser.add_argument("--index", default="01")
    parser.add_argument("--frame-start", type=int, default=0)
    parser.add_argument("--frame-stop", type=int, default=60)
    parser.add_argument("--output-csv", default=None)
    return parser.parse_args()


def load_cfg(args: argparse.Namespace) -> dict:
    with open(_resolve_config_path(args.base_config), "r", encoding="utf-8") as fh:
        base_cfg = yaml.safe_load(fh) or {}
    with open(_resolve_config_path(args.guide_config), "r", encoding="utf-8") as fh:
        guide_cfg = yaml.safe_load(fh) or {}
    cfg = _apply_cluster_mount_fallback(_deep_update(base_cfg, guide_cfg))
    return cfg


def frame_dir(root: str, index: str) -> Path:
    return Path(root).expanduser().resolve() / f"transit_att_{index}" / "joint_multiframe"


def load_json(path: Path) -> dict[str, Any]:
    with open(path, "r", encoding="utf-8") as fh:
        return json.load(fh)


def matched_key(row: dict[str, Any]) -> tuple[str, str] | None:
    if row.get("matched") is not True:
        return None
    detector_id = row.get("detector_id")
    if detector_id is None:
        return None
    catalog_id = row.get("matched_catalog_id")
    if catalog_id is None:
        catalog_id = row.get("truth_catalog_source_id")
    if catalog_id is None:
        catalog_id = row.get("truth_star_id")
    if catalog_id is None:
        return None
    return str(detector_id), str(catalog_id)


def covariance_from_row(row: dict[str, Any]) -> np.ndarray | None:
    flags = row.get("candidate_flags") or {}
    try:
        cov_xx = float(flags["centroid_cov_xx_pix2"])
        cov_xy = float(flags["centroid_cov_xy_pix2"])
        cov_yy = float(flags["centroid_cov_yy_pix2"])
    except (KeyError, TypeError, ValueError):
        return None
    cov = np.array([[cov_xx, cov_xy], [cov_xy, cov_yy]], dtype=np.float64)
    if not np.all(np.isfinite(cov)):
        return None
    return cov


def sigma_from_row(row: dict[str, Any], geometry_adapter, cfg: dict) -> tuple[np.ndarray | None, float | None]:
    x = row.get("observed_detector_x_pix")
    y = row.get("observed_detector_y_pix")
    detector_id = row.get("detector_id")
    if x is None or y is None or detector_id is None:
        return None, None
    cov_pix = covariance_from_row(row)
    if cov_pix is None:
        return None, None
    return propagate_centroid_covariance(
        geometry_adapter,
        str(detector_id),
        float(x),
        float(y),
        cov_pix,
        cfg,
    )


def build_matched_star(
    row: dict[str, Any],
    geometry_adapter,
    cfg: dict,
    *,
    use_truth_pixel: bool,
) -> MatchedStar:
    detector_id = str(row["detector_id"])
    if use_truth_pixel:
        x_pix = float(row["truth_detector_x_pix"])
        y_pix = float(row["truth_detector_y_pix"])
    else:
        x_pix = float(row["observed_detector_x_pix"])
        y_pix = float(row["observed_detector_y_pix"])

    los_body = geometry_adapter.pixel_to_body_los(detector_id, x_pix, y_pix)
    los_inertial = radec_to_unit_vector(float(row["truth_ra_deg"]), float(row["truth_dec_deg"]))
    _los_cov_body, sigma_angle_arcsec = sigma_from_row(row, geometry_adapter, cfg)
    snr = float(row.get("snr", 1.0) or 1.0)
    weight, weight_flags = observed_weight_from_sigma(snr, sigma_angle_arcsec, cfg)
    residual_pix = row.get("match_residual_pix")
    residual_arcsec = row.get("solution_residual_model_arcsec")
    match_score = 0.0
    if residual_pix is not None:
        residual_pix = float(residual_pix)
        match_score = 1.0 / (1.0 + residual_pix * residual_pix)

    return MatchedStar(
        detector_id=detector_id,
        source_id=str(row.get("observed_source_id", matched_key(row))),
        catalog_id=int(row.get("matched_catalog_id") or row.get("truth_catalog_source_id") or row["truth_star_id"]),
        los_body=np.asarray(los_body, dtype=np.float64),
        los_inertial=np.asarray(los_inertial, dtype=np.float64),
        residual_arcsec=None if residual_arcsec is None else float(residual_arcsec),
        weight=float(weight),
        match_score=float(match_score),
        flags={
            "residual_pix": residual_pix,
            "observed_xy": (float(row["observed_detector_x_pix"]), float(row["observed_detector_y_pix"])),
            "sigma_angle_arcsec": sigma_angle_arcsec,
            "weight_source": weight_flags.get("weight_source"),
            "weight_mode": weight_flags.get("weight_mode"),
            "recompute_from": "truth_detector" if use_truth_pixel else "observed_detector",
        },
    )


def centroid_radial_stats(rows: list[dict[str, Any]]) -> tuple[float, float, float]:
    radial = []
    for row in rows:
        dx = float(row["observed_detector_x_pix"]) - float(row["truth_detector_x_pix"])
        dy = float(row["observed_detector_y_pix"]) - float(row["truth_detector_y_pix"])
        radial.append(float(np.hypot(dx, dy)))
    arr = np.asarray(radial, dtype=np.float64)
    return float(np.mean(arr)), float(np.std(arr)), float(np.sqrt(np.mean(arr**2)))


def original_delta(result_payload: dict[str, Any]) -> dict[str, float | None]:
    return result_payload["error_audit"]["summary"]["counterfactual_solutions"]["delta_components"]["current_to_frame_truth"]


def solution_c(solution) -> np.ndarray | None:
    if solution is None:
        return None
    if solution.c_ib is not None:
        return np.asarray(solution.c_ib, dtype=np.float64)
    return None


def summarize(rows: list[dict[str, Any]], prefix: str) -> dict[str, float]:
    payload: dict[str, float] = {}
    if not rows:
        return payload
    for key in [
        "orig_total_qe65",
        "orig_nonroll_qe65",
        "orig_roll_qe65",
        "orig_total_qe68",
        "orig_nonroll_qe68",
        "orig_roll_qe68",
        "common_total_qe65",
        "common_nonroll_qe65",
        "common_roll_qe65",
        "common_total_qe68",
        "common_nonroll_qe68",
        "common_roll_qe68",
        "delta_total_orig_qe68_minus_qe65",
        "delta_nonroll_orig_qe68_minus_qe65",
        "delta_roll_orig_qe68_minus_qe65",
        "delta_total_common_qe68_minus_qe65",
        "delta_nonroll_common_qe68_minus_qe65",
        "delta_roll_common_qe68_minus_qe65",
        "common_total_between_qe_runs_arcsec",
        "common_nonroll_between_qe_runs_arcsec",
        "common_roll_between_qe_runs_arcsec",
        "common_count",
        "centroid_mean_common_qe65",
        "centroid_std_common_qe65",
        "centroid_rms_common_qe65",
        "centroid_mean_common_qe68",
        "centroid_std_common_qe68",
        "centroid_rms_common_qe68",
    ]:
        values = np.asarray([float(row[key]) for row in rows], dtype=np.float64)
        payload[f"{prefix}_{key}_mean"] = float(np.mean(values))
        payload[f"{prefix}_{key}_std"] = float(np.std(values))
    return payload


def main() -> int:
    args = parse_args()
    cfg = load_cfg(args)
    registry, transformer, _catalog, _gaia_filter = _load_et_coord(cfg)
    geometry_adapter = build_exact_focalplane_geometry_adapter(cfg, registry, transformer)

    qe65_dir = frame_dir(args.qe65_root, args.index)
    qe68_dir = frame_dir(args.qe68_root, args.index)
    output_csv = args.output_csv
    if output_csv is None:
        output_csv = str((qe68_dir.parent / "common_match_attitude_compare.csv").resolve())

    results: list[dict[str, Any]] = []

    for frame_index in range(args.frame_start, args.frame_stop):
        audit65 = load_json(qe65_dir / f"tran_suffix_{args.index}_error_audit_joint_f{frame_index:04d}.json")
        audit68 = load_json(qe68_dir / f"tran_suffix_{args.index}_error_audit_joint_f{frame_index:04d}.json")
        result65 = load_json(qe65_dir / f"tran_suffix_{args.index}_result_joint_f{frame_index:04d}.json")
        result68 = load_json(qe68_dir / f"tran_suffix_{args.index}_result_joint_f{frame_index:04d}.json")

        rows65 = {key: row for row in audit65["per_star"] if (key := matched_key(row)) is not None}
        rows68 = {key: row for row in audit68["per_star"] if (key := matched_key(row)) is not None}
        common_keys = sorted(set(rows65) & set(rows68))
        if not common_keys:
            continue

        common_rows65 = [rows65[key] for key in common_keys]
        common_rows68 = [rows68[key] for key in common_keys]

        current65 = [build_matched_star(row, geometry_adapter, cfg, use_truth_pixel=False) for row in common_rows65]
        truth65 = [build_matched_star(row, geometry_adapter, cfg, use_truth_pixel=True) for row in common_rows65]
        current68 = [build_matched_star(row, geometry_adapter, cfg, use_truth_pixel=False) for row in common_rows68]
        truth68 = [build_matched_star(row, geometry_adapter, cfg, use_truth_pixel=True) for row in common_rows68]

        current_solution65 = solve_attitude(current65, cfg)
        truth_solution65 = solve_attitude(truth65, cfg)
        current_solution68 = solve_attitude(current68, cfg)
        truth_solution68 = solve_attitude(truth68, cfg)

        common_delta65 = _rotation_error_components(solution_c(current_solution65), solution_c(truth_solution65))
        common_delta68 = _rotation_error_components(solution_c(current_solution68), solution_c(truth_solution68))
        between_qe_delta = _rotation_error_components(solution_c(current_solution68), solution_c(current_solution65))
        centroid_mean65, centroid_std65, centroid_rms65 = centroid_radial_stats(common_rows65)
        centroid_mean68, centroid_std68, centroid_rms68 = centroid_radial_stats(common_rows68)
        orig65 = original_delta(result65)
        orig68 = original_delta(result68)

        results.append(
            {
                "frame_index": frame_index,
                "common_count": len(common_keys),
                "orig_total_qe65": float(orig65["total_arcsec"]),
                "orig_nonroll_qe65": float(orig65["non_roll_arcsec"]),
                "orig_roll_qe65": float(orig65["roll_arcsec"]),
                "orig_total_qe68": float(orig68["total_arcsec"]),
                "orig_nonroll_qe68": float(orig68["non_roll_arcsec"]),
                "orig_roll_qe68": float(orig68["roll_arcsec"]),
                "common_total_qe65": float(common_delta65["total_arcsec"]),
                "common_nonroll_qe65": float(common_delta65["non_roll_arcsec"]),
                "common_roll_qe65": float(common_delta65["roll_arcsec"]),
                "common_total_qe68": float(common_delta68["total_arcsec"]),
                "common_nonroll_qe68": float(common_delta68["non_roll_arcsec"]),
                "common_roll_qe68": float(common_delta68["roll_arcsec"]),
                "delta_total_orig_qe68_minus_qe65": float(orig68["total_arcsec"] - orig65["total_arcsec"]),
                "delta_nonroll_orig_qe68_minus_qe65": float(orig68["non_roll_arcsec"] - orig65["non_roll_arcsec"]),
                "delta_roll_orig_qe68_minus_qe65": float(orig68["roll_arcsec"] - orig65["roll_arcsec"]),
                "delta_total_common_qe68_minus_qe65": float(common_delta68["total_arcsec"] - common_delta65["total_arcsec"]),
                "delta_nonroll_common_qe68_minus_qe65": float(common_delta68["non_roll_arcsec"] - common_delta65["non_roll_arcsec"]),
                "delta_roll_common_qe68_minus_qe65": float(common_delta68["roll_arcsec"] - common_delta65["roll_arcsec"]),
                "common_total_between_qe_runs_arcsec": float(between_qe_delta["total_arcsec"]),
                "common_nonroll_between_qe_runs_arcsec": float(between_qe_delta["non_roll_arcsec"]),
                "common_roll_between_qe_runs_arcsec": float(between_qe_delta["roll_arcsec"]),
                "centroid_mean_common_qe65": centroid_mean65,
                "centroid_std_common_qe65": centroid_std65,
                "centroid_rms_common_qe65": centroid_rms65,
                "centroid_mean_common_qe68": centroid_mean68,
                "centroid_std_common_qe68": centroid_std68,
                "centroid_rms_common_qe68": centroid_rms68,
            }
        )

    if not results:
        print("No valid common matched-star frames found.", file=sys.stderr)
        return 2

    output_path = Path(output_csv).expanduser().resolve()
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with open(output_path, "w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(results[0].keys()))
        writer.writeheader()
        writer.writerows(results)

    summary = summarize(results, "frames")
    print("=== Common-match attitude recompute ===")
    print(f"frames={len(results)} common_count_mean={summary['frames_common_count_mean']:.3f} output_csv={output_path}")
    print(
        "orig qe68-qe65 mean delta arcsec: "
        f"total={summary['frames_delta_total_orig_qe68_minus_qe65_mean']:.6f} "
        f"nonroll={summary['frames_delta_nonroll_orig_qe68_minus_qe65_mean']:.6f} "
        f"roll={summary['frames_delta_roll_orig_qe68_minus_qe65_mean']:.6f}"
    )
    print(
        "common qe68-qe65 mean delta arcsec: "
        f"total={summary['frames_delta_total_common_qe68_minus_qe65_mean']:.6f} "
        f"nonroll={summary['frames_delta_nonroll_common_qe68_minus_qe65_mean']:.6f} "
        f"roll={summary['frames_delta_roll_common_qe68_minus_qe65_mean']:.6f}"
    )
    print(
        "common current-solution qe68 vs qe65 mean arcsec: "
        f"total={summary['frames_common_total_between_qe_runs_arcsec_mean']:.6f} "
        f"nonroll={summary['frames_common_nonroll_between_qe_runs_arcsec_mean']:.6f} "
        f"roll={summary['frames_common_roll_between_qe_runs_arcsec_mean']:.6f}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())