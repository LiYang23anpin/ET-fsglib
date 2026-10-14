#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import glob
import json
import math
from pathlib import Path
from typing import Any


StarKey = tuple[str, int]
Obs = tuple[float, float]


# result_dir = Path("/cluster/home/liyang/Transit/AttitudeAlgorithm/ph7_transit_10p5m_dark7_att/transit_att_03")
result_dir = Path("/home/liyang/cluster_mount/Transit/AttitudeAlgorithm/ph7_trans_100f_20260523_045407_et7/transit_att_01")
max_frames = 100


def _parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Export stars used by attitude solving across transit joint result JSON files in one folder. "
            "The script joins per-star records from error_audit and error_budget and writes one CSV."
        )
    )
    parser.add_argument(
        "--result-dir",
        default=str(result_dir)+'/joint_multiframe',
        help="Directory containing suffix_*_result_joint_fXXXX.json files.",
    )
    parser.add_argument(
        "--output-csv",
        default=str(result_dir),
        help="Optional output CSV path. Defaults inside result-dir.",
    )
    parser.add_argument(
        "--result-pattern",
        default="*_result_joint_f*.json",
        help="Glob pattern for result files inside result-dir.",
    )
    parser.add_argument(
        "--max-frames",
        type=int,
        default=int(max_frames),
        help="Only process the first N frames after sorting by filename. Use 0 to process all.",
    )
    return parser.parse_args()


def _load_json(path: Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"))


def _compute_stats(obs_list: list[Obs]) -> tuple[float, float, float]:
    count = len(obs_list)
    if count == 0:
        raise ValueError("Empty observation list")
    x_bar = sum(x for x, _ in obs_list) / count
    y_bar = sum(y for _, y in obs_list) / count
    rms = math.sqrt(sum((x - x_bar) ** 2 + (y - y_bar) ** 2 for x, y in obs_list) / count)
    return x_bar, y_bar, rms


def _star_summary_row(
    *,
    star_index: int,
    detector_id: str,
    truth_star_id: int,
    mag_g: float | None,
    x_bar: float,
    y_bar: float,
    rms: float,
    is_common_all_frames: int,
) -> dict[str, Any]:
    return {
        "star_index": star_index,
        "detector_id": detector_id,
        "truth_star_id": truth_star_id,
        "is_common_all_frames": is_common_all_frames,
        "mag_g": mag_g,
        "x_bar": x_bar,
        "y_bar": y_bar,
        "rms": rms,
    }


def _list_result_files(result_dir: Path, pattern: str, max_frames: int) -> list[Path]:
    files = sorted(Path(path) for path in glob.glob(str(result_dir / pattern)) if Path(path).is_file())
    if max_frames > 0:
        files = files[:max_frames]
    return files


def _candidate_local_path(path: Path) -> Path:
    path_str = str(path)
    if path_str.startswith("/cluster/home/liyang/"):
        return Path(path_str.replace("/cluster/home/liyang/", "/home/liyang/cluster_mount/", 1))
    return path


def _resolve_detail_path(result_path: Path, result_payload: dict[str, Any], detail_key: str, fallback_tag: str) -> Path:
    detail_path = result_payload.get(detail_key)
    fallback_path = result_path.with_name(result_path.name.replace("_result_joint_", fallback_tag))
    candidates: list[Path] = [fallback_path]
    if detail_path:
        raw_path = Path(detail_path)
        candidates.extend(
            [
                raw_path,
                result_path.parent / raw_path.name,
                _candidate_local_path(raw_path),
                _candidate_local_path(result_path.parent / raw_path.name),
            ]
        )
    for candidate in candidates:
        if candidate.exists():
            return candidate
    return candidates[0]


def _magnitude_value(audit_entry: dict[str, Any]) -> tuple[float | None, str]:
    truth_mag = audit_entry.get("truth_mag")
    matched_catalog_id = audit_entry.get("matched_catalog_id")
    truth_catalog_id = audit_entry.get("truth_catalog_source_id")
    if truth_mag is None:
        return None, "missing"
    if matched_catalog_id is not None and truth_catalog_id is not None and int(matched_catalog_id) == int(truth_catalog_id):
        return float(truth_mag), "truth_mag_for_correct_match"
    return None, "unavailable_for_incorrect_match"


def _resolve_output_path(output_csv: str | None, result_dir: Path, max_frames: int) -> Path:
    default_name = f"attitude_used_stars_{max_frames}_frames.csv"
    if output_csv is None:
        return result_dir / default_name

    output_path = Path(output_csv).expanduser().resolve()
    if output_path.exists() and output_path.is_dir():
        return output_path / default_name
    return output_path


def main() -> None:
    args = _parse_args()
    result_dir = Path(args.result_dir).expanduser().resolve()
    result_paths = _list_result_files(result_dir, args.result_pattern, args.max_frames)
    if not result_paths:
        raise SystemExit(f"No result files found under {result_dir} with pattern {args.result_pattern}")

    selected_results: list[tuple[Path, dict[str, Any], Path, Path]] = []
    for result_path in result_paths:
        result_payload = _load_json(result_path)
        audit_path = _resolve_detail_path(
            result_path,
            result_payload,
            "error_audit_detail_path",
            "_error_audit_joint_",
        )
        budget_path = _resolve_detail_path(
            result_path,
            result_payload,
            "error_budget_detail_path",
            "_error_budget_joint_",
        )
        selected_results.append((result_path, result_payload, audit_path, budget_path))

    observations_by_key: dict[StarKey, list[Obs]] = {}
    magnitude_by_key: dict[StarKey, float | None] = {}
    frame_key_union: set[StarKey] = set()
    frame_key_intersection: set[StarKey] | None = None
    matched_count = 0
    final_used_count = 0
    reported_matched_total = 0

    for _, result_payload, audit_path, budget_path in selected_results:
        audit_payload = _load_json(audit_path)
        budget_payload = _load_json(budget_path)
        budget_by_source = {
            str(entry.get("source_id")): entry
            for entry in (budget_payload.get("per_star") or [])
            if entry.get("source_id") is not None
        }

        frame_keys: set[StarKey] = set()
        reported_matched_total += int(result_payload.get("matching_for_attitude", {}).get("num_matched", 0))
        for audit_entry in (audit_payload.get("per_star") or []):
            if not bool(audit_entry.get("matched", False)):
                continue
            source_id = str(audit_entry.get("observed_source_id"))
            budget_entry = budget_by_source.get(source_id)
            if budget_entry is None:
                continue
            matched_count += 1
            if bool(budget_entry.get("rejected", False)):
                continue
            final_used_count += 1
            truth_star_id = audit_entry.get("truth_star_id")
            detector_id = audit_entry.get("detector_id")
            x = audit_entry.get("observed_detector_x_pix")
            y = audit_entry.get("observed_detector_y_pix")
            if truth_star_id is None or detector_id is None or x is None or y is None:
                continue
            key = (str(detector_id), int(truth_star_id))
            frame_keys.add(key)
            observations_by_key.setdefault(key, []).append((float(x), float(y)))
            if key not in magnitude_by_key:
                magnitude_g, _ = _magnitude_value(audit_entry)
                magnitude_by_key[key] = magnitude_g

        frame_key_union |= frame_keys
        if frame_key_intersection is None:
            frame_key_intersection = set(frame_keys)
        else:
            frame_key_intersection &= frame_keys

    if not observations_by_key:
        raise SystemExit("No attitude-used stars found in the provided files.")

    common_keys = frame_key_intersection or set()
    ordered_keys = sorted(frame_key_union, key=lambda item: (item[0], item[1]))
    rows: list[dict[str, Any]] = []
    for star_index, key in enumerate(ordered_keys, start=1):
        obs_list = observations_by_key[key]
        x_bar, y_bar, rms = _compute_stats(obs_list)
        rows.append(
            _star_summary_row(
                star_index=star_index,
                detector_id=key[0],
                truth_star_id=key[1],
                mag_g=magnitude_by_key.get(key),
                x_bar=x_bar,
                y_bar=y_bar,
                rms=rms,
                is_common_all_frames=1 if key in common_keys else 0,
            )
        )
    exported_count = len(rows)

    output_path = _resolve_output_path(args.output_csv, result_dir, args.max_frames)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    with output_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)

    print(f"result_dir={result_dir}")
    print(f"result_pattern={args.result_pattern}")
    print(f"selected_result_files={len(selected_results)}")
    print(f"num_audit_files={len(selected_results)}")
    print(f"reported_matching_for_attitude_num_matched_total={reported_matched_total}")
    print(f"exported_matched_rows={matched_count}")
    print(f"matched_not_rejected_rows={final_used_count}")
    print(f"unique_attitude_used_stars={exported_count}")
    print(f"common_all_frames_stars={len(common_keys)}")
    print(f"output_csv={output_path}")


if __name__ == "__main__":
    main()