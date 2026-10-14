#!/usr/bin/env python3
"""Compute centroid RMS for consistently matched stars across frames.

Workflow:
1. Read all files matching *error_audit_joint* in input directory.
2. From each file's per_star list, keep rows with matched == True.
3. Build intersection keys across all frames using (detector_id, truth_star_id).
4. For each intersection key, compute:
   x_bar = mean(observed_detector_x_pix)
   y_bar = mean(observed_detector_y_pix)
   rms = sqrt(mean((x - x_bar)^2 + (y - y_bar)^2))
5. Write CSV with detector_id, truth_star_id, x_bar, y_bar, rms.


How to run:
python calc_joint_match_rms.py --index 05
"""



from __future__ import annotations

import argparse
import csv
import glob
import json
import math
import os
import sys
from typing import Dict, List, Set, Tuple

StarKey = Tuple[str, int]
Obs = Tuple[float, float]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Compute per-star centroid RMS across joint multiframe error_audit files."
    )
    parser.add_argument(
        "--index",
        default="01",
        help="Dataset index used in full_1min_{index} (default: 01).",
    )
    parser.add_argument(
        "--base-root",
        default='/home/liyang/ET7/Results/Microlens/Attitude_jit0p12/Defocus0_jit0p12_phot',  # IGNORE --- default="/home/liyang/cluster_mount/Transit/AttitudeAlgorithm/guide_full_1min_100times_11p5m",
        #default="/home/liyang/cluster_mount/Transit/AttitudeAlgorithm/guide_full_1min_100times_11p5m",
        help="Base root that contains full_1min_{index} folders.",
    )
    parser.add_argument(
        "--input-dir",
        default=None,
        help="Directory containing *error_audit_joint* files. If omitted, auto-uses base-root/transit_att_{index}/joint_multiframe.",
    )
    parser.add_argument(
        "--pattern",
        default="*error_audit_joint*",
        help="Glob pattern inside input-dir (default: *error_audit_joint*).",
    )
    parser.add_argument(
        "--expected-files",
        type=int,
        default=50,
        help="Expected number of input files; script exits if mismatch unless set <= 0.",
    )
    parser.add_argument(
        "--output-csv",
        default=None,
        help="Output CSV path. If omitted, auto-uses base-root/transit_att_{index}/common_star_rms.csv (outside joint_multiframe).",
    )
    return parser.parse_args()


def resolve_paths(args: argparse.Namespace) -> Tuple[str, str]:
    full_dir = os.path.join(args.base_root, f"microlens_att_{args.index}")
    input_dir = args.input_dir or os.path.join(full_dir, "joint_multiframe")
    output_csv = args.output_csv or os.path.join(full_dir, "common_star_rms.csv")
    print(f"Input dir: {input_dir}")
    print(f"Output CSV: {output_csv}")
    return input_dir, output_csv


def list_input_files(input_dir: str, pattern: str) -> List[str]:
    files = sorted(glob.glob(os.path.join(input_dir, pattern)))
    files = [f for f in files if os.path.isfile(f)]
    return files


def load_matches(file_path: str) -> Dict[StarKey, Obs]:
    with open(file_path, "r", encoding="utf-8") as f:
        data = json.load(f)

    per_star = data.get("per_star")
    if not isinstance(per_star, list):
        raise ValueError(f"Missing or invalid per_star in file: {file_path}")

    result: Dict[StarKey, Obs] = {}
    for row in per_star:
        if not isinstance(row, dict):
            continue
        if row.get("matched") is not True:
            continue

        detector_id = row.get("detector_id")
        truth_star_id = row.get("truth_star_id")
        x = row.get("observed_detector_x_pix")
        y = row.get("observed_detector_y_pix")

        if detector_id is None or truth_star_id is None or x is None or y is None:
            continue

        try:
            key: StarKey = (str(detector_id), int(truth_star_id))
            obs: Obs = (float(x), float(y))
        except (TypeError, ValueError):
            continue

        result[key] = obs

    return result


def compute_stats(obs_list: List[Obs]) -> Tuple[float, float, float]:
    n = len(obs_list)
    if n == 0:
        raise ValueError("Empty observation list.")

    x_bar = sum(x for x, _ in obs_list) / n
    y_bar = sum(y for _, y in obs_list) / n
    rms = math.sqrt(sum((x - x_bar) ** 2 + (y - y_bar) ** 2 for x, y in obs_list) / n)
    return x_bar, y_bar, rms


def main() -> int:
    args = parse_args()
    input_dir, output_csv = resolve_paths(args)

    files = list_input_files(input_dir, args.pattern)
    if not files:
        print("No input files found.", file=sys.stderr)
        return 2

    if args.expected_files > 0 and len(files) != args.expected_files:
        print(
            f"File count mismatch: expected {args.expected_files}, found {len(files)}",
            file=sys.stderr,
        )
        return 2

    frame_maps: List[Dict[StarKey, Obs]] = []
    key_intersection: Set[StarKey] | None = None

    for file_path in files:
        star_map = load_matches(file_path)
        frame_maps.append(star_map)
        keys = set(star_map.keys())
        if key_intersection is None:
            key_intersection = keys
        else:
            key_intersection &= keys

    if key_intersection is None:
        print("No valid frames parsed.", file=sys.stderr)
        return 2

    common_keys = sorted(key_intersection, key=lambda k: (k[0], k[1]))
    if not common_keys:
        print("No common matched stars across all frames.", file=sys.stderr)
        return 3

    os.makedirs(os.path.dirname(os.path.abspath(output_csv)), exist_ok=True)
    with open(output_csv, "w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(["star_index", "detector_id", "truth_star_id", "x_bar", "y_bar", "rms"])
        for idx, key in enumerate(common_keys, start=1):
            obs_list = [frame_map[key] for frame_map in frame_maps]
            x_bar, y_bar, rms = compute_stats(obs_list)
            writer.writerow([idx, key[0], key[1], f"{x_bar:.10f}", f"{y_bar:.10f}", f"{rms:.10f}"])

    print(f"Input files: {len(files)}")
    print(f"Common stars across all frames: {len(common_keys)}")
    print(f"Input dir: {input_dir}")
    print(f"Output CSV: {output_csv}")
    
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
