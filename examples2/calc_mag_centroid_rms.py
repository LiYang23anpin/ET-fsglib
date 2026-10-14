#!/usr/bin/env python3
"""Export per-star magnitudes and centroid RMS from joint multiframe error_audit files.

This script keeps every observed star row from each input file and writes a CSV
with one output row per input per_star entry.

For rows with matched == True and a valid truth_star_id, the script also computes
the centroid RMS across all frames for the same (detector_id, truth_star_id)
pair using the original RMS definition:

    x_bar = mean(observed_detector_x_pix)
    y_bar = mean(observed_detector_y_pix)
    rms = sqrt(mean((x - x_bar)^2 + (y - y_bar)^2))

Rows without a truth_star_id get truth_star_id = "none" in the output.
Unmatched rows keep matched = False and centroid_rms = "none".

How to run:
    python calc_mag_centroid_rms.py --index 01
"""

from __future__ import annotations

import argparse
import csv
import glob
import json
import math
import os
import re
import sys
from collections import defaultdict
from typing import DefaultDict, Dict, List, Optional, Tuple

StarKey = Tuple[str, int]
Obs = Tuple[float, float]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Export all observed stars and matched-star centroid RMS from error_audit_joint files."
    )
    parser.add_argument(
        "--index",
        default="55",
        help="Dataset index used in suffix_full_{index} (default: 06).",
    )
    parser.add_argument(
        "--base-root",
        default="/home/liyang/cluster_mount/Transit/AttitudeAlgorithm/ph7_transit_10p5m_dark7_att",
        help="Base root that contains transit_att_{index} folders.",
    )
    parser.add_argument(
        "--input-dir",
        default=None,
        help="Directory containing *error_audit_joint* files. If omitted, auto-uses base-root/transit_att_{index}",
    )
    parser.add_argument(
        "--pattern",
        default="*error_audit_joint*.json",
        help="Glob pattern inside input-dir (default: *error_audit_joint*.json).",
    )
    parser.add_argument(
        "--expected-files",
        type=int,
        default=100,
        help="Expected number of input files; script exits if mismatch unless set <= 0.",
    )
    #python examples/calc_mag_centroid_rms.py --index 00 --expected-files 0
    
    parser.add_argument(
        "--output-csv",
        default=None,
        help="Output CSV path. If omitted, auto-uses base-root/transit_att_{index}/all_observed_stars.csv.",
    )
    return parser.parse_args()


def resolve_paths(args: argparse.Namespace) -> Tuple[str, str]:
    full_dir = os.path.join(args.base_root, f"transit_att_{args.index}")
    input_dir = args.input_dir or os.path.join(full_dir, "joint_multiframe")
    output_csv = args.output_csv or os.path.join(full_dir, "all_observed_stars.csv")
    return input_dir, output_csv


def list_input_files(input_dir: str, pattern: str) -> List[str]:
    files = sorted(glob.glob(os.path.join(input_dir, pattern)))
    # print(files[0])
    return [path for path in files if os.path.isfile(path)]


def parse_frame_index(file_path: str) -> str:
    match = re.search(r"f(\d{4})", os.path.basename(file_path))
    return match.group(1) if match else "none"


def format_optional_int(value: object) -> str:
    if value is None:
        return "none"
    try:
        return str(int(value))
    except (TypeError, ValueError):
        return "none"


def format_optional_float(value: object) -> str:
    if value is None:
        return "none"
    try:
        return f"{float(value):.10f}"
    except (TypeError, ValueError):
        return "none"


def compute_stats(obs_list: List[Obs]) -> Tuple[float, float, float]:
    n = len(obs_list)
    if n == 0:
        raise ValueError("Empty observation list.")

    x_bar = sum(x for x, _ in obs_list) / n
    y_bar = sum(y for _, y in obs_list) / n
    rms = math.sqrt(sum((x - x_bar) ** 2 + (y - y_bar) ** 2 for x, y in obs_list) / n)
    return x_bar, y_bar, rms


def load_rows(file_path: str) -> List[dict]:
    with open(file_path, "r", encoding="utf-8") as f:
        data = json.load(f)

    per_star = data.get("per_star")
    if not isinstance(per_star, list):
        raise ValueError(f"Missing or invalid per_star in file: {file_path}")

    rows: List[dict] = []
    for row in per_star:
        if isinstance(row, dict):
            rows.append(row)
    return rows


def main() -> int:
    args = parse_args()
    input_dir, output_csv = resolve_paths(args)
    print(input_dir)
    files = list_input_files(input_dir, args.pattern)
    if not files:
        print("No input files found.", file=sys.stderr)
        return 2

    if args.expected_files > 0 and len(files) != args.expected_files:
        if len(files) > args.expected_files:
            print(len(files))
            files = files[: args.expected_files-1]
        else:
            print(
                f"File count mismatch: expected {args.expected_files}, found {len(files)}",
                file=sys.stderr,
            )
        return 2

    all_rows: List[dict] = []
    matched_obs_map: DefaultDict[StarKey, List[Obs]] = defaultdict(list)

    for file_path in files:
        frame_index = parse_frame_index(file_path)
        for row_index, row in enumerate(load_rows(file_path), start=1):
            detector_id = row.get("detector_id")
            truth_star_id = row.get("truth_star_id")
            matched = row.get("matched") is True
            x = row.get("observed_detector_x_pix")
            y = row.get("observed_detector_y_pix")

            detector_id_text = "none" if detector_id is None else str(detector_id)
            truth_star_id_text = format_optional_int(truth_star_id)
            truth_mag_text = format_optional_float(row.get("truth_mag"))
            observed_x_text = format_optional_float(x)
            observed_y_text = format_optional_float(y)

            key: Optional[StarKey] = None
            if matched and detector_id is not None and truth_star_id is not None and x is not None and y is not None:
                try:
                    key = (str(detector_id), int(truth_star_id))
                    matched_obs_map[key].append((float(x), float(y)))
                except (TypeError, ValueError):
                    key = None

            all_rows.append(
                {
                    "source_file": os.path.basename(file_path),
                    "frame_index": frame_index,
                    "row_index": str(row_index),
                    "detector_id": detector_id_text,
                    "truth_star_id": truth_star_id_text,
                    "matched": "True" if matched else "False",
                    "truth_mag": truth_mag_text,
                    "observed_detector_x_pix": observed_x_text,
                    "observed_detector_y_pix": observed_y_text,
                    "star_key": key,
                }
            )

    centroid_stats: Dict[StarKey, Tuple[float, float, float]] = {}
    for key, obs_list in matched_obs_map.items():
        centroid_stats[key] = compute_stats(obs_list)

    os.makedirs(os.path.dirname(os.path.abspath(output_csv)), exist_ok=True)
    with open(output_csv, "w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(
            [
                "source_file",
                "frame_index",
                "row_index",
                "detector_id",
                "truth_star_id",
                "matched",
                "truth_mag",
                "observed_detector_x_pix",
                "observed_detector_y_pix",
                "centroid_x_bar",
                "centroid_y_bar",
                "centroid_rms",
            ]
        )

        for row in all_rows:
            key = row["star_key"]
            if key is None:
                centroid_x_bar = "none"
                centroid_y_bar = "none"
                centroid_rms = "none"
            else:
                stats = centroid_stats.get(key)
                if stats is None:
                    centroid_x_bar = "none"
                    centroid_y_bar = "none"
                    centroid_rms = "none"
                else:
                    centroid_x_bar = f"{stats[0]:.10f}"
                    centroid_y_bar = f"{stats[1]:.10f}"
                    centroid_rms = f"{stats[2]:.10f}"

            writer.writerow(
                [
                    row["source_file"],
                    row["frame_index"],
                    row["row_index"],
                    row["detector_id"],
                    row["truth_star_id"],
                    row["matched"],
                    row["truth_mag"],
                    row["observed_detector_x_pix"],
                    row["observed_detector_y_pix"],
                    centroid_x_bar,
                    centroid_y_bar,
                    centroid_rms,
                ]
            )

    total_rows = len(all_rows)
    matched_rows = sum(1 for row in all_rows if row["matched"] == "True")

    print(f"Input files: {len(files)}")
    print(f"Total rows: {total_rows}")
    print(f"Matched rows: {matched_rows}")
    print(f"Unique matched star keys: {len(centroid_stats)}")
    print(f"Input dir: {input_dir}")
    print(f"Output CSV: {output_csv}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())