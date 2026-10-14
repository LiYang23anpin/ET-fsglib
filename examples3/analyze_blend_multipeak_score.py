#!/usr/bin/env python3
"""Analyze blend/multipeak likelihood fields in guide error-audit JSON files."""

from __future__ import annotations

import argparse
import csv
import json
import math
import re
from pathlib import Path
from typing import Any


REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in __import__("sys").path:
    __import__("sys").path.insert(0, str(REPO_ROOT))

from fsglib.extract.quality import compute_blend_multipeak_likelihood


DEFAULT_SCORE_CUTS = (0.6, 0.7, 0.8)


def _safe_float(value: Any) -> float | None:
    if value is None:
        return None
    try:
        result = float(value)
    except (TypeError, ValueError):
        return None
    if not math.isfinite(result):
        return None
    return result


def _safe_int(value: Any) -> int | None:
    if value is None:
        return None
    try:
        return int(value)
    except (TypeError, ValueError):
        return None


def _frame_index_from_path(path: Path) -> int | None:
    match = re.search(r"_f(\d{4,})", path.name)
    if match is None:
        return None
    return int(match.group(1))


def _audit_payload(data: dict[str, Any]) -> dict[str, Any] | None:
    if isinstance(data.get("per_star"), list):
        return data
    error_audit = data.get("error_audit")
    if isinstance(error_audit, dict) and isinstance(error_audit.get("per_star"), list):
        return error_audit
    return None


def _iter_audit_files(input_dir: Path, pattern: str, recursive: bool) -> list[Path]:
    iterator = input_dir.rglob(pattern) if recursive else input_dir.glob(pattern)
    return sorted(path for path in iterator if path.is_file())


def _extract_rows(path: Path) -> list[dict[str, Any]]:
    with path.open("r", encoding="utf-8") as handle:
        data = json.load(handle)
    payload = _audit_payload(data)
    if payload is None:
        return []

    frame_index = _frame_index_from_path(path)
    rows: list[dict[str, Any]] = []
    for entry in payload.get("per_star", []) or []:
        if not isinstance(entry, dict):
            continue
        candidate_flags = entry.get("candidate_flags") if isinstance(entry.get("candidate_flags"), dict) else {}
        components = entry.get("blend_multipeak_components")
        if not isinstance(components, dict):
            components = candidate_flags.get("blend_multipeak_components")
        if not isinstance(components, dict):
            components = {}
        score = _safe_float(entry.get("blend_multipeak_likelihood"))
        score_source = "entry"
        if score is None:
            score = _safe_float(candidate_flags.get("blend_multipeak_likelihood"))
            score_source = "candidate_flags"
        if score is None and candidate_flags:
            score, components = compute_blend_multipeak_likelihood(
                candidate_flags,
                snr=_safe_float(entry.get("snr")),
                flux=_safe_float(entry.get("flux")),
                peak=_safe_float(entry.get("peak")),
                area=_safe_float(entry.get("area_pix")),
            )
            score_source = "computed_from_candidate_flags"

        rows.append(
            {
                "audit_file": str(path),
                "frame_index": frame_index,
                "detector_id": entry.get("detector_id"),
                "observed_source_id": entry.get("observed_source_id"),
                "candidate_source_id": entry.get("candidate_source_id"),
                "matched": bool(entry.get("matched")),
                "match_is_correct": entry.get("match_is_correct"),
                "blend_multipeak_likelihood": score,
                "blend_multipeak_score_source": score_source,
                "blend_flag": components.get("blend_flag", candidate_flags.get("blend_flag")),
                "num_local_peaks": _safe_int(components.get("num_local_peaks", candidate_flags.get("num_local_peaks"))),
                "secondary_peak_ratio_score": _safe_float(components.get("secondary_peak_ratio_score")),
                "centroid_sigma_radial_pix": _safe_float(
                    components.get("centroid_sigma_radial_pix", candidate_flags.get("centroid_sigma_radial_pix"))
                ),
                "shape_score": _safe_float(components.get("shape_score")),
                "area_score": _safe_float(components.get("area_score")),
                "snr": _safe_float(entry.get("snr")),
                "flux": _safe_float(entry.get("flux")),
                "peak": _safe_float(entry.get("peak")),
                "area_pix": _safe_int(entry.get("area_pix", candidate_flags.get("area_pix"))),
                "match_residual_pix": _safe_float(entry.get("match_residual_pix")),
                "centroid_error_detector_radial_pix": _safe_float(entry.get("centroid_error_detector_radial_pix")),
                "centroid_error_sim_radial_pix": _safe_float(entry.get("centroid_error_sim_radial_pix")),
                "solution_residual_model_arcsec": _safe_float(entry.get("solution_residual_model_arcsec")),
                "solution_residual_exact_body_arcsec": _safe_float(entry.get("solution_residual_exact_body_arcsec")),
                "truth_catalog_sep_arcsec": _safe_float(entry.get("truth_catalog_sep_arcsec")),
            }
        )
    return rows


def _stats(values: list[float]) -> dict[str, float | int | None]:
    finite = sorted(value for value in values if value is not None and math.isfinite(value))
    if not finite:
        return {"count": 0, "mean": None, "median": None, "p90": None, "p95": None, "max": None}

    def percentile(q: float) -> float:
        if len(finite) == 1:
            return finite[0]
        rank = q * (len(finite) - 1)
        lo = int(math.floor(rank))
        hi = int(math.ceil(rank))
        if lo == hi:
            return finite[lo]
        return finite[lo] * (hi - rank) + finite[hi] * (rank - lo)

    return {
        "count": len(finite),
        "mean": sum(finite) / len(finite),
        "median": percentile(0.5),
        "p90": percentile(0.9),
        "p95": percentile(0.95),
        "max": finite[-1],
    }


def _threshold_summary(
    rows: list[dict[str, Any]],
    score_cuts: list[float],
    solution_residual_arcsec: float,
    centroid_radial_pix: float,
    match_residual_pix: float,
) -> list[dict[str, Any]]:
    scored = [row for row in rows if row["blend_multipeak_likelihood"] is not None]
    matched = [row for row in scored if row["matched"]]
    high_solution = [
        row
        for row in matched
        if row["solution_residual_model_arcsec"] is not None
        and row["solution_residual_model_arcsec"] >= solution_residual_arcsec
    ]
    high_centroid = [
        row
        for row in matched
        if row["centroid_error_detector_radial_pix"] is not None
        and row["centroid_error_detector_radial_pix"] >= centroid_radial_pix
    ]
    high_match = [
        row
        for row in matched
        if row["match_residual_pix"] is not None and row["match_residual_pix"] >= match_residual_pix
    ]

    summaries: list[dict[str, Any]] = []
    for cut in score_cuts:
        excluded = [row for row in matched if row["blend_multipeak_likelihood"] > cut]
        excluded_ids = {id(row) for row in excluded}
        summaries.append(
            {
                "score_cut": cut,
                "matched_scored_count": len(matched),
                "excluded_count": len(excluded),
                "excluded_fraction": None if not matched else len(excluded) / len(matched),
                "high_solution_residual_threshold_arcsec": solution_residual_arcsec,
                "high_solution_residual_count": len(high_solution),
                "high_solution_residual_excluded": sum(id(row) in excluded_ids for row in high_solution),
                "high_solution_residual_capture_fraction": None
                if not high_solution
                else sum(id(row) in excluded_ids for row in high_solution) / len(high_solution),
                "high_centroid_radial_threshold_pix": centroid_radial_pix,
                "high_centroid_radial_count": len(high_centroid),
                "high_centroid_radial_excluded": sum(id(row) in excluded_ids for row in high_centroid),
                "high_centroid_radial_capture_fraction": None
                if not high_centroid
                else sum(id(row) in excluded_ids for row in high_centroid) / len(high_centroid),
                "high_match_residual_threshold_pix": match_residual_pix,
                "high_match_residual_count": len(high_match),
                "high_match_residual_excluded": sum(id(row) in excluded_ids for row in high_match),
                "high_match_residual_capture_fraction": None
                if not high_match
                else sum(id(row) in excluded_ids for row in high_match) / len(high_match),
            }
        )
    return summaries


def _write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        path.write_text("", encoding="utf-8")
        return
    fieldnames = list(rows[0].keys())
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def _parse_score_cuts(value: str) -> list[float]:
    cuts = []
    for item in value.split(","):
        item = item.strip()
        if not item:
            continue
        cuts.append(float(item))
    if not cuts:
        raise argparse.ArgumentTypeError("at least one score cutoff is required")
    return cuts


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", required=True, type=Path, help="Directory containing audit or result JSON files.")
    parser.add_argument("--pattern", default="*error_audit*.json", help="JSON filename glob. Use '*result*.json' for result JSONs.")
    parser.add_argument("--recursive", action="store_true", help="Search input directory recursively.")
    parser.add_argument("--output-prefix", type=Path, help="Output prefix without extension.")
    parser.add_argument("--score-cuts", type=_parse_score_cuts, default=list(DEFAULT_SCORE_CUTS), help="Comma-separated score cutoffs.")
    parser.add_argument("--solution-residual-arcsec", type=float, default=2.0)
    parser.add_argument("--centroid-radial-pix", type=float, default=0.7)
    parser.add_argument("--match-residual-pix", type=float, default=1.0)
    args = parser.parse_args()

    input_dir = args.input_dir.expanduser().resolve()
    if not input_dir.exists():
        raise FileNotFoundError(input_dir)
    output_prefix = args.output_prefix or (input_dir / "blend_multipeak_score")

    rows: list[dict[str, Any]] = []
    files = _iter_audit_files(input_dir, args.pattern, args.recursive)
    for path in files:
        rows.extend(_extract_rows(path))
    if not rows:
        print(f"No per-star audit rows found under {input_dir} with pattern {args.pattern!r}")
        return 1

    score_values = [row["blend_multipeak_likelihood"] for row in rows if row["blend_multipeak_likelihood"] is not None]
    threshold_rows = _threshold_summary(
        rows,
        list(args.score_cuts),
        args.solution_residual_arcsec,
        args.centroid_radial_pix,
        args.match_residual_pix,
    )

    per_star_csv = output_prefix.with_name(output_prefix.name + "_per_star.csv")
    threshold_csv = output_prefix.with_name(output_prefix.name + "_thresholds.csv")
    _write_csv(per_star_csv, rows)
    _write_csv(threshold_csv, threshold_rows)

    stats = _stats(score_values)
    print("=== blend/multipeak likelihood audit ===")
    print(f"input_dir: {input_dir}")
    print(f"json_files: {len(files)}")
    print(f"per_star_rows: {len(rows)}")
    print(f"scored_rows: {stats['count']}")
    print(
        "score mean/median/p90/p95/max: "
        f"{stats['mean']}, {stats['median']}, {stats['p90']}, {stats['p95']}, {stats['max']}"
    )
    for row in threshold_rows:
        print(
            f"cut>{row['score_cut']}: exclude {row['excluded_count']}/{row['matched_scored_count']} "
            f"({row['excluded_fraction']}); capture high-solution "
            f"{row['high_solution_residual_excluded']}/{row['high_solution_residual_count']} "
            f"({row['high_solution_residual_capture_fraction']})"
        )
    print(f"per_star_csv: {per_star_csv}")
    print(f"threshold_csv: {threshold_csv}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())