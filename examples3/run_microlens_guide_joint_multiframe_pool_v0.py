#!/usr/bin/env python3
from __future__ import annotations

import argparse
import copy
import json
import sys
from datetime import datetime
from pathlib import Path

import yaml


REPO_ROOT = Path(__file__).resolve().parents[1]
SCRIPT_DIR = Path(__file__).resolve().parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from run_transit_guide_joint_multiframe_pool_et7 import (  # noqa: E402
    TransitGuideJointRunner,
    _apply_cluster_mount_fallback,
    _build_suffixes,
    _build_summary_filename,
    _deep_update,
    _json_default,
    _reference_candidate_pool_path,
    _reference_candidate_pool_projected_cache_path,
    _reference_catalog_mode,
    _render_output_filename,
    _resolve_config_path,
    _result_payload,
)


DEFAULT_BASE_CONFIG = "configs/base.yaml"
DEFAULT_GUIDE_CONFIG = "examples3/guide_microlens_v1_noise_psf_etcoord_loop.yaml"


def _parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Run ET7 microlens guide matching and attitude solve on pooled datasets"
    )
    parser.add_argument("--base_config", default=DEFAULT_BASE_CONFIG)
    parser.add_argument("--guide_config", default=DEFAULT_GUIDE_CONFIG)
    parser.add_argument("--suffixes", type=str, default=None)
    parser.add_argument("--suffix_start_end", type=str, default=None)
    parser.add_argument("--n_frames", type=int, default=None)
    parser.add_argument("--output_root", type=str, default=None)
    parser.add_argument("--dataset_parent", type=str, default=None)
    parser.add_argument("--dataset_name_template", type=str, default=None)
    parser.add_argument("--mag_lim_min", type=float, default=None)
    parser.add_argument("--saturation_value", type=float, default=None)
    parser.add_argument("--match_algorithm", type=str, default=None)
    parser.add_argument(
        "--max_observed_per_detector",
        type=int,
        default=None,
        help="<=0 disables the observed-star cap; omit to use YAML",
    )
    return parser.parse_args()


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
    if args.max_observed_per_detector is not None:
        cfg["guide_init"]["max_observed_per_detector"] = (
            None if args.max_observed_per_detector <= 0 else int(args.max_observed_per_detector)
        )

    cfg["match"].setdefault("mode", "init")
    cfg["match"].setdefault("algorithm", "predicted_position_and_local_pyramid")
    cfg["guide_init"].setdefault("attitude_exclude_bright_g_mag_min", 10.5)
    return cfg


class MicrolensGuideJointRunner(TransitGuideJointRunner):
    def _meta(self, frame_index: int) -> dict:
        payload = super()._meta(frame_index)
        payload["algorithm_script"] = str(Path(__file__).resolve())
        payload["payload"] = "microlens"
        return payload


def main() -> None:
    args = _parse_args()
    cfg = _load_config(args)
    pool_cfg = cfg["guide_pool"]
    run_timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")

    dataset_parent = Path(pool_cfg["dataset_parent"]).expanduser()
    dataset_name_template = pool_cfg.get("dataset_name_template", "micro_10min_{suffix}")
    default_suffixes = pool_cfg.get("default_suffixes", [f"{index:02d}" for index in range(1, 11)])
    suffixes, suffix_source = _build_suffixes(pool_cfg, default_suffixes=default_suffixes)
    n_frames = int(pool_cfg.get("n_frames", 2400))
    output_root = Path(pool_cfg["output_root"]).expanduser()
    output_subdir_template = pool_cfg.get("output_subdir_template", "micro_suffix_{suffix}")
    output_leaf_dir = pool_cfg.get("output_leaf_dir", "joint_multiframe")
    output_name_prefix = pool_cfg.get("output_name_prefix", "microlens_suffix")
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
    print("[PRECHECK] ET7 microlens guide pool settings")
    print(f"- dataset_parent: {dataset_parent}")
    print(f"- dataset_name_template: {dataset_name_template}")
    print(f"- suffix_source: {suffix_source}")
    print(f"- suffixes ({len(suffixes)}): {suffixes}")
    print(f"- n_frames: {n_frames}")
    print(f"- match_algorithm: {cfg['match'].get('algorithm')}")
    print(f"- detector.saturation_value: {cfg.get('detector', {}).get('saturation_value')}")
    print(f"- attitude_exclude_bright_g_mag_min: {cfg['guide_init'].get('attitude_exclude_bright_g_mag_min')}")
    print(f"- reference_catalog_mode: {_reference_catalog_mode(cfg)}")
    print(
        "- reference_candidate_pool_csv: "
        f"{None if _reference_candidate_pool_path(cfg) is None else _reference_candidate_pool_path(cfg)}"
    )
    print(
        "- reference_candidate_pool_projected_cache_csv: "
        f"{None if _reference_candidate_pool_projected_cache_path(cfg) is None else _reference_candidate_pool_projected_cache_path(cfg)}"
    )
    print(
        "- reference_candidate_pool_detector_map: "
        f"{cfg['guide_init'].get('reference_candidate_pool_detector_map')}"
    )
    print(
        "- output_result_example: "
        f"{(first_output_dir / _render_output_filename(result_filename_template, output_name_prefix=output_name_prefix, suffix=first_suffix, frame_index=0, dataset_name=first_dataset_name)).resolve()}"
    )
    print(f"- output_summary: {(output_root / summary_filename).resolve()}")
    print("=" * 80)

    run_summary: list[dict] = []
    for suffix in suffixes:
        dataset_name = dataset_name_template.format(suffix=suffix)
        dataset_root = dataset_parent / dataset_name
        output_dir = output_root / output_subdir_template.format(
            suffix=suffix,
            dataset=dataset_name,
        ) / output_leaf_dir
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
            runner = MicrolensGuideJointRunner(dataset_cfg)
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

        for frame_index in range(n_frames):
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
        message = f"- {item['dataset']}: {item['status']}"
        if item.get("reason"):
            message += f" ({item['reason']})"
        print(message)


if __name__ == "__main__":
    main()
