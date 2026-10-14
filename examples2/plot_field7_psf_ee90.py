#!/usr/bin/env python3
from __future__ import annotations

import argparse
import pickle
from dataclasses import dataclass
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import PowerNorm
from matplotlib.patches import Circle


DEFAULT_DATASETS = {
    "Focus": Path("/home/liyang/Photosim6/data/psf/et/241006/D280mm-focus-guide6p5um/sim_psf_images.pkl"),
    "Defocus -0.03 mm": Path(
        "/home/liyang/Photosim6/data/psf/et/241006/D280mm-defocus(-0.03mm)-guide6p5um/sim_psf_images.pkl"
    ),
    "Defocus +0.03 mm": Path(
        "/home/liyang/Photosim6/data/psf/et/241006/D280mm-defocus(+0.03mm)-guide6p5um/sim_psf_images.pkl"
    ),
}
MICROLENS_DATASETS = {
    "Microlens Focus": Path(
        "/home/liyang/Photosim6/data/psf/et/microlens/RebinnedPSF_LE_BEST_GD1_Field1_multiband_Defocus0/sim_psf_images.pkl"
    )
}
DEFAULT_OUTPUT = Path("/home/liyang/Photosim6/data/psf/et/241006/field7_fov14deg_psf_ee90.png")
MICROLENS_OUTPUT = Path(
    "/home/liyang/Photosim6/data/psf/et/microlens/RebinnedPSF_LE_BEST_GD1_Field1_multiband_Defocus0/field0_psf_ee90.png"
)


@dataclass
class PsfSummary:
    label: str
    x_grid: np.ndarray
    y_grid: np.ndarray
    intensity: np.ndarray
    ee_radius_pix: float
    radius_samples_pix: np.ndarray
    encircled_energy: np.ndarray
    pixel_size_um: float
    field_angle_deg: float


def _parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Plot PSF image and EE90 comparison")
    parser.add_argument(
        "--dataset-family",
        choices=("transit", "microlens"),
        default="transit",
        help="Choose the built-in PSF dataset family.",
    )
    parser.add_argument("--field-id", type=int, default=7)
    parser.add_argument(
        "--subpixel-grid",
        type=int,
        default=1,
        help="Subpixel grid level to load from the PSF bundle, e.g. 1 for 1x1.",
    )
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    return parser.parse_args()


def _pixel_size_um(pixel_diameter: str | float | int) -> float:
    text = str(pixel_diameter).strip().lower().replace("μ", "u")
    if text.endswith("um"):
        text = text[:-2].strip()
    return float(text)


def _load_field_psf(path: Path, field_id: int, subpixel_grid: int, label: str) -> PsfSummary:
    with path.open("rb") as handle:
        data = pickle.load(handle)

    angles = data["angles"]
    if int(field_id) >= len(angles):
        raise KeyError(f"field_id={field_id} exceeds angle list length {len(angles)}")
    field_angle_deg = float(angles[int(field_id)])

    field_entries = data["images"][int(field_id)]
    if int(subpixel_grid) not in field_entries:
        raise KeyError(
            f"subpixel_grid={subpixel_grid} not available for {path}. "
            f"Choices: {sorted(field_entries)}"
        )
    planes = np.asarray(field_entries[int(subpixel_grid)], dtype=np.float64)
    if planes.shape[0] != 3:
        raise ValueError(f"Unexpected PSF planes shape for {path}: {planes.shape}")

    x_grid, y_grid, intensity = planes
    total_flux = float(np.sum(intensity))
    if total_flux <= 0.0:
        raise ValueError(f"Non-positive PSF flux for {path}")
    intensity = intensity / total_flux

    radius_pix = np.sqrt(x_grid * x_grid + y_grid * y_grid)
    order = np.argsort(radius_pix, axis=None)
    sorted_radius = radius_pix.ravel()[order]
    sorted_flux = intensity.ravel()[order]
    encircled = np.cumsum(sorted_flux)
    ee_radius_pix = float(np.interp(0.9, encircled, sorted_radius))

    return PsfSummary(
        label=(
            f"{label} | Field ID {field_id} | FoV {field_angle_deg:g} deg | "
            f"Subpixel {subpixel_grid}x{subpixel_grid}"
        ),
        x_grid=x_grid,
        y_grid=y_grid,
        intensity=intensity,
        ee_radius_pix=ee_radius_pix,
        radius_samples_pix=sorted_radius,
        encircled_energy=encircled,
        pixel_size_um=_pixel_size_um(data["pixel_diameter"]),
        field_angle_deg=field_angle_deg,
    )


def _image_half_width(summary: PsfSummary) -> float:
    full_half_width = float(max(abs(summary.x_grid).max(), abs(summary.y_grid).max()))
    zoom_half_width = max(12.0, 4.0 * summary.ee_radius_pix)
    return min(full_half_width, zoom_half_width)


def _plot_image(ax: plt.Axes, summary: PsfSummary) -> None:
    extent = [summary.x_grid.min(), summary.x_grid.max(), summary.y_grid.min(), summary.y_grid.max()]
    image = ax.imshow(
        summary.intensity,
        origin="lower",
        extent=extent,
        cmap="magma",
        norm=PowerNorm(gamma=0.35, vmin=0.0, vmax=float(summary.intensity.max())),
    )
    ee_circle = Circle((0.0, 0.0), summary.ee_radius_pix, fill=False, color="cyan", linewidth=1.8)
    ax.add_patch(ee_circle)
    half_width = _image_half_width(summary)
    ax.set_xlim(-half_width, half_width)
    ax.set_ylim(-half_width, half_width)
    ax.set_aspect("equal")
    ax.text(
        0.03,
        0.97,
        (
            f"{summary.field_angle_deg:g} deg FoV\n"
            f"Pixel size = {summary.pixel_size_um:.1f} um\n"
            f"EE90 = {summary.ee_radius_pix:.3f} pix\n"
            f"View = +/-{half_width:.1f} pix"
        ),
        transform=ax.transAxes,
        va="top",
        ha="left",
        color="white",
        fontsize=9,
        bbox={"facecolor": "black", "alpha": 0.45, "edgecolor": "none", "pad": 4},
    )
    ax.set_title(summary.label, fontsize=11)
    ax.set_xlabel("x [pixel]")
    ax.set_ylabel("y [pixel]")
    plt.colorbar(image, ax=ax, fraction=0.046, pad=0.04, label="Normalized intensity")


def _plot_ee_curve(ax: plt.Axes, summary: PsfSummary) -> None:
    ax.plot(summary.radius_samples_pix, summary.encircled_energy, color="tab:blue", linewidth=1.8)
    ax.axhline(0.9, color="tab:red", linestyle="--", linewidth=1.2)
    ax.axvline(summary.ee_radius_pix, color="tab:red", linestyle="--", linewidth=1.2)
    ax.scatter([summary.ee_radius_pix], [0.9], color="tab:red", zorder=3)
    ax.annotate(
        f"EE90 = {summary.ee_radius_pix:.3f} pix\n= {summary.ee_radius_pix * summary.pixel_size_um:.2f} um",
        xy=(summary.ee_radius_pix, 0.9),
        xytext=(0.62, 0.18),
        textcoords="axes fraction",
        arrowprops={"arrowstyle": "->", "color": "tab:red", "lw": 1.0},
        fontsize=9,
        color="tab:red",
    )
    ax.set_title(f"Encircled energy | {summary.label}", fontsize=11)
    ax.set_xlabel("Radius [pixel]")
    ax.set_ylabel("Cumulative flux")
    ax.set_xlim(left=0.0)
    ax.set_ylim(0.0, 1.01)
    ax.grid(True, alpha=0.25)

    top_axis = ax.secondary_xaxis(
        "top",
        functions=(
            lambda radius_pix: radius_pix * summary.pixel_size_um,
            lambda radius_um: radius_um / summary.pixel_size_um,
        ),
    )
    top_axis.set_xlabel("Radius [um]")


def main() -> None:
    args = _parse_args()
    datasets = DEFAULT_DATASETS if args.dataset_family == "transit" else MICROLENS_DATASETS
    if args.output == DEFAULT_OUTPUT and args.dataset_family == "microlens":
        args.output = MICROLENS_OUTPUT
    summaries = [
        _load_field_psf(path, args.field_id, args.subpixel_grid, label) for label, path in datasets.items()
    ]

    if len(summaries) == 1:
        figsize = (11.5, 5.2)
    else:
        figsize = (13.0, 4.8 * len(summaries))
    fig, axes = plt.subplots(nrows=len(summaries), ncols=2, figsize=figsize, constrained_layout=True)
    for row_axes, summary in zip(np.atleast_2d(axes), summaries):
        _plot_image(row_axes[0], summary)
        _plot_ee_curve(row_axes[1], summary)

    first_summary = summaries[0]
    fig.suptitle(
        (
            f"{args.dataset_family.capitalize()} PSF comparison at {first_summary.field_angle_deg:g} deg FoV "
            f"(Field ID {args.field_id}, Subpixel {args.subpixel_grid}x{args.subpixel_grid})"
        ),
        fontsize=15,
    )
    args.output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.output, dpi=220)
    print(f"Saved figure to: {args.output}")
    for summary in summaries:
        print(
            f"{summary.label}: EE90={summary.ee_radius_pix:.6f} pix "
            f"({summary.ee_radius_pix * summary.pixel_size_um:.6f} um)"
        )


if __name__ == "__main__":
    main()