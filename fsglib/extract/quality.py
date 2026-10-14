"""Image-quality scores for extracted guide-star candidates."""

from __future__ import annotations

import math
from typing import Any


BLEND_MULTIPEAK_LIKELIHOOD_KEY = "blend_multipeak_likelihood"
BLEND_MULTIPEAK_COMPONENTS_KEY = "blend_multipeak_components"


def _finite_float(value: Any, default: float | None = None) -> float | None:
    try:
        result = float(value)
    except (TypeError, ValueError):
        return default
    if not math.isfinite(result):
        return default
    return result


def _clip01(value: Any) -> float:
    result = _finite_float(value, 0.0)
    if result is None:
        return 0.0
    return max(0.0, min(1.0, result))


def _positive_ratio(numerator: Any, denominator: Any) -> float:
    num = _finite_float(numerator, 0.0)
    den = _finite_float(denominator, None)
    if num is None or den is None or den <= 0.0:
        return 0.0
    return _clip01(num / den)


def _peak_value(peak: dict, key: str) -> float | None:
    if not isinstance(peak, dict):
        return None
    return _finite_float(peak.get(key), None)


def _secondary_peak_ratio(local_peaks: Any) -> float:
    if not isinstance(local_peaks, list) or len(local_peaks) < 2:
        return 0.0
    primary = local_peaks[0]
    secondary = local_peaks[1]
    primary_snr = _peak_value(primary, "snr")
    secondary_snr = _peak_value(secondary, "snr")
    if primary_snr is not None and secondary_snr is not None:
        return _positive_ratio(secondary_snr, primary_snr)
    return _positive_ratio(_peak_value(secondary, "peak"), _peak_value(primary, "peak"))


def _shape_score(flags: dict[str, Any]) -> tuple[float, dict[str, float]]:
    ellipticity = _finite_float(flags.get("shape_ellipticity"), 0.0) or 0.0
    fwhm_pix = _finite_float(flags.get("shape_fwhm_pix"), 0.0) or 0.0
    sharpness = _finite_float(flags.get("shape_sharpness"), 0.0) or 0.0
    roundness = abs(_finite_float(flags.get("shape_roundness"), 0.0) or 0.0)

    components = {
        "ellipticity_score": _clip01((ellipticity - 0.25) / 0.50),
        "fwhm_score": _clip01((fwhm_pix - 3.0) / 4.0),
        "sharpness_score": _clip01((sharpness - 2.0) / 6.0),
        "roundness_score": _clip01((roundness - 0.25) / 0.75),
    }
    return max(components.values()), components


def compute_blend_multipeak_likelihood(
    flags: dict[str, Any] | None,
    *,
    snr: float | None = None,
    flux: float | None = None,
    peak: float | None = None,
    area: int | float | None = None,
) -> tuple[float, dict[str, Any]]:
    """Estimate how likely an extracted source is a multi-peak blend.

    The score is intentionally heuristic and truth-independent. It only uses
    image-derived measurements available before matching and attitude solving.
    A score near 0 means the source looks single and compact; a score near 1
    means the source has strong multi-peak or unstable-centroid evidence.
    """

    flags = {} if flags is None else dict(flags)
    local_peaks = flags.get("local_peaks")
    num_local_peaks = int(max(_finite_float(flags.get("num_local_peaks"), 0.0) or 0.0, 0.0))
    if isinstance(local_peaks, list):
        num_local_peaks = max(num_local_peaks, len(local_peaks))

    blend_flag_score = 1.0 if bool(flags.get("blend_flag", False)) else 0.0
    num_peaks_score = _clip01((num_local_peaks - 1.0) / 4.0)
    secondary_peak_ratio_score = _secondary_peak_ratio(local_peaks)
    centroid_sigma = _finite_float(flags.get("centroid_sigma_radial_pix"), 0.0) or 0.0
    centroid_sigma_score = _clip01((centroid_sigma - 0.08) / 0.25)
    shape_score, shape_components = _shape_score(flags)
    area_value = _finite_float(area, _finite_float(flags.get("area_pix"), 0.0)) or 0.0
    area_score = _clip01((area_value - 80.0) / 160.0)

    score = _clip01(
        0.30 * blend_flag_score
        + 0.25 * num_peaks_score
        + 0.20 * secondary_peak_ratio_score
        + 0.10 * centroid_sigma_score
        + 0.10 * shape_score
        + 0.05 * area_score
    )
    components: dict[str, Any] = {
        "blend_flag": bool(flags.get("blend_flag", False)),
        "blend_flag_score": blend_flag_score,
        "num_local_peaks": num_local_peaks,
        "num_peaks_score": num_peaks_score,
        "secondary_peak_ratio_score": secondary_peak_ratio_score,
        "centroid_sigma_radial_pix": centroid_sigma,
        "centroid_sigma_score": centroid_sigma_score,
        "shape_score": shape_score,
        "area_pix": area_value,
        "area_score": area_score,
        "snr": _finite_float(snr, None),
        "flux": _finite_float(flux, None),
        "peak": _finite_float(peak, None),
    }
    components.update(shape_components)
    return score, components


def blend_multipeak_fields_from_flags(
    flags: dict[str, Any] | None,
    *,
    snr: float | None = None,
    flux: float | None = None,
    peak: float | None = None,
    area: int | float | None = None,
) -> dict[str, Any]:
    """Return score fields suitable for embedding in another flags dict."""

    flags = {} if flags is None else dict(flags)
    score = _finite_float(flags.get(BLEND_MULTIPEAK_LIKELIHOOD_KEY), None)
    components = flags.get(BLEND_MULTIPEAK_COMPONENTS_KEY)
    if score is None or not isinstance(components, dict):
        score, components = compute_blend_multipeak_likelihood(
            flags,
            snr=snr,
            flux=flux,
            peak=peak,
            area=area,
        )
    return {
        BLEND_MULTIPEAK_LIKELIHOOD_KEY: float(score),
        BLEND_MULTIPEAK_COMPONENTS_KEY: components,
    }