from functools import lru_cache
from typing import Any
import warnings

import numpy as np

from fsglib.common.coords import radec_to_unit_vector, unit_vector_to_radec
from fsglib.ephemeris.observer_astrometry import (
    apply_observer_astrometry,
    observer_state_from_config,
)
from fsglib.ephemeris.types import CatalogStar, ReferenceStar

_REGION_QUERY_MODES = {"init", "init_known_field", "local_reacquire"}
_OBSERVER_STATE_UNSET = object()


@lru_cache(maxsize=4)
def _load_gaia_to_kp_coefficients(poly_path: str) -> np.ndarray:
    return np.load(poly_path)


def _gaia_to_kepler_mag(mag_g: float | None, cfg: dict) -> float | None:
    if mag_g is None:
        return None
    poly_path = cfg.get("ephemeris", {}).get("gaia_to_kp_poly_path")
    if not poly_path:
        return None
    try:
        coeffs = _load_gaia_to_kp_coefficients(str(poly_path))
    except OSError:
        return None
    return float(np.polyval(coeffs, float(mag_g)))


def _finite_float(value) -> float | None:
    if value is None:
        return None
    try:
        value = float(value)
    except (TypeError, ValueError):
        return None
    if not np.isfinite(value):
        return None
    return value


def magnitude_to_flux_weight(magnitude: float | None) -> float:
    magnitude = _finite_float(magnitude)
    if magnitude is None:
        return 1.0
    return float(10.0 ** (-0.4 * magnitude))


def reference_weight_from_magnitudes(
    *,
    mag_g: float | None,
    mag_kp: float | None,
) -> tuple[float, dict]:
    mag_kp = _finite_float(mag_kp)
    if mag_kp is not None:
        weight = magnitude_to_flux_weight(mag_kp)
        return weight, {
            "weight_source": "kepler",
            "weight_magnitude": mag_kp,
            "flux_weight": weight,
        }

    mag_g = _finite_float(mag_g)
    if mag_g is not None:
        weight = magnitude_to_flux_weight(mag_g)
        return weight, {
            "weight_source": "gaia_g",
            "weight_magnitude": mag_g,
            "flux_weight": weight,
        }

    return 1.0, {
        "weight_source": "default",
        "weight_magnitude": None,
        "flux_weight": 1.0,
    }


def _target_epoch_from_cfg(cfg: dict, target_epoch: float | None = None) -> float:
    if target_epoch is not None:
        return float(target_epoch)
    return float(cfg.get("ephemeris", {}).get("target_epoch", 2000.0))


def _reference_epoch_for_star(star: CatalogStar, cfg: dict) -> float:
    ref_epoch = _finite_float(getattr(star, "ref_epoch", None))
    if ref_epoch is not None:
        return ref_epoch
    return float(cfg.get("ephemeris", {}).get("reference_epoch_default", 2016.0))


def _has_motion_terms(star: CatalogStar) -> bool:
    values = (
        _finite_float(star.pm_ra_mas_per_yr),
        _finite_float(star.pm_dec_mas_per_yr),
        _finite_float(star.rv_km_s),
    )
    return any(value is not None and abs(value) > 0.0 for value in values)


def _try_linear_proper_motion(
    *,
    ra_deg: float,
    dec_deg: float,
    pm_ra_mas_per_yr: float | None,
    pm_dec_mas_per_yr: float | None,
    rv_km_s: float | None,
    epoch_delta_yr: float,
) -> tuple[float, float] | None:
    if rv_km_s is not None:
        return None
    cos_dec = float(np.cos(np.deg2rad(dec_deg)))
    if abs(cos_dec) < 1.0e-8:
        return None
    # 新增：Gaia pmra为pm_ra_cosdec；无径向速度时用小角度线性传播，避免批量候选池逐星调用Astropy。
    pm_ra = float(pm_ra_mas_per_yr or 0.0)
    pm_dec = float(pm_dec_mas_per_yr or 0.0)
    delta_dec_deg = pm_dec * epoch_delta_yr / 3_600_000.0
    delta_ra_deg = pm_ra * epoch_delta_yr / (3_600_000.0 * cos_dec)
    return (ra_deg + delta_ra_deg) % 360.0, float(np.clip(dec_deg + delta_dec_deg, -90.0, 90.0))


def _catalog_star_astrometry(
    star: CatalogStar,
    cfg: dict,
    target_epoch: float | None = None,
    *,
    observer_state=_OBSERVER_STATE_UNSET,
) -> tuple[np.ndarray, dict]:
    eph_cfg = cfg.get("ephemeris", {})
    target_epoch_value = _target_epoch_from_cfg(cfg, target_epoch)
    ref_epoch = _reference_epoch_for_star(star, cfg)
    original_ra = float(star.ra_deg)
    original_dec = float(star.dec_deg)
    propagated_ra = original_ra
    propagated_dec = original_dec
    astrometry_applied = False

    enable_proper_motion = bool(eph_cfg.get("enable_proper_motion", False))
    epoch_delta_yr = target_epoch_value - ref_epoch
    # 新增：目标历元等于参考历元时，自行传播为恒等变换，跳过昂贵的Astropy调用。
    if enable_proper_motion and abs(epoch_delta_yr) > 1.0e-12 and _has_motion_terms(star):
        parallax = _finite_float(star.parallax_mas)
        rv_km_s = _finite_float(star.rv_km_s)
        linear_motion = _try_linear_proper_motion(
            ra_deg=original_ra,
            dec_deg=original_dec,
            pm_ra_mas_per_yr=_finite_float(star.pm_ra_mas_per_yr),
            pm_dec_mas_per_yr=_finite_float(star.pm_dec_mas_per_yr),
            rv_km_s=rv_km_s,
            epoch_delta_yr=epoch_delta_yr,
        )
        if linear_motion is not None:
            propagated_ra, propagated_dec = linear_motion
        else:
            try:
                from astropy import units as astropy_units
                from astropy.coordinates import Distance, SkyCoord
                from astropy.time import Time
            except ImportError as exc:
                raise ImportError(
                    "Astropy is required for ephemeris.enable_proper_motion but is not "
                    "installed. Install it with: pip install astropy"
                ) from exc
            kwargs = {
                "ra": original_ra * astropy_units.deg,
                "dec": original_dec * astropy_units.deg,
                "pm_ra_cosdec": (
                    float(_finite_float(star.pm_ra_mas_per_yr) or 0.0)
                    * astropy_units.mas
                    / astropy_units.yr
                ),
                "pm_dec": (
                    float(_finite_float(star.pm_dec_mas_per_yr) or 0.0)
                    * astropy_units.mas
                    / astropy_units.yr
                ),
                "obstime": Time(ref_epoch, format="jyear"),
            }
            if parallax is not None and parallax > 0.0:
                kwargs["distance"] = Distance(parallax=parallax * astropy_units.mas)
            if rv_km_s is not None:
                kwargs["radial_velocity"] = rv_km_s * astropy_units.km / astropy_units.s

            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                moved = SkyCoord(**kwargs).apply_space_motion(
                    Time(target_epoch_value, format="jyear")
                )
            propagated_ra = float(moved.ra.deg)
            propagated_dec = float(moved.dec.deg)
        astrometry_applied = True

    geometric_los = radec_to_unit_vector(propagated_ra, propagated_dec)
    # 新增：观测者天体测量校正。默认关闭；打开后返回近似L2观测者看到的 apparent LOS。
    if observer_state is _OBSERVER_STATE_UNSET:
        observer_state = observer_state_from_config(eph_cfg, target_epoch_value)
    apparent_los, observer_meta = apply_observer_astrometry(
        geometric_los,
        parallax_mas=_finite_float(star.parallax_mas),
        observer_state=observer_state,
        enable_annual_parallax=bool(eph_cfg.get("enable_annual_parallax", False)),
        enable_dva=bool(eph_cfg.get("enable_dva", False)),
    )
    if observer_meta["observer_astrometry_applied"]:
        apparent_ra, apparent_dec = unit_vector_to_radec(apparent_los)
    else:
        apparent_ra = propagated_ra
        apparent_dec = propagated_dec

    meta = {
        "ra_deg": apparent_ra,
        "dec_deg": apparent_dec,
        "original_ra_deg": original_ra,
        "original_dec_deg": original_dec,
        "propagated_ra_deg": propagated_ra,
        "propagated_dec_deg": propagated_dec,
        "apparent_ra_deg": apparent_ra,
        "apparent_dec_deg": apparent_dec,
        "ref_epoch": ref_epoch,
        "target_epoch": target_epoch_value,
        "astrometry_applied": astrometry_applied,
        "proper_motion_enabled": enable_proper_motion,
        "pm_ra_mas_per_yr": _finite_float(star.pm_ra_mas_per_yr),
        "pm_dec_mas_per_yr": _finite_float(star.pm_dec_mas_per_yr),
        "parallax_mas": _finite_float(star.parallax_mas),
        "rv_km_s": _finite_float(star.rv_km_s),
        **observer_meta,
    }
    return apparent_los, meta


def catalog_star_astrometry(
    star: CatalogStar,
    cfg: dict,
    target_epoch: float | None = None,
) -> tuple[np.ndarray, dict]:
    return _catalog_star_astrometry(star, cfg, target_epoch)


def _row_value(row: Any, key: str, default=None):
    if isinstance(row, dict):
        return row.get(key, default)
    getter = getattr(row, "get", None)
    if callable(getter):
        return getter(key, default)
    try:
        return row[key]
    except (KeyError, IndexError, TypeError):
        return default


def tabular_catalog_row_to_star(
    row: Any,
    *,
    source_id_key: str = "source_id",
    ra_key: str = "ra",
    dec_key: str = "dec",
    pmra_key: str = "pmra",
    pmdec_key: str = "pmdec",
    parallax_key: str = "parallax",
    rv_key: str = "radial_velocity",
    g_mag_key: str = "phot_g_mean_mag",
    bp_mag_key: str = "phot_bp_mean_mag",
    rp_mag_key: str = "phot_rp_mean_mag",
    ref_epoch_key: str = "ref_epoch",
) -> CatalogStar:
    bp_mag = _finite_float(_row_value(row, bp_mag_key))
    rp_mag = _finite_float(_row_value(row, rp_mag_key))
    color_bp_rp = None
    if bp_mag is not None and rp_mag is not None:
        color_bp_rp = float(bp_mag - rp_mag)

    return CatalogStar(
        catalog_id=int(_row_value(row, source_id_key)),
        ra_deg=float(_row_value(row, ra_key)),
        dec_deg=float(_row_value(row, dec_key)),
        pm_ra_mas_per_yr=_finite_float(_row_value(row, pmra_key)),
        pm_dec_mas_per_yr=_finite_float(_row_value(row, pmdec_key)),
        parallax_mas=_finite_float(_row_value(row, parallax_key)),
        rv_km_s=_finite_float(_row_value(row, rv_key)),
        mag_g=_finite_float(_row_value(row, g_mag_key)),
        color_bp_rp=color_bp_rp,
        ref_epoch=_finite_float(_row_value(row, ref_epoch_key)),
    )


def _project_radec_to_detector_fast(
    ra_values: list[float],
    dec_values: list[float],
    *,
    detector_id: str,
    transformer,
) -> tuple[np.ndarray, np.ndarray, np.ndarray] | None:
    registry = getattr(transformer, "registry", None)
    if registry is None or not ra_values:
        return None

    try:
        detector = registry.get_detector(detector_id)
        patch = detector.sky_patch
    except (AttributeError, KeyError):
        return None
    if patch is None:
        return None

    try:
        from et_coord.catalog import _detector_inverse_interpolator
        from et_coord.geometry import lonlat_to_vector, polygon_contains_points, project_vectors_to_tangent
    except ImportError:
        return None

    vectors_eq = lonlat_to_vector(
        np.asarray(ra_values, dtype=float),
        np.asarray(dec_values, dtype=float),
    )
    points_xy = project_vectors_to_tangent(
        vectors_eq,
        patch.center_vector,
        patch.tangent_basis_x,
        patch.tangent_basis_y,
    )
    inside_polygon = np.asarray(polygon_contains_points(points_xy, patch.boundary_polygon_xy), dtype=bool)
    interpolator = _detector_inverse_interpolator(detector)
    _, u_values, v_values = interpolator.invert_vectors(vectors_eq)
    u_values = np.asarray(u_values, dtype=float)
    v_values = np.asarray(v_values, dtype=float)
    finite_uv = np.isfinite(u_values) & np.isfinite(v_values)
    inside_uv = (
        finite_uv
        & (u_values >= -1.0e-8)
        & (u_values <= 1.0 + 1.0e-8)
        & (v_values >= -1.0e-8)
        & (v_values <= 1.0 + 1.0e-8)
    )
    valid = inside_uv & inside_polygon
    edge_candidates = inside_uv & ~inside_polygon
    if np.any(edge_candidates):
        approx_vectors = np.asarray(
            [
                patch.vector_at(float(u_value), float(v_value))
                for u_value, v_value in zip(u_values[edge_candidates], v_values[edge_candidates])
            ],
            dtype=float,
        )
        norms = np.linalg.norm(approx_vectors, axis=1)
        safe = np.isfinite(norms) & (norms > 0.0)
        residual_arcsec = np.full(approx_vectors.shape[0], np.inf, dtype=float)
        if np.any(safe):
            approx_unit = approx_vectors[safe] / norms[safe, None]
            cosine = np.clip(
                np.einsum("ij,ij->i", vectors_eq[edge_candidates][safe], approx_unit),
                -1.0,
                1.0,
            )
            residual_arcsec[safe] = np.degrees(np.arccos(cosine)) * 3600.0
        residual_limit = float(getattr(registry.config, "sky_inverse_max_residual_arcsec", 30.0))
        # 新增：插值网格在探测器边缘比慢速最小化更保守，允许小残差贴边点通过。
        edge_valid = residual_arcsec <= max(2.0 * residual_limit, residual_limit + 30.0)
        valid[np.where(edge_candidates)[0]] = edge_valid
    # 新增：复用et_coord候选源查询的插值反演，避免每颗候选星走慢速数值最小化sky_to_focal。
    return u_values * float(detector.pixel_width), v_values * float(detector.pixel_height), valid


def project_tabular_catalog_rows_to_detector(
    rows,
    *,
    detector_id: str,
    transformer,
    cfg: dict,
    target_epoch: float | None = None,
) -> list[dict[str, Any]]:
    projected_rows: list[dict[str, Any]] = []
    # 新增：候选池批量投影时，同一target_epoch的近似L2观测者状态只需构造一次。
    eph_cfg = cfg.get("ephemeris", {})
    observer_state = observer_state_from_config(eph_cfg, _target_epoch_from_cfg(cfg, target_epoch))
    prepared_rows: list[tuple[Any, CatalogStar, dict, float, float]] = []
    for row in rows:
        star = tabular_catalog_row_to_star(row)
        _, astrometry_meta = _catalog_star_astrometry(
            star,
            cfg,
            target_epoch,
            observer_state=observer_state,
        )
        # 新增：投影使用 apparent RA/Dec；默认关闭 observer 校正时与 propagated RA/Dec 相同。
        projection_ra = float(astrometry_meta.get("apparent_ra_deg", astrometry_meta["propagated_ra_deg"]))
        projection_dec = float(astrometry_meta.get("apparent_dec_deg", astrometry_meta["propagated_dec_deg"]))
        prepared_rows.append((row, star, astrometry_meta, projection_ra, projection_dec))

    fast_projection = _project_radec_to_detector_fast(
        [item[3] for item in prepared_rows],
        [item[4] for item in prepared_rows],
        detector_id=detector_id,
        transformer=transformer,
    )

    for index, (row, star, astrometry_meta, projection_ra, projection_dec) in enumerate(prepared_rows):
        if fast_projection is None:
            mapped = transformer.sky_to_focal(
                ra=projection_ra,
                dec=projection_dec,
            )
            if getattr(mapped, "status", None) != "ok":
                continue
            if str(getattr(mapped, "detector_id", "")) != str(detector_id):
                continue
            xpix = _finite_float(getattr(mapped, "xpix", None))
            ypix = _finite_float(getattr(mapped, "ypix", None))
        else:
            x_values, y_values, valid = fast_projection
            if not bool(valid[index]):
                continue
            xpix = _finite_float(x_values[index])
            ypix = _finite_float(y_values[index])
        if xpix is None or ypix is None:
            continue

        projected_rows.append(
            {
                "source_id": int(star.catalog_id),
                "ra_deg": projection_ra,
                "dec_deg": projection_dec,
                "propagated_ra_deg": float(astrometry_meta["propagated_ra_deg"]),
                "propagated_dec_deg": float(astrometry_meta["propagated_dec_deg"]),
                "apparent_ra_deg": projection_ra,
                "apparent_dec_deg": projection_dec,
                "g_mean_mag": star.mag_g,
                "xpix": float(xpix),
                "ypix": float(ypix),
                "catalog_detector_id": _row_value(row, "detector_id"),
                "astrometry_meta": astrometry_meta,
                "astrometry_source": (
                    "candidate_pool_csv_observer_astrometry"
                    if astrometry_meta.get("observer_astrometry_applied")
                    else "candidate_pool_csv"
                ),
            }
        )
    return projected_rows


def catalog_star_to_unit_vector(
    star: CatalogStar,
    cfg: dict,
    target_epoch: float | None = None,
) -> np.ndarray:
    los_inertial, _ = _catalog_star_astrometry(star, cfg, target_epoch)
    return los_inertial


def _apply_reference_selection(
    ref_stars: list[ReferenceStar],
    cfg: dict,
    mode: str,
) -> list[ReferenceStar]:
    eph_cfg = cfg.get("ephemeris", {})
    selection_mode = eph_cfg.get("reference_selection_mode", "visible_only")
    if mode not in _REGION_QUERY_MODES:
        return ref_stars
    if selection_mode != "sim_rect_topk":
        return ref_stars

    reference_topk = int(eph_cfg.get("reference_topk", 0) or 0)
    if reference_topk <= 0 or len(ref_stars) <= reference_topk:
        return ref_stars

    def _sort_key(star: ReferenceStar) -> tuple[float, float, int]:
        mag_kp = star.meta.get("mag_kp")
        mag_g = star.mag_g
        kp_key = float(mag_kp) if mag_kp is not None else np.inf
        g_key = float(mag_g) if mag_g is not None else np.inf
        return kp_key, g_key, int(star.catalog_id)

    return sorted(ref_stars, key=_sort_key)[:reference_topk]

def build_reference_stars(ctx, catalog_provider, projector, cfg):
    if ctx.mode in _REGION_QUERY_MODES:
        catalog_stars = catalog_provider.query_region(
            boresight_vec=ctx.boresight_inertial,
            radius_deg=cfg["match"]["init_max_catalog_radius_deg"],
            mag_limit=cfg["ephemeris"]["mag_limit"],
        )
    else:
        catalog_stars = catalog_provider.query_tracking_targets(ctx)

    attitude_q = ctx.prior_attitude_q
    if attitude_q is None:
        attitude_q = np.array([1.0, 0.0, 0.0, 0.0], dtype=np.float64)

    ref_stars = []
    for star in catalog_stars:
        los_inertial, astrometry_meta = _catalog_star_astrometry(star, cfg)
        predicted_xy, predicted_valid, visible_det_ids = projector.project_to_detectors(
            los_inertial=los_inertial,
            attitude_q=attitude_q,
        )
        mag_kp = _gaia_to_kepler_mag(star.mag_g, cfg)
        weight_hint, weight_meta = reference_weight_from_magnitudes(
            mag_g=star.mag_g,
            mag_kp=mag_kp,
        )

        # Only add to reference list if it's visible on at least one detector,
        # or if we are skipping projection checks for now.
        if visible_det_ids:
            ref_stars.append(
                ReferenceStar(
                    catalog_id=star.catalog_id,
                    time_s=ctx.time_s,
                    los_inertial=los_inertial,
                    mag_g=star.mag_g,
                    detector_ids_visible=visible_det_ids,
                    predicted_xy=predicted_xy,
                    predicted_valid=predicted_valid,
                    weight_hint=weight_hint,
                    meta={
                        **astrometry_meta,
                        "mag_kp": mag_kp,
                        **weight_meta,
                    },
                )
            )
    return _apply_reference_selection(ref_stars, cfg, ctx.mode)
