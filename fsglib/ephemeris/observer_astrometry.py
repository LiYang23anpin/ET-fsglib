from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np


C_KM_S = 299792.458
EARTH_ORBIT_SPEED_KM_S = 29.784691831
PARSEC_AU = 206264.80624709636
JULIAN_YEAR_DAY = 365.25
SUPPORTED_OBSERVER_STATE_MODELS = {"none", "simple_l2_circular"}


@dataclass(frozen=True)
class ObserverState:
    # 新增：观测者状态统一用位置(AU)和速度(km/s)表达，后续可替换为真实L2轨道表。
    position_au: np.ndarray
    velocity_km_s: np.ndarray
    epoch_jyear: float
    model_name: str
    meta: dict = field(default_factory=dict)


def _unit_vector(vector: np.ndarray) -> np.ndarray:
    array = np.asarray(vector, dtype=np.float64)
    norm = float(np.linalg.norm(array))
    if norm <= 0.0 or not np.isfinite(norm):
        raise ValueError("Cannot normalize a zero or non-finite vector")
    return array / norm


def _rotate_ecliptic_to_equatorial(vector: np.ndarray, obliquity_deg: float) -> np.ndarray:
    eps = np.deg2rad(float(obliquity_deg))
    x, y, z = np.asarray(vector, dtype=np.float64)
    return np.array(
        [
            x,
            y * np.cos(eps) - z * np.sin(eps),
            y * np.sin(eps) + z * np.cos(eps),
        ],
        dtype=np.float64,
    )


def simple_l2_circular_observer_state(
    epoch_jyear: float,
    *,
    reference_epoch_jyear: float = 2000.0,
    phase_deg: float = 0.0,
    heliocentric_radius_au: float = 1.01,
    speed_km_s: float | None = None,
    obliquity_deg: float = 23.4392911,
) -> ObserverState:
    # 新增：定性近似L2观测者。当前位置按近1 AU圆轨道，速度按圆轨道切向速度给出。
    radius = float(heliocentric_radius_au)
    if radius <= 0.0:
        raise ValueError("heliocentric_radius_au must be positive")
    speed = float(speed_km_s) if speed_km_s is not None else EARTH_ORBIT_SPEED_KM_S / np.sqrt(radius)
    phase = np.deg2rad(float(phase_deg)) + 2.0 * np.pi * (
        float(epoch_jyear) - float(reference_epoch_jyear)
    )

    position_ecliptic = radius * np.array(
        [np.cos(phase), np.sin(phase), 0.0],
        dtype=np.float64,
    )
    velocity_ecliptic = speed * np.array(
        [-np.sin(phase), np.cos(phase), 0.0],
        dtype=np.float64,
    )
    return ObserverState(
        position_au=_rotate_ecliptic_to_equatorial(position_ecliptic, obliquity_deg),
        velocity_km_s=_rotate_ecliptic_to_equatorial(velocity_ecliptic, obliquity_deg),
        epoch_jyear=float(epoch_jyear),
        model_name="simple_l2_circular",
        meta={
            "reference_epoch_jyear": float(reference_epoch_jyear),
            "phase_deg": float(phase_deg),
            "heliocentric_radius_au": radius,
            "speed_km_s": speed,
            "obliquity_deg": float(obliquity_deg),
        },
    )


def apply_annual_parallax(
    los_barycentric: np.ndarray,
    *,
    parallax_mas: float | None,
    observer_position_au: np.ndarray,
) -> np.ndarray:
    # 新增：把星表的质心几何方向转换为观测者所在位置看到的几何方向。
    los = _unit_vector(los_barycentric)
    if parallax_mas is None or float(parallax_mas) <= 0.0:
        return los

    distance_au = PARSEC_AU * 1000.0 / float(parallax_mas)
    star_position_au = los * distance_au
    return _unit_vector(star_position_au - np.asarray(observer_position_au, dtype=np.float64))


def apply_velocity_aberration(
    los_geometric: np.ndarray,
    *,
    observer_velocity_km_s: np.ndarray,
) -> np.ndarray:
    # 新增：一阶速度光行差近似；用于定性DVA测试，真实轨道接入后替换速度输入即可。
    los = _unit_vector(los_geometric)
    beta = np.asarray(observer_velocity_km_s, dtype=np.float64) / C_KM_S
    beta_perp = beta - los * float(np.dot(los, beta))
    return _unit_vector(los + beta_perp)


def observer_state_from_config(eph_cfg: dict, target_epoch: float) -> ObserverState | None:
    # 新增：默认只有在显式打开年周视差或DVA时才构造观测者状态，避免影响旧流程。
    enable_annual_parallax = bool(eph_cfg.get("enable_annual_parallax", False))
    enable_dva = bool(eph_cfg.get("enable_dva", False))
    if not enable_annual_parallax and not enable_dva:
        return None

    model_name = str(eph_cfg.get("observer_state_model", "simple_l2_circular")).lower()
    if model_name not in SUPPORTED_OBSERVER_STATE_MODELS:
        valid = ", ".join(sorted(SUPPORTED_OBSERVER_STATE_MODELS))
        raise ValueError(f"Unsupported ephemeris.observer_state_model {model_name!r}; valid values: {valid}")
    if model_name == "none":
        return None

    epoch_value = eph_cfg.get("observer_epoch_jyear", target_epoch)
    epoch = float(target_epoch if epoch_value is None else epoch_value)
    simple_cfg = eph_cfg.get("simple_l2_orbit", {}) or {}
    return simple_l2_circular_observer_state(
        epoch,
        reference_epoch_jyear=float(simple_cfg.get("reference_epoch_jyear", 2000.0)),
        phase_deg=float(simple_cfg.get("phase_deg", 0.0)),
        heliocentric_radius_au=float(simple_cfg.get("heliocentric_radius_au", 1.01)),
        speed_km_s=simple_cfg.get("speed_km_s"),
        obliquity_deg=float(simple_cfg.get("obliquity_deg", 23.4392911)),
    )


def apply_observer_astrometry(
    los_barycentric: np.ndarray,
    *,
    parallax_mas: float | None,
    observer_state: ObserverState | None,
    enable_annual_parallax: bool,
    enable_dva: bool,
) -> tuple[np.ndarray, dict]:
    # 新增：统一封装“年周视差 + 速度光行差”，pipeline只需要调用这一层。
    los = _unit_vector(los_barycentric)
    meta = {
        "observer_astrometry_applied": False,
        "annual_parallax_applied": False,
        "velocity_aberration_applied": False,
        "observer_state_model": None,
        "observer_epoch_jyear": None,
        "observer_position_au": None,
        "observer_velocity_km_s": None,
    }
    if observer_state is None:
        return los, meta

    meta.update(
        {
            "observer_state_model": observer_state.model_name,
            "observer_epoch_jyear": float(observer_state.epoch_jyear),
            "observer_position_au": [float(value) for value in observer_state.position_au],
            "observer_velocity_km_s": [float(value) for value in observer_state.velocity_km_s],
            "observer_state_meta": dict(observer_state.meta),
        }
    )
    if enable_annual_parallax:
        los = apply_annual_parallax(
            los,
            parallax_mas=parallax_mas,
            observer_position_au=observer_state.position_au,
        )
        meta["annual_parallax_applied"] = bool(parallax_mas is not None and float(parallax_mas) > 0.0)
    if enable_dva:
        los = apply_velocity_aberration(
            los,
            observer_velocity_km_s=observer_state.velocity_km_s,
        )
        meta["velocity_aberration_applied"] = True

    meta["observer_astrometry_applied"] = bool(
        meta["annual_parallax_applied"] or meta["velocity_aberration_applied"]
    )
    return los, meta