"""Authoritative scientific calculation library for Global Reef Monitor (GRM).

Single source of truth for thermal stress, climatology, solar irradiance
integration, warming trends, and composite coral reef risk modeling. All
pipeline and validation scripts should import directly from this module so
definitions remain identical across grids, stations, validation, and UI outputs.

Key scientific references
-------------------------
- NOAA Coral Reef Watch (CRW) v3.1 (Dec 2023): 5-km Bleaching Alert Area
  (BAA5, Alert Levels 1–5) and 1985–1990 + 1993 MMM climatology excluding the
  1991–1992 Mt. Pinatubo volcanic cooling period (Liu et al., 2014; Skirving
  et al., 2020).
- Monthly pre-satellite Degree Heating Months (DHM) thermal stress proxy:
  Donner et al. (2005), Spillman et al. (2011), Mason et al. (2025), using
  ``HS_m = max(0, SST_m - MMM)`` (0.0 °C threshold, NOT 1.0 °C) and a
  3-month trailing accumulation window scaled to DHW-equivalent units.
"""

from __future__ import annotations

import calendar
import math
from typing import Any, Mapping, Sequence

import numpy as np
from scipy import stats

# ---------------------------------------------------------------------------
# Authoritative scientific constants
# ---------------------------------------------------------------------------

PREINDUSTRIAL_START: int = 1850
PREINDUSTRIAL_END: int = 1900
ERSST_BASE_START: int = 1854
ERSST_BASE_END: int = 1900

# Official NOAA CRW v3.1 climatology reference years (excludes Mt. Pinatubo 1991–1992)
CRW_CLIM_YEARS: tuple[int, ...] = (1985, 1986, 1987, 1988, 1989, 1990, 1993)
CRW_EXCLUDED_PINATUBO_YEARS: tuple[int, ...] = (1991, 1992)

TREND_START: int = 1981
RECENT_YEARS: int = 10
FREQ_YEARS: int = 15

# Monthly DHM proxy parameters (Donner et al., 2005)
DEFAULT_DHM_WINDOW_MONTHS: int = 3
DEFAULT_DHM_TO_DHW: float = 4.0
GREGORIAN_WEEKS_PER_MONTH: float = 365.25 / 12.0 / 7.0  # ~4.3482

# NOAA CRW v3.1 (Dec 2023) DHW thresholds (°C-weeks)
WATCH_DHW_THRESHOLD: float = 1.0
ALERT1_DHW_THRESHOLD: float = 4.0
ALERT2_DHW_THRESHOLD: float = 8.0
ALERT3_DHW_THRESHOLD: float = 12.0
ALERT4_DHW_THRESHOLD: float = 16.0
ALERT5_DHW_THRESHOLD: float = 20.0

BAA5_LABELS: dict[int, str] = {
    0: "No Stress",
    1: "Bleaching Watch",
    2: "Bleaching Warning",
    3: "Alert Level 1",
    4: "Alert Level 2",
    5: "Alert Level 3",
    6: "Alert Level 4",
    7: "Alert Level 5",
}

# Composite Thermal Risk Index defaults
RISK_COMPONENT_NAMES: tuple[str, str, str, str] = (
    "warming",
    "velocity",
    "severity",
    "frequency",
)
DEFAULT_RISK_WEIGHTS: tuple[float, float, float, float] = (0.28, 0.17, 0.30, 0.25)
DEFAULT_RISK_CAPS: tuple[float, float, float, float] = (1.35, 0.30, 12.0, 0.55)
RISK_TIER_THRESHOLDS: tuple[tuple[float, str], ...] = (
    (80.0, "Critical"),
    (65.0, "Severe"),
    (45.0, "High"),
    (25.0, "Moderate"),
    (0.0, "Low"),
)


def _is_finite_scalar(value: float | int | None) -> bool:
    """Return True iff *value* is a non-None, non-bool finite real number."""
    if value is None or isinstance(value, bool):
        return False
    try:
        return math.isfinite(float(value))
    except (TypeError, ValueError):
        return False


# ---------------------------------------------------------------------------
# 1. NOAA CRW v3.1 (Dec 2023) Bleaching Alert Area (BAA5) & Annual DHW Tiers
# ---------------------------------------------------------------------------


def classify_baa5(hs: float | None, dhw: float | None) -> int | None:
    """Classify daily coral thermal stress under official NOAA CRW v3.1 (Dec 2023) BAA5.

    Both daily HotSpot (*hs*, °C above MMM) and Degree Heating Weeks (*dhw*,
    °C-weeks) are required by the official BAA5 decision tree:

    - ``0``: No Stress (``hs <= 0``)
    - ``1``: Bleaching Watch (``0 < hs < 1``)
    - ``2``: Bleaching Warning (``hs >= 1`` and ``dhw < 4``)
    - ``3``: Alert Level 1 (``hs >= 1`` and ``4 <= dhw < 8``)
    - ``4``: Alert Level 2 (``hs >= 1`` and ``8 <= dhw < 12``)
    - ``5``: Alert Level 3 (``hs >= 1`` and ``12 <= dhw < 16``)
    - ``6``: Alert Level 4 (``hs >= 1`` and ``16 <= dhw < 20``)
    - ``7``: Alert Level 5 (``hs >= 1`` and ``dhw >= 20``)

    Returns ``None`` if *dhw* or *hs* is ``None`` or non-finite (NaN/inf) so
    missing satellite pixels are never silently coerced to ``0`` (No Stress).
    """
    if not _is_finite_scalar(dhw):
        return None
    if not _is_finite_scalar(hs):
        return None

    hs_val = float(hs)
    dhw_val = float(dhw)

    if hs_val <= 0.0:
        return 0
    if hs_val < 1.0:
        return 1
    if dhw_val < ALERT1_DHW_THRESHOLD:
        return 2
    if dhw_val < ALERT2_DHW_THRESHOLD:
        return 3
    if dhw_val < ALERT3_DHW_THRESHOLD:
        return 4
    if dhw_val < ALERT4_DHW_THRESHOLD:
        return 5
    if dhw_val < ALERT5_DHW_THRESHOLD:
        return 6
    return 7


def classify_annual_dhw_tier(peak_dhw: float | None) -> str:
    """Classify an annual peak DHW value cleanly apart from daily BAA5 codes.

    Annual summary tiers:
    - ``None`` / NaN / inf -> ``"No Data"``
    - ``< 1`` -> ``"No Stress"``
    - ``1 <= peak_dhw < 4`` -> ``"Thermal Watch (1–4)"``
    - ``4 <= peak_dhw < 8`` -> ``"Alert 1 (4–8)"``
    - ``8 <= peak_dhw < 12`` -> ``"Alert 2 (8–12)"``
    - ``>= 12`` -> ``"Alert 3+ (≥12)"``
    """
    if not _is_finite_scalar(peak_dhw):
        return "No Data"

    val = float(peak_dhw)
    if val < WATCH_DHW_THRESHOLD:
        return "No Stress"
    if val < ALERT1_DHW_THRESHOLD:
        return "Thermal Watch (1–4)"
    if val < ALERT2_DHW_THRESHOLD:
        return "Alert 1 (4–8)"
    if val < ALERT3_DHW_THRESHOLD:
        return "Alert 2 (8–12)"
    return "Alert 3+ (≥12)"


# ---------------------------------------------------------------------------
# 2. Pre-Satellite Monthly Thermal Stress Proxy (DHM) & Validation Metrics
# ---------------------------------------------------------------------------


def compute_monthly_dhm_proxy(
    monthly_sst: Sequence[float] | np.ndarray,
    years_of_months: Sequence[int] | np.ndarray,
    unique_years: Sequence[int] | np.ndarray,
    mmm: float | np.ndarray,
    window_months: int = DEFAULT_DHM_WINDOW_MONTHS,
    scale_to_dhw: float | None = DEFAULT_DHM_TO_DHW,
) -> dict[str, Any]:
    """Compute monthly Degree Heating Months (DHM) and annual peak DHW proxy.

    Follows Donner et al. (2005), Spillman et al. (2011), and Mason et al.
    (2025) for coarse monthly SST series (1-D ``(T,)`` or N-D ``(T, ...)``):
    - Monthly HotSpot uses ``hs_threshold = 0.0 °C``:
      ``HS_m = max(0.0, SST_m - MMM)`` (NOT a 1.0 °C threshold, which would
      undercount heat stress on monthly-averaged SST).
    - Rolling ``window_months``-month trailing sum yields ``DHM`` (°C-months).
    - Linearly scaled proxy ``DHW_proxy = DHM * scale_to_dhw`` (°C-weeks;
      defaults to ``4.0`` per Donner et al., 2005).
    - Missing/NaN months propagate as ``NaN``; years with no finite observations
      remain ``NaN`` and NEVER silently become ``0.0``.
    """
    if window_months < 1:
        raise ValueError(f"window_months must be >= 1, got {window_months}")

    sst_in = np.asarray(monthly_sst)
    if sst_in.ndim < 1:
        raise ValueError("monthly_sst must have at least 1 dimension (time)")
    work_dtype = np.float32 if (sst_in.ndim > 1 and sst_in.dtype == np.float32) else np.float64
    sst = sst_in.astype(work_dtype, copy=False)

    y_months = np.asarray(years_of_months, dtype=np.int64)
    u_years = np.asarray(unique_years, dtype=np.int64)

    if sst.shape[0] != len(y_months):
        raise ValueError(
            f"monthly_sst length ({sst.shape[0]}) != years_of_months length ({len(y_months)})"
        )

    scale = 1.0 if scale_to_dhw is None else float(scale_to_dhw)
    n_months = sst.shape[0]
    trailing_shape = sst.shape[1:]
    n_years = len(u_years)

    mmm_arr = np.asarray(mmm, dtype=work_dtype)
    if mmm_arr.ndim == 0:
        mmm_broadcast = mmm_arr
        mmm_out: float | np.ndarray = float(mmm_arr) if np.isfinite(mmm_arr) else float("nan")
    else:
        if mmm_arr.shape != trailing_shape:
            raise ValueError(
                f"mmm shape {mmm_arr.shape} incompatible with monthly_sst spatial shape {trailing_shape}"
            )
        mmm_broadcast = mmm_arr[None, ...]
        mmm_out = mmm_arr

    finite_mask = np.isfinite(sst) & np.isfinite(mmm_broadcast)
    diff = np.where(finite_mask, sst - mmm_broadcast, 0.0)
    hs_monthly = np.where(finite_mask, np.maximum(work_dtype(0.0), diff), np.nan).astype(work_dtype, copy=False)

    # Vectorized trailing rolling sum over window_months; NaN months remain NaN
    hs_zeroed = np.where(finite_mask, hs_monthly, work_dtype(0.0))
    csum = np.cumsum(hs_zeroed, axis=0, dtype=np.float64)
    dhm_sum = csum.copy()
    if n_months > window_months:
        dhm_sum[window_months:] = csum[window_months:] - csum[:-window_months]
    dhm_monthly = np.where(finite_mask, dhm_sum, np.nan).astype(work_dtype, copy=False)
    dhw_proxy_monthly = (dhm_monthly * work_dtype(scale)).astype(work_dtype, copy=False)

    ann_shape = (n_years,) + trailing_shape
    peak_hs = np.full(ann_shape, np.nan, dtype=work_dtype)
    peak_dhm = np.full(ann_shape, np.nan, dtype=work_dtype)
    peak_dhw_proxy = np.full(ann_shape, np.nan, dtype=work_dtype)
    valid_months_per_year = np.zeros(ann_shape, dtype=np.int64)

    for yi, yr in enumerate(u_years):
        ymask = y_months == yr
        if not np.any(ymask):
            continue
        hs_y = hs_monthly[ymask]
        dhm_y = dhm_monthly[ymask]
        valid_y = np.isfinite(hs_y)
        valid_counts = np.sum(valid_y, axis=0)
        valid_months_per_year[yi] = valid_counts
        has_any = valid_counts > 0
        if np.any(has_any):
            hs_max = np.max(np.where(valid_y, hs_y, -np.inf), axis=0)
            dhm_max = np.max(np.where(valid_y, dhm_y, -np.inf), axis=0)
            peak_hs[yi] = np.where(has_any, hs_max, np.nan)
            peak_dhm[yi] = np.where(has_any, dhm_max, np.nan)
            peak_dhw_proxy[yi] = np.where(has_any, dhm_max * scale, np.nan)

    return {
        "hs_monthly": hs_monthly,
        "dhm_monthly": dhm_monthly,
        "dhw_proxy_monthly": dhw_proxy_monthly,
        "years": u_years,
        "peak_hs": peak_hs,
        "peak_dhm": peak_dhm,
        "peak_dhw_proxy": peak_dhw_proxy,
        "valid_months_per_year": valid_months_per_year,
        "window_months": int(window_months),
        "scale_to_dhw": scale,
        "mmm": mmm_out,
    }


def evaluate_dhw_validation(
    pred: Sequence[float] | np.ndarray,
    obs: Sequence[float] | np.ndarray,
    threshold: float = ALERT1_DHW_THRESHOLD,
) -> dict[str, Any]:
    """Evaluate predicted DHW proxy against observed satellite DHW.

    Computes continuous error statistics (``mae``, ``rmse``, ``bias`` where
    ``bias = mean(pred - obs)``, ``pearson_r``) and binary alert-detection
    metrics at ``>= threshold`` (``alert_agreement_pct``, ``tp``, ``tn``,
    ``fp``, ``fn``, ``sensitivity``, ``specificity``, ``fpr``, ``fnr``).
    Non-finite pairs are excluded and counted in ``n_missing``.
    """
    p_arr = np.asarray(pred, dtype=np.float64)
    o_arr = np.asarray(obs, dtype=np.float64)
    if p_arr.shape != o_arr.shape:
        raise ValueError(f"pred shape {p_arr.shape} != obs shape {o_arr.shape}")

    p_flat = p_arr.ravel()
    o_flat = o_arr.ravel()
    valid = np.isfinite(p_flat) & np.isfinite(o_flat)
    n = int(np.sum(valid))
    n_missing = int(p_flat.size - n)

    if n == 0:
        return {
            "n": 0,
            "n_missing": n_missing,
            "threshold": float(threshold),
            "mae": None,
            "rmse": None,
            "bias": None,
            "pearson_r": None,
            "alert_agreement_pct": None,
            "tp": 0,
            "tn": 0,
            "fp": 0,
            "fn": 0,
            "sensitivity": None,
            "specificity": None,
            "fpr": None,
            "fnr": None,
        }

    p = p_flat[valid]
    o = o_flat[valid]
    err = p - o

    mae = float(np.mean(np.abs(err)))
    rmse = float(np.sqrt(np.mean(err * err)))
    bias = float(np.mean(err))

    if n >= 2 and float(np.std(p)) > 0.0 and float(np.std(o)) > 0.0:
        pearson_r: float | None = float(np.corrcoef(p, o)[0, 1])
    else:
        pearson_r = None

    thresh = float(threshold)
    p_pos = p >= thresh
    o_pos = o >= thresh

    tp = int(np.sum(p_pos & o_pos))
    tn = int(np.sum((~p_pos) & (~o_pos)))
    fp = int(np.sum(p_pos & (~o_pos)))
    fn = int(np.sum((~p_pos) & o_pos))

    alert_agreement_pct = float(100.0 * (tp + tn) / n)
    sensitivity = float(tp / (tp + fn)) if (tp + fn) > 0 else None
    specificity = float(tn / (tn + fp)) if (tn + fp) > 0 else None
    fpr = float(fp / (fp + tn)) if (fp + tn) > 0 else None
    fnr = float(fn / (fn + tp)) if (fn + tp) > 0 else None

    return {
        "n": n,
        "n_missing": n_missing,
        "threshold": thresh,
        "mae": mae,
        "rmse": rmse,
        "bias": bias,
        "pearson_r": pearson_r,
        "alert_agreement_pct": alert_agreement_pct,
        "tp": tp,
        "tn": tn,
        "fp": fp,
        "fn": fn,
        "sensitivity": sensitivity,
        "specificity": specificity,
        "fpr": fpr,
        "fnr": fnr,
    }


def _compute_r2(obs: np.ndarray, pred: np.ndarray) -> float | None:
    """Compute coefficient of determination R² on finite aligned arrays."""
    valid = np.isfinite(obs) & np.isfinite(pred)
    if int(np.sum(valid)) < 2:
        return None
    y = obs[valid]
    yhat = pred[valid]
    ss_res = float(np.sum((y - yhat) ** 2))
    ss_tot = float(np.sum((y - np.mean(y)) ** 2))
    if ss_tot == 0.0:
        return 1.0 if ss_res == 0.0 else None
    return float(1.0 - ss_res / ss_tot)


def calibrate_dhm_to_dhw(
    train_dhm: Sequence[float] | np.ndarray,
    train_dhw: Sequence[float] | np.ndarray,
    *,
    fit_intercept: bool = False,
    val_dhm: Sequence[float] | np.ndarray | None = None,
    val_dhw: Sequence[float] | np.ndarray | None = None,
    alert_threshold: float = ALERT1_DHW_THRESHOLD,
) -> dict[str, Any]:
    """Calibrate a linear DHM (°C-months) -> DHW (°C-weeks) scaling relationship.

    Supports both physically constrained zero-origin scaling (``fit_intercept=False``,
    ``DHW = slope * DHM``) and full OLS (``fit_intercept=True``,
    ``DHW = slope * DHM + intercept``). Computes training R², MAE, RMSE, bias,
    Pearson r, and binary alert metrics, plus optional out-of-sample holdout
    validation statistics when *val_dhm* and *val_dhw* are provided.
    """
    x_raw = np.asarray(train_dhm, dtype=np.float64).ravel()
    y_raw = np.asarray(train_dhw, dtype=np.float64).ravel()
    if x_raw.shape != y_raw.shape:
        raise ValueError(f"train_dhm shape {x_raw.shape} != train_dhw shape {y_raw.shape}")

    valid = np.isfinite(x_raw) & np.isfinite(y_raw)
    n_train = int(np.sum(valid))
    n_train_missing = int(x_raw.size - n_train)

    min_pts = 2 if fit_intercept else 1
    if n_train < min_pts:
        raise ValueError(
            f"Insufficient finite training pairs ({n_train}) for calibration (need >= {min_pts})"
        )

    x = x_raw[valid]
    y = y_raw[valid]

    if fit_intercept:
        x_mean = float(np.mean(x))
        y_mean = float(np.mean(y))
        sxx = float(np.sum((x - x_mean) ** 2))
        if sxx == 0.0:
            raise ValueError("Cannot fit OLS with intercept when train_dhm has zero variance")
        slope = float(np.sum((x - x_mean) * (y - y_mean)) / sxx)
        intercept = float(y_mean - slope * x_mean)
    else:
        sum_x2 = float(np.sum(x * x))
        if sum_x2 == 0.0:
            raise ValueError("Cannot fit zero-origin calibration when train_dhm is all zeros")
        slope = float(np.sum(x * y) / sum_x2)
        intercept = 0.0

    pred_train = slope * x + intercept
    r2_train = _compute_r2(y, pred_train)
    train_metrics = evaluate_dhw_validation(pred_train, y, threshold=alert_threshold)

    holdout_metrics: dict[str, Any] | None = None
    if val_dhm is not None or val_dhw is not None:
        if val_dhm is None or val_dhw is None:
            raise ValueError("Both val_dhm and val_dhw must be provided for holdout validation")
        vx_raw = np.asarray(val_dhm, dtype=np.float64).ravel()
        vy_raw = np.asarray(val_dhw, dtype=np.float64).ravel()
        if vx_raw.shape != vy_raw.shape:
            raise ValueError(f"val_dhm shape {vx_raw.shape} != val_dhw shape {vy_raw.shape}")
        pred_val = slope * vx_raw + intercept
        holdout_metrics = evaluate_dhw_validation(pred_val, vy_raw, threshold=alert_threshold)
        holdout_metrics["r2"] = _compute_r2(vy_raw, pred_val)

    return {
        "slope": slope,
        "intercept": intercept,
        "fit_intercept": bool(fit_intercept),
        "n_train": n_train,
        "n_train_missing": n_train_missing,
        "r2": r2_train,
        "mae": train_metrics["mae"],
        "rmse": train_metrics["rmse"],
        "bias": train_metrics["bias"],
        "pearson_r": train_metrics["pearson_r"],
        "train_metrics": train_metrics,
        "holdout_metrics": holdout_metrics,
    }


# ---------------------------------------------------------------------------
# 3. NOAA CRW Reference Climatology (1985–1990 + 1993) & Pre-Industrial Baseline
# ---------------------------------------------------------------------------


def _compute_monthly_climatology_from_mask(
    monthly_sst: Sequence[float] | np.ndarray,
    years_of_months: Sequence[int] | np.ndarray,
    months_of_months: Sequence[int] | np.ndarray,
    year_mask: np.ndarray,
) -> tuple[np.ndarray, float | np.ndarray, float | np.ndarray, int | None | np.ndarray]:
    """Internal helper to compute 12-month climatology, annual mean, MMM, and warmest month.

    Supports both 1-D station series ``(T,)`` and N-D gridded fields ``(T, ...)``.
    Missing/all-NaN months stay ``NaN`` without emitting runtime warnings.
    """
    sst = np.asarray(monthly_sst, dtype=np.float64)
    y_arr = np.asarray(years_of_months, dtype=np.int64)
    m_arr = np.asarray(months_of_months, dtype=np.int64)

    if sst.ndim < 1:
        raise ValueError("monthly_sst must have at least 1 dimension (time)")
    if len(y_arr) != sst.shape[0] or len(m_arr) != sst.shape[0]:
        raise ValueError(
            f"Time dimension mismatch: sst={sst.shape[0]}, years={len(y_arr)}, months={len(m_arr)}"
        )

    trailing_shape = sst.shape[1:]
    clim_monthly = np.full((12,) + trailing_shape, np.nan, dtype=np.float64)

    for m in range(1, 13):
        sel = year_mask & (m_arr == m)
        if not np.any(sel):
            continue
        sub = sst[sel]
        finite = np.isfinite(sub)
        counts = np.sum(finite, axis=0)
        sums = np.sum(np.where(finite, sub, 0.0), axis=0)
        with np.errstate(invalid="ignore", divide="ignore"):
            clim_monthly[m - 1] = np.where(counts > 0, sums / counts, np.nan)

    valid_clim = np.isfinite(clim_monthly)
    n_valid_m = np.sum(valid_clim, axis=0)
    sum_m = np.sum(np.where(valid_clim, clim_monthly, 0.0), axis=0)
    with np.errstate(invalid="ignore", divide="ignore"):
        annual_mean_arr = np.where(n_valid_m > 0, sum_m / n_valid_m, np.nan)

    neg_inf_filled = np.where(valid_clim, clim_monthly, -np.inf)
    max_vals = np.max(neg_inf_filled, axis=0)
    mmm_arr = np.where(n_valid_m > 0, max_vals, np.nan)
    warmest_idx = np.argmax(neg_inf_filled, axis=0) + 1

    if sst.ndim == 1:
        has_data = bool(n_valid_m > 0)
        return (
            clim_monthly,
            float(annual_mean_arr) if has_data else float("nan"),
            float(mmm_arr) if has_data else float("nan"),
            int(warmest_idx) if has_data else None,
        )

    warmest_arr = np.where(n_valid_m > 0, warmest_idx, 0).astype(np.int64)
    return clim_monthly, annual_mean_arr, mmm_arr, warmest_arr


def compute_crw_reference_mmm(
    monthly_sst: Sequence[float] | np.ndarray,
    years_of_months: Sequence[int] | np.ndarray,
    months_of_months: Sequence[int] | np.ndarray,
) -> dict[str, Any]:
    """Compute NOAA CRW reference monthly climatology and MMM (1985–1990 + 1993).

    Explicitly excludes 1991 and 1992 to remove volcanic aerosol cooling from
    the June 1991 Mt. Pinatubo eruption, matching NOAA CRW v3.1 methodology:
    ``((years >= 1985) & (years <= 1990)) | (years == 1993)``.

    Works on both 1-D station series ``(T,)`` and N-D grids ``(T, lat, lon)``.
    """
    y_arr = np.asarray(years_of_months, dtype=np.int64)
    crw_mask = ((y_arr >= 1985) & (y_arr <= 1990)) | (y_arr == 1993)
    clim_monthly, annual_mean, mmm, warmest_month = _compute_monthly_climatology_from_mask(
        monthly_sst, y_arr, months_of_months, crw_mask
    )
    return {
        "mmm": mmm,
        "monthly_climatology": clim_monthly,
        "annual_mean": annual_mean,
        "warmest_month": warmest_month,
        "reference_years": CRW_CLIM_YEARS,
        "excluded_years": CRW_EXCLUDED_PINATUBO_YEARS,
        "n_months_used": int(np.sum(crw_mask)),
    }


def compute_preindustrial_climatology(
    monthly_sst: Sequence[float] | np.ndarray,
    years_of_months: Sequence[int] | np.ndarray,
    months_of_months: Sequence[int] | np.ndarray,
    start_year: int = PREINDUSTRIAL_START,
    end_year: int = PREINDUSTRIAL_END,
) -> dict[str, Any]:
    """Compute pre-industrial baseline climatology (default 1850–1900).

    Kept strictly separate from the NOAA CRW 1985–1990 + 1993 coral thermal
    stress MMM so climate warming anomalies (relative to pre-industrial) and
    coral bleaching thresholds (relative to CRW MMM) are never conflated.
    """
    if start_year > end_year:
        raise ValueError(f"start_year ({start_year}) must be <= end_year ({end_year})")
    y_arr = np.asarray(years_of_months, dtype=np.int64)
    base_mask = (y_arr >= int(start_year)) & (y_arr <= int(end_year))
    clim_monthly, annual_mean, mmm, warmest_month = _compute_monthly_climatology_from_mask(
        monthly_sst, y_arr, months_of_months, base_mask
    )
    return {
        "monthly_climatology": clim_monthly,
        "annual_mean": annual_mean,
        "mmm": mmm,
        "warmest_month": warmest_month,
        "start_year": int(start_year),
        "end_year": int(end_year),
        "n_months_used": int(np.sum(base_mask)),
    }


def compute_deseasonalized_annual_anomalies(
    monthly_sst: Sequence[float] | np.ndarray,
    years_of_months: Sequence[int] | np.ndarray,
    months_of_months: Sequence[int] | np.ndarray,
    monthly_climatology: Sequence[float] | np.ndarray,
    unique_years: Sequence[int] | np.ndarray | None = None,
) -> dict[str, Any]:
    """Compute deseasonalized monthly and annual SST anomalies and absolute SST.

    Subtracting the calendar-month climatology *before* averaging each year
    eliminates seasonal sampling bias in partial years (e.g., Jan–Nov 2026).
    All-NaN or unobserved years remain ``NaN``.
    """
    sst = np.asarray(monthly_sst, dtype=np.float64)
    y_arr = np.asarray(years_of_months, dtype=np.int64)
    m_arr = np.asarray(months_of_months, dtype=np.int64)
    clim = np.asarray(monthly_climatology, dtype=np.float64)

    if clim.shape != (12,) + sst.shape[1:]:
        raise ValueError(
            f"monthly_climatology shape {clim.shape} incompatible with monthly_sst shape {sst.shape}"
        )
    if np.any((m_arr < 1) | (m_arr > 12)):
        raise ValueError("months_of_months must contain values in 1..12")

    u_years = (
        np.unique(y_arr)
        if unique_years is None
        else np.asarray(unique_years, dtype=np.int64)
    )

    monthly_anom = sst - clim[m_arr - 1]
    clim_finite = np.isfinite(clim)
    clim_counts = np.sum(clim_finite, axis=0)
    with np.errstate(invalid="ignore", divide="ignore"):
        clim_annual_mean = np.where(
            clim_counts > 0,
            np.sum(np.where(clim_finite, clim, 0.0), axis=0) / clim_counts,
            np.nan,
        )

    out_shape = (len(u_years),) + sst.shape[1:]
    ann_anom = np.full(out_shape, np.nan, dtype=np.float64)
    ann_abs = np.full(out_shape, np.nan, dtype=np.float64)
    months_per_year = np.zeros(len(u_years), dtype=np.int64)

    for yi, yr in enumerate(u_years):
        ymask = y_arr == yr
        if not np.any(ymask):
            continue
        sub = monthly_anom[ymask]
        fin = np.isfinite(sub)
        counts = np.sum(fin, axis=0)
        months_per_year[yi] = int(np.sum(ymask))
        with np.errstate(invalid="ignore", divide="ignore"):
            mean_anom = np.where(counts > 0, np.sum(np.where(fin, sub, 0.0), axis=0) / counts, np.nan)
        ann_anom[yi] = mean_anom
        ann_abs[yi] = clim_annual_mean + mean_anom

    return {
        "years": u_years,
        "monthly_anom": monthly_anom,
        "ann_anom": ann_anom,
        "ann_abs": ann_abs,
        "months_per_year": months_per_year,
    }


# ---------------------------------------------------------------------------
# 4. Exact Calendar-Day Cumulative Solar Energy
# ---------------------------------------------------------------------------


def days_in_month(year: int, month: int) -> int:
    """Return exact Gregorian calendar days in (*year*, *month*), including leap years."""
    m = int(month)
    if m < 1 or m > 12:
        raise ValueError(f"month must be in 1..12, got {month}")
    return int(calendar.monthrange(int(year), m)[1])


def compute_monthly_solar_mwh(
    monthly_wm2: np.ndarray | Sequence[float],
    years: np.ndarray | Sequence[int],
    months: np.ndarray | Sequence[int],
) -> np.ndarray:
    """Convert monthly mean irradiance (W/m²) into exact monthly energy (MWh/m²).

    Uses exact Gregorian calendar days for each ``(year, month)``:
    ``E_month = W_m2 * (days_in_month(year, month) * 24) / 1e6``.
    NaNs are preserved element-wise. Supports 1-D ``(T,)`` and N-D ``(T, ...)``.
    """
    wm2 = np.asarray(monthly_wm2, dtype=np.float64)
    y_arr = np.asarray(years, dtype=np.int64)
    m_arr = np.asarray(months, dtype=np.int64)

    if wm2.ndim < 1:
        raise ValueError("monthly_wm2 must have at least 1 dimension (time)")
    if len(y_arr) != wm2.shape[0] or len(m_arr) != wm2.shape[0]:
        raise ValueError(
            f"Time dimension mismatch: monthly_wm2={wm2.shape[0]}, years={len(y_arr)}, months={len(m_arr)}"
        )

    days = np.array(
        [days_in_month(int(y), int(m)) for y, m in zip(y_arr, m_arr)],
        dtype=np.float64,
    )
    factor = (days * 24.0) / 1e6
    if wm2.ndim > 1:
        factor = factor.reshape((len(days),) + (1,) * (wm2.ndim - 1))

    return wm2 * factor


def compute_cumulative_solar_mwh(
    monthly_wm2: np.ndarray | Sequence[float],
    years: np.ndarray | Sequence[int],
    months: np.ndarray | Sequence[int],
) -> np.ndarray:
    """Integrate monthly mean irradiance (W/m²) into exact cumulative energy (MWh/m²).

    Each month is weighted by its exact Gregorian calendar length
    (``wm2 * (days * 24) / 1e6``), so leap years (366 days) and partial years
    (e.g., 11 months of 2026 = 334 days) are integrated accurately without ever
    scaling a partial year as 365.25 days.

    NaN handling:
    - If *all* months for a series/pixel are NaN (or the input is empty), the
      output is ``NaN`` (never silently ``0.0``).
    - If a subset of months is NaN, only finite months are accumulated.
    """
    monthly_mwh = compute_monthly_solar_mwh(monthly_wm2, years, months)
    if monthly_mwh.shape[0] == 0:
        return np.full(monthly_mwh.shape[1:], np.nan, dtype=np.float64)

    finite = np.isfinite(monthly_mwh)
    has_any = np.any(finite, axis=0)
    summed = np.sum(np.where(finite, monthly_mwh, 0.0), axis=0)
    return np.asarray(np.where(has_any, summed, np.nan), dtype=np.float64)


# ---------------------------------------------------------------------------
# 5. Linear Warming Trend (°C/decade) with OLS Standard Error
# ---------------------------------------------------------------------------


def linear_slope_per_decade(
    years: Sequence[float] | np.ndarray,
    values: Sequence[float] | np.ndarray,
) -> tuple[float, float] | None:
    """Compute OLS linear warming slope and standard error in °C/decade.

    Returns ``(slope_per_dec, se_per_dec)``, or ``None`` if fewer than 5 finite
    ``(year, value)`` pairs exist or if *years* has zero variance.
    """
    x_raw = np.asarray(years, dtype=np.float64).ravel()
    y_raw = np.asarray(values, dtype=np.float64).ravel()
    if x_raw.shape != y_raw.shape:
        raise ValueError(f"years shape {x_raw.shape} != values shape {y_raw.shape}")

    mask = np.isfinite(x_raw) & np.isfinite(y_raw)
    n = int(np.sum(mask))
    if n < 5:
        return None

    x = x_raw[mask]
    y = y_raw[mask]
    dx = x - float(np.mean(x))
    dy = y - float(np.mean(y))
    sxx = float(np.sum(dx * dx))
    if sxx <= 0.0:
        return None

    slope_per_yr = float(np.sum(dx * dy) / sxx)
    intercept = float(np.mean(y) - slope_per_yr * np.mean(x))
    residuals = y - (intercept + slope_per_yr * x)
    rss = float(np.sum(residuals * residuals))
    dof = n - 2
    se_per_yr = math.sqrt(max(0.0, (rss / dof) / sxx))

    return (slope_per_yr * 10.0, se_per_yr * 10.0)


# ---------------------------------------------------------------------------
# 6. Authoritative Composite Thermal Risk Index (0–100) & Sensitivity Analysis
# ---------------------------------------------------------------------------


def classify_risk_tier(risk_score: float | None) -> str:
    """Map a 0–100 Composite Thermal Risk score to its categorical tier."""
    if not _is_finite_scalar(risk_score):
        return "No Data"
    val = float(risk_score)
    for threshold, label in RISK_TIER_THRESHOLDS:
        if val >= threshold:
            return label
    return "Low"


def compute_composite_risk(
    years: Sequence[int] | np.ndarray,
    ann_anom: Sequence[float] | np.ndarray,
    peak_dhw: Sequence[float] | np.ndarray,
    trend_start: int = TREND_START,
    recent_years: int = RECENT_YEARS,
    freq_years: int = FREQ_YEARS,
    weights: tuple[float, float, float, float] = DEFAULT_RISK_WEIGHTS,
    caps: tuple[float, float, float, float] = DEFAULT_RISK_CAPS,
) -> dict[str, Any]:
    """Compute the single authoritative 0–100 Composite Coral Thermal Risk Index.

    Combines four transparent, saturated sub-scores (each 0–100):
    1. ``sub_warming`` (default weight 0.28, cap 1.35 °C): recent *recent_years*
       mean annual SST anomaly vs pre-industrial baseline.
    2. ``sub_velocity`` (default weight 0.17, cap 0.30 °C/dec): OLS warming rate
       since *trend_start* (negative trends clip to 0.0 in sub-score while
       preserving the signed raw trend).
    3. ``sub_severity`` (default weight 0.30, cap 12.0 °C-weeks): effective DHW
       blending recent peak and mean DHW
       (``0.60 * max_dhw_recent + 0.40 * (mean_dhw_recent * 2.2)``).
    4. ``sub_frequency`` (default weight 0.25, cap 0.55): fraction of valid years
       in the recent *freq_years* window reaching Alert Level 1 (``DHW >= 4.0``).

    Missing/NaN values are excluded from denominators rather than coerced to 0.
    If any component lacks sufficient finite data, ``risk_score`` is ``None``
    and ``risk_tier`` is ``"No Data"``. When valid, rounded outputs satisfy:
    ``abs(risk_score - (w0*sub_warming + w1*sub_velocity + w2*sub_severity + w3*sub_frequency)) <= 0.15``.
    """
    if len(weights) != 4:
        raise ValueError(f"weights must have length 4, got {len(weights)}")
    if any(w < 0.0 or not math.isfinite(w) for w in weights):
        raise ValueError(f"weights must be finite and non-negative, got {weights}")
    w_sum = float(sum(weights))
    if w_sum <= 0.0:
        raise ValueError(f"sum(weights) must be positive, got {w_sum}")
    w = tuple(float(wi) / w_sum for wi in weights)

    if len(caps) != 4 or any(c <= 0.0 or not math.isfinite(c) for c in caps):
        raise ValueError(f"caps must be 4 finite positive numbers, got {caps}")
    cap_warming, cap_velocity, cap_severity, cap_frequency = (float(c) for c in caps)

    y_arr = np.asarray(years, dtype=np.int64).ravel()
    anom_arr = np.asarray(ann_anom, dtype=np.float64).ravel()
    dhw_arr = np.asarray(peak_dhw, dtype=np.float64).ravel()

    if not (len(y_arr) == len(anom_arr) == len(dhw_arr)):
        raise ValueError(
            f"Length mismatch: years={len(y_arr)}, ann_anom={len(anom_arr)}, peak_dhw={len(dhw_arr)}"
        )

    if len(y_arr) == 0:
        return {
            "risk_score": None,
            "risk_tier": "No Data",
            "sub_warming": None,
            "sub_velocity": None,
            "sub_severity": None,
            "sub_frequency": None,
            "delta_t_recent": None,
            "trend_decade_modern": None,
            "trend_se_decade": None,
            "trend_century": None,
            "max_dhw_recent": None,
            "mean_dhw_recent": None,
            "alert1_freq_15y": None,
            "alert2_freq_15y": None,
            "bleach_years_total": None,
            "severe_years_total": None,
            "n_valid_recent": 0,
            "n_valid_freq": 0,
            "n_valid_trend": 0,
            "weights": w,
            "caps": (cap_warming, cap_velocity, cap_severity, cap_frequency),
        }

    end_year = int(np.max(y_arr))
    recent_mask = y_arr >= (end_year - int(recent_years) + 1)
    freq_mask = y_arr >= (end_year - int(freq_years) + 1)
    trend_mask = y_arr >= int(trend_start)

    recent_anom_fin = anom_arr[recent_mask][np.isfinite(anom_arr[recent_mask])]
    recent_dhw_fin = dhw_arr[recent_mask][np.isfinite(dhw_arr[recent_mask])]
    n_valid_recent = int(
        np.sum(np.isfinite(anom_arr[recent_mask]) & np.isfinite(dhw_arr[recent_mask]))
    )
    freq_dhw_fin = dhw_arr[freq_mask][np.isfinite(dhw_arr[freq_mask])]
    n_valid_freq = int(len(freq_dhw_fin))
    n_valid_trend = int(np.sum(np.isfinite(anom_arr[trend_mask])))

    # 1. Warming magnitude
    if len(recent_anom_fin) > 0:
        delta_t_recent: float | None = float(np.mean(recent_anom_fin))
        s_warming_raw: float | None = float(np.clip(delta_t_recent / cap_warming, 0.0, 1.0) * 100.0)
    else:
        delta_t_recent = None
        s_warming_raw = None

    # 2. Modern warming velocity (OLS since trend_start)
    trend_res = linear_slope_per_decade(y_arr[trend_mask], anom_arr[trend_mask])
    if trend_res is not None:
        trend_decade: float | None = trend_res[0]
        trend_se: float | None = trend_res[1]
        s_velocity_raw: float | None = float(np.clip(trend_decade / cap_velocity, 0.0, 1.0) * 100.0)
    else:
        trend_decade = None
        trend_se = None
        s_velocity_raw = None

    full_trend_res = linear_slope_per_decade(y_arr, anom_arr)
    trend_century: float | None = (
        round(full_trend_res[0] * 10.0, 3) if full_trend_res is not None else None
    )

    # 3. Recent DHW severity
    if len(recent_dhw_fin) > 0:
        max_dhw_recent: float | None = float(np.max(recent_dhw_fin))
        mean_dhw_recent: float | None = float(np.mean(recent_dhw_fin))
        effective_dhw = 0.60 * max_dhw_recent + 0.40 * (mean_dhw_recent * 2.2)
        s_severity_raw: float | None = float(np.clip(effective_dhw / cap_severity, 0.0, 1.0) * 100.0)
    else:
        max_dhw_recent = None
        mean_dhw_recent = None
        s_severity_raw = None

    # 4. Recent Alert Level 1 frequency (over finite years only)
    if n_valid_freq > 0:
        alert1_freq: float | None = float(np.mean(freq_dhw_fin >= ALERT1_DHW_THRESHOLD))
        alert2_freq: float | None = float(np.mean(freq_dhw_fin >= ALERT2_DHW_THRESHOLD))
        s_frequency_raw: float | None = float(np.clip(alert1_freq / cap_frequency, 0.0, 1.0) * 100.0)
    else:
        alert1_freq = None
        alert2_freq = None
        s_frequency_raw = None

    all_dhw_fin = dhw_arr[np.isfinite(dhw_arr)]
    if len(all_dhw_fin) > 0:
        bleach_years_total: int | None = int(np.sum(all_dhw_fin >= ALERT1_DHW_THRESHOLD))
        severe_years_total: int | None = int(np.sum(all_dhw_fin >= ALERT2_DHW_THRESHOLD))
    else:
        bleach_years_total = None
        severe_years_total = None

    sub_warming = round(s_warming_raw, 1) if s_warming_raw is not None else None
    sub_velocity = round(s_velocity_raw, 1) if s_velocity_raw is not None else None
    sub_severity = round(s_severity_raw, 1) if s_severity_raw is not None else None
    sub_frequency = round(s_frequency_raw, 1) if s_frequency_raw is not None else None

    if (
        s_warming_raw is not None
        and s_velocity_raw is not None
        and s_severity_raw is not None
        and s_frequency_raw is not None
    ):
        raw_risk = (
            w[0] * s_warming_raw
            + w[1] * s_velocity_raw
            + w[2] * s_severity_raw
            + w[3] * s_frequency_raw
        )
        risk_score: float | None = round(float(np.clip(raw_risk, 0.0, 100.0)), 1)
        risk_tier = classify_risk_tier(risk_score)
    else:
        risk_score = None
        risk_tier = "No Data"

    return {
        "risk_score": risk_score,
        "risk_tier": risk_tier,
        "sub_warming": sub_warming,
        "sub_velocity": sub_velocity,
        "sub_severity": sub_severity,
        "sub_frequency": sub_frequency,
        "delta_t_recent": round(delta_t_recent, 3) if delta_t_recent is not None else None,
        "trend_decade_modern": round(trend_decade, 3) if trend_decade is not None else None,
        "trend_se_decade": round(trend_se, 3) if trend_se is not None else None,
        "trend_century": trend_century,
        "max_dhw_recent": round(max_dhw_recent, 2) if max_dhw_recent is not None else None,
        "mean_dhw_recent": round(mean_dhw_recent, 2) if mean_dhw_recent is not None else None,
        "alert1_freq_15y": round(alert1_freq * 100.0, 1) if alert1_freq is not None else None,
        "alert2_freq_15y": round(alert2_freq * 100.0, 1) if alert2_freq is not None else None,
        "bleach_years_total": bleach_years_total,
        "severe_years_total": severe_years_total,
        "n_valid_recent": n_valid_recent,
        "n_valid_freq": n_valid_freq,
        "n_valid_trend": n_valid_trend,
        "weights": w,
        "caps": (cap_warming, cap_velocity, cap_severity, cap_frequency),
    }


def _extract_subscores_matrix(
    records_df_or_list: Any,
) -> tuple[np.ndarray, int]:
    """Extract an ``(N_valid, 4)`` float64 matrix of sub-scores from DataFrame or records."""
    cols = ("sub_warming", "sub_velocity", "sub_severity", "sub_frequency")

    if hasattr(records_df_or_list, "to_dict") and hasattr(records_df_or_list, "columns"):
        missing_cols = [c for c in cols if c not in records_df_or_list.columns]
        if missing_cols:
            raise ValueError(f"Missing required sub-score columns: {missing_cols}")
        raw = records_df_or_list[list(cols)].to_numpy(dtype=np.float64)
    elif isinstance(records_df_or_list, Sequence) and not isinstance(records_df_or_list, (str, bytes)):
        rows: list[list[float]] = []
        for idx, rec in enumerate(records_df_or_list):
            if not isinstance(rec, Mapping):
                raise TypeError(f"Record at index {idx} must be a mapping, got {type(rec).__name__}")
            row_vals: list[float] = []
            for c in cols:
                v = rec.get(c)
                row_vals.append(float(v) if _is_finite_scalar(v) else float("nan"))
            rows.append(row_vals)
        raw = np.asarray(rows, dtype=np.float64).reshape((-1, 4))
    else:
        raise TypeError("records_df_or_list must be a pandas DataFrame or a sequence of mappings")

    valid_rows = np.all(np.isfinite(raw), axis=1)
    n_excluded = int(raw.shape[0] - np.sum(valid_rows))
    return raw[valid_rows], n_excluded


def run_risk_sensitivity_analysis(
    records_df_or_list: Any,
    base_weights: tuple[float, float, float, float] = DEFAULT_RISK_WEIGHTS,
    perturbation: float = 0.20,
) -> dict[str, Any]:
    """Quantify station ranking stability under weight perturbations and equal weighting.

    Evaluates 9 alternative weighting schemes against *base_weights*:
    - Each of the 4 weights perturbed by ``+perturbation`` and ``-perturbation``
      (default ±20%), renormalized so weights sum to 1.0 (8 scenarios).
    - Equal weights ``(0.25, 0.25, 0.25, 0.25)`` (1 scenario).

    For each scenario computes Spearman rank correlation ``rho``, p-value,
    mean/median/max absolute rank shift, score differences, and top-k overlap.
    """
    if not (0.0 < perturbation < 1.0):
        raise ValueError(f"perturbation must be in (0, 1), got {perturbation}")
    if len(base_weights) != 4 or any(w < 0.0 or not math.isfinite(w) for w in base_weights):
        raise ValueError(f"base_weights must be 4 finite non-negative values, got {base_weights}")
    bw_sum = float(sum(base_weights))
    if bw_sum <= 0.0:
        raise ValueError("sum(base_weights) must be positive")
    bw = np.array([float(w) / bw_sum for w in base_weights], dtype=np.float64)

    sub_mat, n_excluded = _extract_subscores_matrix(records_df_or_list)
    n_stations = int(sub_mat.shape[0])
    if n_stations < 3:
        raise ValueError(
            f"Need at least 3 stations with finite sub-scores for sensitivity analysis, got {n_stations}"
        )

    base_scores = sub_mat @ bw
    # Rank 1 = highest risk score
    base_ranks = stats.rankdata(-base_scores, method="average")
    top_k = min(10, n_stations)
    base_top_k = set(np.argsort(-base_scores)[:top_k].tolist())

    pct_label = int(round(perturbation * 100))
    scenario_weights: dict[str, np.ndarray] = {}
    for idx, comp in enumerate(RISK_COMPONENT_NAMES):
        for sign_name, factor in ((f"plus_{pct_label}pct", 1.0 + perturbation), (f"minus_{pct_label}pct", 1.0 - perturbation)):
            w_pert = bw.copy()
            w_pert[idx] *= factor
            w_pert /= float(np.sum(w_pert))
            scenario_weights[f"{comp}_{sign_name}"] = w_pert
    scenario_weights["equal_weights"] = np.array([0.25, 0.25, 0.25, 0.25], dtype=np.float64)

    scenarios: dict[str, dict[str, Any]] = {}
    rhos: list[float] = []
    mean_shifts: list[float] = []
    max_shifts: list[float] = []

    for name, w_vec in scenario_weights.items():
        alt_scores = sub_mat @ w_vec
        alt_ranks = stats.rankdata(-alt_scores, method="average")
        rank_shifts = np.abs(alt_ranks - base_ranks)
        score_diffs = np.abs(alt_scores - base_scores)

        if float(np.std(base_scores)) > 0.0 and float(np.std(alt_scores)) > 0.0:
            res = stats.spearmanr(base_scores, alt_scores)
            rho = float(res.statistic)
            pval = float(res.pvalue)
        else:
            rho = float("nan")
            pval = float("nan")

        alt_top_k = set(np.argsort(-alt_scores)[:top_k].tolist())
        top_k_overlap_pct = float(100.0 * len(base_top_k & alt_top_k) / top_k)

        mean_shift = float(np.mean(rank_shifts))
        median_shift = float(np.median(rank_shifts))
        max_shift = float(np.max(rank_shifts))

        if math.isfinite(rho):
            rhos.append(rho)
        mean_shifts.append(mean_shift)
        max_shifts.append(max_shift)

        scenarios[name] = {
            "weights": tuple(round(float(x), 6) for x in w_vec),
            "spearman_rho": round(rho, 6) if math.isfinite(rho) else None,
            "p_value": pval if math.isfinite(pval) else None,
            "mean_rank_shift": round(mean_shift, 3),
            "median_rank_shift": round(median_shift, 3),
            "max_rank_shift": round(max_shift, 3),
            "mean_score_diff": round(float(np.mean(score_diffs)), 3),
            "max_score_diff": round(float(np.max(score_diffs)), 3),
            "top_k": top_k,
            "top_k_overlap_pct": round(top_k_overlap_pct, 1),
        }

    return {
        "n_stations": n_stations,
        "n_excluded": n_excluded,
        "base_weights": tuple(round(float(x), 6) for x in bw),
        "perturbation_pct": round(perturbation * 100.0, 1),
        "min_spearman_rho": round(min(rhos), 6) if rhos else None,
        "mean_spearman_rho": round(float(np.mean(rhos)), 6) if rhos else None,
        "max_mean_rank_shift": round(max(mean_shifts), 3),
        "overall_max_rank_shift": round(max(max_shifts), 3),
        "scenarios": scenarios,
    }
