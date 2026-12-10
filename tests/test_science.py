"""Independent scientific unit & regression tests for scripts/risk_model.py.

Every test checks implementation outputs against independently hand-calculated
reference values and boundary conditions covering:
  1. Temperature anomalies & deseasonalized partial years (zero seasonal bias)
  2. NOAA CRW 1985–1990 + 1993 MMM (Pinatubo 1991–1992 exclusion) vs 1850–1900 baseline
  3. Monthly DHM thermal stress proxy (Donner et al., 2005: HS > 0 °C, NaN propagation)
  4. DHM -> DHW calibration & holdout validation metrics (MAE, RMSE, bias, r, FP/FN, etc.)
  5. Official NOAA CRW v3.1 (Dec 2023) BAA5 classification & annual DHW tiers
  6. Exact calendar-day cumulative solar energy integration (leap & partial years)
  7. OLS linear warming trend slope & standard error
  8. Composite Thermal Risk Index reconstruction, caps, negative trends, missing data,
     and weight-perturbation sensitivity analysis
"""

from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from scipy import stats

PROJECT_ROOT = Path(__file__).resolve().parent.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from scripts.risk_model import (  # noqa: E402
    BAA5_LABELS,
    CRW_CLIM_YEARS,
    CRW_EXCLUDED_PINATUBO_YEARS,
    DEFAULT_RISK_CAPS,
    DEFAULT_RISK_WEIGHTS,
    calibrate_dhm_to_dhw,
    classify_annual_dhw_tier,
    classify_baa5,
    compute_composite_risk,
    compute_crw_reference_mmm,
    compute_cumulative_solar_mwh,
    compute_deseasonalized_annual_anomalies,
    compute_monthly_dhm_proxy,
    compute_monthly_solar_mwh,
    compute_preindustrial_climatology,
    days_in_month,
    evaluate_dhw_validation,
    linear_slope_per_decade,
    run_risk_sensitivity_analysis,
)


# ---------------------------------------------------------------------------
# 1. Temperature Anomalies & Deseasonalized Partial Year (Zero Seasonal Bias)
# ---------------------------------------------------------------------------


def test_deseasonalized_partial_year_eliminates_seasonal_bias():
    """A partial year (Jan–Jun) with uniform +1.25 °C warming must yield +1.25 °C anomaly,
    not a biased winter-skewed anomaly."""
    # Strong Northern-Hemisphere seasonal cycle: cool Jan–Jun, warm Jul–Dec
    seasonal = np.array(
        [21.0, 20.5, 21.5, 23.0, 25.0, 27.0, 29.0, 30.0, 29.5, 28.0, 25.5, 22.0],
        dtype=np.float64,
    )
    annual_clim_mean = float(np.mean(seasonal))  # 25.166666... °C

    years = []
    months = []
    sst = []
    # Baseline years 1880–1889: exact climatology (anomaly = 0.0)
    for yr in range(1880, 1890):
        for m in range(1, 13):
            years.append(yr)
            months.append(m)
            sst.append(seasonal[m - 1])

    # Full warm year 2025: exact +0.80 °C every month
    for m in range(1, 13):
        years.append(2025)
        months.append(m)
        sst.append(seasonal[m - 1] + 0.80)

    # Partial year 2026: only Jan–Jun observed, exact +1.25 °C warming
    for m in range(1, 7):
        years.append(2026)
        months.append(m)
        sst.append(seasonal[m - 1] + 1.25)

    sst_arr = np.array(sst)
    yrs_arr = np.array(years)
    mon_arr = np.array(months)

    # Sanity check: naive raw mean of Jan–Jun 2026 minus annual_clim_mean has huge negative bias!
    naive_2026_anom = float(np.mean(sst_arr[yrs_arr == 2026]) - annual_clim_mean)
    assert naive_2026_anom < -0.5  # Strongly biased (~ -0.92 °C instead of +1.25 °C)

    clim = compute_preindustrial_climatology(sst_arr, yrs_arr, mon_arr, start_year=1850, end_year=1900)
    res = compute_deseasonalized_annual_anomalies(
        sst_arr, yrs_arr, mon_arr, clim["monthly_climatology"], unique_years=[1885, 2025, 2026]
    )

    assert res["ann_anom"][0] == pytest.approx(0.0, abs=1e-12)
    assert res["ann_anom"][1] == pytest.approx(0.80, abs=1e-12)
    assert res["ann_anom"][2] == pytest.approx(1.25, abs=1e-12)
    assert res["ann_abs"][2] == pytest.approx(annual_clim_mean + 1.25, abs=1e-12)
    assert list(res["months_per_year"]) == [12, 12, 6]


def test_deseasonalized_anomalies_preserve_nans_and_support_grids():
    """All-NaN years and land grid cells must remain NaN rather than becoming 0."""
    # Grid shape (T=24, 1, 2): pixel (0,0)=ocean, pixel (0,1)=land (all NaN)
    yrs = np.repeat([1890, 2025], 12)
    mons = np.tile(np.arange(1, 13), 2)
    grid = np.full((24, 1, 2), np.nan, dtype=np.float64)
    grid[:12, 0, 0] = 26.0 + np.arange(12) * 0.2
    grid[12:, 0, 0] = np.nan  # Entire year 2025 missing

    clim = compute_preindustrial_climatology(grid, yrs, mons, start_year=1850, end_year=1900)
    res = compute_deseasonalized_annual_anomalies(
        grid, yrs, mons, clim["monthly_climatology"], unique_years=[1890, 2025, 2026]
    )

    assert res["ann_anom"][0, 0, 0] == pytest.approx(0.0, abs=1e-12)
    assert np.isnan(res["ann_anom"][1, 0, 0])  # All-NaN year
    assert np.isnan(res["ann_anom"][2, 0, 0])  # Unobserved year
    assert np.all(np.isnan(res["ann_anom"][:, 0, 1]))  # Land pixel


# ---------------------------------------------------------------------------
# 2. Climatology: NOAA CRW (Pinatubo 1991–1992 Excluded) vs 1850–1900 Baseline
# ---------------------------------------------------------------------------


def test_crw_reference_mmm_excludes_pinatubo_1991_1992():
    """NOAA CRW MMM uses 1985–1990 + 1993 ONLY; extreme perturbations in 1991–1992
    must have zero effect on the computed MMM or monthly climatology."""
    assert CRW_CLIM_YEARS == (1985, 1986, 1987, 1988, 1989, 1990, 1993)
    assert CRW_EXCLUDED_PINATUBO_YEARS == (1991, 1992)

    all_years = list(range(1980, 1996))
    yrs = np.repeat(all_years, 12)
    mons = np.tile(np.arange(1, 13), len(all_years))

    # Base seasonal cycle peaking in August (month 8) at 28.5 °C
    base_cycle = np.array([25.0, 24.8, 25.2, 26.0, 27.0, 27.8, 28.2, 28.5, 28.1, 27.4, 26.5, 25.5])
    sst_clean = np.tile(base_cycle, len(all_years)).astype(np.float64)

    # Give each CRW year a known deterministic offset so we can hand-calculate the exact mean:
    # Offsets for 1985..1990, 1993: [-0.3, -0.2, -0.1, 0.0, +0.1, +0.2, +1.0] -> mean = +0.7 / 7 = +0.10 °C
    offsets = {1985: -0.3, 1986: -0.2, 1987: -0.1, 1988: 0.0, 1989: 0.1, 1990: 0.2, 1993: 1.0}
    for y, off in offsets.items():
        sst_clean[yrs == y] += off

    # Create a Pinatubo-perturbed copy with extreme values in 1991 (-5.0 °C) and 1992 (+12.0 °C)
    sst_perturbed = sst_clean.copy()
    sst_perturbed[yrs == 1991] -= 5.0
    sst_perturbed[yrs == 1992] += 12.0

    crw_clean = compute_crw_reference_mmm(sst_clean, yrs, mons)
    crw_perturbed = compute_crw_reference_mmm(sst_perturbed, yrs, mons)

    # Exact hand-calculated MMM: August base (28.5) + mean offset (+0.10) = 28.60 °C
    assert crw_clean["mmm"] == pytest.approx(28.60, abs=1e-12)
    assert crw_perturbed["mmm"] == pytest.approx(28.60, abs=1e-12)
    assert crw_clean["warmest_month"] == 8
    assert crw_perturbed["warmest_month"] == 8
    assert crw_clean["n_months_used"] == 7 * 12  # 84 months, NOT 108
    np.testing.assert_allclose(crw_clean["monthly_climatology"], crw_perturbed["monthly_climatology"], atol=1e-12)


def test_preindustrial_climatology_separated_from_crw_mmm():
    """Pre-industrial (1850–1900) climatology must remain completely independent of
    1985–1993 NOAA CRW climatology."""
    years_list = list(range(1854, 1901)) + list(range(1985, 1994))
    yrs = np.repeat(years_list, 12)
    mons = np.tile(np.arange(1, 13), len(years_list))

    base_cycle = np.array([24.0, 24.5, 25.5, 26.5, 27.0, 26.8, 26.2, 25.8, 25.2, 24.8, 24.4, 24.1])
    sst = np.tile(base_cycle, len(years_list)).astype(np.float64)
    # Modern 1985–1993 period is +0.9 °C warmer than 1854–1900, except Pinatubo 1991–92 (-1.5 °C)
    sst[yrs >= 1985] += 0.9
    sst[(yrs == 1991) | (yrs == 1992)] -= 2.4

    preind = compute_preindustrial_climatology(sst, yrs, mons, start_year=1850, end_year=1900)
    crw = compute_crw_reference_mmm(sst, yrs, mons)

    assert preind["mmm"] == pytest.approx(27.0, abs=1e-12)
    assert preind["warmest_month"] == 5
    assert preind["annual_mean"] == pytest.approx(float(np.mean(base_cycle)), abs=1e-12)
    assert crw["mmm"] == pytest.approx(27.9, abs=1e-12)
    assert crw["mmm"] - preind["mmm"] == pytest.approx(0.9, abs=1e-12)


def test_climatology_returns_nan_when_reference_window_absent():
    """Missing reference years must yield NaN without warnings."""
    yrs = np.repeat([2015, 2016], 12)
    mons = np.tile(np.arange(1, 13), 2)
    sst = np.full(24, 28.0)

    crw = compute_crw_reference_mmm(sst, yrs, mons)
    preind = compute_preindustrial_climatology(sst, yrs, mons)

    assert np.isnan(crw["mmm"])
    assert crw["warmest_month"] is None
    assert np.isnan(preind["mmm"])
    assert np.isnan(preind["annual_mean"])


# ---------------------------------------------------------------------------
# 3. Monthly DHM Thermal Stress Proxy (Donner et al., 2005)
# ---------------------------------------------------------------------------


def test_monthly_dhm_uses_zero_threshold_and_rolling_3m_sum():
    """Donner et al. (2005) monthly DHM accumulates HS_m = max(0, SST_m - MMM) with a
    0.0 °C threshold (NOT 1.0 °C) over a 3-month rolling window."""
    mmm = 28.0
    # Year 2020: 3 consecutive months at +0.6 °C above MMM (below 1.0 °C!)
    #   HS_m = [0, 0, 0, 0, 0.6, 0.6, 0.6, 0, 0, 0, 0, 0]
    #   Peak DHM_3m = 1.8 °C-months; Peak DHW_proxy (x4.0) = 7.2 °C-weeks
    # Year 2021: Southern Hemisphere summer spanning Dec 2020 (+0.5) -> Jan 2021 (+1.0) -> Feb 2021 (+1.5)
    #   Check exact cross-year boundary accumulation!
    sst_2020 = [27.0, 27.5, 28.0, 27.9, 28.6, 28.6, 28.6, 27.5, 27.0, 26.8, 27.2, 28.5]
    sst_2021 = [29.0, 29.5, 28.0, 27.0, 26.5, 26.0, 26.0, 26.0, 26.5, 27.0, 27.5, 27.8]
    sst = np.array(sst_2020 + sst_2021, dtype=np.float64)
    yrs = np.array([2020] * 12 + [2021] * 12, dtype=np.int64)

    res = compute_monthly_dhm_proxy(sst, yrs, [2020, 2021], mmm=mmm, window_months=3, scale_to_dhw=4.0)

    # 2020: May-Jul HS = 0.6 each -> 3-month sum = 1.8 °C-months -> 7.2 °C-weeks
    assert res["peak_hs"][0] == pytest.approx(0.6, abs=1e-12)
    assert res["peak_dhm"][0] == pytest.approx(1.8, abs=1e-12)
    assert res["peak_dhw_proxy"][0] == pytest.approx(7.2, abs=1e-12)

    # 2021 Feb (index 13): trailing 3 months = Dec 2020 (0.5) + Jan 2021 (1.0) + Feb 2021 (1.5) = 3.0 °C-months
    assert res["dhm_monthly"][13] == pytest.approx(3.0, abs=1e-12)
    assert res["peak_hs"][1] == pytest.approx(1.5, abs=1e-12)
    assert res["peak_dhm"][1] == pytest.approx(3.0, abs=1e-12)
    assert res["peak_dhw_proxy"][1] == pytest.approx(12.0, abs=1e-12)


def test_monthly_dhm_nan_propagation_and_partial_year():
    """All-NaN years and unobserved years must remain NaN (never 0.0), individual NaN
    months stay NaN, and partial years compute peaks over observed months."""
    mmm = 28.0
    # 2023: all NaN (12 months)
    # 2024: normal year with one NaN month in June
    # 2025: completely absent from years_of_months
    # 2026: partial year (Jan–Nov, 11 months) with warm peak in Aug–Oct
    sst_2023 = [np.nan] * 12
    sst_2024 = [27.0, 27.0, 27.0, 28.5, 29.0, np.nan, 27.0, 27.0, 27.0, 27.0, 27.0, 27.0]
    sst_2026 = [27.0, 27.0, 27.0, 27.0, 27.0, 27.0, 27.0, 28.5, 29.0, 28.5, 27.0]

    sst = np.array(sst_2023 + sst_2024 + sst_2026, dtype=np.float64)
    yrs = np.array([2023] * 12 + [2024] * 12 + [2026] * 11, dtype=np.int64)

    res = compute_monthly_dhm_proxy(sst, yrs, [2023, 2024, 2025, 2026], mmm=mmm)

    # 2023: all-NaN year -> strictly NaN (NEVER 0.0!)
    assert np.isnan(res["peak_hs"][0])
    assert np.isnan(res["peak_dhm"][0])
    assert np.isnan(res["peak_dhw_proxy"][0])
    assert res["valid_months_per_year"][0] == 0

    # 2024: June (index 17) is NaN in monthly outputs; Apr (0.5) + May (1.0) = 1.5 -> DHW 6.0
    assert np.isnan(res["hs_monthly"][17])
    assert np.isnan(res["dhm_monthly"][17])
    assert res["peak_hs"][1] == pytest.approx(1.0, abs=1e-12)
    assert res["peak_dhm"][1] == pytest.approx(1.5, abs=1e-12)
    assert res["peak_dhw_proxy"][1] == pytest.approx(6.0, abs=1e-12)
    assert res["valid_months_per_year"][1] == 11

    # 2025: absent year -> strictly NaN
    assert np.isnan(res["peak_hs"][2])
    assert np.isnan(res["peak_dhm"][2])
    assert np.isnan(res["peak_dhw_proxy"][2])
    assert res["valid_months_per_year"][2] == 0

    # 2026: partial 11-month year -> Aug(0.5)+Sep(1.0)+Oct(0.5) = 2.0 °C-months -> 8.0 °C-weeks
    assert res["peak_dhm"][3] == pytest.approx(2.0, abs=1e-12)
    assert res["peak_dhw_proxy"][3] == pytest.approx(8.0, abs=1e-12)
    assert res["valid_months_per_year"][3] == 11


def test_monthly_dhm_3d_grid_and_nan_mmm():
    """Vectorized 3D grid DHM computes ocean cells accurately while keeping land NaN."""
    yrs = np.full(12, 2024, dtype=np.int64)
    grid = np.full((12, 1, 2), np.nan, dtype=np.float32)
    grid[:, 0, 0] = np.array(
        [27.0, 27.0, 28.5, 29.0, 28.5, 27.0, 27.0, 27.0, 27.0, 27.0, 27.0, 27.0],
        dtype=np.float32,
    )
    mmm_grid = np.array([[28.0, np.nan]], dtype=np.float32)

    res = compute_monthly_dhm_proxy(grid, yrs, [2024], mmm=mmm_grid, window_months=3, scale_to_dhw=4.0)
    assert res["peak_dhm"].shape == (1, 1, 2)
    assert res["peak_dhm"][0, 0, 0] == pytest.approx(2.0, abs=1e-6)
    assert res["peak_dhw_proxy"][0, 0, 0] == pytest.approx(8.0, abs=1e-6)
    assert np.isnan(res["peak_dhm"][0, 0, 1])
    assert np.isnan(res["peak_dhw_proxy"][0, 0, 1])


# ---------------------------------------------------------------------------
# 4. Calibration & Holdout Validation Metrics
# ---------------------------------------------------------------------------


def test_evaluate_dhw_validation_hand_calculated():
    """Verify MAE, RMSE, bias, Pearson r, and confusion-matrix rates against hand calculations."""
    # 8 valid pairs + 2 missing pairs (NaN) -> n=8, n_missing=2, threshold=4.0
    # Valid pairs (pred, obs):
    #   (0.0, 0.0) err= 0.0  -> TN
    #   (2.0, 1.0) err=+1.0  -> TN
    #   (3.0, 3.0) err= 0.0  -> TN
    #   (5.0, 2.0) err=+3.0  -> FP
    #   (2.0, 5.0) err=-3.0  -> FN
    #   (3.0, 6.0) err=-3.0  -> FN
    #   (6.0, 5.0) err=+1.0  -> TP
    #   (9.0, 8.0) err=+1.0  -> TP
    # Errors: [0, +1, 0, +3, -3, -3, +1, +1]
    #   sum(err) = 0 -> bias = 0.0
    #   sum(|err|) = 12 -> MAE = 12 / 8 = 1.5
    #   sum(err^2) = 0 + 1 + 0 + 9 + 9 + 9 + 1 + 1 = 30 -> RMSE = sqrt(30 / 8) = sqrt(3.75)
    # Confusion matrix: TP=2, TN=3, FP=1, FN=2
    #   alert_agreement_pct = 5/8 * 100 = 62.5%
    #   sensitivity = 2 / (2+2) = 0.50; fnr = 0.50
    #   specificity = 3 / (3+1) = 0.75; fpr = 0.25
    pred = [0.0, 2.0, 3.0, 5.0, 2.0, 3.0, 6.0, 9.0, np.nan, 4.0]
    obs = [0.0, 1.0, 3.0, 2.0, 5.0, 6.0, 5.0, 8.0, 4.0, np.nan]

    m = evaluate_dhw_validation(pred, obs, threshold=4.0)

    assert m["n"] == 8
    assert m["n_missing"] == 2
    assert m["bias"] == pytest.approx(0.0, abs=1e-12)
    assert m["mae"] == pytest.approx(1.5, abs=1e-12)
    assert m["rmse"] == pytest.approx(math.sqrt(3.75), abs=1e-12)
    assert m["pearson_r"] == pytest.approx(
        float(np.corrcoef(pred[:8], obs[:8])[0, 1]), abs=1e-12
    )
    assert (m["tp"], m["tn"], m["fp"], m["fn"]) == (2, 3, 1, 2)
    assert m["alert_agreement_pct"] == pytest.approx(62.5, abs=1e-12)
    assert m["sensitivity"] == pytest.approx(0.5, abs=1e-12)
    assert m["fnr"] == pytest.approx(0.5, abs=1e-12)
    assert m["specificity"] == pytest.approx(0.75, abs=1e-12)
    assert m["fpr"] == pytest.approx(0.25, abs=1e-12)
    assert m["sensitivity"] + m["fnr"] == pytest.approx(1.0, abs=1e-12)
    assert m["specificity"] + m["fpr"] == pytest.approx(1.0, abs=1e-12)

    # All-NaN input returns None metrics without raising
    empty_m = evaluate_dhw_validation([np.nan, np.nan], [1.0, np.nan])
    assert empty_m["n"] == 0
    assert empty_m["n_missing"] == 2
    assert empty_m["mae"] is None
    assert empty_m["sensitivity"] is None

    # No observed positives -> sensitivity/fnr are None; specificity is defined
    neg_only = evaluate_dhw_validation([1.0, 5.0], [0.5, 2.0], threshold=4.0)
    assert neg_only["sensitivity"] is None
    assert neg_only["fnr"] is None
    assert neg_only["specificity"] == pytest.approx(0.5, abs=1e-12)
    assert neg_only["fpr"] == pytest.approx(0.5, abs=1e-12)


def test_calibrate_dhm_to_dhw_zero_origin_intercept_and_holdout():
    """Test both zero-origin and OLS-with-intercept calibration plus holdout validation."""
    # Zero-origin exact analytical check:
    #   x = [0, 1, 2, 3], y = [0, 4.5, 8.5, 13.0]
    #   sum(x*y) = 0 + 4.5 + 17.0 + 39.0 = 60.5; sum(x^2) = 14 -> slope = 60.5 / 14
    train_x = np.array([0.0, 1.0, 2.0, 3.0, np.nan])
    train_y = np.array([0.0, 4.5, 8.5, 13.0, 5.0])
    val_x = np.array([0.5, 1.0, 2.0, np.nan])
    val_y = np.array([2.0, 4.2, 8.8, 3.0])

    cal0 = calibrate_dhm_to_dhw(train_x, train_y, fit_intercept=False, val_dhm=val_x, val_dhw=val_y)
    expected_slope = 60.5 / 14.0
    assert cal0["slope"] == pytest.approx(expected_slope, abs=1e-12)
    assert cal0["intercept"] == 0.0
    assert cal0["n_train"] == 4
    assert cal0["n_train_missing"] == 1
    assert cal0["r2"] > 0.99

    # Verify holdout predictions & metrics independently
    pred_val = expected_slope * val_x[:3]
    expected_val_mae = float(np.mean(np.abs(pred_val - val_y[:3])))
    assert cal0["holdout_metrics"]["n"] == 3
    assert cal0["holdout_metrics"]["n_missing"] == 1
    assert cal0["holdout_metrics"]["mae"] == pytest.approx(expected_val_mae, abs=1e-12)
    assert cal0["holdout_metrics"]["alert_agreement_pct"] == pytest.approx(100.0, abs=1e-12)

    # Full OLS with intercept on exact affine line y = 3.8 * x + 0.5
    ax = np.array([0.0, 1.0, 2.0, 3.0, 4.0])
    ay = 3.8 * ax + 0.5
    cal1 = calibrate_dhm_to_dhw(ax, ay, fit_intercept=True)
    assert cal1["slope"] == pytest.approx(3.8, abs=1e-12)
    assert cal1["intercept"] == pytest.approx(0.5, abs=1e-12)
    assert cal1["r2"] == pytest.approx(1.0, abs=1e-12)
    assert cal1["rmse"] == pytest.approx(0.0, abs=1e-12)


# ---------------------------------------------------------------------------
# 5. Official NOAA CRW v3.1 (Dec 2023) BAA5 & Annual DHW Tiers
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("hs", "dhw", "expected"),
    [
        # No Stress (HS <= 0), regardless of historical DHW
        (-1.2, 0.0, 0),
        (0.0, 0.0, 0),
        (0.0, 15.0, 0),
        # Bleaching Watch (0 < HS < 1), regardless of DHW
        (0.01, 0.0, 1),
        (0.5, 0.0, 1),
        (0.5, 12.5, 1),
        (0.999, 25.0, 1),
        # Bleaching Warning (HS >= 1 and DHW < 4)
        (1.0, 0.0, 2),
        (1.0, 3.99, 2),
        # Alert Level 1 (HS >= 1 and 4 <= DHW < 8)
        (1.0, 4.0, 3),
        (1.2, 7.99, 3),
        # Alert Level 2 (HS >= 1 and 8 <= DHW < 12)
        (1.0, 8.0, 4),
        (1.5, 11.99, 4),
        # Alert Level 3 (HS >= 1 and 12 <= DHW < 16)
        (1.0, 12.0, 5),
        (1.5, 15.99, 5),
        # Alert Level 4 (HS >= 1 and 16 <= DHW < 20)
        (1.0, 16.0, 6),
        (2.0, 19.99, 6),
        # Alert Level 5 (HS >= 1 and DHW >= 20)
        (1.0, 20.0, 7),
        (2.5, 32.0, 7),
        # Missing / non-finite data NEVER coerces to 0
        (1.5, None, None),
        (1.5, float("nan"), None),
        (1.5, np.nan, None),
        (1.5, float("inf"), None),
        (None, 5.0, None),
        (float("nan"), 5.0, None),
        (None, None, None),
    ],
)
def test_classify_baa5_boundaries_and_missing(hs, dhw, expected):
    code = classify_baa5(hs, dhw)
    assert code is expected if expected is None else code == expected
    if code is not None:
        assert code in BAA5_LABELS


@pytest.mark.parametrize(
    ("peak_dhw", "expected_tier"),
    [
        (None, "No Data"),
        (float("nan"), "No Data"),
        (float("inf"), "No Data"),
        (0.0, "No Stress"),
        (0.99, "No Stress"),
        (1.0, "Thermal Watch (1–4)"),
        (3.99, "Thermal Watch (1–4)"),
        (4.0, "Alert 1 (4–8)"),
        (7.99, "Alert 1 (4–8)"),
        (8.0, "Alert 2 (8–12)"),
        (11.99, "Alert 2 (8–12)"),
        (12.0, "Alert 3+ (≥12)"),
        (24.5, "Alert 3+ (≥12)"),
    ],
)
def test_classify_annual_dhw_tier_boundaries(peak_dhw, expected_tier):
    assert classify_annual_dhw_tier(peak_dhw) == expected_tier


# ---------------------------------------------------------------------------
# 6. Exact Calendar-Day Cumulative Solar Energy Integration
# ---------------------------------------------------------------------------


def test_days_in_month_leap_and_century_rules():
    assert days_in_month(2024, 2) == 29  # Leap year
    assert days_in_month(2025, 2) == 28  # Common year
    assert days_in_month(2000, 2) == 29  # Divisible by 400 -> leap
    assert days_in_month(1900, 2) == 28  # Divisible by 100 but not 400 -> common
    assert sum(days_in_month(2024, m) for m in range(1, 13)) == 366
    assert sum(days_in_month(2025, m) for m in range(1, 13)) == 365
    assert sum(days_in_month(2026, m) for m in range(1, 12)) == 334  # Jan–Nov 2026

    with pytest.raises(ValueError):
        days_in_month(2025, 0)
    with pytest.raises(ValueError):
        days_in_month(2025, 13)


def test_cumulative_solar_mwh_exact_calendar_days():
    """Verify exact energy integration for common, leap, partial, and multi-year records."""
    # 2025 (365 days) at constant 200 W/m²: 200 * 365 * 24 / 1e6 = 1.752 MWh/m²
    e_2025 = compute_cumulative_solar_mwh(
        np.full(12, 200.0), np.full(12, 2025), np.arange(1, 13)
    )
    assert isinstance(e_2025, np.ndarray)
    assert float(e_2025) == pytest.approx(1.752, abs=1e-12)

    # 2024 leap year (366 days) at 200 W/m²: 200 * 366 * 24 / 1e6 = 1.7568 MWh/m²
    e_2024 = compute_cumulative_solar_mwh(
        np.full(12, 200.0), np.full(12, 2024), np.arange(1, 13)
    )
    assert float(e_2024) == pytest.approx(1.7568, abs=1e-12)

    # Partial 2026 Jan–Nov (334 days) at 200 W/m²: 200 * 334 * 24 / 1e6 = 1.6032 MWh/m²
    # Must NOT treat partial year as full 365.25-day year (1.7532 MWh/m²)!
    e_2026_partial = compute_cumulative_solar_mwh(
        np.full(11, 200.0), np.full(11, 2026), np.arange(1, 12)
    )
    assert float(e_2026_partial) == pytest.approx(1.6032, abs=1e-12)
    assert float(e_2026_partial) < 1.70

    # Combined 2024–2026 (366 + 365 + 334 = 1065 days) at 200 W/m²: 5.112 MWh/m²
    yrs_multi = np.array([2024] * 12 + [2025] * 12 + [2026] * 11)
    mons_multi = np.array(list(range(1, 13)) + list(range(1, 13)) + list(range(1, 12)))
    e_multi = compute_cumulative_solar_mwh(np.full(35, 200.0), yrs_multi, mons_multi)
    assert float(e_multi) == pytest.approx(5.112, abs=1e-12)

    # Unequal month-length weighting: Jan (31d) at 100 W/m² + Feb 2025 (28d) at 300 W/m²
    monthly = compute_monthly_solar_mwh([100.0, 300.0], [2025, 2025], [1, 2])
    assert monthly[0] == pytest.approx(100.0 * 31 * 24 / 1e6, abs=1e-12)
    assert monthly[1] == pytest.approx(300.0 * 28 * 24 / 1e6, abs=1e-12)


def test_cumulative_solar_mwh_nan_handling():
    """All-NaN series/pixels must return NaN rather than silently summing to 0.0."""
    yrs = np.full(12, 2025)
    mons = np.arange(1, 13)

    # 1D all-NaN
    all_nan = compute_cumulative_solar_mwh(np.full(12, np.nan), yrs, mons)
    assert np.isnan(all_nan)

    # 3D grid (12, 1, 2): pixel 0 = all NaN, pixel 1 = 200 W/m² except Dec is NaN (334 days)
    grid = np.full((12, 1, 2), np.nan, dtype=np.float64)
    grid[:11, 0, 1] = 200.0
    out = compute_cumulative_solar_mwh(grid, yrs, mons)
    assert out.shape == (1, 2)
    assert np.isnan(out[0, 0])
    assert out[0, 1] == pytest.approx(200.0 * 334 * 24 / 1e6, abs=1e-12)


# ---------------------------------------------------------------------------
# 7. Linear Warming Trend OLS Slope & Standard Error
# ---------------------------------------------------------------------------


def test_linear_slope_per_decade_exact_and_noisy_ols():
    """Check exact noiseless linear series, negative trend, noisy hand-calculated SE,
    and < 5 finite point guard."""
    # Exact noiseless warming: +0.025 °C/yr -> +0.25 °C/decade, SE = 0.0
    yrs = np.arange(1981, 2027, dtype=np.float64)
    vals = 0.1 + 0.025 * (yrs - 1981.0)
    res = linear_slope_per_decade(yrs, vals)
    assert res is not None
    slope, se = res
    assert slope == pytest.approx(0.25, abs=1e-12)
    assert se == pytest.approx(0.0, abs=1e-12)

    # Negative trend: -0.015 °C/yr -> -0.15 °C/decade, SE = 0.0
    neg = linear_slope_per_decade(yrs, -0.015 * (yrs - 1981.0))
    assert neg is not None
    assert neg[0] == pytest.approx(-0.15, abs=1e-12)
    assert neg[1] == pytest.approx(0.0, abs=1e-12)

    # Hand-calculated noisy 5-point series:
    #   x = [2000, 2001, 2002, 2003, 2004], x_mean = 2002, dx = [-2, -1, 0, 1, 2], Sxx = 10
    #   y = [0.0, 0.2, 0.1, 0.4, 0.3], y_mean = 0.2, dy = [-0.2, 0.0, -0.1, 0.2, 0.1]
    #   Sxy = (-2)(-0.2) + (-1)(0) + 0 + (1)(0.2) + (2)(0.1) = 0.4 + 0.2 + 0.2 = 0.8
    #   slope_yr = 0.8 / 10 = 0.08 -> slope_dec = 0.80 °C/dec
    #   yhat = [0.04, 0.12, 0.20, 0.28, 0.36]
    #   resid = [-0.04, +0.08, -0.10, +0.12, -0.06]
    #   RSS = 0.0016 + 0.0064 + 0.0100 + 0.0144 + 0.0036 = 0.0360
    #   s^2 = 0.0360 / (5 - 2) = 0.0120; se_yr = sqrt(0.0120 / 10) = sqrt(0.0012)
    #   se_dec = 10 * sqrt(0.0012)
    x5 = np.array([2000, 2001, 2002, 2003, 2004], dtype=np.float64)
    y5 = np.array([0.0, 0.2, 0.1, 0.4, 0.3], dtype=np.float64)
    noisy = linear_slope_per_decade(x5, y5)
    assert noisy is not None
    assert noisy[0] == pytest.approx(0.80, abs=1e-12)
    assert noisy[1] == pytest.approx(10.0 * math.sqrt(0.0012), abs=1e-12)

    # Cross-check against scipy.stats.linregress
    lr = stats.linregress(x5, y5)
    assert noisy[0] == pytest.approx(lr.slope * 10.0, abs=1e-12)
    assert noisy[1] == pytest.approx(lr.stderr * 10.0, abs=1e-12)

    # Fewer than 5 finite points -> None
    assert linear_slope_per_decade([2020, 2021, 2022, 2023], [0.1, 0.2, 0.3, 0.4]) is None
    assert linear_slope_per_decade(
        [2018, 2019, 2020, 2021, 2022, 2023],
        [0.1, np.nan, 0.2, np.nan, 0.3, 0.4],
    ) is None
    # Constant x (zero variance) -> None
    assert linear_slope_per_decade([2020] * 6, [0.1, 0.2, 0.3, 0.4, 0.5, 0.6]) is None


# ---------------------------------------------------------------------------
# 8. Composite Thermal Risk Index & Sensitivity Analysis
# ---------------------------------------------------------------------------


def test_composite_risk_hand_calculated_exact():
    """Verify every sub-score, composite risk score, and raw input against hand calculation."""
    years = np.arange(1981, 2027)  # 46 years, end_year = 2026
    # Linear anomaly with slope = +0.020 °C/yr = +0.200 °C/dec:
    # Recent 10 years = 2017..2026 (mean year = 2021.5)
    # Set anom(y) = 0.675 + 0.020 * (y - 2021.5) so recent 10y mean is EXACTLY 0.675 °C!
    ann_anom = 0.675 + 0.020 * (years - 2021.5)

    # DHW series:
    #   Earlier years (1981..2011): all 0.0
    #   Freq window (2012..2026, 15 years):
    #     2012..2016 (5 yrs): 0.0
    #     2017..2026 (recent 10 yrs): [0, 0, 0, 0, 0, 0, 4.0, 4.0, 6.0, 10.0]
    #     -> max_dhw_recent = 10.0
    #     -> mean_dhw_recent = 24.0 / 10 = 2.4
    #     -> effective_dhw = 0.60 * 10.0 + 0.40 * (2.4 * 2.2) = 6.0 + 2.112 = 8.112
    #     -> alert1_freq = 4 / 15; alert2_freq = 1 / 15
    peak_dhw = np.zeros(len(years), dtype=np.float64)
    peak_dhw[-4:] = [4.0, 4.0, 6.0, 10.0]

    r = compute_composite_risk(years, ann_anom, peak_dhw)

    # Hand-calculated sub-scores:
    exp_warming = (0.675 / 1.35) * 100.0  # 50.0
    exp_velocity = (0.20 / 0.30) * 100.0  # 66.6666...
    exp_severity = (8.112 / 12.0) * 100.0  # 67.6
    exp_frequency = ((4.0 / 15.0) / 0.55) * 100.0  # 48.4848...
    exp_risk = (
        0.28 * exp_warming
        + 0.17 * exp_velocity
        + 0.30 * exp_severity
        + 0.25 * exp_frequency
    )

    assert r["delta_t_recent"] == pytest.approx(0.675, abs=1e-6)
    assert r["trend_decade_modern"] == pytest.approx(0.200, abs=1e-6)
    assert r["trend_se_decade"] == pytest.approx(0.0, abs=1e-6)
    assert r["max_dhw_recent"] == pytest.approx(10.0, abs=1e-6)
    assert r["mean_dhw_recent"] == pytest.approx(2.4, abs=1e-6)
    assert r["alert1_freq_15y"] == pytest.approx(round(400.0 / 15.0, 1), abs=1e-6)
    assert r["alert2_freq_15y"] == pytest.approx(round(100.0 / 15.0, 1), abs=1e-6)
    assert r["bleach_years_total"] == 4
    assert r["severe_years_total"] == 1
    assert r["n_valid_recent"] == 10

    assert r["sub_warming"] == pytest.approx(round(exp_warming, 1), abs=1e-6)
    assert r["sub_velocity"] == pytest.approx(round(exp_velocity, 1), abs=1e-6)
    assert r["sub_severity"] == pytest.approx(round(exp_severity, 1), abs=1e-6)
    assert r["sub_frequency"] == pytest.approx(round(exp_frequency, 1), abs=1e-6)
    assert r["risk_score"] == pytest.approx(round(exp_risk, 1), abs=1e-6)
    assert r["risk_tier"] == "High"  # ~57.7 -> High (45..65)

    # Exact weighted reconstruction guarantee (<= 0.15)
    w0, w1, w2, w3 = DEFAULT_RISK_WEIGHTS
    recon = w0 * r["sub_warming"] + w1 * r["sub_velocity"] + w2 * r["sub_severity"] + w3 * r["sub_frequency"]
    assert abs(r["risk_score"] - recon) <= 0.15


def test_composite_risk_reconstruction_guarantee_randomized():
    """Across 200 diverse synthetic series, weighted sub-score reconstruction error
    must NEVER exceed 0.15 points."""
    rng = np.random.default_rng(42)
    years = np.arange(1981, 2027)
    w0, w1, w2, w3 = DEFAULT_RISK_WEIGHTS

    for _ in range(200):
        slope = rng.uniform(-0.02, 0.05)
        offset = rng.uniform(-0.3, 1.8)
        anom = offset + slope * (years - 2000) + rng.normal(0.0, 0.15, size=len(years))
        dhw = np.clip(rng.exponential(scale=rng.uniform(0.5, 6.0), size=len(years)), 0.0, 25.0)

        r = compute_composite_risk(years, anom, dhw)
        assert r["risk_score"] is not None
        recon = (
            w0 * r["sub_warming"]
            + w1 * r["sub_velocity"]
            + w2 * r["sub_severity"]
            + w3 * r["sub_frequency"]
        )
        assert abs(r["risk_score"] - recon) <= 0.15


def test_composite_risk_saturation_caps_negative_trends_and_missing_data():
    """Verify saturation caps, negative warming trend clamping, and NaN handling."""
    years = np.arange(1981, 2027)

    # 1. Extreme values saturate cleanly at 100.0
    r_sat = compute_composite_risk(
        years,
        ann_anom=2.0 + 0.05 * (years - 2010),
        peak_dhw=np.full(len(years), 18.0),
    )
    assert r_sat["sub_warming"] == 100.0
    assert r_sat["sub_velocity"] == 100.0
    assert r_sat["sub_severity"] == 100.0
    assert r_sat["sub_frequency"] == 100.0
    assert r_sat["risk_score"] == 100.0
    assert r_sat["risk_tier"] == "Critical"

    # 2. Negative warming trend and negative anomaly clamp sub-scores to 0.0 while keeping signed raw stats
    r_cool = compute_composite_risk(
        years,
        ann_anom=-0.30 - 0.015 * (years - 2021.5),
        peak_dhw=np.zeros(len(years)),
    )
    assert r_cool["delta_t_recent"] < 0.0
    assert r_cool["trend_decade_modern"] < 0.0
    assert r_cool["sub_warming"] == 0.0
    assert r_cool["sub_velocity"] == 0.0
    assert r_cool["sub_severity"] == 0.0
    assert r_cool["sub_frequency"] == 0.0
    assert r_cool["risk_score"] == 0.0
    assert r_cool["risk_tier"] == "Low"

    # 3. Partial NaNs inside freq_years window: frequency must divide by finite years, NOT total 15
    dhw_partial = np.zeros(len(years), dtype=np.float64)
    # In last 15 years: 5 NaNs, 5 years at DHW=6.0, 5 years at DHW=0.0 -> true freq = 5/10 = 50% (NOT 5/15 = 33.3%)
    dhw_partial[-15:-10] = np.nan
    dhw_partial[-10:-5] = 6.0
    dhw_partial[-5:] = 0.0
    r_part = compute_composite_risk(years, np.full(len(years), 0.7), dhw_partial)
    assert r_part["alert1_freq_15y"] == pytest.approx(50.0, abs=1e-6)
    assert r_part["n_valid_freq"] == 10
    assert r_part["n_valid_recent"] == 10

    # 4. All-NaN recent window -> risk_score is None, risk_tier is "No Data" (NEVER 0.0!)
    anom_missing = np.full(len(years), 0.5)
    anom_missing[-10:] = np.nan
    r_miss = compute_composite_risk(years, anom_missing, np.zeros(len(years)))
    assert r_miss["n_valid_recent"] == 0
    assert r_miss["sub_warming"] is None
    assert r_miss["risk_score"] is None
    assert r_miss["risk_tier"] == "No Data"

    # 5. Insufficient trend observations (< 5 finite since 1981) -> risk_score is None
    anom_short = np.full(len(years), np.nan)
    anom_short[-4:] = [0.6, 0.7, 0.8, 0.9]
    r_short = compute_composite_risk(years, anom_short, np.zeros(len(years)))
    assert r_short["trend_decade_modern"] is None
    assert r_short["sub_velocity"] is None
    assert r_short["risk_score"] is None
    assert r_short["risk_tier"] == "No Data"


def test_risk_sensitivity_analysis_list_and_dataframe():
    """Verify ±20% weight perturbations, equal weights, Spearman rho, rank shifts,
    and support for both list-of-dicts and pandas DataFrame inputs."""
    # 1. Perfectly ordered stations (all 4 sub-scores strictly increasing together) -> rho == 1.0, shift == 0.0
    monotonic_records = [
        {"name": f"S{i}", "sub_warming": i * 10.0, "sub_velocity": i * 10.0, "sub_severity": i * 10.0, "sub_frequency": i * 10.0}
        for i in range(1, 11)
    ]
    res_mono = run_risk_sensitivity_analysis(monotonic_records)
    assert res_mono["n_stations"] == 10
    assert res_mono["n_excluded"] == 0
    assert len(res_mono["scenarios"]) == 9  # 4 * (+20%, -20%) + equal_weights
    assert "equal_weights" in res_mono["scenarios"]
    assert res_mono["min_spearman_rho"] == pytest.approx(1.0, abs=1e-6)
    assert res_mono["max_mean_rank_shift"] == pytest.approx(0.0, abs=1e-6)
    assert res_mono["overall_max_rank_shift"] == pytest.approx(0.0, abs=1e-6)

    # Every scenario's weights must sum to 1.0
    for sc in res_mono["scenarios"].values():
        assert sum(sc["weights"]) == pytest.approx(1.0, abs=1e-5)

    # 2. Diverse stations with trade-offs + 1 excluded record with None sub-score, tested via DataFrame
    diverse_records = [
        {"sub_warming": 95.0, "sub_velocity": 20.0, "sub_severity": 40.0, "sub_frequency": 30.0},
        {"sub_warming": 40.0, "sub_velocity": 95.0, "sub_severity": 50.0, "sub_frequency": 40.0},
        {"sub_warming": 55.0, "sub_velocity": 45.0, "sub_severity": 95.0, "sub_frequency": 25.0},
        {"sub_warming": 50.0, "sub_velocity": 40.0, "sub_severity": 35.0, "sub_frequency": 95.0},
        {"sub_warming": 85.0, "sub_velocity": 80.0, "sub_severity": 85.0, "sub_frequency": 80.0},
        {"sub_warming": 15.0, "sub_velocity": 25.0, "sub_severity": 10.0, "sub_frequency": 20.0},
        {"sub_warming": None, "sub_velocity": 50.0, "sub_severity": 50.0, "sub_frequency": 50.0},  # excluded
    ]
    res_list = run_risk_sensitivity_analysis(diverse_records)
    res_df = run_risk_sensitivity_analysis(pd.DataFrame(diverse_records))

    assert res_list["n_stations"] == 6
    assert res_list["n_excluded"] == 1
    assert res_list == res_df

    # Independently verify equal_weights Spearman rho against scipy.stats.spearmanr
    mat = np.array(
        [[r["sub_warming"], r["sub_velocity"], r["sub_severity"], r["sub_frequency"]] for r in diverse_records[:6]],
        dtype=np.float64,
    )
    base_s = mat @ np.array(DEFAULT_RISK_WEIGHTS)
    eq_s = mat @ np.array([0.25, 0.25, 0.25, 0.25])
    expected_rho = float(stats.spearmanr(base_s, eq_s).statistic)
    assert res_df["scenarios"]["equal_weights"]["spearman_rho"] == pytest.approx(expected_rho, abs=1e-5)
    assert res_df["scenarios"]["equal_weights"]["weights"] == (0.25, 0.25, 0.25, 0.25)

    # Verify warming +20% renormalized weights manually:
    #   [0.28*1.2, 0.17, 0.30, 0.25] / (0.28*1.2 + 0.72) = [0.336, 0.17, 0.30, 0.25] / 1.056
    exp_w_warm_plus = tuple(round(x / 1.056, 6) for x in (0.336, 0.17, 0.30, 0.25))
    assert res_df["scenarios"]["warming_plus_20pct"]["weights"] == exp_w_warm_plus
