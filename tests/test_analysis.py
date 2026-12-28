import numpy as np
import pytest
from datetime import date
from pathlib import Path
from insar_lab.analysis import correlation_matrix, fit_trend, reference_series, read_rows, demo, run


def test_recovers_known_trend_and_annual_signal():
    t = np.linspace(0, 3, 80)
    y = 2-7*t+3*np.sin(2*np.pi*t)+4*np.cos(2*np.pi*t)
    fit = fit_trend(t, y, np.ones(80), seasonal=True)
    assert fit["velocity_mm_per_year"] == pytest.approx(-7)
    assert fit["seasonal_amplitude_mm"] == pytest.approx(5)


def test_outlier_does_not_dominate_velocity():
    t = np.linspace(0, 3, 61)
    y = 4*t
    y[30] += 40
    fit = fit_trend(t, y, np.ones(61))
    assert fit["n_outliers"] == 1
    assert fit["velocity_mm_per_year"] == pytest.approx(4)


def test_reference_subtraction_quality_and_variance():
    d = date(2024, 1, 1)
    d2 = date(2024, 2, 1)
    point = {d: [10, 3, .9], d2: [15, 3, .9]}
    ref = {d: [2, 4, .9], d2: [2, 4, .3]}
    epochs, values, sigma = reference_series(point, ref, .6)
    assert epochs == [d]
    assert values[0] == 8 and sigma[0] == 5


def test_duplicate_epochs_rejected(tmp_path):
    file = tmp_path / "bad.csv"
    file.write_text("point_id,date,displacement_mm,sigma_mm,coherence\na,2024-01-01,2,1,.9\na,2024-01-01,3,1,.9\n")
    with pytest.raises(ValueError, match="Duplicate"):
        read_rows(file)


def test_synthetic_demo_recovers_relative_velocities(tmp_path):
    r = demo(tmp_path)
    assert r["points"]["asset_A"]["velocity_mm_per_year"] == pytest.approx(-8, abs=.5)
    assert r["points"]["asset_B"]["velocity_mm_per_year"] == pytest.approx(-2, abs=.5)
    assert r["points"]["asset_A"]["n_outliers"] >= 1
    assert r["points"]["asset_B"]["n_unmatched_or_low_quality"] >= 8


def test_correlation_uses_real_time_separation():
    c = correlation_matrix(np.array([0., 1., 2., 4.]), .5)
    np.testing.assert_allclose(c[0], [1, .5, .25, .0625])
    np.testing.assert_allclose(correlation_matrix(np.arange(4.), 0), np.eye(4))


def test_adjusted_interval_covers_truth_when_errors_are_correlated():
    rng = np.random.default_rng(5)
    t = np.arange(61)*12/365.25
    chol = np.linalg.cholesky(correlation_matrix(t, .6))
    hits = {"formal": 0, "adjusted": 0}
    for _ in range(150):
        fit = fit_trend(t, -5*t+chol@rng.normal(size=61), np.ones(61))
        for name in hits:
            low, high = fit[f"{name}_95_percent_interval"]
            hits[name] += low <= -5 <= high
    assert hits["formal"]/150 < .85
    assert hits["adjusted"]/150 > .88


def test_adjusted_interval_never_narrower_and_keeps_velocity():
    rng = np.random.default_rng(6)
    t = np.linspace(0, 3, 60)
    fit = fit_trend(t, 2*t+rng.normal(0, .2, 60), np.ones(60))
    assert fit["adjusted_sigma_velocity"] >= fit["formal_sigma_velocity"]
    assert np.mean(fit["adjusted_95_percent_interval"]) == pytest.approx(fit["velocity_mm_per_year"])


def test_real_egms_points_match_published_velocity_difference(tmp_path):
    """slope_east and the reference have EGMS velocities of -1.2 and 1.0 mm/year (rounded to 0.1)."""
    csv = Path(__file__).parents[1] / "examples/ancona/descending/input.csv"
    r = run(csv, "reference", tmp_path, min_coherence=.8, seasonal=True)
    assert r["points"]["slope_east"]["velocity_mm_per_year"] == pytest.approx(-1.2-1.0, abs=.15)
