import numpy as np
import pytest
from datetime import date
from insar_lab.analysis import fit_trend, reference_series, read_rows, demo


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
