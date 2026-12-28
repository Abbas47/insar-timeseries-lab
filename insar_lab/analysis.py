from collections import defaultdict
from datetime import date, timedelta
from pathlib import Path
import csv as csvlib
import json
import numpy as np

FIELDS = ["point_id", "date", "displacement_mm", "sigma_mm", "coherence"]


def design(t, seasonal=False):
    columns = [np.ones_like(t), t]
    if seasonal:
        columns += [np.sin(2*np.pi*t), np.cos(2*np.pi*t)]
    return np.column_stack(columns)


def correlation_matrix(t, rho):
    """Exponential (continuous AR(1)) correlation; rho applies at the median epoch spacing.

    Actual time separations are used, so dropped or irregular epochs are handled.
    """
    lag = np.abs(t[:, None]-t[None, :])/np.median(np.diff(np.sort(t)))
    return np.where(lag == 0, 1., float(rho)**lag)


def estimate_correlation(a, b, t, grid=np.linspace(0, .95, 96)):
    """Restricted maximum likelihood (REML) estimate of rho and the variance factor.

    a and b are the design matrix and observations already divided by sigma. REML
    accounts for the fitted parameters, which bias a plain residual lag-1 estimate low.
    """
    n, k = a.shape
    best = None
    for rho in grid:
        try:
            chol = np.linalg.cholesky(correlation_matrix(t, rho))
        except np.linalg.LinAlgError:
            continue
        aw, bw = np.linalg.solve(chol, a), np.linalg.solve(chol, b)
        beta = np.linalg.lstsq(aw, bw, rcond=None)[0]
        factor = float(np.sum((bw-aw@beta)**2)/(n-k))
        score = -.5*((n-k)*np.log(max(factor, 1e-300)) + 2*np.log(np.diag(chol)).sum()
                     + np.linalg.slogdet(aw.T@aw)[1])
        if best is None or score > best[0]:
            best = (score, float(rho), factor)
    return best[1], best[2]


def fit_trend(t, displacement, sigma, seasonal=False, clip_sigma=4.):
    t, y, sigma = (np.asarray(a, dtype=float) for a in (t, displacement, sigma))
    if t.ndim != 1 or t.shape != y.shape or y.shape != sigma.shape:
        raise ValueError("Time, displacement and uncertainty must be paired 1D arrays")
    if not np.isfinite(np.concatenate((t, y, sigma))).all() or np.any(sigma <= 0):
        raise ValueError("All values finite; uncertainty strictly positive")
    x = design(t, seasonal)
    if len(t) < x.shape[1]+3 or np.ptp(t) < (1.5 if seasonal else .5):
        raise ValueError("Need >= parameters+3 epochs and >=0.5 years (1.5 with seasonality)")
    keep = np.ones(len(t), dtype=bool)
    for _ in range(4):
        a = x[keep]/sigma[keep, None]
        b = y[keep]/sigma[keep]
        beta, _, rank, _ = np.linalg.lstsq(a, b, rcond=None)
        if rank != x.shape[1]:
            raise ValueError("Rank-deficient temporal sampling")
        residual = y-x@beta
        candidate = keep & (np.abs(residual)/sigma <= clip_sigma)
        if np.array_equal(candidate, keep):
            break
        if candidate.sum() < x.shape[1]+3:
            raise ValueError("Too few observations after outlier filtering")
        keep = candidate
    a = x[keep]/sigma[keep, None]
    if np.ptp(t[keep]) < (1.5 if seasonal else .5):
        raise ValueError("Insufficient time span after outlier filtering")
    beta, _, rank, _ = np.linalg.lstsq(a, y[keep]/sigma[keep], rcond=None)
    if rank != x.shape[1]:
        raise ValueError("Rank-deficient filtered sampling")
    covariance = np.linalg.inv(a.T@a)
    fitted = x@beta
    residual = y-fitted
    slope_sigma = float(np.sqrt(covariance[1, 1]))
    # Same velocity estimate; its variance is recomputed for correlated errors (sandwich form).
    rho, factor = estimate_correlation(a, y[keep]/sigma[keep], t[keep])
    middle = a.T@correlation_matrix(t[keep], rho)@a
    # The factor never shrinks the supplied sigmas, only inflates them.
    adjusted = float(np.sqrt((covariance@middle@covariance)[1, 1]*max(1., factor)))
    adjusted = max(adjusted, slope_sigma)
    return {"velocity_mm_per_year": float(beta[1]), "formal_sigma_velocity": slope_sigma,
            "formal_95_percent_interval": [float(beta[1]-1.96*slope_sigma), float(beta[1]+1.96*slope_sigma)],
            "adjusted_sigma_velocity": adjusted,
            "adjusted_95_percent_interval": [float(beta[1]-1.96*adjusted), float(beta[1]+1.96*adjusted)],
            "residual_correlation": rho, "variance_factor": factor,
            "seasonal_amplitude_mm": float(np.hypot(beta[2], beta[3])) if seasonal else None,
            "intercept_mm": float(beta[0]), "rmse_inlier_mm": float(np.sqrt(np.mean(residual[keep]**2))),
            "n_used": int(keep.sum()), "n_outliers": int((~keep).sum()),
            "span_years": float(np.ptp(t[keep])), "keep": keep, "fitted": fitted, "residual": residual}


def read_rows(path):
    points = defaultdict(dict)
    with open(path, newline="") as file:
        reader = csvlib.DictReader(file)
        if not set(FIELDS).issubset(reader.fieldnames or []):
            raise ValueError("CSV requires: " + ", ".join(FIELDS))
        for line, row in enumerate(reader, start=2):
            point = row["point_id"].strip()
            epoch = date.fromisoformat(row["date"])
            values = [float(row[k]) for k in FIELDS[2:]]
            if not point or not np.isfinite(values).all() or values[1] <= 0 or not 0 <= values[2] <= 1:
                raise ValueError(f"Invalid point, uncertainty or coherence at CSV line {line}")
            if epoch in points[point]:
                raise ValueError(f"Duplicate point/date at line {line}")
            points[point][epoch] = values
    return points


def reference_series(point, reference, min_coherence):
    epochs, values, sigma = [], [], []
    for epoch in sorted(set(point) & set(reference)):
        p, r = point[epoch], reference[epoch]
        if min(p[2], r[2]) >= min_coherence:
            epochs.append(epoch)
            values.append(p[0]-r[0])
            sigma.append(np.hypot(p[1], r[1]))
    return epochs, np.asarray(values), np.asarray(sigma)


def run(csv, reference, output, min_coherence=.6, seasonal=False, synthetic=False):
    if not 0 <= min_coherence <= 1:
        raise ValueError("Coherence threshold must be in [0,1]")
    out = Path(output)
    out.mkdir(parents=True, exist_ok=True)
    if (out / "report.json").exists():
        raise FileExistsError("Choose a fresh output directory")
    points = read_rows(csv)
    if reference not in points:
        raise ValueError("Reference point not present")
    fits, skipped, plot_data, rows = {}, {}, {}, []
    for point, observations in points.items():
        if point == reference:
            continue
        epochs, values, sigma = reference_series(observations, points[reference], min_coherence)
        if not epochs:
            skipped[point] = "No matching epochs passing quality thresholds"
            continue
        t = np.array([(d-epochs[0]).days/365.25 for d in epochs])
        try:
            fit = fit_trend(t, values, sigma, seasonal)
        except ValueError as error:
            skipped[point] = str(error)
            continue
        fits[point] = {k: v for k, v in fit.items() if k not in ("keep", "fitted", "residual")}
        fits[point]["n_input"] = len(observations)
        fits[point]["n_unmatched_or_low_quality"] = len(observations)-len(epochs)
        fits[point]["origin_date"] = epochs[0].isoformat()
        plot_data[point] = (epochs, values, sigma, fit)
        for i, epoch in enumerate(epochs):
            rows.append([point, epoch.isoformat(), values[i], sigma[i], bool(fit["keep"][i]), fit["fitted"][i], fit["residual"][i]])
    if not fits:
        raise ValueError("No point has enough valid observations: " + json.dumps(skipped))
    with open(out / "analysed-series.csv", "w", newline="") as file:
        writer = csvlib.writer(file)
        writer.writerow(["point_id", "date", "referenced_los_mm", "sigma_mm", "inlier", "fitted_mm", "residual_mm"])
        writer.writerows(rows)
    report = {"synthetic": synthetic, "source_csv": str(csv), "reference": reference,
              "min_coherence": min_coherence, "annual_seasonality": seasonal,
              "sign_convention": "Preserved from input; positive/negative LOS is NOT interpreted as vertical uplift/subsidence",
              "points": fits, "skipped": skipped,
              "limitations": ["Existing displacement product analysis only: no SAR focusing, interferometry or unwrapping",
                              "Reference stability is an assumption; results are relative to that point",
                              "Formal intervals assume supplied independent Gaussian epoch errors and zero point/reference covariance",
                              "Adjusted intervals add an exponential temporal correlation estimated from residuals; strong correlation in short records is underestimated",
                              "Velocity intervals assume steady motion; they do not cover acceleration or change within the record",
                              "Spatially correlated atmosphere and reference-point motion are not modelled",
                              "Outlier clipping makes intervals conditional on selected inliers",
                              "Points sharing a reference have correlated errors; no independent ground validation supplied"]}
    (out / "report.json").write_text(json.dumps(report, indent=2, allow_nan=False))
    plot(plot_data, out, synthetic)
    return report


def plot(data, out, synthetic):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(len(data), 1, figsize=(9, 3*len(data)), squeeze=False)
    for ax, (point, (epochs, values, sigma, fit)) in zip(axes.flat, data.items()):
        keep = fit["keep"]
        dates = np.array(epochs)
        ax.errorbar(dates[keep], values[keep], yerr=sigma[keep], fmt=".", color="#2563eb", alpha=.7, label="Retained ±1σ")
        ax.scatter(dates[~keep], values[~keep], marker="x", color="#dc2626", label="Flagged outlier")
        ax.plot(epochs, fit["fitted"], color="#0d9488", label="Trend + annual cycle" if fit["seasonal_amplitude_mm"] is not None else "Trend")
        ax.set_title(f"{point}: relative LOS velocity {fit['velocity_mm_per_year']:.2f} ± {1.96*fit['adjusted_sigma_velocity']:.2f} mm/year (adjusted 95%)")
        ax.set_ylabel("Relative LOS (mm)")
        ax.legend(fontsize=8)
        ax.grid(alpha=.2)
    fig.suptitle("SYNTHETIC displacement — not observed infrastructure motion" if synthetic else "Existing InSAR product analysis")
    fig.tight_layout()
    fig.savefig(out / "preview.png", dpi=140)
    plt.close(fig)


def demo(output="demo-output"):
    out = Path(output)
    if (out / "report.json").exists():
        raise FileExistsError("Choose a fresh output directory")
    out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(47)
    rows = []
    for i in range(61):
        epoch = date(2022, 1, 1)+timedelta(days=18*i)
        t = 18*i/365.25
        common = 2*np.sin(2*np.pi*t/1.7)
        for point, velocity in (("reference", 0), ("asset_A", -8), ("asset_B", -2)):
            displacement = common + velocity*t + (3*np.sin(2*np.pi*t) if point != "reference" else 0) + rng.normal(0, .6)
            if point == "asset_A" and i == 28:
                displacement += 20
            coherence = .3 if point == "asset_B" and i % 7 == 0 else .9
            rows.append([point, epoch.isoformat(), displacement, .6, coherence])
    path = out / "synthetic-input.csv"
    with open(path, "w", newline="") as file:
        writer = csvlib.writer(file)
        writer.writerow(FIELDS)
        writer.writerows(rows)
    report = run(path, "reference", out, seasonal=True, synthetic=True)
    (out / "synthetic-ground-truth.json").write_text(json.dumps({"asset_A_mm_per_year": -8, "asset_B_mm_per_year": -2,
         "note": "Simulation parameters, not measured field velocities"}, indent=2))
    return report
