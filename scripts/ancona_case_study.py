"""Real-data case study: EGMS Calibrated (L2b) time series over the Ancona landslide, Italy.

Needs the 'case' extra and a checkout of the repository that redistributes the EGMS crop:

  pip install -e '.[case]'
  git clone https://github.com/agent-engineering-studio/egms-client
  python scripts/ancona_case_study.py --data egms-client/benchmarks/data/ancona --output ancona-output
"""
import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
import pandas as pd
from insar_lab.analysis import fit_trend, reference_series, read_rows, run

TRACKS = ("ascending", "descending")
MIN_COHERENCE = .8
# Patches (lat, lon) chosen by eye from the velocity map; within each, the point with the
# MEDIAN velocity is used, not the fastest one.
PATCHES = {"slope_west": (43.6027, 13.4780), "slope_east": (43.6011, 13.4832),
           "coast_railway": (43.6076, 13.4730), "city_control": (43.6095, 13.4915)}
RADIUS_M = 80
CITY = dict(lat=(43.606, 43.612), lon=(13.488, 13.496))  # reference candidates


def load(folder, track):
    points = pd.read_parquet(folder / f"{track}.parquet").set_index("pid")
    series = pd.read_parquet(folder / f"{track}-series.parquet").set_index("pid")
    dates = [c for c in series.columns if c.isdigit()]
    return points.loc[series.index], series[dates].astype(float), pd.to_datetime(dates)


def choose_points(points):
    good = points[points.temporal_coherence >= MIN_COHERENCE]
    city = good[good.latitude.between(*CITY["lat"]) & good.longitude.between(*CITY["lon"])]
    typical = city[(city.mean_velocity-city.mean_velocity.median()).abs() <= .3]
    references = list(typical.sort_values("rmse_ts").index[:200:20])  # 10 candidates, quietest first
    chosen = {}
    for name, (lat, lon) in PATCHES.items():
        distance = np.hypot((good.latitude-lat)*111100, (good.longitude-lon)*111320*np.cos(np.radians(lat)))
        near = good[distance <= RADIUS_M].sort_values("mean_velocity")
        chosen[name] = (near.index[(len(near)-1)//2], len(near))
    return references, chosen


def write_csv(path, names, points, series, dates):
    rows = [(name, d.date().isoformat(), round(series.at[pid, c], 2), points.at[pid, "rmse_ts"],
             points.at[pid, "temporal_coherence"])
            for name, pid in names.items() for d, c in zip(dates, series.columns)]
    pd.DataFrame(rows, columns=["point_id", "date", "displacement_mm", "sigma_mm", "coherence"]
                 ).to_csv(path, index=False, float_format="%.2f")


def check_point(job):
    t, y, sigma, published, ref, ref_sigma = job
    whole = fit_trend(t, y, np.full(len(t), sigma), seasonal=True)
    result = [whole["velocity_mm_per_year"]-published, whole["residual_correlation"],
              whole["adjusted_sigma_velocity"]/whole["formal_sigma_velocity"]]
    for values, s in ((y, sigma), (y-ref, np.hypot(sigma, ref_sigma))):
        first, second = (fit_trend(t[m], values[m], np.full(m.sum(), s), seasonal=True)
                         for m in (t <= t[-1]/2, t > t[-1]/2))
        change = second["velocity_mm_per_year"]-first["velocity_mm_per_year"]
        result += [abs(change)/np.hypot(first[k], second[k])
                   for k in ("formal_sigma_velocity", "adjusted_sigma_velocity")]+[change]
    return result


def validate(points, series, dates, sample, reference):
    t = np.asarray((dates-dates[0]).days)/365.25
    good = points.index[points.temporal_coherence >= MIN_COHERENCE]
    ids = np.random.default_rng(47).choice(good, sample, replace=False)
    jobs = [(t, series.loc[i].to_numpy(), points.at[i, "rmse_ts"], points.at[i, "mean_velocity"],
             series.loc[reference].to_numpy(), points.at[reference, "rmse_ts"]) for i in ids]
    with ProcessPoolExecutor() as pool:
        r = np.array(list(pool.map(check_point, jobs, chunksize=10)))
    return {"n_points": sample,
            "velocity_minus_egms_mm_per_year": {"median_absolute": float(np.median(np.abs(r[:, 0]))),
                                                "max_absolute": float(np.abs(r[:, 0]).max())},
            "residual_correlation_quantiles_10_50_90": np.quantile(r[:, 1], [.1, .5, .9]).round(2).tolist(),
            "adjusted_over_formal_width_quantiles_10_50_90": np.quantile(r[:, 2], [.1, .5, .9]).round(2).tolist(),
            "first_vs_second_half_velocity_agrees_at_95_percent": {
                name: {"formal": float(np.mean(r[:, i] < 1.96)), "adjusted": float(np.mean(r[:, i+1] < 1.96)),
                       "median_absolute_change_mm_per_year": float(np.median(np.abs(r[:, i+2])))}
                for name, i in (("unreferenced", 3), ("referenced", 6))}}


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--data", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    p.add_argument("--sample", type=int, default=400, help="Points per track for the validation")
    a = p.parse_args()
    summary = {"source": json.loads((a.data / "source.json").read_text()), "tracks": {}}
    for track in TRACKS:
        points, series, dates = load(a.data, track)
        references, chosen = choose_points(points)
        out = a.output / track
        out.mkdir(parents=True, exist_ok=True)
        names = {"reference": references[0], **{k: v[0] for k, v in chosen.items()}}
        write_csv(out / "input.csv", names, points, series, dates)
        report = run(out / "input.csv", "reference", out, min_coherence=MIN_COHERENCE, seasonal=True)
        # Repeat with the other candidates: how much does the choice of reference matter?
        spread = {k: [] for k in chosen}
        rows = read_rows(out / "input.csv")
        for ref in references:
            alternative = {d.date(): [series.at[ref, c], points.at[ref, "rmse_ts"], points.at[ref, "temporal_coherence"]]
                           for d, c in zip(dates, series.columns)}
            for name in chosen:
                epochs, y, sigma = reference_series(rows[name], alternative, MIN_COHERENCE)
                t = np.array([(e-epochs[0]).days for e in epochs])/365.25
                spread[name].append(fit_trend(t, y, sigma, True)["velocity_mm_per_year"])
        summary["tracks"][track] = {
            "points_with_series": len(points), "epochs": len(dates),
            "period": [str(dates[0].date()), str(dates[-1].date())],
            "los_unit_vector_east_north_up": points[["los_east", "los_north", "los_up"]].median().round(3).tolist(),
            "reference_pid": references[0],
            "reference_published_velocity": float(points.at[references[0], "mean_velocity"]),
            "case_points": {k: {"pid": pid, "coherent_points_in_patch": n,
                                "latitude": float(points.at[pid, "latitude"]), "longitude": float(points.at[pid, "longitude"]),
                                "relative_velocity": round(report["points"][k]["velocity_mm_per_year"], 2),
                                "adjusted_95_percent_interval": np.round(report["points"][k]["adjusted_95_percent_interval"], 2).tolist(),
                                "range_over_10_references": [round(min(spread[k]), 2), round(max(spread[k]), 2)]}
                            for k, (pid, n) in chosen.items()},
            "validation": validate(points, series, dates, a.sample, references[0])}
    (a.output / "summary.json").write_text(json.dumps(summary, indent=2))
    plot_map(a.data, summary, a.output / "map.png")


def plot_map(folder, summary, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 2, figsize=(13, 5), sharex=True, sharey=True, layout="constrained")
    for ax, track in zip(axes, TRACKS):
        points, _, _ = load(folder, track)
        good = points[points.temporal_coherence >= MIN_COHERENCE]
        info = summary["tracks"][track]
        relative = good.mean_velocity-info["reference_published_velocity"]
        im = ax.scatter(good.longitude, good.latitude, c=relative, s=4, cmap="RdBu", vmin=-6, vmax=6)
        ref = points.loc[info["reference_pid"]]
        ax.plot(ref.longitude, ref.latitude, "k*", ms=13, label="reference")
        ax.legend(loc="upper left")
        for name, c in info["case_points"].items():
            ax.plot(c["longitude"], c["latitude"], "o", mfc="none", mec="k", ms=11)
            ax.annotate(name, (c["longitude"], c["latitude"]), xytext=(7, 9 if name == "city_control" else -13), textcoords="offset points", weight="bold")
        ax.set_title(f"{track.capitalize()} track")
        ax.set_aspect(1/np.cos(np.radians(43.6)))
        ax.ticklabel_format(useOffset=False)
        ax.tick_params(labelsize=8)
    fig.colorbar(im, ax=axes, label="LOS velocity relative to reference (mm/year)\nnegative = away from satellite", shrink=.8)
    fig.suptitle("Ancona landslide area: EGMS Calibrated velocities, 2020-2025")
    fig.supxlabel("Contains modified Copernicus Land Monitoring Service information (EGMS), © European Union.", fontsize=8)
    fig.savefig(path, dpi=130)
    plt.close(fig)


if __name__ == "__main__":
    main()
