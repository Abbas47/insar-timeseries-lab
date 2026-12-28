# InSAR LOS time-series analysis lab

[![Tests](https://github.com/Abbas47/insar-timeseries-lab/actions/workflows/tests.yml/badge.svg)](https://github.com/Abbas47/insar-timeseries-lab/actions/workflows/tests.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

**Analyse an existing displacement product: quality filtering, stable-point referencing, weighted trend/seasonal fitting and explicit uncertainty assumptions.** This does not generate interferograms or process raw SAR imagery.

![Synthetic LOS displacement time series](examples/synthetic/preview.png)

## Tested on real data: the Ancona landslide

The code was run on European Ground Motion Service (EGMS) Sentinel-1 series over the Ancona landslide in Italy, December 2020 to November 2025. See the [full case study](examples/ancona/README.md).

![EGMS velocities around the Ancona landslide](examples/ancona/map.png)

- For 800 points, fitted velocities match the EGMS published values with a median difference of 0.03 mm/year.
- Two slope patches move away from the satellite on both tracks, at 1.0 to 2.3 mm/year relative to the city.
- **The intervals are too narrow for real motion that is not steady.** Velocities from the first and second half of the record agree within the adjusted 95% intervals for only 57 to 63% of points (45 to 51% with the formal intervals).

## Quick start

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -e '.[dev]'
python -m insar_lab demo --output demo-output
python -m pytest -q
```

The deterministic simulation contains two moving points, a reference point, common-mode displacement, annual cycles, noise, a gross outlier and low-quality epochs. Its known relative velocities are −8 and −2 mm/year. The generated ground-truth file is a simulation specification, not field validation.

## Analyse a displacement CSV

```csv
point_id,date,displacement_mm,sigma_mm,coherence
reference,2022-01-01,0.4,0.6,0.92
asset_A,2022-01-01,-0.8,0.8,0.87
```

Supply enough epochs: at least five for a linear fit and seven for an annual model, spanning at least 0.5 and 1.5 years respectively. The tiny CSV above only illustrates the schema; it is not enough to fit. Dates use ISO `YYYY-MM-DD`. Sigma is a positive per-observation uncertainty in mm. Coherence must be in `[0,1]`; provider quality measures that are not coherence need an explicit justified conversion, not relabelling.

```bash
python -m insar_lab run --csv data/displacement.csv \
  --reference stable_point --min-coherence 0.6 --seasonal --output run-output
```

`--seasonal` adds annual sine and cosine terms. Omit it for a linear model. Missing reference epochs are dropped, not interpolated. A reference failing the coherence threshold excludes the epoch for the target point as well.

## Methods and assumptions

```mermaid
flowchart LR
 A[Existing LOS displacement CSV] --> B[Schema / duplicate checks]
 B --> C[Matching epochs + quality filter]
 C --> D[Subtract reference; propagate sigma]
 D --> E[Weighted fit + residual clipping]
 E --> F[Residual correlation estimate]
 F --> G[Velocity / formal and adjusted intervals / residuals]
```

The fit uses years of 365.25 days from the first retained epoch. The model is an intercept plus linear velocity, optionally annual sine/cosine. Weighted least squares uses `1 / sigma²`. Reference subtraction uses `sqrt(sigma_point² + sigma_reference²)`, assuming zero covariance. Up to four iterations remove residuals exceeding four supplied standard deviations.

### Velocity uncertainty

Two 95% intervals are reported for the same velocity estimate:

- **Formal** (`formal_95_percent_interval`): 1.96 times the slope standard error from the inverse weighted normal matrix. It assumes the supplied errors are independent and Gaussian.
- **Adjusted** (`adjusted_95_percent_interval`): allows for errors that are correlated in time, as residual atmosphere and unmodelled motion often are. An exponential correlation and a variance factor are estimated from the residuals by restricted maximum likelihood, and the slope variance is recomputed with them. It is never narrower than the formal interval. Prefer this one when reporting a velocity, and state the period: both intervals assume steady motion.

How often each interval contained the true velocity in 1000 simulated series (61 epochs, 12 days apart, unless stated; rho is the correlation between consecutive epochs):

| Simulated error | Formal | Adjusted |
| --- | --- | --- |
| Independent | 95% | 96% |
| rho 0.3 | 85% | 95% |
| rho 0.6 | 70% | 95% |
| rho 0.8 | 56% | 93% |
| rho 0.6, 25% epochs missing | 76% | 94% |
| rho 0.6, seasonal model | 69% | 94% |
| rho 0.6, 181 epochs | 69% | 94% |
| Independent, sigma understated 1.5x | 81% | 94% |

Reproduce with `python scripts/coverage_check.py` (a few minutes). The simulated errors follow the same correlation model that the fit assumes, so this table is a best case. The [real-data test](examples/ancona/README.md) shows lower agreement. Neither interval covers reference instability or spatially correlated atmosphere, and both are conditional on the retained observations. Points sharing a reference have correlated errors.

Outputs: `report.json`, epoch-level `analysed-series.csv`, trend plots and (for the demo) input fixtures and known simulation velocities. Skipped points include an explanation. Tests recover known trends and annual amplitude, check outlier rejection, interval coverage under correlated errors, reference uncertainty propagation and duplicate rejection.

## Interpretation boundaries

Input sign convention is preserved. Negative LOS displacement must not automatically be described as subsidence: interpreting vertical motion needs viewing geometry and additional assumptions or observations. The implementation does not estimate 3D motion, unwrap phase, correct atmospheric delay or validate against GNSS/levelling. Stability of the chosen reference is a scientific assumption that needs external support.

For another case study, document product provider, acquisition period, orbit/viewing geometry, LOS sign, quality metric and licence. Add independent measurements and error analysis before claiming measured infrastructure deformation accuracy.

See [development and provenance](DEVELOPMENT.md). Code and synthetic fixtures: MIT; `examples/ancona` contains modified Copernicus Land Monitoring Service information (EGMS), © European Union; external displacement products retain their source licences.

## Verification

The workflow above runs tests and the synthetic demo on Python 3.11 and 3.12;
check the badge or Actions tab for the current result. Outputs in
`examples/synthetic` use simulated inputs; those in `examples/ancona` use real EGMS data.
