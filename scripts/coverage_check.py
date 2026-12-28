"""Monte Carlo check: how often do the 95% velocity intervals contain the true velocity?

Run: python scripts/coverage_check.py [--trials 1000]
"""
import argparse
import numpy as np
from insar_lab.analysis import correlation_matrix, fit_trend


def coverage(rho, trials, epochs=61, spacing_days=12, understated=1., seasonal=False, drop=0., seed=0):
    """Share of trials whose formal and adjusted intervals contain the true -5 mm/year.

    understated is the true noise divided by the sigma supplied to the fit.
    """
    rng = np.random.default_rng(seed)
    t_all = np.arange(epochs)*spacing_days/365.25
    chol = np.linalg.cholesky(correlation_matrix(t_all, rho))
    hits = np.zeros(2)
    for _ in range(trials):
        noise = understated*(chol@rng.normal(size=epochs))
        use = rng.random(epochs) >= drop
        t = t_all[use]
        y = -5*t+noise[use]
        if seasonal:
            y = y+3*np.sin(2*np.pi*t)
        fit = fit_trend(t, y, np.ones(len(t)), seasonal)
        for i, key in enumerate(("formal", "adjusted")):
            low, high = fit[f"{key}_95_percent_interval"]
            hits[i] += low <= -5 <= high
    return hits/trials


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--trials", type=int, default=1000)
    n = p.parse_args().trials
    cases = [("Independent", dict(rho=0)), ("rho 0.3", dict(rho=.3)), ("rho 0.6", dict(rho=.6)),
             ("rho 0.8", dict(rho=.8)), ("rho 0.6, 25% epochs missing", dict(rho=.6, drop=.25)),
             ("rho 0.6, seasonal model", dict(rho=.6, seasonal=True)),
             ("rho 0.6, 181 epochs", dict(rho=.6, epochs=181)),
             ("Independent, sigma understated 1.5x", dict(rho=0, understated=1.5))]
    print("| Simulated error | Formal | Adjusted |\n| --- | --- | --- |")
    for label, options in cases:
        formal, adjusted = coverage(trials=n, **options)
        print(f"| {label} | {formal:.0%} | {adjusted:.0%} |")
