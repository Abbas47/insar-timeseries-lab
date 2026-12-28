# Case study: Ancona landslide, Italy

A test of the code on real Sentinel-1 displacement series, not a hazard assessment.

## Data

- **Product:** EGMS Calibrated (L2b), release 2020-2025, one burst per direction: `EGMS_L2b_117_0256_IW3_VV_2020_2025_1` (ascending) and `EGMS_L2b_022_0816_IW2_VV_2020_2025_1` (descending).
- **Area:** 16,608 points with series within 1.5 km of 43.607 N, 13.478 E. 195 ascending and 203 descending epochs, 4 December 2020 to 26 November 2025.
- **Obtained from:** the crop redistributed in [egms-client](https://github.com/agent-engineering-studio/egms-client) (commit `1e332d8`), not downloaded from the EGMS portal directly.
- **Credit:** contains modified Copernicus Land Monitoring Service information (EGMS), © European Union.

The landslide is large and deep-seated, and was reactivated on 13 December 1982 ([A new appraisal of the Ancona landslide](https://www.lyellcollection.org/doi/full/10.1144/qjegh2013-028)).

## Choices

- Points need a temporal coherence of at least 0.8. EGMS gives one value per point, so this filters points, not epochs.
- `sigma_mm` is the EGMS `rmse_ts` of each point, used for every epoch.
- The reference is a quiet city point whose velocity is typical of the city. This removes the regional motion, which has opposite signs on the two tracks. Its stability is assumed, not verified.
- The four patches were picked by eye from the velocity map. Within each, the point with the median velocity is used, not the fastest.

## Results

Line-of-sight velocity relative to the reference, in mm/year. Negative is away from the satellite. "Range" is the spread over 10 different city references.

| Patch | Ascending (adjusted 95%) | Range | Descending (adjusted 95%) | Range |
| --- | --- | --- | --- | --- |
| slope_west | -1.28 (-1.56 to -1.01) | -1.76 to -1.28 | -1.03 (-1.61 to -0.45) | -1.37 to -0.88 |
| slope_east | -1.66 (-1.91 to -1.40) | -2.13 to -1.66 | -2.28 (-2.42 to -2.14) | -2.63 to -2.11 |
| coast_railway | 0.28 (-0.02 to 0.57) | -0.23 to 0.28 | 0.41 (-0.04 to 0.85) | 0.07 to 0.59 |
| city_control | -0.13 (-0.55 to 0.29) | -0.60 to -0.13 | -0.02 (-0.24 to 0.21) | -0.36 to 0.16 |

Both slope patches move away from the satellite on both tracks. The tracks look from opposite sides, so this suggests a downward component. The coast and the control patch show no clear motion.

![Descending series](descending/preview.png)

## Checks

400 random coherent points per track:

| Check | Ascending | Descending |
| --- | --- | --- |
| Median difference from EGMS published velocity | 0.03 mm/year | 0.03 mm/year |
| Largest difference | 0.14 mm/year | 0.56 mm/year |
| Median residual correlation between epochs | 0.20 | 0.45 |
| Median width, adjusted / formal interval | 1.56 | 1.57 |
| First and second half agree at 95%, formal | 51% | 45% |
| First and second half agree at 95%, adjusted | 63% | 57% |

The first check shows that the fit is implemented correctly. It is not independent validation, because both velocities come from the same series.

The last two rows are the important ones. With steady motion and correct intervals, about 95% should agree. The correlation-aware interval helps but is still too narrow, because velocities changed by a median of 0.7 to 0.8 mm/year between the halves. This test cannot separate real change in ground motion from slow residual errors. Treat the velocities as averages for 2020-2025, not as long-term rates.

## Limits

- **North-south motion is almost invisible.** The north component of the line of sight is about -0.10 to -0.12, so a landslide moving towards the coast in the north can be much faster than these values suggest.
- No GNSS, levelling or inclinometer comparison was made.
- Changing the reference moves the velocities by up to about 0.5 mm/year, often more than the interval width.

## Reproduce

```bash
pip install -e '.[case]'
git clone https://github.com/agent-engineering-studio/egms-client
python scripts/ancona_case_study.py --data egms-client/benchmarks/data/ancona --output ancona-output
```
