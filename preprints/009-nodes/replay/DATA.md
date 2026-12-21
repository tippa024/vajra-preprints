# Lunar data and replay scope

## Reduced laser ranges

The DE440 reduction uses 16,117 training normal points from 7 April 2006 to 21 December 2024 ([Paris Observatory Lunar Analysis Center](https://polac.obspm.fr/llrdatae2.html), OGRA0924 and OAPO0624). Evaluation uses 1,361 points from 3 February 2025 to 17 July 2026, comprising 1,159 from Grasse and 202 from Apache Point ([EUROLAS Data Center](https://edc.dgfi.tum.de/en/satellites/), ILRS and contributing stations). The evaluation is retrospective. The orbital perturbations use [DE421](https://ssd.jpl.nasa.gov/planets/eph_export.html) directions and the mean ecliptic of date.

`scores.npz` contains seven arrays. Each design uses the same evaluation row order.

| Keys | Shape and dtype | Meaning |
|---|---|---|
| `time` | (1361,) datetime64[M] | Evaluation month. Seven quarters starting 2025 Q1 have 384, 151, 200, 287, 197, 116 and 26 points. |
| `B+`, `rich`, `wider` | (1361, 5) float64 each | Designs with 48, 60 and 64 nuisance columns respectively. Each row holds the baseline residual e followed by four projected responses B, in one-way mm per unit coefficient for the responses. |
| `B+stat`, `richstat`, `widerstat` | (2,) float64 each | Training cross-products (bᵀWe, bᵀWb) in mm² for the first response b and frozen robust weights W. Their ratio gives the fitted coefficient. |

The axis rotates from the ascending node R towards z × R, with z ecliptic north. The response columns use 0°, 45°, 90° and 135° in that order. A positive unit uses +∇Ψ and κ₃ = 10⁻³³ m⁻¹ s⁻². Training fits remove nuisance contributions from both residuals and responses. The corrected residual is e − Bh. Positive gain means a decrease in unweighted squared error.

`witness.py` repeats the RMS comparisons, retrospective seven-quarter control and two exact rational certificates for the stored binary64 evaluation rows. The archive omits raw timings, individual training rows, nuisance matrices, orbit integrations and station paths. It cannot regenerate the reduction, refit the designs or replay the winding test.

## Synthetic 2027 tides

These tables use geocentric solar and lunar positions from DE421 with Skyfield. Longitudes are in degrees in the ecliptic of date. Signed errors are inferred minus reference, with angular differences wrapped to [−180°, 180°) before conversion to arcseconds.

| File under `tables/` | Contents |
|---|---|
| `daily.csv` | 365 UTC dates at midnight. Six probabilities at each of −3 and +3 hours. Suffixes 01, 02, 03, 12, 13, 23 denote yz−, xz−, xy−, xy+, xz+, yz+. Final fields give inferred and instantaneous reference ascending longitudes and signed error. |
| `frames.npz` | In daily row order, float64 solar unit vectors `early` and `late` of shape (365, 3) and `rotation` of shape (365, 3, 3) mapping inertial column vectors into the central ecliptic frame. |
| `swiss.json` | `tropical_deg` contains 365 comparison longitudes in daily order from the Swiss Ephemeris true node with the Moshier option. |
| `hourly.csv` | 27 crossing summaries. Inferred and reference UTC times rounded to seconds, inferred ascending and descending longitudes, errors in seconds and arcseconds computed before timestamp rounding, and reference crossing type. |
| `odd.csv` | The same 27 events by inferred UTC time. Solar plus lunar directional gradient in m⁻¹ s⁻², inferred label and reference label. Positive denotes ascending. |

`sky.py` decodes daily probabilities, resamples multinomial counts and checks the stored crossing errors and gradient signs. The original ephemeris files and hourly shear series are absent. The crossing search and gradient synthesis cannot be repeated from the summaries.
