# tempsv 0.1.0

First release. The package rewrites the R Markdown calibration scripts I wrote
in April 2025 (one per city) as documented, tested functions. The changes
from those scripts are below. The effects quoted are for ERA5 data for
1980–2020, with the scripts' own data definition unless stated.

## Data

* Temperatures come from `fetch_era5_daily()` (ERA5 through the Open-Meteo
  API) instead of CSV files on disk.
* The daily temperature is now `(Tmax + Tmin) / 2`, the definition in the
  paper and in temperature derivative contracts. The scripts used the mean of
  the 24 hourly values; `prepare_daily(temperature = "mean")` keeps that
  option. Together with removing 29 February (below), this raises Tokyo's
  `kappa` from 0.336 to 0.371; for Brussels the change is small (0.200 to
  0.206).
* Days are local calendar days. The scripts read ERA5's UTC timestamps in the
  computer's own time zone, so where a day began depended on that setting.
* 29 February is removed, as in the paper, so that each year has 365 steps
  and the 365-day seasonal terms stay aligned with the calendar. With it kept,
  the cycle drifts by a day every leap year; for Brussels the fitted coldest
  point of `s(t)` moves from about 26 January to about 20 January once it is
  removed.

## Estimation

* **Realized variance blocks** (`realized_variance()`). Block `i` now uses the
  `Q` one-day increments from day `iQ` to day `(i+1)Q`, divides by `Q`, and is
  dated at day `iQ` (paper, eq. 8). The scripts had three versions. The first
  Tokyo script used `Q - 1` increments inside each block and skipped the
  increment between blocks. The Brussels script used `Q` increments but dated
  each block `Q` days late, which shifts the estimated seasonal variance
  `sigma2(t)` by about 10 days, and its first block contained an increment of
  a day with itself. For Brussels, `gamma1` changes from 0.406 to 0.185,
  `gamma2` from -0.180 to -0.513, `delta2` from 0.911 to 0.775 and `K` from
  0.381 to 0.355.
* **eta^2** (`fit_eta2()`). The conditional-variance weights now use the
  block length of `Q` days. The scripts used one day (the `Q` argument was
  unused), which roughly halved the weights and inflated `eta2`. For
  Brussels, one-day weights give 1.65 instead of 0.99 with everything else
  unchanged. The scripts as a whole gave 1.73 against the package's 1.02 on
  the same data (Tokyo: 1.67 against 0.78).
* **rho** (`fit_rho()`). The temperature residual is now the `Q`-day-ahead
  residual at each block start, so it covers the same days as the variance
  residual it is multiplied with (paper, eq. 16). The scripts paired the first
  `I - 1` one-day residuals of the whole series with the block residuals. The
  weights now use `eta` instead of `eta^2`, and their seasonal terms follow the
  integral behind the paper's eq. (49). `rho` moves from -0.006 to 0.014 for
  Brussels and from 0.005 to 0.119 for Tokyo.
* `fit_temperature()` and `fit_volatility()` stop with an explanation when an
  estimated autoregressive coefficient falls outside (0, 1), instead of
  returning `NaN`.

## Checks

* Closed forms for the conditional mean, variance and covariance are tested
  against numerical integration.
* Simulation tests recover the parameters when the variance is observed, and
  reproduce the paper's simulation results for `K` (its Table 9). For `eta2`
  the same simulations give about 1.4 times the paper's Table 10 values.
* `R CMD check` runs on Linux and Windows through GitHub Actions.
