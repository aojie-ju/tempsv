<!-- README.md is generated from README.Rmd by knitr::knit(); edit README.Rmd. -->



# tempsv

[![R-CMD-check](https://github.com/aojie-ju/tempsv/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/aojie-ju/tempsv/actions/workflows/R-CMD-check.yaml)

tempsv fits the stochastic volatility model for daily temperature of
Alfonsi and Vadillo (2024) in R. It implements the paper's conditional
least squares estimators, downloads ERA5 temperatures from the Open-Meteo
API, and simulates the model. The simulated paths are the input for pricing
temperature derivatives such as heating degree day contracts.

## The model

Daily temperature is a seasonal mean plus a deviation that decays back to it,
and the variance of the deviation's shocks is itself random:

$$T_t = s(t) + \tilde T_t, \qquad d\tilde T_t = -\kappa\,\tilde T_t\,dt + \sqrt{\zeta_t}\,\big(\rho\,dW_t + \sqrt{1-\rho^2}\,dZ_t\big),$$

$$d\zeta_t = -K\big(\zeta_t - \sigma^2(t)\big)\,dt + \eta\sqrt{\zeta_t}\,dW_t,$$

where $s(t) = \alpha_0 + \beta_0 t + \alpha_1 \sin(\xi t) + \beta_1 \cos(\xi t)$,
$\sigma^2(t) = \gamma_0 + \sum_{k=1}^{2} \big(\gamma_k \sin(k\xi t) + \delta_k \cos(k\xi t)\big)$,
$\xi = 2\pi/365$, and $t$ counts days.

| Parameter | Meaning |
|---|---|
| $\alpha_0, \beta_0$ | level and warming trend (°C per day) of the seasonal mean |
| $\alpha_1, \beta_1$ | annual cycle of the seasonal mean |
| $\kappa$ | speed at which temperature returns to its seasonal mean (per day) |
| $\gamma_0, \gamma_k, \delta_k$ | level and seasonal cycle that the variance returns to (°C²) |
| $K$ | speed at which the variance returns to that level (per day) |
| $\eta^2$ | volatility of the variance |
| $\rho$ | correlation between temperature and variance shocks |

## Installation

```r
# install.packages("remotes")
remotes::install_github("aojie-ju/tempsv")
```

## Example: Brussels

`fetch_era5_daily()` downloads daily ERA5 temperatures for a location. Here
it uses the coordinates of Brussels National airport, the station in the
paper. Forty-one years take about two minutes, because the free API allows
600 calls a minute and counts each two weeks of data as one call.


``` r
library(tempsv)
raw <- fetch_era5_daily(50.90, 4.53, "1980-01-01", "2020-12-31", timezone = "Europe/Brussels")
```



`prepare_daily()` takes the daily temperature as the average of the daily
maximum and minimum, removes 29 February so that every year has 365 days, and
counts days from 0. `fit_model_m()` runs the five estimation steps of the
paper's section 2.1.


``` r
daily <- prepare_daily(raw)
fit <- fit_model_m(daily, Q = 10)
fit
#> Model M fit (Alfonsi and Vadillo, 2024)
#> 14965 days, 1980-01-01 to 2020-12-31; realized variance over 10-day blocks (1496 blocks)
#> 
#> Temperature: s(t) = alpha0 + beta0 t + alpha1 sin(xi t) + beta1 cos(xi t); mean reversion kappa
#>   alpha0    beta0   alpha1    beta1    kappa 
#>     9.87 0.000116    -2.54     -7.1    0.206 
#> 
#> Variance level: sigma2(t) = gamma0 + sum_k gamma_k sin(k xi t) + delta_k cos(k xi t); mean reversion K
#> gamma0 gamma1 gamma2 delta1 delta2      K 
#>   4.82  0.226 -0.473  0.583  0.405  0.356 
#> 
#> Volatility of variance eta2 and correlation rho
#>   eta2    rho 
#>   0.99 0.0267
```

`simulate_model_m()` draws paths from the fitted model. The example
simulates January 2021, which the fit has not seen, and compares the
simulated heating degree days (the sum of $\max(18 - T, 0)$ over the month)
with the ERA5 value.


``` r
set.seed(1)
sim <- simulate_model_m(coef(fit), n_days = 31, n_paths = 10000,
                        t0 = max(daily$t), temp0 = tail(daily$temp, 1))
hdd <- colSums(pmax(18 - sim$temp[-1, ], 0))
quantile(hdd, c(0.05, 0.5, 0.95))
#>       5%      50%      95% 
#> 342.7968 435.1150 527.8019
```



The observed value for January 2021 was 452 degree days,
higher than 62% of the simulated values.

## Results



Estimates for 1980–2020 with $Q = 10$. The paper's Brussels estimates (its
Tables 2, 3, 5 and 6) come from airport station data supplied by Speedwell;
the ERA5 values are averages over a grid cell about 28 km wide.



|Parameter | Brussels, paper (station)| Brussels, ERA5| Tokyo, ERA5|
|:---------|-------------------------:|--------------:|-----------:|
|alpha0    |                     9.746|          9.870|      14.916|
|beta0     |                  1.20e-04|       1.16e-04|    1.13e-04|
|alpha1    |                    -3.467|         -2.535|      -5.043|
|beta1     |                    -6.761|         -7.101|      -9.770|
|kappa     |                     0.195|          0.206|       0.371|
|gamma0    |                     4.490|          4.819|       4.654|
|gamma1    |                     0.266|          0.226|       1.069|
|gamma2    |                    -0.337|         -0.473|       0.104|
|delta1    |                     0.298|          0.583|       1.014|
|delta2    |                     0.431|          0.405|      -0.719|
|K         |                     0.255|          0.356|       0.244|
|eta2      |                     0.713|          0.990|       0.754|
|rho       |                    -0.014|          0.027|       0.107|



For Brussels the temperature parameters agree closely. The mean reversion
$\kappa$ is 0.206 against
0.195, the warming trend is
0.42 °C per decade against
0.44, and the amplitude of the annual
cycle is 7.54 °C against
7.60. The timing of the cycle differs (see the
notes below). The variance parameters have the paper's signs and magnitudes
but larger $K$ and $\eta^2$; these are the parameters the paper finds hardest
to estimate, because the variance is not observed. Tokyo's temperature
returns to its seasonal mean faster than Brussels' ($\kappa$ of
0.37 against
0.21), and its variance has a stronger
annual cycle.

The realized variance over each 10-day block (points) and the fitted
seasonal level $\sigma^2(t)$ (line), by day of the year:

![plot of chunk variance](man/figures/README-variance-1.png)

## How the estimates are checked

The tests in `tests/testthat` check each step separately:

* The closed forms behind the estimators (the conditional mean, variance and
  covariance of the model over one step) agree with numerical integration of
  their definitions to a relative error below $10^{-8}$.
* When the variance is observed directly in a simulation, the estimators
  recover all thirteen parameters within sampling error.
* With the realized variance, the estimates of $K$ reproduce the paper's
  simulation study (its section 2.2.3):





|  Q| K, paper| K, tempsv| eta2, paper| eta2, tempsv|
|--:|--------:|---------:|-----------:|------------:|
|  2|    1.042|     1.043|      10.652|       14.441|
|  5|    0.401|     0.398|       1.921|        2.652|
| 10|    0.228|     0.234|       0.599|        0.890|



Each row is the median over 40 simulated 41-year series with Brussels
parameters (true $K = 0.255$, $\eta^2 = 0.713$). Noise in the realized
variance pushes both estimates up when $Q$ is small, and averaging over the
block pulls them down when $Q$ is large. For $\eta^2$ this implementation
gives about 1.4 times the paper's values at every $Q$. Its estimator matches
the closed form and recovers $\eta^2$ when the variance is observed, and the
paper's code is not public, so the source of the gap is open.

Run the tests with `testthat::test_local()` or `devtools::test()`.

## Notes on the implementation

* **Daily temperature.** The default is $(T_{max} + T_{min})/2$ in local time,
  the definition in the paper and in temperature derivative contracts;
  `prepare_daily(temperature = "mean")` uses the mean of the hourly values.
* **Time index.** After 29 February is removed, $t$ counts observations, so
  each year has exactly 365 steps and the annual cycle stays aligned with the
  calendar. Counting calendar days instead lets the cycle drift by a day in
  every leap year: on Brussels 1980–2020 the coldest point of $s(t)$ moves
  from about 20 January to about 26 January, near the paper's 28 January.
* **Covariance weights.** In the paper's eq. (49), the term $\phi''_0$
  inside the brackets $(A''_k - \phi''_0)$ must not include the factor
  $\eta$ used in its definition; the closed form here follows the integral
  and is tested against it.
* **Simulation.** `simulate_model_m()` uses the paper's second-order scheme
  (its eq. 28), which needs $K\sigma^2(t) \ge \eta^2/4$.

The changes from my original 2025 scripts are listed in [NEWS.md](NEWS.md).

## Background

This package grew out of my part of a five-person team project on pricing
weather derivatives at the Illinois Risk Lab (IRisk Lab), University of
Illinois, in spring 2025 (instructor: Prof. Tolulope Fadina). I wrote the
model calibration in R Markdown then and ran it for all 13 cities in the
team's report; this package rewrites it as tested functions and corrects the
errors listed in NEWS.md. The team's report and pricing work are not part of
this repository.

## Data

Temperatures are ERA5 reanalysis data (Hersbach et al., 2023) from the
Copernicus Climate Change Service, served by the Open-Meteo Historical
Weather API (Zippenfenig, 2023) under the CC BY 4.0 licence. The free API is
for non-commercial use. The repository contains no data.

## References

Alfonsi, A. and Vadillo, N. (2024). A stochastic volatility model for the
valuation of temperature derivatives. *IMA Journal of Management
Mathematics*. Preprint: [arXiv:2209.05918](https://doi.org/10.48550/arXiv.2209.05918).

Hersbach, H., Bell, B., Berrisford, P., et al. (2023). ERA5 hourly data on
single levels from 1940 to present. ECMWF, Copernicus Climate Change Service.
<https://doi.org/10.24381/cds.adbb2d47>

Zippenfenig, P. (2023). Open-Meteo.com Weather API. Zenodo.
<https://doi.org/10.5281/zenodo.7970649>
