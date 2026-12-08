# adf-monte-carlo
** ADF unit root test: size and power in small samples (Monte Carlo) **


![ADF rejection rates](adf_mc_plot.png)
**Question: How reliable is the Augmented Dickey-Fuller (ADF) test when the sample is small and the process is stationary but very persistent (ρ close to 1)?**

## Design
- **Data:** simulated AR(1) series, no external data: `y_t = ρ · y_{t-1} + ε_t`, `ε_t ~ N(0, 1)`, 50 burn-in observations.
- **Grid:** ρ ∈ {1, 0.99, 0.95, 0.90} × T ∈ {25, 50, 100, 250}, 5,000 replications per cell, `set.seed(2026)`.
- **Test:** `tseries::adf.test()` (constant and linear trend, default lag order), 5% significance level.
- **Reading the results:** for ρ = 1 the rejection rate is the empirical **size** (should be about 5%). For ρ < 1 the rejection rate is the **power** (higher is better).

## Results

Rejection rate of H0 (unit root) at the 5% level:

| T   | ρ = 1 (size) | ρ = 0.99 | ρ = 0.95 | ρ = 0.90 |
|----:|-------------:|---------:|---------:|---------:|
| 25  | 0.047        | 0.041    | 0.048    | 0.049    |
| 50  | 0.045        | 0.052    | 0.051    | 0.061    |
| 100 | 0.049        | 0.048    | 0.064    | 0.124    |
| 250 | 0.050        | 0.054    | 0.187    | 0.530    |

## Monte Carlo standard errors are at most about 0.007 (full table in `adf_mc_results.csv`).

## Findings

1. Size is close to nominal. With ρ = 1 the test rejects 4.5–5.0% of the time at every sample size.
2. Power is very low when ρ is close to 1. For ρ = 0.99 the rejection rate stays around 4–5%, indistinguishable from the size, even at T = 250.
3. Power grows slowly with T. At ρ = 0.95 it reaches 19% at T = 250, and at ρ = 0.90 it reaches 53%. At T = 25 there is essentially no power for any ρ in the grid.
4. Implication: in short samples of persistent series, failing to reject a unit root is weak evidence that the series really has one. It may mostly reflect the low power of the test.

## Limitations

- Errors are i.i.d. Gaussian: no serial correlation, no MA terms, no heteroskedasticity.
- `adf.test()` includes a linear trend that the data generating process does not have, which likely lowers power. A constant-only version should be compared.
- Default lag order only, no lag-selection comparison.

## Reproduce

```r
install.packages(c("tseries", "ggplot2"))
source("adf_monte_carlo.R")   # about 20 minutes with reps = 5000; use reps = 500 for a quick test
```

Outputs: `adf_mc_results.csv` and `adf_mc_plot.png`.

## Possible extensions

- MA(1) errors (θ = -0.5) to study size distortions
- AIC-selected lag length versus a fixed lag order
- Constant-only specification (`urca::ur.df(y, type = "drift")`)
- Apply the test to a real persistent series (for example Eurostat HICP inflation) and interpret the result in light of these power figures
