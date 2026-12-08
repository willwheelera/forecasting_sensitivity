# Jones-Faddy T(z; nu, g) = F^-1(Phi(z)), raw (not standardised)

Base shape: nu = 7.708 (1/nu = 0.1297), g = 0.0095 (medians over 11 NYISO zones); 1/nu_L = 0.1250, 1/nu_R = 0.1345.
Clip: 1/nu_L, 1/nu_R in [0.002, 0.45].

## T at z = 5 versus 1/nu at the base g

| 1/nu | T(5) | T(-5) | mean | sd |
|---|---|---|---|---|
| 0.02 | 8.88 | -3.42 | 1.832 | 1.085 |
| 0.05 | 8.54 | -6.08 | 0.463 | 1.065 |
| 0.13 | 16.49 | -13.64 | 0.125 | 1.165 |
| 0.17 | 24.93 | -20.93 | 0.090 | 1.233 |
| 0.25 | 61.69 | -52.41 | 0.060 | 1.416 |
| 0.45 | 694.98 | -643.62 | 0.021 | 3.094 |

## T at z = 5 versus g at the base 1/nu

| g | T(5) | T(-5) |
|---|---|---|
| -0.2 | 1.42 | -237.36 |
| -0.1 | 5.82 | -45.66 |
| -0.05 | 9.24 | -25.26 |
| 0.0 | 14.95 | -14.95 |
| 0.05 | 25.26 | -9.24 |
| 0.1 | 45.66 | -5.82 |
| 0.2 | 237.36 | -1.42 |

## Departure from a straight line in the side's tail parameter
Max distance of the curve from the chord through its endpoints, as a fraction of the curve's range, over the full clip range and over [0.05, 0.25]. Other side fixed at its base value.

| side | z | asinh T full | asinh T [0.05, 0.25] | log abs T full | log abs T [0.05, 0.25] | T full |
|---|---|---|---|---|---|---|
| L | -7.5 | 0.251 | 0.008 | 0.187 | 0.008 | 0.740 |
| L | -6 | 0.327 | 0.004 | 0.404 | 0.005 | 0.652 |
| L | -4 | 0.453 | 0.066 | 0.804 | 0.073 | 0.369 |
| L | -2 | 0.550 | 0.269 | 0.980 | 0.385 | 0.703 |
| R | 2 | 0.552 | 0.262 | 0.982 | 0.354 | 0.690 |
| R | 4 | 0.453 | 0.064 | 0.733 | 0.070 | 0.376 |
| R | 6 | 0.327 | 0.004 | 0.428 | 0.005 | 0.653 |
| R | 7.5 | 0.251 | 0.007 | 0.180 | 0.007 | 0.740 |
