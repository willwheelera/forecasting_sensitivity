# 3-bus toy: sensitivity facet by facet from the forecast region (step 1)

Forecast 200 MW at bus 3, error std 30 MW. Forecast region R0: 180-280 MW, LMP 80 $/MWh.

Facets (d = signed distance from the forecast, jump = price above minus below):

| facet load (MW) | d (MW) | jump ($/MWh) | layer |
|---|---|---|---|
| 180 | -20 | +60 | 1 |
| 280 | +80 | +920 | 1 |
| 50 | -150 | +20 | 2 |
| 0 | -200 | +1000 | 3 |

## Gaussian error, std 30 MW

| facet load (MW) | layer | dE/dmu | dE/dstd | dE/dnu at fixed std |
|---|---|---|---|---|
| 180 | 1 | +0.6389 | -0.4259 | - |
| 280 | 1 | +0.3495 | +0.9319 | - |
| 50 | 2 | +0.0000 | -0.0000 | - |
| 0 | 3 | +0.0000 | -0.0000 | - |
| **R0 facets only (layer 1)** | | +0.9884 | +0.5060 | - |
| **all facets** | | +0.9884 | +0.5060 | - |
| **exact** | | +0.9884 | +0.5060 | - |

## t4 error, std 30 MW

| facet load (MW) | layer | dE/dmu | dE/dstd | dE/dnu at fixed std |
|---|---|---|---|---|
| 180 | 1 | +0.6422 | -0.4282 | -1.2326 |
| 280 | 1 | +0.3672 | +0.9791 | -0.4139 |
| 50 | 2 | +0.0005 | -0.0026 | +0.0099 |
| 0 | 3 | +0.0068 | -0.0453 | +0.2530 |
| **R0 facets only (layer 1)** | | +1.0094 | +0.5509 | -1.6465 |
| **all facets** | | +1.0167 | +0.5029 | -1.3835 |
| **exact** | | +1.0167 | +0.5029 | -1.3835 |

Units: $/MWh per MW for mu and std; $/MWh per unit nu. The all-facet sums equal the exact 1-D gradients (asserted to 1e-6).
