# Ray example (2-D, DC-OPF regions)

Script: `experiments/ray_example.py`; figure: `figures/ray_tangent.py` (fig2_rays). Units: prices $/MWh, loads MW.

## Network

5 buses (PJM 5-bus topology), lines [(1, 2), (1, 4), (1, 5), (2, 3), (3, 4), (4, 5)] with reactance [0.0281, 0.0304, 0.0064, 0.0108, 0.0297, 0.0297] and limits [inf, 80.0, 300.0, inf, 120.0, inf] MW.

| generator | bus | cost ($/MWh) | pmax (MW) |
|---|---|---|---|
| G1 | bus 1 | 14 | 150 |
| G2 | bus 5 | 10 | 400 |
| G3 | bus 3 | 30 | 150 |
| G4 | bus 4 | 35 | 400 |

Forecast loads [250.0, 100.0, 150.0, 100.0, 0.0] MW; uncertain: buses 1 and 4, load = forecast + 50 MW x xi, xi ~ N(0, I) (whitened). VOLL 1000, price at bus 2 (LP dual). Box +-7 sd, rays stop at r = 7.

## Regions

29 regions in the box (15 reach the 3.2 sd plot window), 0 overlaps, 29 OPF solves. Prices at bus 2 in the plot window: [10.0, 13.32, 14.0, 22.6, 24.84, 25.56, 28.18, 30.0, 31.71, 35.0, 45.47]. Total mass at s = 1: 1.000000. 70 price-changing boundary segments; the forecast is 0.71 sd from the nearest one. Price-changing facets in the window by kind (flow = congestion, gen = generator limit): {'gen': 9, 'flow': 11}.

## Rays

Seed 20261106, 8 equal-angle rays with random offset; angles (deg) [3.9, 48.9, 93.9, 138.9, 183.9, 228.9, 273.9, 318.9].

| ray | crossings | volume form | facet form |
|---|---|---|---|
| 0 | 3 | +9.5957 | +9.5957 |
| 1 | 3 | +5.4090 | +5.4090 |
| 2 | 2 | +2.2136 | +2.2136 |
| 3 | 3 | -4.1314 | -4.1314 |
| 4 | 2 | -9.1237 | -9.1237 |
| 5 | 4 | -6.5227 | -6.5227 |
| 6 | 5 | -7.8595 | -7.8595 |
| 7 | 3 | +1.2512 | +1.2512 |

Crossings with a price change: 25 total, per ray [3, 3, 2, 3, 2, 4, 5, 3]; 400 volume-form nodes (16 Gauss-Legendre per constant-price segment in arcsinh r).

## dE[lam]/ds at s = 1 ($/MWh per unit scale)

| estimate | value |
|---|---|
| 8-ray mean, volume form | -1.1460 |
| 8-ray mean, facet form | -1.1460 |
| 2000 rays, volume form | -1.0214 |
| 2000 rays, facet form | -1.0214 |
| central difference of E[lam](s), h = 0.01 | -1.0217 |
| central difference, h = 0.02 | -1.0226 |
| Richardson of the two (O(h^4)) | -1.0214 |

E[lam] at s = 1: 26.8966 $/MWh (mass 1.000000).
