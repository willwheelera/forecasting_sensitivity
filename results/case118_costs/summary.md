# Linear against quadratic generator costs, PGLib IEEE 118-bus, at the forecast load

Case: data/pglib/pglib_opf_case118_ieee.m, PGLib-OPF v23.07 (commit dc6be4b2f85c). 118 buses, 99 with load > 0 (forecast total 4242 MW), 186 branches (all limited, rate_a), 54 generators of which 19 have pmax > 0 (total 6515 MW); the other 35 are synchronous condensers with pmin = pmax = 0 and c1 = 0. All pmin = 0. Deterministic: no random numbers.

## PGLib costs (the case file)

- c2 = 0 and c0 = 0 for every generator: PGLib's costs are already linear, so the full polynomial and its linear part are the same function, and the relative marginal-cost spread over [pmin, pmax] is 0 for every unit (median 0, max 0).
- Quadratic (QP) against linear (LP) solve: max |LMP difference| 0.0e+00 $/MWh, max |dispatch difference| 0.0e+00 MW.
- Ties: no two units with pmax > 0 share c1 (smallest gap between sorted c1 0.0043 $/MWh, units at 24.6008 and 24.6051; next smallest 0.1216). The 35 zero-capacity condensers all tie at c1 = 0 but are fixed at 0 MW.
- Forecast dispatch (linear): 3 marginal units, at buses 54, 69, 103 with c1 27.28, 25.76, 28.65 $/MWh; LMPs 25.76 to 28.65 $/MWh (109 distinct values), 2 lines at their limit. Agrees with lmpsens.dcopf.Network.solve (asserted, 1e-6 $/MWh).

## Original IEEE/MATPOWER quadratic costs (from the file's notes), on PGLib's bounds

- c1 = 20 $/MWh for all 19 units with pmax > 0; c2 from 0.01647 to 2.5 $/MW^2h. Relative spread (mc(pmax) - mc(pmin)) / mc(pmin) of the marginal cost c1 + 2 c2 p over [0, pmax]: median 1.22, max 2.70 (min 1.00); mc(pmax) from 40.0 to 74.0 $/MWh.
- Quadratic dispatch at the forecast: LMPs 38.90 to 39.67 $/MWh; against the PGLib linear LMPs, max |difference| 13.69 $/MWh, max |dispatch difference| 406.7 MW. These are different cost data, not a linearisation error. The linear part (all c1 = 20) is a full tie, so its dispatch is not unique and is not reported.

## Files

`gens.parquet`, one row per (cost_set, generator):

| column | meaning |
|---|---|
| cost_set | `pglib` (the case file's costs) or `ieee_original` (IEEE/MATPOWER quadratic costs) |
| gen | generator index, file order (0-based) |
| bus | MATPOWER bus number |
| type | PGLib unit class from the notes: NG, COW, PEL, SYNC (condenser) |
| c0, c1, c2 | cost = c0 + c1 p + c2 p^2: $/h, $/MWh, $/MW^2h |
| pmin, pmax | MW (PGLib bounds for both cost sets) |
| mc_at_pmin, mc_at_pmax | marginal cost c1 + 2 c2 p at pmin and pmax, $/MWh |
| mc_rel_spread | (mc_at_pmax - mc_at_pmin) / mc_at_pmin; NaN where pmax = pmin |
| p_linear | dispatch at the forecast with cost c1 p, MW (NaN for ieee_original) |
| p_quadratic | dispatch at the forecast with the full polynomial, MW |

`buses.parquet`, one row per (cost_set, bus):

| column | meaning |
|---|---|
| cost_set | as above |
| bus | MATPOWER bus number |
| pd | forecast load, MW |
| lmp_linear | LMP with linear costs, $/MWh (NaN for ieee_original) |
| lmp_quadratic | LMP with the full polynomial costs, $/MWh |
