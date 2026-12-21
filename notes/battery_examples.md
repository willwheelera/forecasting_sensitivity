# Battery decision examples (catalog)

Collect candidate examples here; choose which go in the paper at the end (user, 2026-12-10).
All compare accepting a fixed payment K ($/MWh) with keeping the energy for the New York evening peak (hours 16 to 19, bus 1486).

## A. 1 MWh, sell in the first hour above c0 (current §5 example)
- Rule: sell all in the first of hours 16 to 19 with price above c0, else at the end of the window at b.
- Current formula V = qT + (1-q)b with q = 1-(1-P)^4 assumes independent, identical hours. Invalid: the lag-1 autocorrelation of the hourly forecast error is 0.93, so the hours are strongly correlated. With P = 1/4, the chance of no sale is (3/4)^4 = 0.32 for independent hours and 3/4 for perfectly correlated hours.
- With correlated, ramping prices the first exceedance also tends to fall just above c0, below T.
- Needs: joint sampling of the four hours (each hour's fitted marginal, tied by the measured correlation), one OPF per hour.

## B. 4-hour battery (4 MWh, 1 MW), fixed discharge over hours 16 to 19
- Revenue = mean of the four hourly prices; its expectation needs only each hour's E[lambda] per parameter draw, not the hour-to-hour correlation.
- New York storage is mostly 4-hour (capacity rules); unverified background, check before citing.
- Needs: nested runs (or E[lambda] per draw) for each of hours 16 to 19.

## C. 2 MWh, 1 MW: discharge in two of the four hours above c0
- Discharge 1 MWh in each of the first two hours above c0. Forced discharge at the end: if 2 MWh remain at hour 18, discharge at 18 and 19; if 1 MWh remains at hour 19, discharge at 19. Hour 20 is not assumed to be higher.
- Needs: joint sampling of the four hours, as in A.

## D. Single hour (N = 1)
- Keep for one evening hour; sell at that hour's price if above c0, else at b. V = P T + (1-P) b, no assumption across hours.
- Valid with the existing nested run, but less realistic.
