# Zone vs pooled IS proposal, P(shed), same fit (skewt, raw ISO forecast errors)

Per-solve variance var(w 1(shed)); ratio pooled / zone > 1 means the zone proposal needs fewer solves. Bootstrap B = 1000, seed 20262202.

| case | zone N | zone P(shed) ± se | pooled N | pooled P(shed) ± se | var pooled / var zone ± se |
|---|---|---|---|---|---|
| ny | 90000 | 0.0007493 ± 5.3e-06 | 100000 | 0.0007563 ± 1.1e-05 | 4.57 ± 0.48 |
| texas2k | 90000 | 0.01815 ± 8.9e-05 | 20000 | 0.01777 ± 0.00024 | 1.66 ± 0.04 |
