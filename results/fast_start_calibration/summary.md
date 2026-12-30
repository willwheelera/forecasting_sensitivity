# TX quick-start capacity calibration, winter

Share of theta0 samples (300 per Q and hour, 4800 OPF solves) with reserve price > 0.001 $/MW-h, by quick-start capacity Q (MW) and hour-starting hour; operating points at the winter load level (grid_cases.evening_factor).

|     Q |     16 |     17 |     18 |     19 |   mean |
|------:|-------:|-------:|-------:|-------:|-------:|
|  6000 | 0.0367 | 0.0233 | 0.0467 | 0.0633 | 0.0425 |
|  8000 | 0.01   | 0.01   | 0.03   | 0.0133 | 0.0158 |
| 10000 | 0      | 0.0033 | 0      | 0.0033 | 0.0017 |
| 12000 | 0      | 0      | 0      | 0      | 0      |

Pooled over the four hours, with exact (Clopper-Pearson) 95% intervals (valid also at 0 positives, where a binomial se is 0):

|     Q |   positives |   samples |   share |   ci95_low |   ci95_high |
|------:|------------:|----------:|--------:|-----------:|------------:|
|  6000 |          51 |      1200 |  0.0425 |     0.0318 |      0.0555 |
|  8000 |          19 |      1200 |  0.0158 |     0.0096 |      0.0246 |
| 10000 |           2 |      1200 |  0.0017 |     0.0002 |      0.006  |
| 12000 |           0 |      1200 |  0      |     0      |      0.0031 |

Resolution: Q was scanned on a grid of 2000 MW and the pooled share at each Q rests on 1200 samples, so shares near 0 are resolved only to the upper bounds above (3/1200 = 0.25%); the chosen Q is therefore uncertain by about one grid step, roughly +-2000 MW.

ERCOT real share of hours with hourly-mean RTORPA > 1 $/MWh (winter months; each year has 4 evening hours x about 90 days = about 360 hours, so a count well below that means incomplete data in the file, e.g. 2025 in winter):

```
2024: 364 hours, share hourly-mean RTORPA > 1 $/MWh = 0.55% (2 hours)
2025: 252 hours, share hourly-mean RTORPA > 1 $/MWh = 0.00% (0 hours)
```
