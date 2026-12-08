# Texas2k operating point: ERCOT 2025 sources

Retrieved 2026-11-24. All numbers below were computed from, or copied out of, the ERCOT files named in the table (scratch scripts, not committed).

## Sources

- **[FM]** ERCOT Fuel Mix Report 2025, `IntGenbyFuel2025.xlsx`: https://www.ercot.com/files/docs/2025/02/07/IntGenbyFuel2025.xlsx (linked from https://www.ercot.com/gridinfo/generation). Sheet `Summary` has energy in GWh by fuel and month, from final settlement. The monthly sheets (`Jan`…`Dec`) have energy in MWh for each 15-minute interval.
- **[CAP-Dec]** ERCOT Capacity Changes by Fuel Type Charts, December 2025: https://www.ercot.com/files/docs/2026/01/08/Capacity-Changes-by-Fuel-Type-Charts_December_2025.xlsx. Sheets `Wind Chart` and `Solar Chart` have a "Year" table with the column "Cumulative MW Operational".
- **[CAP-Jul]** The same report for July 2025: https://www.ercot.com/files/docs/2025/08/08/Capacity-Changes-by-Fuel-Type-Charts_July_2025.xlsx. Its 2025 row gives operational capacity at about the end of July 2025.
- **[ASM]** ERCOT MIS report NP3-783-M (Report ID 13036), "Ancillary Service Requirement Methodology", listed at https://www.ercot.com/misapp/GetReports.do?reportTypeId=13036. The current file is `2026_Ancillary_Service_Requirement_Methodology.zip`, posted 2026-08-18. These folders inside it were used:
  - `Historical Years/ERCOT Regulation Requirements_historical years from 2005 to 2025.xls`, sheet `2025`;
  - `Historical Years/ERCOT ECRS Requirements_historical years from 2023 to 2025.xls`, sheet `2025`;
  - `Historical Years/ERCOT Non-Spin Requirements_historical years from 2008 to August 31 2026.xls`, sheet `2025`;
  - `Historical Years/ERCOT Monthly Responsive Reserve Requirements from June 1, 2015 to 2025.xlsx`, sheet `2024 RRS Minimum Requirements`;
  - `2026 AS Quantities/ERCOT AS Quantities 2026 Effective 09012026.xlsx`, sheet `2026 RRS`.

  Each table is 12 months × 24 hours of minimum hourly requirements in MW. The statistics below are unweighted means over the 288 month-hour cells.
- **[BRD25]** ERCOT Board, Item 5.1, Oct 2024, on the 2025 AS methodology: https://www.ercot.com/files/docs/2024/10/02/5-1-ercot-recommendation-regarding-2025-ercot-methodologies-for-determining-minimum-ancillary-service-requirements.pdf
- **[BRD26]** ERCOT Board, Item 15, Sep 2025, on the 2026 AS methodology: https://www.ercot.com/files/docs/2025/09/15/15-Recommendation-regarding-2026-ERCOT-Methodologies-for-Determining-Minimum-Ancillary-Service-Requirements.pdf

## Table

| quantity | value | units | source URL | where in source |
|---|---|---|---|---|
| Wind energy 2025 | 114,921.47 | GWh | [FM] | `Summary`, row Wind, column Total |
| Solar energy 2025 | 67,814.03 | GWh | [FM] | `Summary`, row Solar, column Total |
| Wind operational capacity, end 2024 / end 2025 | 39,471.13 / 40,718.75 | MW | [CAP-Dec] | `Wind Chart`, Year table rows 2024 and 2025, "Cumulative MW Operational" |
| Solar operational capacity, end 2024 / end 2025 | 29,344.07 / 37,442.74 | MW | [CAP-Dec] | `Solar Chart`, Year table rows 2024 and 2025, "Cumulative MW Operational" |
| Wind / solar operational capacity, about end of July 2025 | 40,564.99 / 33,408.19 | MW | [CAP-Jul] | `Wind Chart` and `Solar Chart`, row 2025, "Cumulative MW Operational" |
| **Wind CF, 2025 annual** | **0.327** | – | [FM] + [CAP-Dec] | energy / (mean of end-2024 and end-2025 capacity = 40,094.94 MW × 8760 h) |
| **Solar CF, 2025 annual** | **0.232** | – | [FM] + [CAP-Dec] | energy / (33,393.41 MW × 8760 h) |
| **Wind CF, Jul–Aug 2025, HE17–20** | **0.272** (mean 11,050 MW) | – | [FM] + [CAP-Jul] | 15-min data in sheets `Jul` and `Aug`: 2,740.5 GWh / (62 d × 4 h) / 40,564.99 MW |
| **Solar CF, Jul–Aug 2025, HE17–20** | **0.445** (mean 14,873 MW) | – | [FM] + [CAP-Jul] | 3,688.6 GWh / (62 d × 4 h) / 33,408.19 MW |
| **Wind CF, Jul–Aug 2025, HE11–14 (midday)** | **0.188** (mean 7,644 MW) | – | [FM] + [CAP-Jul] | 1,895.7 GWh / (62 d × 4 h) / 40,564.99 MW |
| **Solar CF, Jul–Aug 2025, HE11–14 (midday)** | **0.711** (mean 23,762 MW) | – | [FM] + [CAP-Jul] | 5,893.0 GWh / (62 d × 4 h) / 33,408.19 MW |
| Reg-Up 2025 min. requirement | mean 406; range 55–1,110; Jul–Aug HE17–20 mean 544 (449–652) | MW | [ASM] | Regulation file, sheet `2025`, column "Up" |
| Reg-Down 2025 min. requirement | mean 389; range 182–1,020 | MW | [ASM] | Regulation file, sheet `2025`, column "Down" |
| ECRS 2025 min. requirement | mean 1,415; range 567–3,259; Jul–Aug HE17–20 mean 2,012 (1,296–2,518) | MW | [ASM] | ECRS file, sheet `2025` |
| Non-Spin 2025 min. requirement | mean 2,883; range 1,572–5,068; Jul–Aug HE17–20 mean 2,354 (1,913–2,637) | MW | [ASM] | Non-Spin file, sheet `2025`, column "NSRS" |
| Reg-Up + ECRS + Non-Spin, 2025 | mean 4,705; range 2,548–8,221; Jul–Aug HE17–20 mean 4,910 | MW | [ASM] | sum of the three tables above, cell by cell |
| RRS 2025 hourly requirement | **not found** as a 2025 table in the current posting | MW | [ASM] | – |
| RRS 2024 min. requirement (bracket) | mean 2,723; range 2,300–3,178 | MW | [ASM] | RRS file, sheet `2024 RRS Minimum Requirements`, "Total RRS MW" |
| RRS 2026 min. requirement (bracket) | mean 2,734; range 2,300–3,189; Jul–Aug HE17–20 mean 2,341 | MW | [ASM] | 2026 quantities file, sheet `2026 RRS` |
| RRS 2025 vs 2024 / 2026 vs 2025 (ERCOT statements) | +9 MW (0.3%) / −15 MW (−0.5%) | MW, average hourly | [BRD25] slide 5; [BRD26] slide 8 | "RRS average hourly quantities are increasing 9 MW (0.3%)" (based on Jan–Jul 2024 data); "reducing by 15 MW (−0.5%)" (based on Jan–Jul 2025 data) |
| RRS-PFR minimum, 2025 | 1,365 | MW | [BRD25] / market notice M-A121924-01 | https://www.ercot.com/services/comm/mkt_notices/M-A121924-01 |

## Caveats

- **Capacity basis.** "Cumulative MW Operational" counts projects in the interconnection queue that have reached commercial operation. It may leave out small generators and behind-the-meter PV, while the fuel-mix energy covers all settled resources.
  - The annual CF uses the mean of the end-2024 and end-2025 capacity, which is a linear-growth approximation. Solar grew 28% during 2025, so the solar CF depends on this choice: using end-2025 capacity gives 0.207, and end-2024 gives 0.264.
  - The Jul–Aug CFs use the capacity at about the end of July 2025 from [CAP-Jul].
- **Curtailment.** Fuel-mix energy is actual settled output, after curtailment. These are therefore realised CFs, not available-resource CFs.
- **Hour convention.** HE *h* covers the four 15-minute intervals ending at (h−1):15 … h:00, in CPT. Jul–Aug has no DST transitions.
- **The AS values are minimum requirements** as posted under the AS methodology. ERCOT can raise them by market notice (for example, the Non-Spin notices M-A042825-01 and M-A112625-01), so actual procurement can be higher.
  - The means are unweighted over the 12 × 24 month-hour cells, so they are not weighted by days per month.
  - RTC+B went live in December 2025 and changed how AS is procured. The 2025 tables describe the pre-RTC requirements.
- **RRS 2025.** The 2025 RRS table was not in the currently posted zip; the RRS history file stops at 2024, despite its file name. Earlier MIS postings are not archived.
  - The 2024 mean of 2,723 MW and the 2026 mean of 2,734 MW bracket it. ERCOT's board statements put the year-to-year changes at about ±15 MW.
  - The percentage changes in [BRD25]/[BRD26] do not match these levels exactly (9 MW / 0.3% would imply about 3,000 MW), so I did not derive a 2025 level from them.
- **Not checked.** EIA Electric Power Monthly Table 6.07.B was not checked, because the ERCOT-specific sources above made it unnecessary. EIA capacity factors are national or state-level, not ERCOT.
