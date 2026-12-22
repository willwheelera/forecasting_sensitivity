# Scarcity pricing values: ERCOT and NYISO (checked 2026-12-17)

Units: $/MWh for energy and reserve prices, $/MW for ERCOT network shadow price caps (per MW of violation, per interval), MW for quantities.
"Confirmed" means read in the primary document text. Everything else is marked UNCONFIRMED.

## ERCOT

### 1. Network constraint shadow price caps
Source: Nodal Protocol Section 22 Attachment P, section 3.5 and 3.6 (April 1, 2025 and Dec 1, 2026 versions give the same values).
https://ercot.com/files/docs/2024/04/30/22P-040125_Nodal.docx , https://www.ercot.com/files/docs/2024/04/30/22P-120126_Nodal.docx
(Page numbers are not available from the docx text; sections given instead.)

| Constraint type | Cap ($/MW) |
|---|---|
| Base case / voltage violation | 5,251 |
| N-1 contingency, above 200 kV | 4,500 |
| N-1 contingency, 100 to 200 kV | 3,500 |
| N-1 contingency, below 100 kV | 2,800 |
| Irresolvable constraint (sec. 3.6) | min(generic cap, max(MOC of Resource C / abs(shift factor), 2,000)); if constraint net margin exceeds $95,000/MW, min(2,000, max(MOC/abs(SF), LCAP)) for the rest of the year |

- Irresolvable means not resolved for more than 2 consecutive hours on more than 4 consecutive Operating Days, or for more than 20 hours in a rolling 30 days. Shift factors below 0.02 are ignored. Proxy operating cost = 10 x Fuel Index Price.
- IROL (sec. 3.7): cap is the base case cap, or (power balance penalty minus mitigated offer floor of Resource H) / SF of H.
- Not read: the business practice "Setting the Shadow Price Caps and Power Balance Penalties in SCED" itself. The values above come from the Protocol attachment, which is the binding text.

### 2. Power balance penalty and offer cap
Source: Protocol Section 4.4.11 (offer caps), Attachment P section 4.1 and 4.3 (same links as above; Section 4: https://www.ercot.com/files/docs/2024/06/28/04-120126_Nodal.docx).

Pre-RTC+B curve (Attachment P 4.3, April 2025 version; deleted at RTC+B implementation):

| Violation (MW) | Penalty ($/MWh) |
|---|---|
| 0 to 5 | 250 |
| 5 to 10 | 300 |
| 10 to 20 | 400 |
| 20 to 30 | 500 |
| 30 to 40 | 1,000 |
| 40 to 50 | 2,250 |
| 50 to 100 | 4,500 |
| above 100 | HCAP + 1 |

- Over-generation penalty: -250 $/MWh.
- Post RTC+B (Attachment P 4.1): under-generation is a single price, VOLL + RTSWCAP + a constant (April 2025 text: $0.01; Dec 2026 text: $4,052.01, matching the Reg-Up max demand price VOLL + 4,052). System Lambda used for LMPs is capped at the effective VOLL (protocol text; section not pinned down).
- Offer caps (4.4.11 table): ECAP 2,000; HCAP-DAM (DASWCAP) 5,000; HCAP-RTM (RTSWCAP) 2,000; LCAP 2,000; offer floor -250. The Biennial Report says HCAP = VOLL = SWCAP = $5,000/MWh since Jan 1, 2022 (p. 51). The $2,000 RTM entry conflicts with this. UNCONFIRMED which is operative for RTM. Mechanism: when the Peaker Net Margin exceeds $315,000/MW-yr, DASWCAP and VOLL drop to LCAP for the rest of the year.

### 3. Reserve pricing
Sources: Protocol 4.4.12 (RTC+B ASDCs) and ERCOT 2026 Biennial Report on ORDC and ASDC, pp. 49 to 56 (appendix on pre-RTC ORDC).
https://www.ercot.com/files/docs/2026/11/11/ERCOT-2026-Biennial-Report-on-ORDC-and-ASDC-2026.11.04-.pdf

Pre-RTC+B ORDC (confirmed): adder = VOLL x P(reserves < MCL), reserves error ~ normal(mu, sigma) (mu shifted up 0.25 sigma in Mar 2019 and again Mar 2020). VOLL = SWCAP = $5,000. MCL = 3,000 MW (raised from 2,000 on Jan 1 2022). System lambda plus adders capped at SWCAP. Floors since Nov 1 2022: $20 if online reserves (RTOLCAP) at or below 6,500 MW; $10 if above 6,500 and at or below 7,000 MW.

RTC+B (since Dec 5 2025; confirmed structure):
- One aggregate curve AORDC = (1 - pnorm(R - 3000, mu*, sigma*)) x VOLL, fitted by regression on 2014 to Aug 2025 data, tabulated in 1 MW steps for R at or above 3,000 MW and price above $0.01. mu*, sigma* are NOT published in the text I read (UNCONFIRMED).
- Disaggregated into Reg-Up, RRS, ECRS, Non-Spin curves. Up to the MCL, max demand prices: Reg-Up VOLL+4,052; RRS VOLL+2,051; ECRS VOLL+50; Non-Spin VOLL. Reg-Down constant at VOLL. Shares in the 3,000 MW MCL: Reg-Up 90% of plan, RRS up to 90%, ECRS up to 30%, Non-Spin at least 10 MW, ECRS at least 40 MW. Minimum prices beyond MCL: Reg-Up 250, RRS 100 (Dec 2026 text).
- AS Plan MW (the procured total) was not obtained. UNCONFIRMED.

Stepped approximation used here (system-wide, total reserve R; reserve requirement = MCL 3,000 MW as hard floor, curve extends to 7,000 MW):

| Reserve level R (MW) | Shortfall below 7,000 (MW) | Price ($/MWh) | Basis |
|---|---|---|---|
| below 3,000 | more than 4,000 | 5,000 | VOLL, documented |
| 3,000 to 4,500 | 2,500 to 4,000 | 1,000 | my interpolation |
| 4,500 to 6,500 | 500 to 2,500 | 100 | my interpolation |
| 6,500 to 7,000 | 0 to 500 | 20 | documented floor |
| above 7,000 | none | 0 | documented floor 10 only down to 7,000 |

Derivation: only the endpoints (5,000 at the MCL, 20 and 10 floors near 6,500 to 7,000 MW) are documented. The middle two steps are a rough interpolation of a normal-CDF shape between them and are a modelling assumption until mu*, sigma* are found.

## NYISO

### 4. Operating reserve demand curves
Sources: Services Tariff Rate Schedule 3 section 15.4.7 (Sept 2023 posting, partly a redline draft: https://www.nyiso.com/documents/20142/40204141/4a%20mst%2015.4_09_26_2023_posting.pdf/718cfd3c-b5ca-7f5b-aa53-69f525b5dcc7 , pp. 30 to 38); NYISO Locational Reserve Requirements, p. 1 (https://www.nyiso.com/documents/20142/3694424/Locational-Reserves-Requirements.pdf); 2024 State of the Market report p. 67 (https://www.nyiso.com/documents/20142/2223763/2024-State-of-the-Market-Report.pdf/63b4d5c8-7e8c-45ac-02f7-7885406bae71).

Requirements (MW):

| Product | NYCA | East | SENY | NYC | Long Island |
|---|---|---|---|---|---|
| 10-min spinning | 655 | 330 | 0 | 0 | 0 |
| 10-min total | 1,310 | 1,200 | 0 | 625 | 120 |
| 30-min total | 2,620 | 1,200 | 1,300 to 1,800 | 1,250 | 270 to 540 |

Prices: each curve is a single step at the target level unless noted.

| Curve | Price ($/MWh) |
|---|---|
| NYCA spinning | 775 |
| NYCA 10-min total | 750 |
| East (also SENY, NYC, LI) spinning / 10-min, East-type curve | 40 (spin), 775 (10-min) per tariff text, position of items (b),(g) |
| SENY/NYC/LI spinning and 10-min | 40; NYC and LI own curves 25 |
| NYCA 30-min, stepped (shortfall below target) | 0 to 200 MW: 40; 200 to 325: 100; 325 to 380: 175; 380 to 435: 225; 435 to 490: 300; 490 to 545: 375; 545 to 600: 500; 600 to 655: 625; beyond 655: 750 |

- SOM 2024 p. 67 confirms the NYCA combined deep-shortage value: 10-min spin plus 10-min total = $1,525/MWh, and the 30-min curve tops at $750/MWh.
- UNCONFIRMED: whether Sept 2023 text is the current effective tariff (it contains redline-like text); the East/SENY row assignment of 775 vs 40 is read from the item letters and should be rechecked against the effective tariff; the locational MW table is an undated NYISO document.
- Scarcity reserve requirement curve: $500 up to the scarcity requirement (same tariff section).

### 5. Graduated transmission demand curve (GTDC)
Source: 2024 State of the Market report, p. 46 of report (PDF p. 70), footnotes 56 to 58, and the NYISO graduated transmission demand curve filing, FERC ER23-1863. The effective date is unconfirmed. UNCONFIRMED against the tariff or Manual 12.

The steps are 200, 350, 600, 1,500 and 2,500 $/MW at fifths of the constraint reliability margin (CRM), and 4,000 $/MW beyond the CRM. Our 4 MW step widths correspond to the CRM = 20 MW case. The CRM = 10 MW curve and the zero-CRM curve are not modelled.

| Violation | Price ($/MW) |
|---|---|
| step 1 (CRM/5) | 200 |
| step 2 (CRM/5) | 350 |
| step 3 (CRM/5) | 600 |
| step 4 (CRM/5) | 1,500 |
| step 5 (CRM/5) | 2,500 |
| beyond the CRM | 4,000 |

CRM defaults: 10 MW for 69 and 115 kV constraints, 20 MW for most higher voltages; some facilities use a two-step curve with a 5 MW CRM. Before Nov 14 2023: 5 MW at $350 and 15 MW at $1,175.

### 6. Energy offer cap and shortage penalty
- Energy bids above $1,000/MWh are restricted to $1,000 unless the cost-based reference level exceeds it (MST Attachment H, 23.7.2.1, https://www.nyiso.com/documents/20142/11460854/05%20MST%2023.7.pdf/0e3d5196-fd1d-feb0-7f58-ee6859568c48). Verified cost-based offers can go to $2,000 (FERC Order 831 as I recall; not read in a primary NYISO document here). UNCONFIRMED.
- No separate power balance penalty or load shed price was found. SOM 2024 reports statewide shortage pricing "can exceed $2,000 per MWh" under severe conditions (p. 67). UNCONFIRMED: an older NYISO slide snippet said statewide 10-min shortage sets the NYC price to $1,000 (not read).

## Proposed parameter set for the simple model

| Item | ERCOT (Texas2k) | NYISO |
|---|---|---|
| Reserve requirement | 3,000 MW MCL (hard end), curve to 7,000 MW | 2,620 MW 30-min total (1,310 10-min) |
| Reserve steps (shortfall MW: $/MWh) | below 3,000: 5,000; 3,000 to 4,500: 1,000; 4,500 to 6,500: 100; 6,500 to 7,000: 20 (shortfall measured from 7,000) | 0 to 200: 40; 200 to 325: 100; 325 to 545: 270; 545 to 655: 560; beyond 655: 750 |
| Line penalty curve | $5,251/MW base; $4,500 above 200 kV contingency | per CRM (20 MW): first 4 MW: 200; 4 to 8: 350; 8 to 12: 600; 12 to 16: 1,500; 16 to 20: 2,500; above 20: 4,000 |
| Shed price | 5,000 (VOLL) | 2,000 (modelling choice, above the NYISO combined reserve value $1,525 and Order 831 cap) |

Unconfirmed: ERCOT mu*, sigma*, AS Plan MW and the middle steps; RTM cap $2,000 vs $5,000; NYISO current effective tariff text, GTDC in tariff, NYISO shed price.

## NYISO shortage share (target for the NY quick-start calibration, checked 2026-12-18)

Source: NYISO MIS real-time ancillary service prices, http://mis.nyiso.com/public/csv/rtasp/<YYYYMM01>rtasp_csv.zip (5-minute, per zone, column "30 Min Operating Reserve ($/MWHr)"), Jun to Sep 2024 and 2025, downloaded by data_prep/nyiso_rt_reserve_prices.py (raw zips in data/nyiso_raw/rtasp/, series in data/nyiso_rtasp_30min.parquet).
Statewide price = minimum over the 11 zones in each interval (zonal prices are the NYCA price plus non-negative locational adders). Hours ending 17 to 20 (5-minute stamps are interval-ending), 976 hours (488 per summer).

Definition: an hour is a shortage hour if its mean statewide 30-minute reserve price is at least 40 $/MWh, the first step of the curve in SCARCITY["iso"]["ny"]. Justification: 14.6% of hours have a positive mean price (opportunity cost only; the price is exactly 0 in about three quarters of intervals), so the threshold must sit above that band; the model's reserve price is 0 or at least 40.

| Share of hours ending 17 to 20, Jun to Sep | 2024 | 2025 | both |
|---|---|---|---|
| mean price >= 40 $/MWh (chosen) | 4.3% | 8.4% | 6.4% |
| mean price > 0 (for reference) | 12.3% | 16.8% | 14.6% |
| 5-minute intervals with price >= 40 | 5.3% | 9.6% | 7.5% |
