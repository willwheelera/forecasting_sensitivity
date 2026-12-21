# What battery operators decide in ERCOT and NYISO (short term)

Purpose: pick a battery example tied to prices operators face. Date: 2026-12-17.
Read status: ERCOT 2024 and NYISO 2024 State of the Market (SoM) reports and two 2026 slide decks were read as text (relevant passages). Modo Energy pages are paywalled; only the public preview was seen, and the web-search summaries are marked "snippet". The 2025 full SoM reports were not read (decks only).

## 1. Our own library (references/summaries, notes/literature.md)
- wu2025 (Wu, Xu, Anderson, arXiv:2501.08472): day-ahead storage arbitrage LP on NYC zone LMP, 2.5 MW / 10 MWh, 24 intervals. Profit and negative-profit days change with the price uncertainty set and the fitting history (Table I, Figs 2-3). Closest to our setting.
- hirsch2026 (arXiv:2604.19580): German day-ahead; joint 24 h scenarios (Gaussian copula) feed a stochastic program. Risk neutral value depends only on means (p. 19); dependence across hours matters for CVaR and for 4 h or longer batteries (pp. 20-21).
- maciejowska2025: error covariance across hours relates strongly to storage income; RMSE weakly (Table 5, p. 15). Germany, one cycle per day.
- oconnor2025/2026, dudek2026: forecast scores do not imply trading profit (Dudek Sec. 7.5, pp. 22-23); O'Connor 2025 Table 6 shows profit differs by method (Irish DAM and BM).
- None of these is ERCOT or NYISO operations; none propagates uncertainty in the error distribution.

## 2. Revenue split and trend
- ERCOT, 2024 (IMM, primary): ESRs "shifted meaningfully toward energy arbitrage in 2024" as AS saturated; normalized energy revenue has grown every year; total ESR revenue fell in 2024 because of fewer extreme heat days and fewer price spikes. [Potomac 2024 SoM, ERCOT, pp. 61-64, Fig. 23](https://potomaceconomics.com/wp-content/uploads/2025/06/2024-State-of-the-Market-Report.pdf). Fig. 23 values were not extracted from the text.
- ERCOT, Q1 2025 (Modo, public preview): $24.8/kW-yr, under half of Q1 2024; AS awards over a third of the stack, nearly equal to real-time arbitrage; one-hour real-time spread fell from $44.3 to $39.9/MWh (-9%), mainly from battery growth. [Modo, June 2025](https://modoenergy.com/research/ercot-bess-operations-battery-dispatch-one-hour-two-hour-spread-compression-revenue-capture-eolian-engie-sced-offer-curves)
- ERCOT, later 2025 (snippet, Modo): arbitrage share rose from 25% to 76% over 12 months; 2025 revenue 84% below the 2023 high, because of mild weather and saturation. [Modo](https://modoenergy.com/research/ercot-bess-revenues-outlook-load-growth-thermal-retirements-bridging-solutions). Unverified: a HackerNoon claim that AS fell from 97% to 28% of revenue; source not confirmed.
- ERCOT, RTC+B (live 5 Dec 2025; snippet from Modo and Canary Media): batteries must hold state of charge for every awarded AS at once; some fleets stopped bidding day-ahead AS; Modo says energy arbitrage stays the main earner. [ERCOT notice](https://www.ercot.com/news/release/12052025-ercot-goes-live), [Energy-Storage.news](https://www.energy-storage.news/ercot-after-rtcb-how-real-time-optimisation-is-reshaping-battery-storage-economics/). Not read in full.
- NYISO, 2024 (IMM, primary): market revenue for batteries is "far below" the cost of new entry and rests on state and federal incentives (33 to 43% of NYC and 39 to 49% of Long Island storage revenue in 2024); capacity is the largest net revenue source, with energy and AS also major. The IMM's model finds most E&AS revenue comes from selling day-ahead reserves. [Potomac 2024 SoM, NYISO, pp. 37, 43-45](https://www.nyiso.com/documents/20142/2223763/2024-State-of-the-Market-Report.pdf/63b4d5c8-7e8c-45ac-02f7-7885406bae71)
- NYISO, 2025 deck (IMM): "battery net revenues too low without additional subsidies"; chart of E&AS and capacity revenue for 2-hr and 4-hr batteries in Central, NYC, Long Island. Values not readable from text. [NYISO 2025 SoM slides, slide 7](https://www.nyiso.com/documents/20142/58042386/NYISO%202025%20SOM%20Slides%20for%20MC.pdf/794baf3c-8875-60d1-e23f-c92228e89068)

## 3. Duration and cycling
- ERCOT: average duration 1.6 h at the end of 2024; round trip efficiency 85% (NREL ATB cited). [Potomac 2024 SoM, ERCOT, p. 60](https://potomaceconomics.com/wp-content/uploads/2025/06/2024-State-of-the-Market-Report.pdf)
- NYISO: NYSERDA awards 630 MW with average duration 3.4 h; IMM models 2 h and 4 h batteries; the 4 h battery earned only about $10/kW-yr more E&AS than 2 h under the best strategy. [Potomac 2024 SoM, NYISO, pp. 40, 44](https://www.nyiso.com/documents/20142/2223763/2024-State-of-the-Market-Report.pdf/63b4d5c8-7e8c-45ac-02f7-7885406bae71). NYC and Long Island carry the premium and most projects (Modo preview, [June 2025](https://modoenergy.com/research/nyiso-battery-business-case-grid-scale-storage-buildout-energy-arbitrage-ancillary-services-capacity-market-index-storage-credit-chpe-transmission-project-reserve-margin)). Only 273 MW operational then (same preview). So "NY storage is mostly 4 h" is not supported; use 2 to 4 h.
- Cycles per day: not found in a primary source. Unverified.

## 4. How operators decide
- NYISO (IMM model, a proxy not observed behaviour): offer capacity as 10-minute spinning reserve day-ahead, then self-schedule charge and discharge in real time using threshold prices built from the day-ahead forecast, the real-time forecast and the prior week's prices; no perfect foresight. A day-ahead reserve sale requires at least 1 MWh of charge per MW sold, which limits real-time arbitrage. [NYISO 2024 SoM, p. 44 and fn. 23](https://www.nyiso.com/documents/20142/2223763/2024-State-of-the-Market-Report.pdf/63b4d5c8-7e8c-45ac-02f7-7885406bae71)
- ERCOT energy offers: volume doubled from about 1,500 MW to over 3,000 MW (2023 to 2024); nearly half priced between $0 and $100/MWh; 29% of offers still at the system wide offer cap (42% in 2023), partly to hold state of charge for AS obligations; most charging bids at or below $0, with more above $0 each year. [Potomac 2024 SoM, ERCOT, pp. 62-63, Fig. 22](https://potomaceconomics.com/wp-content/uploads/2025/06/2024-State-of-the-Market-Report.pdf)
- ERCOT dispatch (SCED) optimizes state of charge one 5-minute interval at a time; the IMM recommends a multi-interval real-time market (Rec. 2022-1). Same report, p. 57.
- Opportunity cost of duration requirements: a two-hour reserve obligation implies an opportunity cost of twice the energy price in scarcity (IMM argument for one-hour ECRS/NSRS). Same report, Rec. 2024-2.
- Midday solar drives low or negative prices for charging; evening discharge. Same report, p. 62 and Fig. 21.
- Holding energy for evening spikes: individual batteries bid slightly lower at evening peaks, which compresses prices (Modo preview, link above).

## 5. Price features that drive value
- Daily spread: Modo's one-hour real-time spread ($39.9/MWh, Q1 2025).
- Spikes and scarcity: ERCOT revenue fell in 2024 and 2025 because spikes became rarer (Potomac p. 64; Modo snippet).
- Timing: midday solar trough to evening peak (Potomac p. 62).
- Nodal against zone: Jericho Rise node revenue modestly above zonal; negative prices at the node in 7% of real-time hours against 1% zonal, clustered in consecutive hours, limiting storage use (NYISO 2024 SoM, p. 45). Hub against node basis in ERCOT: Modo titles mention it; not read.
- Pressing uncertainty questions named by sources: dependence on DA reserve revenue (NYISO IMM); battery state of charge forecast error for RUC (ERCOT IMM, 2025 deck slides 11-13; [deck](https://www.ercot.com/files/docs/2026/08/06/2026-08-SoM-for-TAC-JDMc.pdf)); future volatility with more renewables (NYISO IMM p. 45).

## 6. What our model can and cannot address
Can:
- Distribution of each hour's bus LMP under uncertainty in the forecast error model; joint over hours with new sampling (hours are strongly correlated, lag-1 0.93).
- Expected value of a fixed schedule (mean price over its hours) and its parameter-driven spread.
- Threshold rules (sell if price above c0) with joint hours, as in the IMM's self-schedule thresholds.
- Evening peak timing and scarcity tail (capped at VOLL).
Cannot:
- AS and reserve prices (the larger value stream in NYISO and, until 2024, ERCOT), until the reserve demand curve is added; capacity revenue; RTC+B state of charge coupling.
- Day-ahead against real-time spread (single period OPF, one forecast error).
- Multi-interval (5 minute) effects and strategic offers.

## 7. Candidates in notes/battery_examples.md
- Closest to an operator question: C (2 MWh, 1 MW, discharge in two of the four evening hours above a threshold with forced discharge at the end), then A. The IMM model uses threshold prices to charge or discharge with limited foresight, and a 2 h battery is a typical duration in both ISOs (1.6 h ERCOT average; 2 h modelled in NYISO). A and C also depend on joint hours, which is where our uncertainty enters.
- B (fixed 4 hour discharge) is the simplest and valid with existing runs, but 4 h is not the typical duration, and a fixed schedule is not a decision; use it as the mean-only baseline.
- Suggest ERCOT too: the same example at a Texas node, since ERCOT spikes and midday-evening shape are the most discussed value drivers there. Choice for the user.
- Caveat for any example: the IMM and Modo agree AS revenue is large in NYISO, so say plainly that the example covers the energy part only.

## 8. Duration and reserve participation sources (added 2026-12-17)
Read status: "read" means text or figure of the primary document was opened; chart values are read off the rendered figure and are approximate; "snippet" means web-search summary only (unverified). No DOIs involved (all items are reports or web pages), so no CrossRef check applies. Page numbers: printed page (PDF page).

Duration
- ERCOT, end of 2024: average battery duration 1.6 h (read). [Potomac Economics (ERCOT IMM), 2024 State of the Market Report, printed p. 22](https://potomaceconomics.com/wp-content/uploads/2025/06/2024-State-of-the-Market-Report.pdf) (already in section 3).
- ERCOT, end of 2025: 13,888 MW and 22,853 MWh operational, so 1.65 h (ratio computed from the two figures); 1.5 h at start of 2025; only 112 MW of systems over 2.5 h commissioned in 2025. Snippet, Modo Energy annual report ([link](https://modoenergy.com/research/ercot-battery-buildout-2025-annual-report)), paywalled. Unverified.
- US, units built through 2020: about 3.0 h average at nameplate power (read). [EIA, "Duration of utility-scale batteries depends on how they're used", Today in Energy, 25 Mar 2022](https://www.eia.gov/todayinenergy/detail.php?id=51798). No regional or yearly breakdown on that page. Older and national; not a good source for ERCOT.
- US hybrid (solar+storage) plants operating end of 2024: average duration 3.0 h. Snippet, LBNL Hybrid Plant Tracking 2025 ([PDF](https://emp.lbl.gov/sites/default/files/2025-10/Hybrid_Plant_Tracking_2025_final_v1.pdf)). Hybrids only, not standalone; unverified.
- LBNL 2021 hybrid configuration study: most attractive hybrids have 2 h storage with little difference to 4 h. Snippet only; unverified.
- NREL: Cole and Karmakar, "Cost Projections for Utility-Scale Battery Storage: 2023 Update", NREL/TP-6A40-85332 ([PDF](https://www.nrel.gov/docs/fy23osti/85332.pdf)). Built on 4 h systems (snippet); not a duration statistic. Not read.
- EIA, "Battery Storage in the United States: An Update on Market Trends" (release 25 Apr 2025, [page](https://www.eia.gov/analysis/studies/electricity/batterystorage/)): the page has no duration number; the data are in the linked Excel workbooks, which were not opened. Gap.
- Modo (snippet): two-hour ERCOT batteries out-earned one-hour in every month for two years, by 15% to 81%. Unverified.
- Peer reviewed papers using 1 to 2 h batteries in ERCOT or NYISO: none found by search. Gap.

Reserve participation, ERCOT (all read, Potomac 2024 SoM)
- Batteries' share of AS provided in 2024: 84% of Reg-Up, 77% of Reg-Down, 39% of RRS (printed p. 23). So batteries mostly provide regulation and fast frequency response (a type of RRS); ECRS and Non-Spin are also offered but need 2 h or 4 h of charge, and the IMM recommends a 1 h requirement (Rec. 2024-2).
- ESR revenue, energy vs AS (Fig. 23, printed p. 26, PDF p. 64; values read off the bars, approximate): 2023 total about $487M, of which energy about $68M (14%); 2024 total about $275M, energy about $120M (44%), AS about $155M (56%). The text confirms the direction: energy arbitrage revenue per kW has grown every year and AS became saturated (printed p. 26).
- AS day-ahead capacity prices, annual average, $/MW-h (Fig. 36 inset table, printed p. 47; text extraction, column order 2020 to 2024 checked against the quoted ECRS 2023 $76.77 and 2024 $9.62):
  - 2024: RRS 5.61, Non-Spin 7.23, Reg-Up 7.37, Reg-Down 3.90, ECRS 9.62.
  - 2023: RRS 20.66, Non-Spin 15.91, Reg-Up 34.61, Reg-Down 15.14, ECRS 76.77.
  - 2022: RRS 20.28, Non-Spin 23.30, Reg-Up 25.69, Reg-Down 9.62 (ECRS did not exist until June 2023).
  - Total AS cost per MWh of load: $0.98 in 2024, $3.74 in 2023 (Executive summary and AS section).
- EIA (read): ERCOT reported 8.1 GW of batteries at end of 2024, half primarily used for arbitrage; nationally 41% of capacity primarily arbitrage, frequency regulation next at 24% of capacity. [EIA, "Utility-scale batteries are more commonly used for price arbitrage", Today in Energy, 22 Sep 2025](https://www.eia.gov/todayinenergy/detail.php?id=66164). Self-reported primary use, not a revenue share.
- Stem white paper (vendor, 2023, snippet): 2 h beats 1 h in valuation for a 9.99 MW battery in four ERCOT zones. Unverified, not peer reviewed.

Reserve participation, NYISO (Potomac 2024 SoM, read)
- IMM model: most storage energy and AS revenue comes from selling day-ahead 10-minute spinning reserves; a 4 h battery earns only about $10/kW-yr more than 2 h (printed p. 20-21; already in section 4). This is a model, not observed revenue shares. The report gives no observed share of battery revenue from reserves.
- NYISO day-ahead AS prices, monthly, 2024 (Fig. A-15, printed p. A-15, PDF p. 197; read off the chart, approximate, $/MWh): 30-min reserve about $3.5 to $6.8, 10-min spinning about $4.5 to $10 (Eastern/NYC regions, stacked components), regulation capacity about $7 to $13. The inset table with annual averages did not extract; exact values are a gap.
- NYISO products relevant to batteries: 10-min spinning, 10-min total, 30-min reserves, regulation (same page).

Gaps
- No primary source giving an observed share of battery revenue from reserves in NYISO; no peer reviewed ERCOT/NYISO paper found for 1 to 2 h batteries.
- ERCOT 2025 full-year IMM report and Modo duration/revenue numbers not read in full.
