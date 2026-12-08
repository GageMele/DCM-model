# Round 15 results (job 57424871, 7 Dec 2026)

Models: **B** = G4r (Region depth curves + dT and distance by Ocean + 6-bump random profiles with SDs by Region + AR(1)); **BM** = B + MLD; **BMx** = B with MLD in place of dT. All 114,136 training rows (1 m), scored on 108 validation and 108 reserve casts.

## Does MLD help? No.
| comparison | validation elpd | reserve elpd |
|---|---|---|
| BM − B (add MLD) | −2.5 ± 6.6 | −3.1 ± 15.4 |
| BMx − B (MLD instead of dT) | −47.9 ± 63.3 | −44.3 ± 49.6 |

The DCM scores (CRPS of log peak, peak depth, excess) differ by less than 2 SE in every pair. Once dT is in the model, MLD adds nothing. **B stays the model.**

## The DCM, model B, by Region (2 km from shore)

**Typical curve** (date and cast effects at zero, the Region's median dT; median [95% interval] over 500 coefficient draws):

| Region | peak (chl / surface) | depth (m) | FWHM (m) | integrated excess (m) |
|---|---|---|---|---|
| South RS | 14.5 [11.5, 18.2] | 63 [61, 63] | 25 [24, 27] | 408 [309, 511] |
| North RS | 9.2 [7.0, 12.0] | 86 [85, 91] | 50 [43, 61] | 477 [363, 608] |
| Central RS | 8.1 [5.7, 11.4] | 87 [65, 93] | 63 [55, 74] | 458 [323, 640] |
| Mariana | 2.4 [2.1, 2.9] | 132 [121, 146] | open at 150 m | 94 [77, 116] |
| Samoa | 2.3 [2.0, 2.7] | 101 [99, 103] | 62 [53, 73] | 81 [64, 101] |
| Hawaiian | 2.2 [1.9, 2.6] | 124 [117, 133] | 68 [63, 72] (open at 150 m in 99% of draws) | 81 [63, 106] |
| NWHI | 1.5 [1.3, 1.7] | 102 [65, 121] | 87 [67, 102] | 39 [26, 57] |
| Equatorial | 1.04 [1.01, 1.08] (no DCM) | 36 | 25 | −35 [−42, −27] (a deficit) |

**Individual casts** (simulated new casts at 2 km against the observed casts; median [10%–90%]):

| Region | peak, simulated | peak, observed | depth, simulated | depth, observed | share > 10×, simulated / observed |
|---|---|---|---|---|---|
| South RS | 17.4 [8.3–31.6] | 15.7 [8.9–22.7] | 61 [53–66] | 60 [47–68] | 0.84 / 0.84 |
| North RS | 12.4 [5.4–30.4] | 11.6 [8.3–22.3] | 89 [73–140] | 86 [71–101] | 0.64 / 0.75 |
| Central RS | 10.9 [5.2–26.4] | 12.0 [7.3–26.8] | 84 [58–103] | 84 [57–99] | 0.57 / 0.76 |
| Mariana | 3.1 [1.8–6.5] | 4.4 [1.3–6.2] | 128 [86–150] | 127 [102–150] | – |
| Hawaiian | 2.9 [1.7–5.2] | 3.3 [1.5–5.3] | 120 [83–146] | 121 [98–140] | – |
| Samoa | 2.8 [1.7–4.8] | 2.6 [2.1–6.2] | 101 [83–133] | 95 [78–112] | – |
| NWHI | 2.0 [1.4–3.4] | 1.5 [1.2–5.1] | 103 [54–139] | 98 [42–129] | – |
| Equatorial | 1.2 [1.0–1.9] | 1.1 [1.0–1.5] | 47 [16–113] | 36 [12–88] | – |

The typical curve has a lower, wider peak than the typical cast. Each cast peaks at a slightly different depth, so averaging the curves flattens the peak. Report both.

## What still misses
- **Pacific deep:** at 120–140 m the predicted median is too low for Mariana (2.3 against 3.2 observed) and Hawaiian (2.2 against 2.7). The typical-curve plots show the same gap. Mariana's peak per cast comes out 3.1 against 4.4 observed.
- **Simulated Red Sea casts:** too broad and not peaked enough. FWHM is 43 m against 34 m observed, and the share above 10× is 0.57 against 0.76 (Central RS). The low tail is too heavy.
- **Held-out 80% coverage:** for the peak ratio this is 0.72 to 0.74 overall, and low in the Pacific (NWHI 0.36, Hawaiian 0.50).
- **2 km against own distance:** at 40–60 m the Red Sea median rises by about 1–2× at 2 km. Only a handful of Red Sea casts lie that close to shore, so this is an extrapolation.

## Effects (typical curve, the Region's 25th → 75th percentile of dT)
dT raises the Red Sea peak: South RS +4.8× [3.8, 6.4], North RS +1.6× [1.1, 2.3], Central RS +0.4× [0.1, 0.7]. It slightly lowers the Hawaiian and Mariana peaks (−0.3×).
