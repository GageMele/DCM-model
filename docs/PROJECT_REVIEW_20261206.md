# Steering the DCM model back to enhancement

*Review of the whole repository, the Ibex run logs and the project conversation, written on 6 December 2026 after Gage asked whether the project had moved away from its goal. Elpd values are comparable only within a campaign.*

Yes, the project drifted. The drift was in what the models were scored on and what they reported; the base quantity stayed the same. Gage's original notebook (dated 17 September 2025) already answered the question he restated on 6 December 2026. It modelled `chl_norm = (Chl − surface)/surface`, with the surface taken as the cast's 5–15 m median, using a Gaussian brms GAMM with one depth spline per Region, a log10-distance slope and date/ENSO intercepts. From that fit it reported each Region's **DCM depth, peak enhancement and width with 95% intervals at 1 km from shore**. Since then, about 900 brms fits and more than a dozen mgcv rounds have tested roughly 30 formula families. Their lasting lessons are all about honest uncertainty:

- model the log ratio;
- give every cast its own random profile;
- model the strong correlation between neighbouring metres (AR(1) alone was worth +6,218 / +7,886 held-out elpd);
- let the spread vary by Region and depth.

The drift came in two waves. Claude proposed most of each wave, and Gage approved the steps on decision cards. First, October–November turned a regional-curve question into an MLD-shape and forecasting programme, scored on RMSE, onset error and elpd. Second, 2–6 December replaced the continuous enhancement with ordinal 1.5×–6× bins, which cannot express the Red Sea DCM: **26–39% of Red Sea rows at 30–130 m exceed 6×, up to 90×**. Today's model is continuous: log(chl/surface) on all 1 m rows with AR(1). That puts it back on the goal, and its predicted medians are within about 10% of the observed ones. Three problems remain: its Red Sea bands are too narrow at DCM depths, mgcv round 14 has not reported, and no output since 2 December says how much enhancement the DCM holds. The way back is to finish round 14 and then report again what the original notebook reported (per-Region peak ratio, peak depth, width and integrated enhancement, with posterior uncertainty), while re-testing MLD, treating the 2 km Red Sea curves as extrapolation, checking quenching, and cross-checking against the raw `DCM_*` columns.

## The 2025 notebook already measured DCM enhancement

The first artefact is a brms notebook titled "DCM accessibility - Andrew", authored by Gage Mele and dated 2025-09-17. It defines the response on lines 126–134 exactly as the project still defines it today: `surface_chl = median(Chl[Depth_m >= 5 & Depth_m <= 15])` and `chl_norm = (Chl − surface_chl)/surface_chl` ([original notebook](../archive/notebooks/original_final_50.Rmd)). The earliest surviving formula is a straight line in depth with one slope per Region, `chl_norm ~ 1 + Region:depth + log10_distance + enso`. The comment log then traces a sequence of steps:

- Gaussian GAMs with k = 5 smooths;
- a brief Student-t;
- date and ENSO random intercepts;
- the choice between candidates by `bayes_R2`, which ran 0.42–0.47.

Gage's own notes keep pointing at depth: "maybe remove Region fixed effect because we only care about the depth really." **MLD was not in the original model at all.**

The final original equation, saved as `my_model_50_FINAL`, was:

```r
andrew_form <- bf(chl_norm ~ 1 + Region + log10_distance +
                    s(depth, by = Region, bs = "cr", k = 15) +
                    (1|Ocean:Region:date) + (1|Ocean:Region:enso),
                  family = gaussian())
```

It was fitted to **255,369 raw rows at 10–250 m**, excluding KAUST. Each chain ran for about 10–11 days, with max R-hat 1.0017 and no divergences. The posterior gives these values ([ORIGINAL_REVIEW](../DCM_Ibex_targeted_tests/ORIGINAL_REVIEW.md)):

- distance: −0.21 surface units per tenfold increase in distance from shore;
- one residual SD of **1.49 surface units at every depth**;
- date SD 0.33;
- ENSO SD 0.69.

The notebook's outputs were the original deliverable. For each posterior draw and Region it took the population curve (`posterior_epred` with group effects removed) at `log10_distance = 0`, i.e. 1 km from shore. From that curve it extracted:

- `dcm_depth`, the depth of the maximum;
- `max_val`, the peak enhancement;
- the full width at half maximum;
- an enhancement-weighted depth SD.

It summarised each with a median and 95% interval and plotted "Posterior DCM depth by Region" and "DCM diffuseness (FWHM) by Region". A second layer used `posterior_predict` to draw probabilities of exceeding 1.25× to 6× the surface at each depth, and Ocean-level curves came from averaging the Region posteriors ([original notebook, lines 2150–2340 and 2468–3188](../archive/notebooks/original_final_50.Rmd)). **Every element of "how much enhancement is in the DCM" was there: peak size, peak depth, width, near shore, per Region, with uncertainty.**

The notebook had one real flaw, and it was in the uncertainty rather than the question. With one Gaussian sigma for all depths and every 1 m row treated as independent, its exceedance plots showed **a 30–50% chance of more than 1.5× enhancement at 10 m and at 250 m, where there is almost none** ([3 Dec status report](STATUS_REPORT_20261203.md)). A refit in that style on 2 December gave P(>1.5×) = 0.325 at 10–20 m against 0.012 observed ([Ibex run logs](../operations/)). By 21 October the campaigns had also found that about 6% of Gaussian predictive draws fall below −1, which is impossible chlorophyll, and that the median lag-one residual correlation within a cast is about 0.97 ([21 Oct review](../results/20261021/review_findings.csv)). The same review found the original equation the best of three on **peak-depth error (18.6 m, against 21.2–21.3 m for the MLD-shift models)**.

**Interpretation:** the original curve and its DCM summaries were probably sound as point estimates, while their intervals were too narrow and the exceedance plots were wrong. The repair the project needed was therefore narrow: fix the variance and the within-cast dependence, and keep the estimand.

## About thirty formula families, and what each one showed

The table compresses the record into one line per family. Elpd values are comparable only within a campaign, because splits and scoring changed between them.

| # | Family (dates) | Core formula | What it showed | Fate |
|---|---|---|---|---|
| 0 | First sketch (2025) | `chl_norm ~ Region:depth + log10_distance + enso` (straight line per Region) | Replaced by smooths before any recorded fit | Dropped |
| 1 | **Original `andrew_form`** (Sept–Oct 2025) | Gaussian `chl_norm ~ Region + log10_distance + s(depth, by=Region, k=15)` + date and ENSO intercepts, 10–250 m | Clean convergence; distance −0.21 per decade; one σ of 1.49 makes P(>1.5×) ≈ 0.3 at the surface; best of three on peak depth in Oct | Benchmark |
| 2 | Regional MLD tensor (13–14 Oct 2026) | `t2(depth, log10_distance, MLD, by=Region, k=c(15,5,5))` | Too slow; RMSE 4.7–8.9; none passed convergence | Dropped |
| 3 | A/B/C MLD, Gage's equations (15 Oct) | + MLD; + MLD·g(depth); MLD·g(depth) in place of Region curves | Little consistent gain; MLD cannot replace Region curves (RMSE 1.93 vs 1.46) | Dropped |
| 4 | Regional σ (16–21 Oct) | `sigma ~ 0 + Region` | 90% interval score −25% (7.34 → 5.49), the largest October gain | Kept; grew into σ by Region × depth |
| 5 | MLD shifts (20 Oct) | `s(depth − 0.5·MLD, by=Region)` | Onset error 11.2 vs 16.0 m; beat no-MLD in 8 of 8 unseen-date comparisons; peak depth worse | Default until 2 Dec; dropped 3 Dec |
| 6 | Shape grid, 282 cases (22 Oct) | MLD × depth by Region, tensors, imposed "sharpening" warps | Best seen-date RMSE (1.41 vs 1.54), but driven by a few casts; worse on unseen dates; warps unsupported | Dropped |
| 7 | Lognormal on chl_norm + 1 (9 Nov) | `ratio ~ …, family = lognormal()` | +5,600 / +4,500 elpd vs Gaussian; no negative chlorophyll | Kept as the log ratio |
| 8 | Gaussian-peak profile (Nov) | background + peak with amplitude, depth and width by Region, MLD and distance | Best seen-date elpd (−9,001); largest peaks in the Red Sea; MLD lowers amplitude about 7.5% per SD; unseen-date fit never converged (R-hat 1.68) | Dropped |
| 9 | Depth-as-factor "histograms", 5 m and 1 m (9–22 Nov; Gage asked for these) | one effect per depth bin | Best seen RMSE (1.40), but per-bin effects do not transfer to new dates | Dropped |
| 10 | Error-structure stack (25–30 Nov) | Student-t on log ratio + date offset and slope + σ below MLD | Best brms (−5,369 / −6,249), but more data scored worse; cov90 0.85; unseen onset error 18 m | Superseded 2 Dec |
| 11 | Basics ladder, mgcv (2 Dec) | depth → Ocean → Region → date/cast effects → one covariate | Cast offset + slope: −13,506 → −3,487; dT best covariate (+275); MLD +34; distance −110; 5-minute mgcv with cast effects beat 35-hour brms without them | Kept |
| 12 | Ordinal bins F1/Q1/B7v (2–6 Dec) | `ocat` on 7 classes cut at 1.5×–6×; anchored date/cast offsets; dT | Best Brier (0.108); surface correct (0.014 vs 0.012); cannot express >6× | Rejected by Gage 6 Dec |
| 13 | Continuous log ratio + AR(1) (6 Dec, rounds 12–13) | Gaussian log(chl/surface); σ by Region × depth; AR(1) within cast; anchored effects | AR(1) +6,218 / +7,886; medians within ~10%; Red Sea cov90 0.70 at 60–100 m | Current; round 14 pending |

Sources for rows 1–6: [EQUATIONS](EQUATIONS.md), [21 Oct review](../results/20261021/review_findings.csv), [25 Oct review](../results/20261025/README.md), [results and interpretation](RESULTS_AND_INTERPRETATION.md). Rows 7–10: [9 Nov](../results/20261109/README.md), [15 Nov](../results/20261115/README.md), [1 m bins](../DCM_Ibex_bins1m/README.md) and [2 Dec](../results/20261202/README.md) results. Rows 11–13: [Ibex run logs](../operations/) and [6 Dec results](../results/20261206/README.md).

### What held up

**Region-specific depth curves are essential.** Swapping them for MLD raised RMSE from 1.46 to 1.93. In the mgcv ladder, moving from Ocean curves to Region curves gained about 6,000 elpd (−19,536 to −13,506).

**Almost every other large gain came from the error model, not the mean.** The steps were:

- regional sigma (−25% interval score);
- the log scale (+5,600 elpd);
- a per-cast offset and depth slope (about +10,000 elpd in the ladder, and the first change that made more data help rather than hurt);
- anchoring the random effects to zero at 10 m (+1,089 ± 412 / +1,628 ± 408 elpd), which, with later changes, brought surface P(>1.5×) from about 0.27 to 0.014–0.05 against 0.012 observed;
- AR(1) within cast.

Sources: [Ibex run logs](../operations/); [2 Dec ladder](../operations/RUN_LOG_20261202_20261203.md).

**Interpretation:** none of this changes the shape of the regional curve much. All of it decides whether a credible interval on DCM enhancement can be believed. That makes it necessary groundwork for the goal, even though it was often pursued for its own sake.

### What the covariates showed

**dT** is Gage's own 2 December idea: the temperature drop below the surface, a proxy for the top of the thermocline. It was the best single covariate in the ladder (+275) and, in its by-Ocean brms form, the only clear structural gain among the ordinal models (+421 ± 198 on reserve) ([Ibex run logs](../operations/)).

**MLD** gave consistent but modest gains, and they were measured on scores that do not target the DCM. Specifically:

- the half-shift improved onset by about 5 m and won every unseen-date comparison in October;
- as a ladder covariate, MLD added only +34, and half-MLD +85 (+665 on reserve);
- removing it in round 3 cost −646 ± 259 on reserve.

**Distance** barely moves predictive skill, but it shifts the near-shore curves.

**ENSO** adds nothing estimable: every Red Sea cast is La Niña, and El Niño appears only in Mariana.

### What failed, and the signal that was missed

Tensors, imposed warps, depth-bin histograms and date curves all failed, mostly by over-fitting seen dates.

The finding most relevant to Gage's question came on 15 November: **"strong peaks are predicted at about half their size"** on new dates, for example 22× observed against 9–10× predicted in the Central Red Sea ([15 Nov results](../results/20261115/README.md)). No campaign targeted it. The parametric peak model (row 8) was the one model whose parameters directly encoded DCM amplitude, depth and width, and it was dropped because its unseen-date fit never converged.

## Two waves of drift, mostly steered by Claude

The dated record shows where the project left the goal and where Gage pulled it back. Times on 2 and 6 December are UTC.

| Date | Turn | Proposed by | Effect on the goal |
|---|---|---|---|
| 17 Sep – Oct 2025 | Notebook: chl_norm, Region curves, DCM depth/peak/FWHM and exceedance at 1 km; final fit `my_model_50_FINAL` | Gage | On goal; uncertainty flawed |
| 13–14 Oct 2026 | MLD enters as a regional 3-D tensor; Ibex at 10–150 m on raw 1 m rows; reference prediction moved from 1 km to regional-median distance and MLD | Gage (MLD hypothesis, raw rows); the reference-distance change appears only in Claude's workflow README as a cleanup choice | Off: MLD becomes the organising question; near-shore reference lost |
| 15–25 Oct | A/B/C, then 586 registrations: regional σ, shifts, 282-case shape grid; scoring moves to held-out RMSE, onset, peak | Gage (A/B/C); Claude (campaign designs) | Mixed: σ on goal, shape programme off |
| 27 Oct | Model choice moves to unseen dates | Claude | Off: forecasting criterion |
| 28 Oct – 9 Nov | 5 m bin medians for screening; lognormal default; histogram models | Claude; Gage approved bins and asked for histograms | Neutral |
| 15 Nov | Strong peaks predicted at half their size | Finding | Directly relevant; not pursued |
| 22 Nov | "No 5 m bins (the final model runs on the full raw data)" | Gage | On goal |
| 25–30 Nov | Families, date slope, σ below MLD; Student-t combo20 becomes the reference | Claude, approved on cards | Off: tuned for elpd |
| 2 Dec 08:14 | "Things have gotten a bit lost"; restart from basics in mgcv | Gage | Back toward goal |
| 2 Dec 08:45–12:00 | Ladder shows cast effects dominate; the surface artefact is fixed with ordinal 1.5×–6× bins | Claude | Off: the target is redefined |
| 2–3 Dec | MLD shift dropped (Gage's preference); every MLD form dropped on bin scores; F1 declared final | Gage (shift); Claude (the rest) | Off: premature closure |
| 4–6 Dec | brms round 1 trained on every 5th metre; priors fixed; near-reef curves at 2 km | Gage asked for brms and near-reef curves; Claude chose the thinning | Off: thinning breaks the 22 Nov instruction |
| 6 Dec 09:09 | "No bins … full posterior … all of the depths" | Gage | Back on goal |
| 6 Dec 10:06–12:31 | Rounds 12–13: AR(1) and spread; coverage failure traced; round 14 submitted; brms2 cancelled | Claude, run by Gage | On goal (uncertainty) |
| 6 Dec 12:34 | Second drift alarm; this review | Gage | — |

Sources: [campaign history](CAMPAIGN_HISTORY.md), [decisions](DECISIONS.md), [Ibex workflow README](../DCM_Ibex_workflow/README.md), the project conversation (not in the repo).

Gage's statements of the goal never changed. On 2 December he wrote, "We are just looking at predicting the vertical distribution of normalized chlorophyll across different regions." On 4 December: "we just want to look at how the enhancmenet of chl-a relative to the surface changes with depth in these different reasons, and we really only care near coral reefs so like a distance from shore = 0 situation." On 6 December: "we are trying to predict the relative difference between chl in the surface and at depth to say something about how much enhancment is in the deep chlorophyll maximum" (project conversation, not in the repo). All three describe the original notebook.

The table below separates the evidence for each drift from the explanation, which is interpretation.

| Drift | Evidence | Why it happened (interpretation) |
|---|---|---|
| **1. MLD became the question** | MLD absent from the original. By 25 Oct, 586 Ibex registrations, mostly MLD variants. Repo docs restate the goal as whether MLD "may alter the onset, position, height, width, and steepness" | A legitimate hypothesis of Gage's absorbed the compute: each campaign produced a new MLD variant worth testing, and nobody re-asked whether the regional curve was done |
| **2. Scores replaced the estimand** | Selection moved from `bayes_R2` to held-out RMSE and onset, then unseen-date elpd, then Brier of P(>1.5×). DCM-depth and peak-size errors were computed in the 2 Dec ladder and appear in no later script. In the ladder, adding cast effects gained ~10,000 elpd while DCM-depth error moved only 16.6 → 15.2 m; the best covariate by elpd (dT) had a DCM-depth error of 18.7 m | Statistical scores rank models automatically every round; DCM metrics were never wired into scoring, so they could not steer anything |
| **3. A display became the response** | 2 Dec 08:45, Claude: "model your enhancement bins directly with an ordinal GAM". The 3 Dec status report: "The plots ask for the probability of each enhancement bin". 26–39% of Red Sea rows at 30–130 m exceed 6× | Fixing the surface artefact by the route that won the probability score turned Gage's post-hoc plot categories into the likelihood |
| **4. Workarounds instead of the root cause** | ~0.97 within-cast correlation documented by 21 Oct; cast effects first added 2 Dec; AR(1) first fitted 6 Dec. Meanwhile 5 m binning, thinning, σ and date-slope tuning; "more data made every model worse" | Overconfidence was treated symptom by symptom across about 900 brms fits on a misspecified error model |
| **5. A procedural requirement was broken** | 22 Nov: final model on full raw data. 4–6 Dec: brms trained on every 5th metre, justified by a Brier tie. Claude on 6 Dec: "the 5 m thinning was my mistake" | Speed |
| **6. Premature closure and a lagging record** | "We have a final model" on 3 Dec, one day after the restart; Gage: "I don't want to stop yet". `main` still presents F1 as final; START_HERE and SCIENTIFIC_BACKGROUND remain MLD-centred; DECISIONS has no entry after 2 Dec | Pressure to declare a deliverable; documentation updated by banner rather than by decision |

Sources: [START_HERE](START_HERE.md), [SCIENTIFIC_BACKGROUND](SCIENTIFIC_BACKGROUND.md), [status report](STATUS_REPORT_20261203.md), [2 Dec ladder](../operations/RUN_LOG_20261202_20261203.md), the project conversation (not in the repo).

### Who drove each wave

The November–December record is unambiguous. Gage never asked for lognormal, σ by depth, the date slope, the half-MLD coordinate, ordinal bins or 5 m thinning. Claude proposed each one, and Gage approved them on decision cards. Gage did ask on 25 November whether other likelihood families were worth testing, and Claude chose and ran them, Student-t among them. The cards framed each choice as which tests to queue, not whether a test served the goal; that last point is interpretation. October is less certain, because only Claude-written paraphrases of Gage's requests survive. The MLD hypothesis and the A/B/C equations were his, and the first MLD tensor arrived in his 14 October notebook. The 282-case shape grid, the later tensors and warps, and the scoring rules came from Claude's campaign designs.

Gage's own interventions repeatedly pulled the work back:

- 22 November: raw 1 m rows;
- 2 December: restart, simple models, temperature and dT;
- 4 December: near reefs, covariates as controls;
- 6 December: no bins, all depths.

The two places where his requests fed the drift were the MLD hypothesis and the 9 November histogram models. Neither was harmful as a test. Both became harmful as a direction.

### The case for the detours

The steelman is real. The original exceedance plots were wrong by a factor of about 25 at the surface. Without cast-level random profiles and AR(1), any interval on DCM enhancement would have been overconfident, and it took most of these campaigns to find that out. Several useful pieces came out of the detours:

- the ordinal detour produced the 10 m anchoring that fixed the surface;
- the October MLD work established a genuine onset effect;
- the brms prior tests found that the old normal(0, 2.5) prior biased the Region curves until Region was sum-coded.

**Interpretation:** the methods were mostly right. What went wrong was that the target drifted while the methods improved.

## Today's continuous model is on goal but not yet trustworthy at the DCM

Since 6 December the model is a Gaussian on **y = log(chl/surface chl)**, fitted on all 114,136 1 m rows of the 75% training casts. Its terms are:

- Region depth curves (k = 15);
- dT by Ocean with a depth interaction;
- log distance by Ocean with a depth interaction;
- anchored date and cast offsets and slopes;
- residual spread by Region × depth;
- AR(1) within cast, with lag-one correlation 0.83.

Round 12 scored it on all 1 m rows of 108 validation and 108 reserve casts ([round 12 script](../DCM_mgcv/round12/round12.R)). AR(1) was the largest single gain in the project's history (**+6,218 ± 756 / +7,886 ± 1,071 elpd**). Predicted medians match observed medians **within about 10% in every Region and depth band**: 8.0× against 8.0× in the Central Red Sea at 80–100 m, and 8.4× against 8.5× in the South Red Sea at 60–80 m ([6 Dec results](../results/20261206/README.md)). It is the first model since November that can say "the typical Central Red Sea cast is about eight times its surface at 80–100 m" without a 6× ceiling. It is also the first whose predicted magnitudes have been checked against the observed ones Region by Region and band by band.

The uncertainty is mis-shaped exactly where the goal lives. Overall 90% coverage is fine (0.91), but it hides three local failures:

- Red Sea coverage on reserve casts is 0.76 (round 12), and **0.70 at 60–100 m** (round 13);
- Pacific bands are about twice too wide at 20–60 m (coverage 0.99 in round 13);
- the model predicts P(>20×) at 30–130 m in the Central Red Sea as 0.015, against 0.106 observed.

Round 13 let the random-effect SDs differ by Ocean or Region. The gain was only +64 ± 28 / +189 ± 119, and coverage did not improve. The diagnosis is structural. An offset plus a straight-line depth slope pivoting at 80 m gives between-cast variance of the form va + vb·((d − 80)/50)², which is smallest at 80 m, "exactly where the Red Sea DCM varies most" ([6 Dec results](../results/20261206/README.md); [run log](../operations/RUN_LOG_20261203_20261206.md)).

**Round 14 was submitted on 6 December (job 57356281) and has not reported.** It replaces the offset and slope with a smooth random profile per date and cast: six Gaussian bumps centred at 30–155 m, 20 m wide, ramped in from 10 m, with one SD per bump by Ocean (G4) or by Region (G4r) ([round 14 script](../DCM_mgcv/round14/round14.R)). This matters for the goal, not just for coverage. Per-cast DCM peaks come from these random profiles, so their spread at 60–110 m sets how large an individual cast's DCM can be.

**The brms continuous model (brms2) was cancelled pending round 14.** Its C1 (Student-t + AR(1)) and C2 (Gaussian + AR(1)) fits on all 1 m rows used the round-13 effect shape, so their bands would have been wrong in the same way. The source already defaults to the bump effects, but the installer has not been rebuilt ([brms2 source](../DCM_brms/round2/src/brms2.R); [run log](../operations/RUN_LOG_20261203_20261206.md)).

Six things remain open:

- Student-t with AR(1) has not been fitted to the real data, because the brms C1 fit that would test it was cancelled.
- No continuous model since 6 December has been scored on unseen dates; rounds 12–13 scored held-out casts only.
- MLD has not been re-tested since the response became continuous.
- The posterior predictive check on the fitted data, which Gage asked for on 2 December, has not been run for the continuous model.
- Results from round 11, brms B8v and B5w were never read.
- On the record side, the `main` branch still presents F1 as the final model. The `handover-update-20261206` branch, pushed on 6 December, corrects the README banner, but its docs still frame MLD as the central hypothesis.

## Six steps lead back to a DCM enhancement estimate

The recommendations follow from one principle: **every model from now on is judged first on how well it recovers DCM enhancement, and only second on elpd.** The steps are in priority order. Step 3 is a few minutes of mgcv and answers several open questions at once.

| Priority | Action | How it serves the goal | Done when |
|---|---|---|---|
| 1 | Write the estimand down with Gage (step 1 below) | Makes "how much enhancement" the selection target | Gage signs off; recorded in DECISIONS |
| 2 | Read round 14 and choose the random-profile shape on Red Sea 60–110 m coverage and DCM-metric error, as well as elpd | The DCM depths are where the bands fail | Reserve Red Sea cov90 at 60–100 m near 0.9 |
| 3 | One mgcv round on the round-14 winner (step 3 below) | Restores the original notebook's outputs and closes three open questions | A predicted vs observed DCM table by Region |
| 4 | Rebuild brms2 on the frozen structure (step 4 below) | Delivers the full posterior Gage asked for | Converged all-cast fit with a posterior DCM table |
| 5 | Report with explicit caveats (step 5 below) | Keeps claims honest | Figures and DCM table drafted |
| 6 | Bring the repo up to date (step 6 below) | Prevents a third drift | Repo matches the current state |

**Step 1: agree the estimand.** "How much enhancement is in the DCM" can mean three different quantities:

1. the peak of the Region's typical-cast curve, which is what the original notebook computed from `posterior_epred`;
2. the distribution of individual casts' peak ratio and peak depth;
3. the depth-integrated excess enhancement, ∫(ratio − 1)dz over 10–150 m.

The first is systematically lower and broader than the second. When casts with DCMs at different depths are averaged, the peak is smeared. That is the same effect behind November's "peaks predicted at half their size" ([15 Nov results](../results/20261115/README.md)). The continuous all-rows posterior can deliver all three after the fit. Quantities 1 and 3 come from draws of the regional curve. Quantity 2 comes from simulating new-cast profiles with their random profile and AR(1) noise, then taking each profile's maximum and the depth where it occurs. This is why Gage's "full posterior so I can decide the display afterwards" is the right design.

**Recommendation:** report all three, with the peak ratio, peak depth and FWHM defined as in the original notebook, so that the old and new numbers can be compared directly. The probability that the peak ratio exceeds 2 is a useful extra, because it is Cornec et al.'s global BGC-Argo DCM criterion: maximum greater than twice the median of the top 15 m ([Cornec et al. 2021](https://doi.org/10.1029/2020GB006759)). It ties the Red Sea and Pacific results to the published literature. Brewin et al.'s northern Red Sea float model uses the same normalisation: its Gaussian peak parameter is enhancement relative to surface, bounded at 100× ([Brewin et al. 2022](https://pmc.ncbi.nlm.nih.gov/articles/PMC9285788)).

**Step 2: freeze the random-profile shape on round 14.** Choose between G3, G4 and G4r on Red Sea 60–110 m coverage and DCM-metric error, as well as elpd.

**Step 3: one combined mgcv round on the round-14 winner.** It should add five things:

- DCM summary scoring on the held-out casts: predicted against observed peak ratio, peak depth, width and integrated excess, per Region.
- A cross-check against the raw CTD columns `DCM_depth`, `DCM_value`, `DCM_thickness` and `perc_of_surface`. These are in every data file and have never been used. Their derivation is undocumented, so first confirm they use the same 5–15 m surface.
- MLD re-entered as a covariate, not a shift: a main effect plus a depth interaction alongside dT, compared on elpd and the DCM metrics. The round-3 decision to drop it was made on ordinal Brier scores, while the continuous fit preferred MLD on reserve (−646 ± 259 without it).
- Curves at the casts' own distance, at 2 km and at 5 km, each printed with the number of casts that support it.
- A day/night split of casts, if the raw `time` column is cast time. It has not been verified.

Even if MLD adds no skill, a dT/MLD effect plot answers Gage's 4 December wish to "say something about how the changes to the mixed layer depth or the vertical profile of temeperature changes how chl is distributed". Expect dT and MLD to share information.

**Step 4: rebuild brms2 on the frozen structure.** Run Student-t against Gaussian, both with AR(1) and on all 1 m rows. Fit first on 75% of casts for validation, then on all 1,080 casts. Save draws on the Region × 1 m grid, plus the step-1 DCM summaries per draw. Add a posterior predictive check on the fitted data and the prior sensitivity runs Gage asked for.

One mathematical caution: under a Student-t on the log ratio, the mean enhancement ratio is infinite. Report medians and quantiles only, or use the Gaussian + AR(1) fit if a mean is needed.

**Step 5: report with explicit caveats.** Five belong in the write-up.

*The 2 km Red Sea curves are extrapolation.* Only 1 of 79 Central, 3 of 55 North and 1 of 60 South Red Sea casts lie within 2 km of shore; 4, 6 and 10 lie within 5 km. The regional medians are 28–42 km. Moving every cast to 2 km raises the Red Sea median by 3 to 5 units of chl/surface at 40–80 m, an effect carried by a single distance effect shared by all three Red Sea regions ([6 Dec results](../results/20261206/README.md); [Ibex run logs](../operations/)). Report 5 km alongside, with the cast counts. In the Pacific, also note that island mass effects raise surface chlorophyll near shore, which would lower the ratio even if the DCM itself were unchanged ([Gove et al. 2016](https://pmc.ncbi.nlm.nih.gov/articles/PMC4757766)).

*Quenching and time of day.* Daytime non-photochemical quenching biases surface fluorescence low by about 44% in quenched profiles ([Baldry et al. 2024](https://www.frontiersin.org/journals/marine-science/articles/10.3389/fmars.2023.1302999/full)). Because the surface is the denominator, that alone would inflate a cast's ratio by about 1.8×; this figure is arithmetic, not a measured effect in these data. DCM depth is robust to quenching, while near-surface parameters and width are not ([Mignot et al. 2011](https://bg.copernicus.org/articles/8/2391/2011/bg-8-2391-2011.pdf)). So the peak depth is the firmer result and the peak size needs the caveat.

*Extreme ratios.* Check absolute surface chlorophyll for the 30–90× casts, where a small denominator or a sensor offset can manufacture enhancement.

*What fluorescence measures.* Frame the results as chlorophyll-fluorescence enhancement, not biomass enhancement.

*The 150 m floor.* The fitting range stops at 150 m, so any deeper DCM gives only a lower bound.

**Step 6: bring the repo up to date.** Add DECISIONS rows for 2–6 December, rewrite the goal paragraphs in START_HERE and SCIENTIFIC_BACKGROUND around the estimand, and merge the 6 December branch. Then read or close the orphaned jobs (round 11, B8v, B5w). Every future round's status script should print the DCM table next to elpd.

## Conclusion

The goal never moved; the yardstick did. Each step away was locally defensible because it won a held-out score: RMSE in October, unseen-date elpd in November, Brier at 1.5× in December. None of those scores measured the quantity Gage cares about. The DCM-specific metrics the project did compute (peak depth and height errors in October, `dcm_mae` and `peak_mae` in the 2 December ladder) never decided a choice and disappeared after the restart. The most useful change is cheap and procedural: make the predicted-versus-observed DCM table part of every round, so that a model which improves elpd but changes the DCM numbers is seen as changing the answer.

The scientific payoff is closer than the history suggests. The current continuous model already reproduces the regional medians: the typical Red Sea cast is about 8× its surface at the DCM, far above the 2× threshold the global literature uses to call a DCM at all. Across 30–130 m, Pacific medians stay at 0.9–1.5×, and no more than 2% of Pacific rows exceed 6×. What is left is to make the per-cast spread at the DCM credible (round 14), put intervals on the peak size, depth and width (steps 3–4), and state clearly where "near the reef" is supported by data and where it is extrapolation. That is the original notebook's deliverable, rebuilt with the uncertainty it lacked.
