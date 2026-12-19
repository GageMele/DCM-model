#!/usr/bin/env Rscript
# brms round 2 (6 Dec 2026): continuous Bayesian model of the enhancement itself, no bins.
# Response y = log(chl / surface chl) = log(chl_norm + 1), on ALL 1 m rows.
#   C1  Student-t, spread (sigma) by Region and depth, AR(1) residuals within each cast (the candidate)
#   C2  the same with Gaussian residuals
#   C3  C1 without the AR(1) term (shows what linking neighbouring metres changes)
# Mean (all models): sum-coded Region + Region depth curves + dT by Ocean (+ depth x dT) + log10
# distance by Ocean (+ depth x distance) + date and cast effects anchored at 10 m (offset and slope
# below 10 m, so every cast starts at ~1x at the surface). Effect shape (EFFECTS): bumps (default) = a
# smooth random depth profile per date and cast from 6 anchored Gaussian bumps, one SD per bump (round 14),
# or slope = offset + linear slope (rounds 12-13, whose spread is forced to be smallest at 80 m). SDs
# separate by EFF_BY (Region, default since round 14, or Ocean). No MLD term.
# DATE_AR=1 (default since 9 Dec, mgcv round 19 model BH7, +812 elpd over B and +217 over the cruise model BC in
# 5-fold date cross-validation): in the Pacific / Equatorial Regions the date profiles follow an AR(1) process over
# calendar day (correlation exp(-gap / DATE_R), DATE_R = 7 days) per Region and bump, so dates a few days apart share
# most of their profile; in the Red Sea (one ~2-week cruise per Region) they stay independent per date. Held-out casts
# get their date effect from the neighbouring training dates (Markov interpolation, with its variance); curves for a
# new cast use a new date (stationary variance). Built as custom Stan code inside the threaded AR(1) code (p_thread.R).
# CRUISE=1 (off; round 17 model BC): a random profile per Region visit of a Pacific cruise.
# AR(1): brms ar(time = depth, gr = cast_f, p = 1): each row's residual carries a share (ar[1]) of the
# residual of the metre above, so 29 m and 30 m are linked and the 1 m rows are not counted as
# independent evidence.
#
# MODE=fit (default) fits and saves; held-out scoring and curves follow unless FINAL=1 (no held-out
# casts) or MODE=curves. MODE=score / curves rerun those parts on a saved fit. MODE=compare prints all
# finished models. MODE=priorsense runs power-scaling prior sensitivity on a saved fit. DRY=1 checks
# the data and the Stan code only.
#
# Held-out scoring (validation and reserve casts, every 1 m row; the cast's date and cast effects are
# new and integrated out, per posterior draw):
#   elpd_cast  log predictive density of each cast's whole profile (AR(1) included; new effects integrated
#              out exactly for Gaussian, by Laplace + importance sampling for Student-t), chl_norm scale
#   cov50, cov90  share of rows inside the central 50% / 90% predictive interval (from simulated new
#              profiles, AR(1) included), also by depth band and Ocean
#   brier15, rps, calib15/3/6  from the implied P(> 1.5x ... 6x); P(> 10x), P(> 20x) at 30-130 m
# Curves (the full posterior, for any display later): for every posterior draw and every Region x 1 m
# depth, over all primary casts (their dT and distance), at their own distance and with every cast at
# NEAR_KM km from shore:
#   eta   mean log ratio of a typical cast (exp(eta) = the typical cast's chl / surface)
#   exc   P(chl / surface > k) for a new cast, k in KGRID (1.1x ... 50x)
#   qnt   5, 25, 50, 75, 95% quantiles of chl / surface for a new cast
# saved as curves/<MODEL>_draws.rds (arrays draws x Region-depth x ...), with CSV summaries (posterior
# mean and 90% interval) and plots. The saved fit (fits/<MODEL>.rds) allows any other summary.
# Settings: DATE_AR (1), DATE_R (7), CRUISE (0), MODEL, MODE, FINAL, TRAIN, THIN (1 = every metre; >1 only for tests), DATA_DIR, CTD_INPUT,
# OUT_DIR, BACKEND (cmdstanr), CHAINS (4), THREADS (per chain, 4; for AR(1) models > 0 = threaded AR(1) code, 0 = plain brms), ITER (2000), WARMUP (1000),
# ADAPT_DELTA (0.95), TREEDEPTH (12), SCORE_DRAWS (400), CURVE_DRAWS (400), NREP (5 simulated profiles
# per cast and draw), NEAR_KM (2), EFFECTS (bumps), EFF_BY (Region), BENCH (1 = time the fit and stop), TAG, IS_M (200), SUBSAMPLE_CASTS (tests only).
options(warn=1,width=220)
env<-function(n,d)Sys.getenv(n,d)
DATA_DIR<-env("DATA_DIR","data");OUT_DIR<-env("OUT_DIR","brms2_results");CTD_INPUT<-env("CTD_INPUT","data/raw/CTD_NOAA_WHOI_KAUST.csv")
MODEL<-env("MODEL","C1");MODE<-env("MODE","fit");FINAL<-env("FINAL","0")=="1";TRAIN<-env("TRAIN",if(FINAL)"primary_p100_all" else "primary_p75_frozen")
THIN<-as.integer(env("THIN","1"));NREP<-as.integer(env("NREP","5"));NEAR_KM<-as.numeric(env("NEAR_KM","2"))
for(d in c("fits","casts","curves","plots","diag"))dir.create(file.path(OUT_DIR,d),recursive=TRUE,showWarnings=FALSE)
say<-function(...){cat(format(Sys.time(),"%Y-%m-%d %H:%M:%S"),...,"\n");flush.console()}
TH<-c(0.5,1,2,3,4,5)   # the old bin thresholds (chl_norm), kept for comparison scores only
KGRID<-c(1.1,1.25,1.5,2,2.5,3,4,5,6,8,10,15,20,30,50)   # chl / surface thresholds for the exceedance curves
QP<-c(0.05,0.25,0.5,0.75,0.95)
BANDS<-c(9,20,40,60,80,100,120,140,151)
ghn<-function(n){J<-matrix(0,n,n);o<-sqrt(seq_len(n-1));J[cbind(1:(n-1),2:n)]<-o;J[cbind(2:n,1:(n-1))]<-o
  e<-eigen(J,symmetric=TRUE);list(x=e$values,w=e$vectors[1,]^2)}
GH7<-ghn(7)
lse<-function(x){m<-max(x);if(!is.finite(m))return(m);m+log(sum(exp(x-m)))}

