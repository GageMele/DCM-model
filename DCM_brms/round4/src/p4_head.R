#!/usr/bin/env Rscript
# brms round 4 (15 Dec 2026): Bayesian fits of the simple mgcv winners (rounds 23-25), on ALL 1 m rows, with a
# data-amount and iteration test.
# Response y = log(chl / surface chl) (surface = median chl at 5-15 m). Gaussian residuals (as in mgcv; FAMILY=student
# possible), residual SD (sigma) by Region x depth, AR(1) residuals between neighbouring metres of a cast.
# Mean: sum-coded Region + Region depth curves (k 15) + dT term + distance term + one random date offset anchored at
# 10 m (a10 = 0 at 10 m, 1 from 30 m), no cast effects, no bumps. Models (mgcv names):
#   RR-R   dT x depth and distance x depth by Region, date SD by Region          (Gage's base, round 23-25)
#   RR-YR  RR-R + Region x year anchored offset (round 25 winner in-sample)
#   RO-R   dT by Region, distance by Ocean, date SD by Region                     (round 23 best held out)
#   OO-R   dT and distance by Ocean, date SD by Region                            (round 23 best simple in-sample)
#   RR-O   RR-R with the date SD by Ocean
# Campaign (98_brms4.sh): every model on 100% of the 1080 usable casts (primary_p100_all) at three run lengths
# (warm-up = sampling = 500, 1000, 2000 per chain), and on 75%, 50% and 25% of the casts (3 different random subsets
# each, stratified by Region, the same subsets for every model) at 1000 + 1000.
# Each fit then computes, from CURVE_DRAWS posterior draws:
#   yardstick  Gage's in-sample score: P(chl / surface > 1.5, 2, 3, 4, 5, 6x) for a new cast on a new date at each
#              cast's own dT and distance (Region x year effect kept, as mgcv), averaged by Region x 1 m depth, minus the
#              observed share; mean |difference| over cells and thresholds, for the training casts, the left-out
#              casts (subsets only) and all 1080 casts
#   typical    typical-cast curve (exp of the mean log ratio, a new date and, for RR-YR, a new year), P(> k) and
#              quantiles for a new cast, at own distance and with every cast at 2 km and 5 km; peak ratio, peak depth,
#              FWHM and integrated excess (10-150 m) per Region with 90% intervals
# MODE=subsets writes the cast subsets; DRY=1 checks data and Stan code; MODE=fit fits then runs post;
# MODE=post reruns post on a saved fit; MODE=collate compares all finished fits (tables, plots, zip).
# MODE=loo: leave-one-cast-out PSIS-LOO of a saved 1 m fit; MODE=rescue: builds the fit from the post-warm-up draws
# CmdStan wrote before a fit hit the time limit, then runs post (RESCUE_MIN_DRAWS per chain, default 50).
# Settings: MODEL, FIT_ID, FRAC (100), SEED, SUB_DIR, POOL (primary_p100_all), FAMILY (gaussian), CHAINS (4),
# THREADS (per chain; threaded AR(1) code), ITER (total per chain), WARMUP, ADAPT_DELTA (0.95), TREEDEPTH (12),
# CURVE_DRAWS (400), NREP (5), NEAR_KM ("2 5"), SAVE_DRAWS (1 = save curve draws), SUBSAMPLE_CASTS (tests only).
# Depth binning (100_brms4_bins.sh, Gage 15 Dec: is the speed-up worth it?): BIN (1 = every 1 m row; 5 or 10 = fit each
# cast's bins of BIN m from 10 m) and BIN_HOW (gmean = mean of log(chl / surface) over the bin's rows, i.e. the geometric
# mean ratio, other columns averaged, depth = mean depth; mid = the single 1 m row at the bin centre). Only the training
# rows are binned: every score and curve is still computed for every 1 m row, with the AR(1) coefficient converted to
# one metre (phi_1m = phi_bin^(1 / BIN)). COMPARE_DIRS (collate): results folders of other runs to compare with.
# AR_FORM (16 Dec): brms (default, brms's ar(): sigma = innovation SD) or stat (mgcv's stationary AR(1): sigma = SD of each
# row, correlation ar^|depth gap| with ar per metre; speed test 105_brms4_arstat.sh after the binned fits hit max tree depth).
options(warn=1,width=220)
env<-function(n,d)Sys.getenv(n,d)
DATA_DIR<-env("DATA_DIR","data");OUT_DIR<-env("OUT_DIR","brms4_results");CTD_INPUT<-env("CTD_INPUT","data/raw/CTD_NOAA_WHOI_KAUST.csv")
MODEL<-env("MODEL","RR-R");MODE<-env("MODE","fit");POOL<-env("POOL","primary_p100_all");FAMILY<-env("FAMILY","gaussian")
FIT_ID<-env("FIT_ID",MODEL);FRAC<-as.integer(env("FRAC","100"));SEED<-as.integer(env("SEED","0"));SUB_DIR<-env("SUB_DIR",file.path(OUT_DIR,"..","subsets"))
NREP<-as.integer(env("NREP","5"));NEAR<-as.numeric(strsplit(env("NEAR_KM","2 5")," +")[[1]])
for(d in c("fits","curves","plots","diag"))dir.create(file.path(OUT_DIR,d),recursive=TRUE,showWarnings=FALSE)
say<-function(...){cat(format(Sys.time(),"%Y-%m-%d %H:%M:%S"),...,"\n");flush.console()}
TH<-c(0.5,1,2,3,4,5)   # chl_norm thresholds = chl / surface 1.5, 2, 3, 4, 5, 6x (the yardstick thresholds)
KGRID<-c(1.1,1.25,1.5,2,2.5,3,4,5,6,8,10,15,20,30,50)   # chl / surface thresholds for the exceedance curves
K6<-match(c(1.5,2,3,4,5,6),KGRID)
QP<-c(0.05,0.25,0.5,0.75,0.95)
THIN<-1L
BIN<-as.integer(env("BIN","1"));BIN_HOW<-env("BIN_HOW","gmean")
AR_FORM<-env("AR_FORM","brms")   # brms = brms's ar() (sigma = innovation SD); stat = stationary AR(1) as mgcv (105_brms4_arstat.sh)
if(!AR_FORM%in%c("brms","stat"))stop("AR_FORM must be brms or stat")
lse<-function(x){m<-max(x);if(!is.finite(m))return(m);m+log(sum(exp(x-m)))}
