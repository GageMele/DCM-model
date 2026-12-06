#!/bin/bash
# Final brms fit (6 Dec): the chosen model refit once on ALL primary casts (training + validation +
# reserve; primary_p100_all, every 5th metre). No held-out scoring; writes the Region curves with
# 90% credible bands and, for the distance models, the curves with every cast at NEAR_KM km
# (default 2) plus the near-reef minus cast-average table. Own run folder brms_final/run_<UTC>;
# reuses the environment and settings of the brms round-1 run. Touches no running job.
# Also (brms1g.R): posterior predictive check and calibration at 1.5x / 3x / 6x by Region and depth band,
# and priorsense power-scaling on the final fit. Progress and results: bash 52_brms_final_status.sh
# Options: MODELS="B7v" (default; B4v also possible); NEAR_KM=2; DRY_ONLY=1 to check without submitting.
set -euo pipefail
root=/ibex/user/meleg/DCM_MODEL
cd "$root"
src=$(cat logs/latest_brms1_run.txt)
[ -f "$src/settings.sh" ] && [ -f "$src/ibex_environment.sh" ] || { echo "brms round-1 run folder not found ($src)"; exit 1; }
models=${MODELS:-"B7v"}; km=${NEAR_KM:-2}
run=$root/brms_final/run_$(date -u +%Y%m%dT%H%M%SZ); mkdir -p "$run/logs"
cp "$src/ibex_environment.sh" "$run/"
{ cat "$src/settings.sh"; echo "export OUT_DIR=$run/results FINAL=1 TRAIN=primary_p100_all NEAR_KM=$km CURVE_DRAWS=400"; } > "$run/settings.sh"
echo "run dir:  $run"; echo "models:   $models (all casts; near-reef distance $km km)"
cat > "$run/brms1g.R" <<'EOF_R'
#!/usr/bin/env Rscript
# brms round 1 (4 Dec 2026): Bayesian versions of the final mgcv model F1 and its rivals, with
# three prior settings, scored with Bayesian held-out evaluation.
#
# All fits use the 75% training casts at every 5th metre (mgcv round 6 T5: no loss vs 1 m) and are
# scored on ALL rows of the held-out validation and reserve casts. The date and cast effects of a
# held-out cast are new, so they are integrated out (20-node Gauss-Hermite) for every posterior draw.
#
# Models (MODEL=<id>):
#   B1d  F1 structure, ordinal (cumulative logit), brms default priors
#   B1w  the same, weakly informative priors (the reference)
#   B1s  the same, strong (tight) priors                        -> prior sensitivity (with B1d, B1w)
#   B2w  B1 + spread term: disc ~ Region + s(depth, by = Ocean)  (targets the deep > 6x problem)
#   B4w  B1 with dT and depth x dT by Ocean
#   B3w  Student-t on ln(chl_norm + 1), same terms, sigma ~ Region + s(depth)
#   dB1w B1w on the unseen-dates split (date_blocked_p20 training, date_blocked_validation)
# Added 4 Dec (brms1b.R, same run folder, so all models compare together):
#   B5w  H1: B1 + region-specific dT and depth x dT deviations shrunk towards the shared surface,
#        t2(depth, dT, Region, bs = c("cr","cr","re")) (brms cannot fit mgcv's "sz" basis; mgcv
#        round 9 H1t checks that this t2 version behaves like H1)
#   B6w  B1 + log10 distance from shore, effect varying with depth, separately by Ocean:
#        s(ldist, by = Ocean, bs = "ps", m = c(2, 1)) + s(depth, by = ldist in each Ocean)
#   dB5w, dB6w  the same on unseen dates
# Added 5 Dec (brms1c.R): the "weak" prior above turned out to be informative. Region contrasts
# against the reference region (Central RS) reach -12 on the latent scale (B1d), and normal(0, 2.5)
# pulled them towards 0, which moved the shared cut points and biased Central RS by ~0.22. New fits
# code Region as sum-to-zero deviations (Rs2..Rs8: each region vs the average of all regions, so
# no region is special) and use properly scaled priors:
#   B1v  F1, wide weakly informative: b normal(0, 10), Intercept student_t(3, 0, 10), sd and sds
#        student_t(3, 0, 2.5)  (the new reference)
#   B1n  F1, narrower but still on the right scale: b normal(0, 5), Intercept normal(0, 5),
#        sd and sds exponential(1)  (prior sensitivity: B1d / B1v / B1n)
#   B4v  dT and depth x dT by Ocean (best so far), B1v priors
#   B7v  B4v + log10 distance varying with depth, by Ocean (adjustment for distance), B1v priors (distance helped only there in mgcv rounds 6 and 8;
#        H1 looked worse there)
# F1's ti(depth, dT) is written as s(dT, bs = "ps", m = c(2, 1)) + s(depth, by = dT) because brms
# has no ti(); mgcv round 8 (Q1b) checks that this scores like Q1.
#
# Bayesian evaluation (per model, per held-out set):
#   elpd     sum over casts of log E_posterior[ p(all bins of the cast) ], the cast's date and cast
#            effects treated as new and integrated out (as in the mgcv rounds):
#            the exact leave-cast-out expected log predictive density on held-out casts (no PSIS
#            approximation; row-level LOO would be wrong because rows within a cast are dependent).
#            Bin-level for every model, so ordinal and Student-t models are compared on equal terms.
#   brier15, rps, logscore   from posterior-mean probabilities (comparable with the mgcv rounds)
#   diagnostics: max Rhat, min bulk/tail ESS, divergences, max-treedepth hits, run time
#   priorsense power-scaling sensitivity (B1w, if the priorsense package is installed)
#   curves with 90% credible bands for P(> 1.5x), P(> 3x), P(> 6x) by Region and depth
# Added 6 Dec (brms1f.R): B8v = B7v + ENSO phase by Ocean: a 0/1 indicator per Ocean x phase other
# than Neutral (phases with >= 2 training dates), each with its own depth curve
# s(depth, by = EO_<Ocean>_<phase>). A numeric ENSO index is cut at +-0.5 into El Nino / La Nina /
# Neutral. Compared with B7v. (mgcv round 11 tests the other ENSO forms quickly.)
# Added 6 Dec (brms1g.R): checks for the final model.
#   Posterior predictive check (every primary curve run, FINAL included): the observed casts are
#   replicated 400 times with new date and cast effects drawn from the fit, and the replicated share
#   above 1.5x, 3x and 6x by Region and 20 m band is compared with the observed share (90% interval,
#   flag * when the observed share is outside). Calibration (mean |predicted - observed| over Region x
#   10 m bands) at 1.5x, 3x and 6x. curves/<MODEL>_ppc.csv.
#   priorsense also runs for every FINAL fit, and MODE=priorsense runs it alone on a saved fit.
#   MODE=prior: prior predictive check. Refits the model with sample_prior = "only" (no data in the
#   likelihood) and simulates bins for the training rows: implied share of each bin, and the implied
#   P(> 1.5x), P(> 3x) by Region and band, next to the observed shares. curves/<MODEL>_prior_*.csv.
#   MODE=baseline: the naive "climatology" forecast, the training share of each bin by Region and
#   depth (plus one pseudo-row spread as the Region's overall shares, so no bin has probability 0), scored on the held-out casts like a model (casts/CLIM_<set>.csv).
#   Compare mode then prints each model's skill against it: 1 - model score / climatology score.
#   Compare mode no longer needs scored models (the FINAL folder has none).
# Added 6 Dec (brms1e.R): FINAL=1 fits the chosen model once on ALL primary casts (TRAIN defaults to
# primary_p100_all, every 5th metre). No held-out scoring (every cast is in training); curves and
# near-reef curves are averaged over the training casts only, with CURVE_DRAWS draws (default 400).
# Added 5 Dec (brms1d.R): MODE=curves redraws the curves of a saved fit without rescoring. For models
# with distance (B6w, B7v) it also draws the curves with every cast moved to NEAR_KM km from shore
# (default 2, the near-reef reference), and the per-draw difference near-reef minus the cast average,
# summarised by Region and depth band with 90% credible intervals (curves/<MODEL>_near.csv, _neardiff.csv).
# MODE=compare (no fitting; used by the status script) collects every finished model: paired elpd
# differences vs B1w (SE from per-date sums), probability scores vs mgcv Q1 (round 6), and the
# largest change in the curves between the prior settings.
#
# Settings (environment variables): MODEL, MODE (fit = fit then score; score; compare; DRY=1 checks
# data and Stan code only), DATA_DIR, CTD_INPUT, OUT_DIR, BACKEND (cmdstanr), THREADS (4 per chain),
# CHAINS (4), ITER (2000), WARMUP (1000), ADAPT_DELTA (0.95), TREEDEPTH (12), SCORE_DRAWS (400),
# MGCV_CASTS (round 6 results/casts folder, for the comparison with mgcv Q1).
options(warn=1,width=220)
env<-function(n,d)Sys.getenv(n,d)
DATA_DIR<-env("DATA_DIR","data");OUT_DIR<-env("OUT_DIR","brms1_results");CTD_INPUT<-env("CTD_INPUT","data/raw/CTD_NOAA_WHOI_KAUST.csv")
MODEL<-env("MODEL","B1w");MODE<-env("MODE","fit");FINAL<-env("FINAL","0")=="1";TRAIN<-env("TRAIN",if(FINAL)"primary_p100_all" else "primary_p75_frozen")
for(d in c("fits","casts","curves","plots","diag"))dir.create(file.path(OUT_DIR,d),recursive=TRUE,showWarnings=FALSE)
say<-function(...){cat(format(Sys.time(),"%Y-%m-%d %H:%M:%S"),...,"\n");flush.console()}
TH<-c(0.5,1,2,3,4,5)   # chl_norm thresholds: 1.5x, 2x, 3x, 4x, 5x, 6x the surface value
BIN<-c("1.5X to <2X","2X to <3X","3X to <4X","4X to <5X","5X to <6X","6X to >6X")
ghn<-function(n){J<-matrix(0,n,n);o<-sqrt(seq_len(n-1));J[cbind(1:(n-1),2:n)]<-o;J[cbind(2:n,1:(n-1))]<-o
  e<-eigen(J,symmetric=TRUE);list(x=e$values,w=e$vectors[1,]^2)}
GH<-ghn(20)
lse<-function(x){m<-max(x);if(!is.finite(m))return(m);m+log(sum(exp(x-m)))}

# ---------------------------------------------------------------- data
read_set<-function(name){p<-file.path(DATA_DIR,paste0(name,".rds"));if(!file.exists(p))stop("Missing data file: ",p)
  d<-readRDS(p);if(is.list(d)&&!is.data.frame(d)&&!is.null(d$model_data))d<-d$model_data;as.data.frame(d)}
# Temperature, salinity, density and PAR from the raw CTD file, matched to model rows by
# cast_key and depth. cast_key is rebuilt exactly as DCM_Ibex_workflow/01_prepare_data.R does.
VARS<-c("temp","sal","sig0","par")
env_table<-function(path) {
  if(!file.exists(path)){say("No raw CTD file at",path);return(NULL)}
  raw<-read.csv(path,stringsAsFactors=FALSE,check.names=FALSE)
  say("Raw CTD columns:",paste(names(raw),collapse=", "))
  pick<-function(a){h<-intersect(a,names(raw));if(!length(h))stop("Raw CTD lacks ",paste(a,collapse="/"));raw[[h[1]]]}
  co<-function(a){x<-rep(NA_real_,nrow(raw));for(h in intersect(a,names(raw))){v<-suppressWarnings(as.numeric(raw[[h]]));i<-is.na(x)&is.finite(v);x[i]<-v[i]};x}
  region<-trimws(as.character(pick(c("Region.x","Region"))));region[region=="Hawaiian"&!is.na(region)]<-"Hawiian"
  loc<-trimws(as.character(raw$LocationCode));loc[is.na(loc)|!nzchar(loc)|tolower(loc)=="not specified"]<-"<missing:LocationCode>"
  ocean<-ifelse(region%in%c("North RS","Central RS","South RS","KAUST"),"RedSea",
    ifelse(region%in%c("NWHI","Samoa","Mariana","Hawiian","Equatorial"),"Pacific","Other"))
  date<-as.character(as.Date(substr(as.character(pick(c("UTCDate.x","date_raw","date"))),1,10)))
  key<-paste(loc,region,as.character(pick(c("DeepCTDID","cast_id"))),ocean,date,sep="\034")
  depth<-suppressWarnings(as.numeric(pick(c("Depth_m","depth"))));temp<-suppressWarnings(as.numeric(pick(c("Temp_DegC","temperature"))))
  sal<-co(c("Saln_PSU","salinity"));par<-co("par")
  sal[!(sal>2&sal<45)]<-NA;par[!(par>=0)]<-NA
  # Density anomaly sigma0 (kg/m3 - 1000). TEOS-10 from T, S, pressure and position when gsw is
  # installed; otherwise (or where that fails) the sigma-theta / sigma-t column already in the file.
  sig0<-rep(NA_real_,nrow(raw));how<-"none"
  if(requireNamespace("gsw",quietly=TRUE)) {
    lat<-co(c("lat","Latitude"));lon<-co(c("lon","Longitude"))
    lat<-ave(lat,key,FUN=function(x)if(all(is.na(x)))x else replace(x,is.na(x),median(x,na.rm=TRUE)))
    lon<-ave(lon,key,FUN=function(x)if(all(is.na(x)))x else replace(x,is.na(x),median(x,na.rm=TRUE)))
    p<-co(c("Pressure_db","pressure"));i<-!is.finite(p)&is.finite(lat);p[i]<-gsw::gsw_p_from_z(-depth[i],lat[i])
    ok<-is.finite(sal)&is.finite(temp)&is.finite(p)&is.finite(lat)&is.finite(lon)
    if(any(ok)){SA<-gsw::gsw_SA_from_SP(sal[ok],p[ok],lon[ok],lat[ok]);CT<-gsw::gsw_CT_from_t(SA,temp[ok],p[ok]);sig0[ok]<-gsw::gsw_sigma0(SA,CT)}
    how<-sprintf("TEOS-10 (gsw) on %.1f%% of rows",100*mean(is.finite(sig0)))
  } else say("R package gsw is not installed: density taken from the sigma-theta / sigma-t columns of the raw file")
  fb<-co(c("sigma_theta","sigmaTheta","Density_Sigmat"));fb[fb>500&is.finite(fb)]<-fb[fb>500&is.finite(fb)]-1000
  i<-!is.finite(sig0)&is.finite(fb);sig0[i]<-fb[i]
  say(sprintf("Density: %s, file columns on %.1f%% more; missing on %.1f%% of rows",how,100*mean(i),100*mean(!is.finite(sig0))))
  ok<-is.finite(depth)
  rowkey<-paste(key[ok],sprintf("%.3f",depth[ok]),sep="@")
  vals<-list(temp=temp,sal=sal,sig0=sig0,par=par)
  out<-list()
  for(v in VARS) {
    x<-vals[[v]][ok];f<-is.finite(x)
    s<-f&depth[ok]>=5&depth[ok]<=15
    out[[v]]<-tapply(x[f],rowkey[f],mean);out[[paste0(v,"_surface")]]<-tapply(x[s],key[ok][s],median)
  }
  out
}
add_env<-function(d,tt,name) {
  if(is.null(tt)){for(v in VARS)d[[v]]<-NA_real_;d$dT<-NA_real_;return(d)}
  k<-paste(as.character(d$cast_key),sprintf("%.3f",as.numeric(d$depth)),sep="@");ck<-as.character(d$cast_key)
  cov<-c()
  for(v in VARS) {
    x<-as.numeric(tt[[v]][k]);miss<-!is.finite(x)
    for(c in unique(ck[miss])){i<-which(ck==c);g<-is.finite(x[i])   # fill gaps by interpolation over depth within the cast
      if(sum(g)>=2&&any(!g))x[i[!g]]<-approx(d$depth[i][g],x[i][g],d$depth[i][!g],rule=2)$y}
    sf<-as.numeric(tt[[paste0(v,"_surface")]][ck])
    nos<-!is.finite(sf);if(any(nos))sf[nos]<-ave(x,ck,FUN=function(z){y<-z[is.finite(z)];if(length(y))rep(y[1],length(z)) else z})[nos]   # no 5-15 m data: shallowest value
    d[[v]]<-x;d[[paste0(v,"_surface")]]<-sf
    cov[v]<-sprintf("%s %.1f%% rows / %.1f%% casts",v,100*mean(is.finite(x)),100*mean(tapply(is.finite(x),ck,all)))
  }
  d$dT<-d$temp_surface-d$temp            # temperature drop below the surface value
  d$dS<-d$sal-d$sal_surface               # salinity change from the surface
  d$dRho<-d$sig0-d$sig0_surface           # density increase below the surface
  d$lpar<-log(pmax(d$par,1e-3*d$par_surface)/d$par_surface)   # light as a log fraction of surface PAR
  d$lpar[!is.finite(d$par_surface)|d$par_surface<=0]<-NA
  say(sprintf("Matched %-32s rows %6d: %s",name,nrow(d),paste(cov,collapse=" | ")))
  d
}
features<-function(d) {
  d$chl_norm<-as.numeric(d$chl_norm);d$depth<-as.numeric(d$depth)
  d$ratio<-pmax(d$chl_norm+1,0.01);d$log_ratio<-log(d$ratio);d$log10_ratio<-log10(d$ratio)
  d$cat<-1L+as.integer(rowSums(outer(d$chl_norm,TH,">")))
  d$Region<-as.character(d$Region);d$Ocean<-as.character(d$Ocean);d$enso<-as.character(d$enso)
  d$date_g<-paste(d$Ocean,d$Region,as.character(d$date),sep=":");d$cast_g<-as.character(d$cast_key)
  d$depth_s<-(d$depth-80)/50
  d$mld<-as.numeric(d$MLD_temp_MIX);d$ldist<-as.numeric(d$log10_distance);d$dist<-10^d$ldist
  d$dml<-pmin(pmax(d$depth-d$mld,-100),140)           # depth relative to the MLD (spread model)
  d$h<-pmin(pmax(d$depth-d$mld,0)/30,1)               # 0 in the mixed layer, 1 from 30 m below it
  d$h_s<-d$h*d$depth_s
  d$depth_half<-d$depth-0.5*d$mld
  d$a10<-pmin(pmax(d$depth-10,0)/20,1)                # 0 at the 10 m reference, 1 from 30 m
  d$a10_s<-d$a10*d$depth_s
  d$a10c_s<-d$a10*(pmin(d$depth,100)-80)/50          # anchored slope that stops growing below 100 m
  d$a50<-pmin(pmax(d$depth-10,0)/40,1)                # 0 at 10 m, 1 from 50 m
  d$depth_q25<-d$depth-0.25*d$mld;d$depth_q75<-d$depth-0.75*d$mld;d$depth_full<-d$depth-d$mld
  d$lmld<-log(pmax(d$mld,1))
  d$depth_rel<-log(d$depth/pmax(d$mld,5))           # depth on a ratio scale relative to the MLD
  d<-d[is.finite(d$chl_norm)&is.finite(d$depth)&is.finite(d$mld)&is.finite(d$ldist),,drop=FALSE]
  d[order(d$cast_g,d$depth),,drop=FALSE]
}

# ---------------------------------------------------------------- models
MU<-"Region + s(depth, by = Region, k = 15, bs = 'cr') + s(dT, k = 8, bs = 'ps', m = c(2, 1)) + s(depth, by = dT, k = 10, bs = 'cr') + (0 + a10 | date_f) + (0 + a10 | cast_f)"
MU_OCE<-"Region + s(depth, by = Region, k = 15, bs = 'cr') + s(dT, by = Ocean, k = 8, bs = 'ps', m = c(2, 1)) + s(depth, by = dT_RS, k = 10, bs = 'cr') + s(depth, by = dT_P, k = 10, bs = 'cr') + (0 + a10 | date_f) + (0 + a10 | cast_f)"
P_WEAK<-c("normal(0, 2.5)|b","normal(0, 4)|Intercept","exponential(1)|sd","student_t(3, 0, 2.5)|sds")
P_STRONG<-c("normal(0, 1)|b","normal(0, 2)|Intercept","exponential(3)|sd","exponential(1)|sds")
P_DISC<-c("normal(0, 1)|b|disc","student_t(3, 0, 2.5)|sds|disc")
P_T<-c("normal(0, 2.5)|b","normal(0, 2)|Intercept","exponential(1)|sd","student_t(3, 0, 2.5)|sds","normal(0, 1)|b|sigma","student_t(3, 0, 2.5)|sds|sigma")
MU_H1<-sub(" + (0 + a10 | date_f)"," + t2(depth, dT, Region, bs = c('cr', 'cr', 're'), k = c(8, 5, 8)) + (0 + a10 | date_f)",MU,fixed=TRUE)
MU_DO<-sub(" + (0 + a10 | date_f)"," + s(ldist, by = Ocean, k = 5, bs = 'ps', m = c(2, 1)) + s(depth, by = ld_RS, k = 8, bs = 'cr') + s(depth, by = ld_P, k = 8, bs = 'cr') + (0 + a10 | date_f)",MU,fixed=TRUE)
SUMREG<-function(mu)sub("^Region \\+ ",paste0(paste0("Rs",2:8,collapse=" + ")," + "),mu)   # sum-to-zero Region coding (8 regions)
P_V<-c("normal(0, 10)|b","student_t(3, 0, 10)|Intercept","student_t(3, 0, 2.5)|sd","student_t(3, 0, 2.5)|sds")
P_N<-c("normal(0, 5)|b","normal(0, 5)|Intercept","exponential(1)|sd","exponential(1)|sds")
MU_VDO<-sub(" + (0 + a10 | date_f)"," + s(ldist, by = Ocean, k = 5, bs = 'ps', m = c(2, 1)) + s(depth, by = ld_RS, k = 8, bs = 'cr') + s(depth, by = ld_P, k = 8, bs = 'cr') + (0 + a10 | date_f)",MU_OCE,fixed=TRUE)
MODELS<-list(
  B1d=list(what="F1 structure, ordinal, brms default priors",kind="ord",mu=MU,prior=character(0)),
  B1w=list(what="F1 structure, ordinal, weakly informative priors (reference)",kind="ord",mu=MU,prior=P_WEAK),
  B1s=list(what="F1 structure, ordinal, strong priors",kind="ord",mu=MU,prior=P_STRONG),
  B2w=list(what="B1 + spread term disc ~ Region + s(depth, by = Ocean)",kind="ord",mu=MU,prior=c(P_WEAK,P_DISC),disc=TRUE),
  B4w=list(what="B1 with dT and depth x dT by Ocean",kind="ord",mu=MU_OCE,prior=P_WEAK),
  B3w=list(what="Student-t on ln(chl_norm + 1), sigma ~ Region + s(depth)",kind="t",mu=MU,prior=P_T),
  dB1w=list(what="unseen dates: B1w",kind="ord",mu=MU,prior=P_WEAK,split="date_blocked"),
  B5w=list(what="H1: B1 + shrunk region-specific dT and depth x dT deviations (t2)",kind="ord",mu=MU_H1,prior=P_WEAK),
  B6w=list(what="B1 + log10 distance varying with depth, by Ocean",kind="ord",mu=MU_DO,prior=P_WEAK),
  dB5w=list(what="unseen dates: B5w (H1)",kind="ord",mu=MU_H1,prior=P_WEAK,split="date_blocked"),
  dB6w=list(what="unseen dates: B6w (distance by depth and Ocean)",kind="ord",mu=MU_DO,prior=P_WEAK,split="date_blocked"),
  B1v=list(what="F1, sum-coded Region, wide weakly informative priors (new reference)",kind="ord",mu=SUMREG(MU),prior=P_V),
  B1n=list(what="F1, sum-coded Region, narrower priors on the right scale",kind="ord",mu=SUMREG(MU),prior=P_N),
  B4v=list(what="dT and depth x dT by Ocean, sum-coded Region, wide priors",kind="ord",mu=SUMREG(MU_OCE),prior=P_V),
  B7v=list(what="B4v + log10 distance varying with depth, by Ocean",kind="ord",mu=SUMREG(MU_VDO),prior=P_V),
  B8v=list(what="B7v + ENSO phase by Ocean, depth effect",kind="ord",mu=sub(" + (0 + a10 | date_f)"," + @ENSO_OC + (0 + a10 | date_f)",SUMREG(MU_VDO),fixed=TRUE),prior=P_V))
ENSO_SPEC<-list(ref="Neutral",oc=list())
enso_phase<-function(e,num)if(num){x<-suppressWarnings(as.numeric(e));ifelse(is.na(x),"missing",ifelse(x>=0.5,"ElNino",ifelse(x<=-0.5,"LaNina","Neutral")))} else ifelse(is.na(e)|e=="","missing",gsub("[^A-Za-z0-9]+","",e))
enso_spec<-function(train){x<-train[!duplicated(train$date_g),c("Ocean","phase")];x$Ocean<-as.character(x$Ocean)
  ref<-if("Neutral"%in%x$phase)"Neutral" else names(which.max(table(x$phase)))
  to<-table(paste(x$Ocean,x$phase,sep="\r"));to<-to[to>=2];oc<-Filter(function(z)!z[2]%in%c(ref,"missing"),strsplit(names(to),"\r"))
  list(ref=ref,oc=setNames(oc,vapply(oc,function(z)paste0("EO_",z[1],"_",z[2]),character(1))))}
make_prior<-function(p){if(!length(p))return(brms::empty_prior())
  do.call(c,lapply(strsplit(p,"|",fixed=TRUE),function(z)brms::set_prior(z[1],class=z[2],dpar=if(length(z)>2)z[3] else "")))}
make_formula<-function(m,regs) {
  if(m$kind=="t")return(brms::bf(as.formula(paste("log_ratio ~",m$mu)),as.formula("sigma ~ Region + s(depth, k = 8, bs = 'cr')")))
  mu<-m$mu;if(grepl("@ENSO_OC",mu,fixed=TRUE)){v<-names(ENSO_SPEC$oc)
    mu<-sub(" + @ENSO_OC",if(length(v))paste0(" + ",paste(sprintf("s(depth, by = %s, k = 8, bs = 'cr')",v),collapse=" + ")) else "",mu,fixed=TRUE)}
  f<-brms::bf(as.formula(paste("cat ~",mu)))
  if(isTRUE(m$disc)){dum<-paste0("R",seq_along(regs)[-1])   # log disc fixed at 0 in the first region (identifiability)
    f<-f+brms::lf(as.formula(paste("disc ~ 0 +",paste(dum,collapse=" + "),"+ s(depth, by = Ocean, k = 6, bs = 'cr')")),cmc=FALSE)}
  f
}
family_of<-function(m)if(m$kind=="t")brms::student() else brms::cumulative("logit")
prep<-function(d,regs,oce) {   # model frame: factors with training levels, dummies
  d$Region<-factor(as.character(d$Region),levels=regs);d$Ocean<-factor(as.character(d$Ocean),levels=oce)
  for(k in seq_along(regs))d[[paste0("R",k)]]<-as.numeric(d$Region==regs[k])
  for(k in seq_along(regs)[-1])d[[paste0("Rs",k)]]<-as.numeric(d$Region==regs[k])-as.numeric(d$Region==regs[1])   # sum-to-zero coding
  d$dT_RS<-d$dT*(as.character(d$Ocean)=="RedSea");d$dT_P<-d$dT*(as.character(d$Ocean)!="RedSea")
  d$ld_RS<-d$ldist*(as.character(d$Ocean)=="RedSea");d$ld_P<-d$ldist*(as.character(d$Ocean)!="RedSea")
  for(v in names(ENSO_SPEC$oc))d[[v]]<-as.numeric(as.character(d$Ocean)==ENSO_SPEC$oc[[v]][1]&d$phase==ENSO_SPEC$oc[[v]][2])
  d$date_f<-factor(d$date_g);d$cast_f<-factor(d$cast_g)
  d
}

# ---------------------------------------------------------------- scoring
# For each posterior draw: linear predictor without the new date/cast effects, their total SD
# (date and cast effects both multiply a10), and the cut points / spread.
draw_parts<-function(fit,m,nd,ids) {
  dm<-posterior::as_draws_matrix(fit,variable=c("sd_date_f__a10","sd_cast_f__a10",if(m$kind=="ord")"b_Intercept" else "nu"))
  dm<-dm[ids,,drop=FALSE]
  sv<-sqrt(dm[,"sd_date_f__a10"]^2+dm[,"sd_cast_f__a10"]^2)
  mu<-brms::posterior_linpred(fit,newdata=nd,re_formula=NA,draw_ids=ids,dpar="mu")
  out<-list(mu=mu,sv=as.numeric(sv),sd_d=as.numeric(dm[,"sd_date_f__a10"]),sd_c=as.numeric(dm[,"sd_cast_f__a10"]),kind=m$kind)
  if(m$kind=="ord"){th<-dm[,grep("^b_Intercept\\[",colnames(dm)),drop=FALSE];out$thr<-matrix(as.numeric(th),nrow(th))
    out$disc<-if(isTRUE(m$disc))brms::posterior_linpred(fit,newdata=nd,re_formula=NA,draw_ids=ids,dpar="disc",transform=TRUE) else NULL}
  else {out$sigma<-brms::posterior_linpred(fit,newdata=nd,re_formula=NA,draw_ids=ids,dpar="sigma",transform=TRUE);out$nu<-as.numeric(dm[,"nu"])}
  out
}
# Cumulative P(bin <= j), j = 1..6, for draw s at random-effect value b (vector over rows).
cum_s<-function(p,s,b) {
  z<-p$mu[s,]+b
  if(p$kind=="ord"){dc<-if(is.null(p$disc))1 else p$disc[s,];sapply(1:6,function(j)plogis(dc*(p$thr[s,j]-z)))}
  else sapply(1:6,function(j)pt((log1p(TH[j])-z)/p$sigma[s,],p$nu[s]))
}
# Posterior-mean exceedance probabilities (N x 6) and per-cast elpd (bin level), new effects integrated.
# P: per row, a smooth one-dimensional integral, so 20-node Gauss-Hermite is exact enough.
# elpd: the joint probability of all of a cast's bins is sharply peaked in the cast's effect z, so
# fixed nodes miss it (errors of 1-3 per cast in tests); adaptive Gauss-Hermite instead: Newton to
# the peak of log p(cast | z) + log N(z), then 15 nodes scaled by the curvature there (checked
# against a 6001-point grid to < 0.01 per cast).
AGH<-ghn(15)
cast_ll<-function(p,s,nd,ci,z){   # log p(all bins of each cast | its standardised effect z[cast])
  Fc<-cum_s(p,s,p$sv[s]*nd$a10*z[ci]);cum<-cbind(0,Fc,1);N<-nrow(nd)
  py<-pmax(cum[cbind(seq_len(N),nd$cat+1)]-cum[cbind(seq_len(N),nd$cat)],1e-300)
  rowsum(log(py),ci,reorder=TRUE)[,1]}
cast_logint<-function(p,s,nd,ci,C) {   # log integral over z of p(cast | z) N(z; 0, 1), per cast
  g<-function(z)cast_ll(p,s,nd,ci,z)-z^2/2;h<-1e-3;z<-rep(0,C);f0<-g(z)
  for(it in 1:40) {
    fp<-g(z+h);fm<-g(z-h);d1<-(fp-fm)/(2*h);d2<-(fp-2*f0+fm)/h^2
    st<-ifelse(d2< -1e-8,-d1/d2,sign(d1)*0.5);st<-pmax(pmin(st,2),-2)
    for(k in 1:30){zn<-z+st;fn<-g(zn);bad<-fn<f0-1e-9;if(!any(bad))break;st[bad]<-st[bad]/2}
    z<-ifelse(bad,z,zn);f0<-ifelse(bad,f0,fn)
    if(max(abs(st[!bad]),0)<1e-7)break
  }
  fp<-g(z+h);fm<-g(z-h);d2<-(fp-2*f0+fm)/h^2;sd<-ifelse(d2< -1e-8,1/sqrt(pmax(-d2,1e-8)),1)
  lk<-sapply(seq_along(AGH$x),function(k)log(AGH$w[k])+g(z+sd*AGH$x[k])+AGH$x[k]^2/2)
  log(sd)+apply(matrix(lk,nrow=C),1,lse)
}
score_draws<-function(p,nd) {
  N<-nrow(nd);S<-nrow(p$mu);Pbar<-matrix(0,N,6);cast<-factor(nd$cast_g);C<-nlevels(cast);ci<-as.integer(cast)
  ll<-matrix(NA_real_,C,S)
  for(s in seq_len(S)) {
    Ps<-matrix(0,N,6)
    for(k in seq_along(GH$x))Ps<-Ps+GH$w[k]*(1-cum_s(p,s,p$sv[s]*nd$a10*GH$x[k]))
    Pbar<-Pbar+Ps/S
    ll[,s]<-cast_logint(p,s,nd,ci,C)
  }
  elpd<-apply(ll,1,function(x)lse(x)-log(length(x)));names(elpd)<-levels(cast)
  list(P=Pbar,elpd=elpd)
}
check_reconstruction<-function(fit,m,nd,ids) {   # my probabilities (ordinal) or mean (Student-t) at b = 0 vs brms's own
  i<-seq_len(min(300,nrow(nd)));j<-ids[1:min(10,length(ids))]
  if(m$kind!="ord"){ep<-brms::posterior_epred(fit,newdata=nd[i,],re_formula=NA,draw_ids=j);p<-draw_parts(fit,m,nd[i,],j);mx<-max(abs(ep-p$mu))
    say(sprintf("   reconstruction check vs posterior_epred: max abs difference %.2e",mx));if(mx>1e-6)stop("mean reconstruction does not match brms");return(invisible(TRUE))}
  ep<-brms::posterior_epred(fit,newdata=nd[i,],re_formula=NA,draw_ids=j)   # draws x rows x categories
  p<-draw_parts(fit,m,nd[i,],j);mx<-0
  for(s in seq_along(j)){cum<-cbind(0,cum_s(p,s,0),1);pc<-cum[,-1]-cum[,-ncol(cum)];mx<-max(mx,abs(pc-ep[s,,]))}
  say(sprintf("   reconstruction check vs posterior_epred: max abs difference %.2e",mx))
  if(mx>1e-6)stop("probability reconstruction does not match brms (max diff ",signif(mx,3),")")
  invisible(TRUE)
}
summarise_set<-function(sc,nd,set) {
  P<-sc$P;I<-outer(nd$chl_norm,TH,">")*1
  pc<-pmax(cbind(1-P[,1],P[,-6]-P[,-1],P[,6]),1e-12);lp<-log(pc[cbind(seq_len(nrow(nd)),nd$cat)])
  band<-paste(nd$Region,floor(nd$depth/10));s<-nd$depth<=20;dp<-nd$depth>=140
  casts<-data.frame(cast_g=names(tapply(nd$depth,nd$cast_g,length)),date_g=as.character(tapply(nd$date_g,nd$cast_g,function(x)x[1])),
    Region=as.character(tapply(as.character(nd$Region),nd$cast_g,function(x)x[1])),rows=as.numeric(tapply(nd$depth,nd$cast_g,length)),
    brier15=as.numeric(tapply((P[,1]-I[,1])^2,nd$cast_g,sum)),rps=as.numeric(tapply(rowSums((P-I)^2)/6,nd$cast_g,sum)),
    logscore=as.numeric(tapply(lp,nd$cast_g,sum)),stringsAsFactors=FALSE)
  casts$elpd<-as.numeric(sc$elpd[casts$cast_g])
  list(casts=casts,score=data.frame(dataset=set,casts=nrow(casts),rows=nrow(nd),elpd=sum(casts$elpd),brier15=mean((P[,1]-I[,1])^2),
    rps=mean(rowSums((P-I)^2))/6,logscore=mean(lp),calib15=mean(abs(tapply(P[,1],band,mean)-tapply(I[,1],band,mean))),
    pred15_surface=mean(P[s,1]),obs15_surface=mean(I[s,1]),pred15_deep=mean(P[dp,1]),obs15_deep=mean(I[dp,1])))
}
# Curves by Region x depth for each draw (population of casts = pool), new effects integrated.
curve_arr<-function(p,nd,G=NULL) {   # draws x (Region, depth) x thresholds
  key<-paste(nd$Region,nd$depth,sep="\r");S<-nrow(p$mu);if(is.null(G))G<-sort(unique(key));arr<-array(NA_real_,c(S,length(G),6))
  for(s in seq_len(S)){Ps<-matrix(0,nrow(nd),6)
    for(k in seq_along(GH$x))Ps<-Ps+GH$w[k]*(1-cum_s(p,s,p$sv[s]*nd$a10*GH$x[k]))
    arr[s,,]<-apply(Ps,2,function(x)tapply(x,key,mean)[G])}
  list(arr=arr,G=G)
}
curve_draws<-function(p,nd,ca=curve_arr(p,nd)) {
  arr<-ca$arr;G<-ca$G
  kk<-do.call(rbind,strsplit(G,"\r"))
  do.call(rbind,lapply(1:6,function(j)data.frame(Region=kk[,1],depth=as.numeric(kk[,2]),threshold=TH[j],bin=BIN[j],
    mean=colMeans(arr[,,j]),q05=apply(arr[,,j],2,quantile,.05),q50=apply(arr[,,j],2,quantile,.5),q95=apply(arr[,,j],2,quantile,.95),stringsAsFactors=FALSE)))
}
BANDS<-c(9,20,40,60,80,100,120,140,151)
# Posterior predictive check: replicate the observed casts with new date and cast effects per draw.
ppc_rep<-function(p,nd,J=c(1,3,6)) {
  grp<-paste(nd$Region,cut(nd$depth,BANDS),sep="\r");G<-sort(unique(grp));gi<-match(grp,G);cnt<-tabulate(gi,length(G))
  di<-as.integer(factor(nd$date_g));ci<-as.integer(factor(nd$cast_g));S<-nrow(p$mu);arr<-array(NA_real_,c(S,length(G),length(J)))
  set.seed(2024)
  for(s in seq_len(S)){b<-nd$a10*(p$sd_d[s]*rnorm(max(di))[di]+p$sd_c[s]*rnorm(max(ci))[ci])
    Fc<-cum_s(p,s,b);yc<-1L+rowSums(runif(nrow(nd))>Fc)   # replicated bin: 1 + number of cumulative probabilities below u
    for(k in seq_along(J))arr[s,,k]<-tabulate(gi[yc>J[k]],length(G))/cnt}
  kk<-do.call(rbind,strsplit(G,"\r"))
  do.call(rbind,lapply(seq_along(J),function(k){ob<-as.numeric(tapply(nd$cat>J[k],grp,mean)[G]);x<-arr[,,k,drop=FALSE][,,1]
    data.frame(Region=kk[,1],band=kk[,2],threshold=TH[J[k]],rows=cnt,observed=ob,rep_mean=colMeans(x),q05=apply(x,2,quantile,.05),q95=apply(x,2,quantile,.95),
      p_rep_ge_obs=colMeans(sweep(x,2,ob,">=")),stringsAsFactors=FALSE)}))
}
show_ppc<-function(pc,id){
  pc$out<-pc$observed<pc$q05|pc$observed>pc$q95
  cat(sprintf("-- %s posterior predictive check: observed share outside the 90%% replicated interval in %d of %d Region x band cells (expect ~10%%)\n",id,sum(pc$out),nrow(pc)))
  print(aggregate(cbind(cells=1,outside=out)~threshold,data=pc,FUN=sum),row.names=FALSE)
  for(th in unique(pc$threshold)){x<-pc[pc$threshold==th,];x$txt<-sprintf("%.2f [%.2f,%.2f]%s",x$observed,x$q05,x$q95,ifelse(x$out,"*"," "))
    w<-reshape(x[,c("Region","band","txt")],idvar="Region",timevar="band",direction="wide");names(w)<-sub("^txt\\.","",names(w))
    w<-w[,c("Region",intersect(levels(cut(1,BANDS)),names(w)))]
    cat(sprintf("   P(> %gx): observed [90%% replicated interval], * = outside\n",1+th));print(w,row.names=FALSE,right=FALSE)}}
calib_of<-function(cv,ob){x<-merge(cv,ob,by=c("Region","depth","threshold"));x<-x[x$threshold%in%TH[c(1,3,6)],]
  b<-paste(x$Region,floor(x$depth/10),x$threshold)
  a<-aggregate(cbind(pred=x$mean,obs=x$prob),list(threshold=x$threshold,b=b),mean)
  aggregate(cbind(calib=abs(a$pred-a$obs))~threshold,data=a,FUN=mean)}
ob_of<-function(pool){key<-paste(pool$Region,pool$depth,sep="\r")
  do.call(rbind,lapply(seq_along(TH),function(j){a<-tapply(pool$chl_norm>TH[j],key,mean);k<-do.call(rbind,strsplit(names(a),"\r"))
    data.frame(Region=k[,1],depth=as.numeric(k[,2]),threshold=TH[j],bin=BIN[j],prob=as.numeric(a))}))}
show_neardiff<-function(nd,id,km){x<-nd[nd$threshold==0.5,]
  x$txt<-sprintf("%+.3f [%+.3f, %+.3f]",x$mean,x$q05,x$q95)
  w<-reshape(x[,c("Region","band","txt")],idvar="Region",timevar="band",direction="wide");names(w)<-sub("^txt\\.","",names(w))
  w<-w[,c("Region",intersect(levels(cut(1,c(9,20,40,60,80,100,120,140,151))),names(w)))]
  cat(sprintf("-- %s: P(> 1.5x) with all casts at %g km minus at their own distance, by depth band (posterior mean [90%% interval])\n",id,km))
  print(w,row.names=FALSE,right=FALSE)}
plot_bands<-function(cv,obs,id,what) {
  if(!have_gg)return(invisible())
  library(ggplot2)
  for(o in names(OCEAN)){t<-cv[cv$Region%in%OCEAN[[o]]&cv$threshold%in%c(0.5,2,5),];if(!nrow(t))next
    ob<-obs[obs$Region%in%OCEAN[[o]]&obs$threshold%in%c(0.5,2,5),]
    t$thr<-factor(sprintf("> %gx",1+t$threshold),levels=sprintf("> %gx",1+c(0.5,2,5)));ob$thr<-factor(sprintf("> %gx",1+ob$threshold),levels=levels(t$thr))
    g<-ggplot(t,aes(x=depth))+geom_ribbon(aes(ymin=q05,ymax=q95,fill=thr),alpha=0.3)+gline(0.7,aes(y=mean,colour=thr))+
      geom_point(data=ob,aes(y=prob,colour=thr),size=0.7)+facet_wrap(~Region,ncol=3)+coord_flip()+scale_x_reverse()+ylim(0,1)+
      labs(x="Depth (m)",y="Probability",fill=NULL,colour=NULL,title=paste0(id,": ",what),subtitle="line = posterior mean, band = 90% credible interval, points = observed share")+theme_minimal(base_size=11)
    ggsave(file.path(OUT_DIR,"plots",paste0(id,"_bands_",o,".png")),g,width=11.8,height=8.5,dpi=110)}
}
OCEAN<-list(pacific=c("Samoa","Mariana","Equatorial","NWHI","Hawiian"),redsea=c("North RS","Central RS","South RS"))
have_gg<-requireNamespace("ggplot2",quietly=TRUE)
if(!have_gg)say("ggplot2 is not installed: no plots, but every curve is written to curves/*.csv")
LW<-if(have_gg&&utils::packageVersion("ggplot2")>="3.4.0")"linewidth" else "size"   # line width argument name
gline<-function(width,...){a<-list(...);a[[LW]]<-width;do.call(ggplot2::geom_line,a)}
plot_style<-function(tab,title,file) {   # the original notebook's filled plot
  if(!have_gg)return(invisible())
  library(ggplot2)
  cols<-setNames(c("#20255c","#4575b4","#74add1","#fdae61","#d73027","#a50026"),BIN)
  for(o in names(OCEAN)) {
    t<-tab[tab$Region%in%OCEAN[[o]],];if(!nrow(t))next
    t$Region<-factor(t$Region,levels=OCEAN[[o]]);t$bin<-factor(t$bin,levels=BIN)
    g<-ggplot(t,aes(x=depth,y=prob,fill=bin))+geom_ribbon(aes(ymin=0,ymax=prob,group=bin),alpha=0.95,colour=NA)+
      gline(0.1,aes(group=bin),colour="white")+facet_wrap(~Region,ncol=3,as.table=FALSE)+coord_flip()+scale_x_reverse()+
      scale_fill_manual(values=cols,name="Level of enhancement relative\nto the surface")+ylim(0,1)+
      labs(x="Depth (m)",y="Probability of enhancement",title=title)+theme_minimal(base_size=12)
    ggsave(file.path(OUT_DIR,"plots",paste0(file,"_",o,".pdf")),g,width=11.8,height=8.5)
    ggsave(file.path(OUT_DIR,"plots",paste0(file,"_",o,".png")),g,width=11.8,height=8.5,dpi=110)
  }
}

# ---------------------------------------------------------------- compare (no data needed)
if(MODE=="compare") {
  f<-list.files(file.path(OUT_DIR,"diag"),pattern="_scores\\.csv$",full.names=TRUE)
  dg<-list.files(file.path(OUT_DIR,"diag"),pattern="_diagnostics\\.csv$",full.names=TRUE)
  if(length(dg)){d<-do.call(rbind,lapply(dg,read.csv,stringsAsFactors=FALSE));cat("-- diagnostics\n");print(d,row.names=FALSE)}
  if(!length(f))say("no held-out scores in this folder")
  sc<-if(length(f))do.call(rbind,lapply(f,read.csv,stringsAsFactors=FALSE)) else data.frame(dataset=character(0),model=character(0))
  for(ds in unique(sc$dataset)){cat("--",ds,"\n");x<-sc[sc$dataset==ds,setdiff(names(sc),"dataset")];num<-sapply(x,is.numeric);x[num]<-lapply(x[num],function(v)round(v,4));print(x,row.names=FALSE)}
  pd<-function(a,b,set,metric,dir_b=file.path(OUT_DIR,"casts")) {
    fa<-file.path(OUT_DIR,"casts",paste0(a,"_",set,".csv"));fb<-file.path(dir_b,paste0(b,"_",set,".csv"))
    if(!file.exists(fa)||!file.exists(fb))return(NULL)
    A<-read.csv(fa,stringsAsFactors=FALSE);B<-read.csv(fb,stringsAsFactors=FALSE);j<-merge(A,B,by="cast_g");j<-j[j$rows.x==j$rows.y,,drop=FALSE]   # same rows only
    if(!metric%in%names(A)||!metric%in%names(B))return(NULL)
    dd<-j[[paste0(metric,".x")]]-j[[paste0(metric,".y")]];if(all(is.na(dd)))return(NULL);ds<-tapply(dd,j$date_g.x,sum)
    data.frame(set=set,metric=metric,model=a,reference=b,difference=round(sum(dd),1),se=round(sqrt(length(ds))*sd(ds),1),casts=nrow(j))
  }
  ids<-setdiff(unique(sc$model),"CLIM");out<-list()
  refof<-function(a)if(a=="B8v"&&"B7v"%in%ids)"B7v" else if(a%in%c("B1n","B4v","B7v","B1d")&&"B1v"%in%ids)"B1v" else "B1w"   # new fits (and B1d) vs B1v; older weak-prior fits vs B1w
  for(set in c("validation","reserve"))for(mt in c("elpd","brier15","rps","logscore"))for(a in setdiff(ids,c("B1w","dB1w")))out[[length(out)+1]]<-if(!startsWith(a,"d"))pd(a,refof(a),set,mt) else if(set=="validation")pd(a,"dB1w",set,mt)
  mc<-env("MGCV_CASTS","")
  if(nzchar(mc)&&dir.exists(mc))for(set in c("validation","reserve"))for(mt in c("brier15","rps","logscore"))for(a in ids)
    out[[length(out)+1]]<-if(startsWith(a,"d")){if(set=="validation")pd(a,"dQ1",set,mt,mc)} else pd(a,"Q1",set,mt,mc)
  if("CLIM"%in%sc$model)for(set in c("validation","reserve"))for(mt in c("brier15","rps","logscore"))for(a in ids[!startsWith(ids,"d")])out[[length(out)+1]]<-pd(a,"CLIM",set,mt)
  out<-do.call(rbind,out)
  if(!is.null(out)) {
    write.csv(out,file.path(OUT_DIR,"deltas.csv"),row.names=FALSE)
    out$txt<-sprintf("%+.1f +- %.1f%s",out$difference,out$se,ifelse(abs(out$difference)>2*out$se&out$se>0,"*",""))
    w<-reshape(out[,c("set","model","reference","casts","metric","txt")],idvar=c("set","model","reference","casts"),timevar="metric",direction="wide")
    names(w)<-sub("^txt\\.","",names(w));w[is.na(w)]<-"-";w<-w[order(w$set!="validation",w$reference,w$model),]
    cat("-- paired differences, summed over casts (model - reference +- se; * = clear, |difference| > 2 se). elpd and logscore: higher is better;\n",
        "   brier15 and rps: lower is better. Reference B7v for B8v, B1v for B1d/B1n/B4v/B7v, B1w for the older weak-prior fits, dB1w for unseen dates; Q1 / dQ1 = mgcv round 6 (same casts, same rows). elpd only between brms models.\n")
    print(w,row.names=FALSE,right=FALSE)
  }
  if("CLIM"%in%sc$model){cat("-- skill against the naive forecast (training share of each bin by Region and depth): 1 - model / climatology, summed over casts.\n",
      "   Brier (P > 1.5x) and RPS: positive = better than climatology. Log score: mean per row, model minus climatology (positive = better).\n")
    sk<-list();for(set in c("validation","reserve")){fc<-file.path(OUT_DIR,"casts",paste0("CLIM_",set,".csv"));if(!file.exists(fc))next;C<-read.csv(fc,stringsAsFactors=FALSE)
      for(a in ids[!startsWith(ids,"d")]){fa<-file.path(OUT_DIR,"casts",paste0(a,"_",set,".csv"));if(!file.exists(fa))next
        j<-merge(read.csv(fa,stringsAsFactors=FALSE),C,by="cast_g");j<-j[j$rows.x==j$rows.y,]
        sk[[length(sk)+1]]<-data.frame(set=set,model=a,casts=nrow(j),brier_skill=round(1-sum(j$brier15.x)/sum(j$brier15.y),3),rps_skill=round(1-sum(j$rps.x)/sum(j$rps.y),3),
          logscore_gain_per_row=round((sum(j$logscore.x)-sum(j$logscore.y))/sum(j$rows.x),3))}}
    if(length(sk))print(do.call(rbind,sk),row.names=FALSE)}
  for(fp in list.files(file.path(OUT_DIR,"curves"),pattern="_ppc\\.csv$",full.names=TRUE))show_ppc(read.csv(fp,stringsAsFactors=FALSE),sub("_ppc\\.csv$","",basename(fp)))
  for(fc in list.files(file.path(OUT_DIR,"diag"),pattern="_calib\\.csv$",full.names=TRUE)){cat("-- calibration",sub("_calib\\.csv$","",basename(fc)),"(mean |predicted - observed| over Region x 10 m bands)\n");print(read.csv(fc),row.names=FALSE)}
  for(fb in list.files(file.path(OUT_DIR,"curves"),pattern="_prior_bins\\.csv$",full.names=TRUE)){id<-sub("_prior_bins\\.csv$","",basename(fb))
    cat("-- prior predictive check",id,": share of rows in each bin implied by the priors alone (no data), vs observed\n");print(read.csv(fb),row.names=FALSE)
    fbb<-file.path(OUT_DIR,"curves",paste0(id,"_prior_bands.csv"));if(file.exists(fbb)){x<-read.csv(fbb,stringsAsFactors=FALSE)
      cat("   implied P(> 1.5x) and P(> 3x) by Region (depths 30-150 m): 90% prior interval vs observed\n");print(x,row.names=FALSE)}}
  cv<-list.files(file.path(OUT_DIR,"curves"),pattern="^B1[dwsvn]\\.csv$",full.names=TRUE)
  rn<-if(any(basename(cv)=="B1v.csv"))"B1v" else "B1w"
  if(length(cv)>1){C<-lapply(cv,read.csv);names(C)<-sub("\\.csv$","",basename(cv));ref<-C[[rn]];cat("-- prior sensitivity: curve changes relative to",rn,"\n")
    if(!is.null(ref))for(n in setdiff(names(C),rn)){x<-merge(C[[n]],ref,by=c("Region","depth","threshold"))
      cat(sprintf("   %s: largest change by Region (P > 1.5x): %s\n",n,paste(sprintf("%s %.3f",sort(unique(x$Region)),tapply(abs(x$mean.x-x$mean.y)[x$threshold==0.5],x$Region[x$threshold==0.5],max)),collapse=", ")))
      cat(sprintf("   %s vs %s: largest change in any curve %.3f (P > 1.5x: %.3f); mean change %.4f\n",n,rn,max(abs(x$mean.x-x$mean.y)),
        max(abs(x$mean.x-x$mean.y)[x$threshold==0.5]),mean(abs(x$mean.x-x$mean.y))))}}
  for(nf in list.files(file.path(OUT_DIR,"curves"),pattern="_neardiff\\.csv$",full.names=TRUE))show_neardiff(read.csv(nf,stringsAsFactors=FALSE),sub("_neardiff\\.csv$","",basename(nf)),as.numeric(env("NEAR_KM","2")))
  for(ps in list.files(file.path(OUT_DIR,"diag"),pattern="_priorsense\\.csv$",full.names=TRUE)){cat("-- priorsense",basename(ps),": variables flagged\n");p<-read.csv(ps);print(p[p$diagnosis!="-",,drop=FALSE],row.names=FALSE)}
  quit(save="no")
}

# ---------------------------------------------------------------- data and fit
suppressPackageStartupMessages({library(brms);library(posterior)})
if(!MODEL%in%names(MODELS))stop("unknown MODEL ",MODEL)
m<-MODELS[[MODEL]];split<-if(is.null(m$split))"primary" else m$split
sets<-if(split=="primary")c(training=TRAIN,validation="primary_validation",reserve="primary_reserve") else
  c(training=c(Filter(function(x)file.exists(file.path(DATA_DIR,paste0(x,".rds"))),c(env("DB_TRAIN",""),"date_blocked_p75_frozen","date_blocked_p75_repeat_20261022","date_blocked_p20_repeat_20261022")),"date_blocked_p20_repeat_20261022")[1],
    validation="date_blocked_validation")   # the same unseen-dates training file mgcv round 6 used
if(FINAL&&split!="primary")stop("FINAL=1 needs a primary-split model")
say("brms round 1:",MODEL,"-",m$what,"| split",split,"| backend",env("BACKEND","cmdstanr"),if(FINAL)"| FINAL fit on all casts" else "")
tt<-env_table(CTD_INPUT);if(is.null(tt))stop("needs the raw CTD csv: set CTD_INPUT")
raw<-lapply(sets,function(n){d<-add_env(features(read_set(n)),tt,n);d[is.finite(d$dT),,drop=FALSE]})
regs<-sort(unique(as.character(raw$training$Region)));oce<-sort(unique(as.character(raw$training$Ocean)))
ev<-unique(unlist(lapply(raw,function(d)d$enso)));num<-suppressWarnings(as.numeric(ev));ENSO_NUM<-mean(is.finite(num))>0.9&&length(ev)>6
for(n in names(raw))raw[[n]]$phase<-enso_phase(raw[[n]]$enso,ENSO_NUM)
ENSO_SPEC<-enso_spec(raw$training)
x<-raw$training[!duplicated(raw$training$date_g),];say(sprintf("ENSO: %d values (%s)%s; training dates by Ocean x phase:",length(ev),paste(head(sort(ev),8),collapse=", "),if(ENSO_NUM)" -> index cut at +-0.5" else ""))
print(table(x$Ocean,x$phase));say("ENSO indicators (reference",ENSO_SPEC$ref,"):",paste(names(ENSO_SPEC$oc),collapse=", "))
train<-prep(raw$training[round(raw$training$depth)%%5==0,,drop=FALSE],regs,oce)
holds<-lapply(raw[names(raw)!="training"],function(d)prep(d[as.character(d$Region)%in%regs,,drop=FALSE],regs,oce))
nsub<-as.integer(env("SUBSAMPLE_CASTS","0"))   # smoke tests only: keep this many training casts per region, 2 held-out casts per region
if(nsub>0){keep<-unlist(tapply(as.character(train$cast_g),train$Region,function(x)head(unique(x),nsub)));train<-prep(train[train$cast_g%in%keep,,drop=FALSE],regs,oce)
  holds<-lapply(holds,function(d){k<-unlist(tapply(as.character(d$cast_g),d$Region,function(x)head(unique(x),2)));d[d$cast_g%in%k,,drop=FALSE]})
  say("SMOKE TEST: training cut to",nsub,"casts per region")}
say(sprintf("training (every 5th metre): %d rows, %d casts, %d dates; held out: %s",nrow(train),nlevels(train$cast_f),nlevels(train$date_f),
  paste(sprintf("%s %d rows / %d casts",names(holds),sapply(holds,nrow),sapply(holds,function(d)length(unique(d$cast_g)))),collapse=", ")))
say("bins in training:",paste(tabulate(train$cat,7),collapse=" "))
form<-make_formula(m,regs);pri<-make_prior(m$prior)
if(env("DRY","0")=="1") {
  for(id in names(MODELS)){mm<-MODELS[[id]];code<-brms::make_stancode(make_formula(mm,regs),data=train,family=family_of(mm),prior=make_prior(mm$prior))
    say(sprintf("Stan code OK: %-5s %5d lines | %s",id,length(strsplit(code,"\n")[[1]]),mm$what))}
  code<-brms::make_stancode(make_formula(MODELS$B2w,regs),data=train,family=family_of(MODELS$B2w),prior=make_prior(MODELS$B2w$prior),threads=brms::threading(4))
  say("Stan code with within-chain threading OK:",grepl("reduce_sum",code))
  for(p in c("cmdstanr","priorsense","ggplot2"))say(p,"installed:",requireNamespace(p,quietly=TRUE))
  if(requireNamespace("cmdstanr",quietly=TRUE)){if(nzchar(env("CMDSTAN","")))cmdstanr::set_cmdstan_path(env("CMDSTAN",""));say("CmdStan",as.character(cmdstanr::cmdstan_version()))}
  say("brms",as.character(utils::packageVersion("brms")),"| posterior",as.character(utils::packageVersion("posterior")))
  if(env("BACKEND","cmdstanr")=="cmdstanr"&&!requireNamespace("cmdstanr",quietly=TRUE))stop("BACKEND is cmdstanr but the cmdstanr package is not installed")
  say("DRY run OK");quit(save="no")
}
if(MODE=="baseline") {   # naive forecast: training share of each bin by Region x depth (5 m), plus one pseudo-row spread as the Region's shares
  if(FINAL)stop("MODE=baseline needs held-out casts (not FINAL)")
  key<-function(d)paste(d$Region,pmin(pmax(round(d$depth/5)*5,10),150),sep="\r")
  rg<-unclass(table(as.character(train$Region),factor(train$cat,levels=1:7)))+0.5;rg<-rg/rowSums(rg)
  cnt<-unclass(table(key(train),factor(train$cat,levels=1:7)));cnt<-cnt+rg[sub("\r.*$","",rownames(cnt)),,drop=FALSE];pr<-cnt/rowSums(cnt)
  res<-list()
  for(n in names(holds)){nd<-holds[[n]];pk<-pr[match(key(nd),rownames(pr)),,drop=FALSE];miss<-is.na(pk[,1])
    if(any(miss))pk[miss,]<-rg[as.character(nd$Region[miss]),];say(sprintf("baseline %s: %d rows, %d without a Region x depth share (Region share used)",n,nrow(nd),sum(miss)))
    P<-t(apply(pk,1,function(q)rev(cumsum(rev(q)))[2:7]))   # P(bin > j) = P(> threshold j)
    cs<-unique(as.character(nd$cast_g));s<-summarise_set(list(P=P,elpd=setNames(rep(NA_real_,length(cs)),cs)),nd,n)
    write.csv(s$casts,file.path(OUT_DIR,"casts",paste0("CLIM_",n,".csv")),row.names=FALSE);res[[n]]<-cbind(model="CLIM",s$score);print(res[[n]],row.names=FALSE)}
  write.csv(do.call(rbind,res),file.path(OUT_DIR,"diag","CLIM_scores.csv"),row.names=FALSE)
  say("done");quit(save="no")
}
if(MODE=="prior") {   # prior predictive check: same model and priors, likelihood switched off
  if(m$kind!="ord")stop("MODE=prior is for the ordinal models")
  pf_file<-file.path(OUT_DIR,"fits",paste0(MODEL,"_prior.rds"))
  if(file.exists(pf_file))pf<-readRDS(pf_file) else {
    backend<-env("BACKEND","cmdstanr");if(backend=="cmdstanr"&&nzchar(env("CMDSTAN","")))cmdstanr::set_cmdstan_path(env("CMDSTAN",""))
    args<-list(formula=form,data=train,family=family_of(m),prior=pri,sample_prior="only",backend=backend,chains=4,cores=4,iter=1000,warmup=500,init=0,seed=4321,refresh=100,
      control=list(adapt_delta=0.95,max_treedepth=12))
    if(backend=="cmdstanr"){args$output_dir<-file.path(OUT_DIR,"fits",paste0(MODEL,"_prior_csv"));dir.create(args$output_dir,showWarnings=FALSE)}
    t0<-proc.time()[["elapsed"]];pf<-do.call(brm,args);saveRDS(pf,pf_file);say(sprintf("prior-only fit in %.2f h",(proc.time()[["elapsed"]]-t0)/3600))}
  set.seed(7);pids<-sort(sample(ndraws(pf),min(as.integer(env("PRIOR_DRAWS","400")),ndraws(pf))))
  yr<-brms::posterior_predict(pf,draw_ids=pids)   # draws x training rows, bins 1..7
  sh<-t(apply(yr,1,function(y)tabulate(y,7)/length(y)))
  bins<-data.frame(bin=c("< 1.5x",BIN),observed=round(tabulate(train$cat,7)/nrow(train),3),prior_q05=round(apply(sh,2,quantile,.05),3),
    prior_median=round(apply(sh,2,quantile,.5),3),prior_q95=round(apply(sh,2,quantile,.95),3))
  write.csv(bins,file.path(OUT_DIR,"curves",paste0(MODEL,"_prior_bins.csv")),row.names=FALSE)
  cat("-- prior predictive: share of rows in each bin\n");print(bins,row.names=FALSE)
  deep<-train$depth>=30;bd<-list()
  for(r in levels(train$Region)){i<-which(deep&train$Region==r);if(!length(i))next
    for(j in c(1,3)){x<-rowMeans(yr[,i,drop=FALSE]>j)
      bd[[length(bd)+1]]<-data.frame(Region=r,threshold=TH[j],observed=round(mean(train$cat[i]>j),3),prior_q05=round(quantile(x,.05),3),prior_median=round(median(x),3),
        prior_q95=round(quantile(x,.95),3),row.names=NULL)}}
  bd<-do.call(rbind,bd);write.csv(bd,file.path(OUT_DIR,"curves",paste0(MODEL,"_prior_bands.csv")),row.names=FALSE)
  cat("-- prior predictive: P(> 1.5x) and P(> 3x) by Region, depths 30-150 m\n");print(bd,row.names=FALSE)
  key<-paste(train$Region,train$depth,sep="\r");G<-sort(unique(key));arr<-array(NA_real_,c(length(pids),length(G),6))
  nk<-as.numeric(table(key)[G]);for(j in 1:6)arr[,,j]<-sweep(t(rowsum(t((yr>j)*1),key,reorder=TRUE)[G,,drop=FALSE]),2,nk,"/")
  cvp<-curve_draws(NULL,train,list(arr=arr,G=G));write.csv(cvp,file.path(OUT_DIR,"curves",paste0(MODEL,"_prior_curves.csv")),row.names=FALSE)
  plot_bands(cvp,ob_of(train),paste0(MODEL,"_prior"),"prior predictive (priors only, no data)")
  say("done");quit(save="no")
}
fit_file<-file.path(OUT_DIR,"fits",paste0(MODEL,".rds"))
if(MODE=="fit") {
  if(file.exists(fit_file))stop("fit exists: ",fit_file," (use MODE=score to rescore)")
  backend<-env("BACKEND","cmdstanr");threads<-as.integer(env("THREADS","4"));chains<-as.integer(env("CHAINS","4"))
  if(backend=="cmdstanr"&&nzchar(env("CMDSTAN","")))cmdstanr::set_cmdstan_path(env("CMDSTAN",""))
  capture.output(print(form),pri,file=file.path(OUT_DIR,"diag",paste0(MODEL,"_model.txt")))
  t0<-proc.time()[["elapsed"]]
  args<-list(formula=form,data=train,family=family_of(m),prior=pri,backend=backend,chains=chains,cores=chains,
    iter=as.integer(env("ITER","2000")),warmup=as.integer(env("WARMUP","1000")),init=0,seed=1234,refresh=50,
    control=list(adapt_delta=as.numeric(env("ADAPT_DELTA","0.95")),max_treedepth=as.integer(env("TREEDEPTH","12"))))
  if(backend=="cmdstanr"){if(threads>0)args$threads<-threading(threads)
    args$output_dir<-file.path(OUT_DIR,"fits",paste0(MODEL,"_csv"));dir.create(args$output_dir,showWarnings=FALSE)}   # chain csv files kept off the node's /tmp
  fit<-do.call(brm,args);rm(args)
  secs<-proc.time()[["elapsed"]]-t0
  invisible(posterior::as_draws_array(fit));saveRDS(fit,fit_file)
  say(sprintf("fitted in %.1f h; saved %s",secs/3600,fit_file))
  np<-nuts_params(fit);sm<-posterior::summarise_draws(posterior::as_draws_array(fit),"rhat","ess_bulk","ess_tail")
  sm<-sm[!grepl("^(lp__|lprior|r_|z_|zs_|Intercept)",sm$variable),]
  dg<-data.frame(model=MODEL,what=m$what,hours=round(secs/3600,2),rows=nrow(train),max_rhat=round(max(sm$rhat,na.rm=TRUE),4),
    min_ess_bulk=round(min(sm$ess_bulk,na.rm=TRUE)),min_ess_tail=round(min(sm$ess_tail,na.rm=TRUE)),
    divergences=sum(np$Value[np$Parameter=="divergent__"]),treedepth_hits=sum(np$Value[np$Parameter=="treedepth__"]>=as.integer(env("TREEDEPTH","12"))))
  write.csv(dg,file.path(OUT_DIR,"diag",paste0(MODEL,"_diagnostics.csv")),row.names=FALSE);print(dg,row.names=FALSE)
  write.csv(as.data.frame(sm[order(-sm$rhat),][1:min(30,nrow(sm)),]),file.path(OUT_DIR,"diag",paste0(MODEL,"_worst_rhat.csv")),row.names=FALSE)
  write.csv(as.data.frame(prior_summary(fit)),file.path(OUT_DIR,"diag",paste0(MODEL,"_priors.csv")),row.names=FALSE)
  rm(sm,np);invisible(gc())
} else fit<-readRDS(fit_file)

# ---------------------------------------------------------------- score
S<-as.integer(env("SCORE_DRAWS","400"));set.seed(99);ids<-sort(sample(ndraws(fit),min(S,ndraws(fit))))
r<-tryCatch({
  if(!MODE%in%c("curves","priorsense"))check_reconstruction(fit,m,if(FINAL)train else holds[[1]],ids)
  res<-list()
  for(n in if(MODE%in%c("curves","priorsense")||FINAL)character(0) else names(holds)){nd<-holds[[n]];say("scoring",n,nrow(nd),"rows")
    out<-NULL
    for(ch in split(unique(nd$cast_g),ceiling(seq_along(unique(nd$cast_g))/40))) {   # 40 casts at a time (memory)
      sub<-nd[nd$cast_g%in%ch,,drop=FALSE];p<-draw_parts(fit,m,sub,ids);sc<-score_draws(p,sub)
      out$P<-rbind(out$P,sc$P);out$elpd<-c(out$elpd,sc$elpd);out$nd<-rbind(out$nd,sub)}
    s<-summarise_set(out,out$nd,n);write.csv(s$casts,file.path(OUT_DIR,"casts",paste0(MODEL,"_",n,".csv")),row.names=FALSE)
    res[[n]]<-cbind(model=MODEL,s$score);print(res[[n]],row.names=FALSE)}
  if(length(res))write.csv(do.call(rbind,res),file.path(OUT_DIR,"diag",paste0(MODEL,"_scores.csv")),row.names=FALSE)
  if(split=="primary"&&MODE!="priorsense") {   # curves over all primary casts (every 5th metre), 200 draws
    parts<-if(FINAL)list(train) else c(list(train),lapply(holds,function(d)d[round(d$depth)%%5==0,,drop=FALSE]))   # FINAL: holdout casts are already in train
    common<-Reduce(intersect,lapply(parts,names))   # the split files carry different extra columns
    pool<-do.call(rbind,lapply(parts,function(d){d<-d[,common,drop=FALSE];d$date_f<-as.character(d$date_f);d$cast_f<-as.character(d$cast_f);d}))
    nc<-as.integer(env("CURVE_DRAWS",if(FINAL)"400" else "200"));cids<-ids[seq(1,length(ids),length.out=min(nc,length(ids)))]
    pp<-draw_parts(fit,m,pool,cids);ca<-curve_arr(pp,pool);cv<-curve_draws(NULL,pool,ca)
    pc<-ppc_rep(pp,pool);rm(pp);write.csv(pc,file.path(OUT_DIR,"curves",paste0(MODEL,"_ppc.csv")),row.names=FALSE);show_ppc(pc,MODEL)
    cl<-calib_of(cv,ob_of(pool));write.csv(cl,file.path(OUT_DIR,"diag",paste0(MODEL,"_calib.csv")),row.names=FALSE)
    cat("-- calibration (mean |predicted - observed| over Region x 10 m bands)\n");print(cl,row.names=FALSE)
    write.csv(cv,file.path(OUT_DIR,"curves",paste0(MODEL,".csv")),row.names=FALSE)
    if(grepl("ldist",m$mu,fixed=TRUE)) {   # near-reef curves: every cast moved to NEAR_KM from shore
      km<-as.numeric(env("NEAR_KM","2"));say("near-reef curves at",km,"km")
      pn<-pool;pn$ldist<-log10(km);pn$dist<-km;pn$ld_RS<-pn$ldist*(as.character(pn$Ocean)=="RedSea");pn$ld_P<-pn$ldist*(as.character(pn$Ocean)!="RedSea")
      cn<-curve_arr(draw_parts(fit,m,pn,cids),pn,ca$G);cvn<-curve_draws(NULL,pn,cn)
      write.csv(cvn,file.path(OUT_DIR,"curves",paste0(MODEL,"_near.csv")),row.names=FALSE)
      plot_bands(cvn,ob_of(pool),paste0(MODEL,"_near",km,"km"),paste0(m$what," | all casts at ",km," km from shore"))
      kk<-do.call(rbind,strsplit(ca$G,"\r"));band<-cut(as.numeric(kk[,2]),c(9,20,40,60,80,100,120,140,151))
      nd<-do.call(rbind,lapply(c(1,3,6),function(j){D<-cn$arr[,,j]-ca$arr[,,j];grp<-paste(kk[,1],band,sep="\r")
        do.call(rbind,lapply(unique(grp),function(g){x<-rowMeans(D[,grp==g,drop=FALSE]);z<-strsplit(g,"\r")[[1]]
          data.frame(Region=z[1],band=z[2],threshold=TH[j],mean=mean(x),q05=quantile(x,.05),q95=quantile(x,.95),p_up=mean(x>0),row.names=NULL)}))}))
      write.csv(nd,file.path(OUT_DIR,"curves",paste0(MODEL,"_neardiff.csv")),row.names=FALSE)
      show_neardiff(nd,MODEL,km)
    }
    ob<-ob_of(pool)
    write.csv(ob,file.path(OUT_DIR,"curves","observed.csv"),row.names=FALSE)
    plot_bands(cv,ob,MODEL,m$what);plot_style(data.frame(Region=cv$Region,depth=cv$depth,threshold=cv$threshold,bin=cv$bin,prob=cv$mean),paste0(MODEL,": ",m$what),MODEL)
  }
  if(MODE=="priorsense"&&!requireNamespace("priorsense",quietly=TRUE))say("priorsense is not installed")
  if((MODE=="priorsense"||(MODE!="curves"&&(FINAL||MODEL%in%c("B1w","B1v"))))&&requireNamespace("priorsense",quietly=TRUE)) {
    v<-grep("^(b_|sd_|sds_)",posterior::variables(fit),value=TRUE)
    ps<-tryCatch(priorsense::powerscale_sensitivity(fit,variable=v),error=function(e){say("priorsense failed:",conditionMessage(e));NULL})
    if(!is.null(ps)){ps<-as.data.frame(ps);write.csv(ps,file.path(OUT_DIR,"diag",paste0(MODEL,"_priorsense.csv")),row.names=FALSE);print(ps[ps$diagnosis!="-",],row.names=FALSE)}
  }
  TRUE},error=function(e){say("SCORING FAILED:",conditionMessage(e));writeLines(conditionMessage(e),file.path(OUT_DIR,"diag",paste0(MODEL,"_SCORE_FAILED.txt")));FALSE})
say(if(isTRUE(r))"done" else "fit saved but scoring failed: fix the script and rerun with MODE=score")
EOF_R
(cd "$run" && md5sum -c --quiet) <<SUMS || { echo "embedded brms1g.R corrupted (bad download/upload?); nothing submitted"; exit 1; }
37bdbe7495e9dd7fb08b17e4ef16bbb8  brms1g.R
SUMS
for m in $models; do
cat > "$run/final_$m.slurm" <<EOF_SLURM
#!/bin/bash
#SBATCH --job-name=dcm-final-$m
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=128G
#SBATCH --time=14-00:00:00
#SBATCH --output=$run/logs/${m}_%j.log
source $run/ibex_environment.sh
source $run/settings.sh
export MODEL=$m MODE=\${MODE:-fit}
date -u; hostname
Rscript --vanilla $run/brms1g.R
date -u
EOF_SLURM
done
echo; echo "=== check (loads all casts, writes the Stan code; nothing is fitted)"
source "$run/ibex_environment.sh" >/dev/null 2>&1
source "$run/settings.sh"
first=$(echo $models | cut -d' ' -f1)
if ! DRY=1 MODEL=$first Rscript --vanilla "$run/brms1g.R"; then echo "CHECK FAILED: nothing submitted. Paste this output to Claude."; exit 3; fi
echo "$run" > logs/latest_brms_final_run.txt
[ "${DRY_ONLY:-0}" = 1 ] && { echo "DRY_ONLY=1: nothing submitted"; exit 0; }
echo; echo "=== submitting"
for m in $models; do printf "%-5s " "$m"; sbatch "$run/final_$m.slurm"; done
sleep 3; squeue -u "${USER:-$(whoami)}" -o "%.10i %.20j %.9T %.10M %.6C %R" | grep -E "JOBID|dcm-" || true
echo "=== END. Expect ~1-1.5 days. Progress and results: bash 52_brms_final_status.sh"
