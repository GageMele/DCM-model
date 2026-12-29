#!/bin/bash
# brms round 3 (9 Dec; round 2 code of 6 Dec): the continuous model of chl / surface chl on ALL 1 m rows (no bins).
# Student-t on log(chl_norm + 1), sigma by Region and depth, AR(1) residuals within each cast,
# Region curves + dT and distance by Ocean + date and cast random depth profiles (6 anchored bumps,
# SDs by Region: the round 14 winner G4r; round 15 showed MLD adds nothing), with the Pacific / Equatorial date
# profiles following an AR(1) over calendar day (range 7 days; mgcv round 19 model BH7, +812 elpd over G4r and +217
# over the cruise model in 5-fold date cross-validation). No cruise effect. (brms2.R header.)
# Fits on 75% of casts, scores the 216 held-out casts (whole-profile elpd, 50% / 90% interval
# coverage, surface fit, P(> 10x / 20x)), then saves the full posterior of the curves (typical cast,
# P(chl / surface > k) for k = 1.1x ... 50x, predictive quantiles) by Region x 1 m depth, at own
# distance and at 2 km. One Slurm job per model: 40 CPUs (4 chains x 10 threads), 192 GB, up to
# 14 days. brms cannot thread AR(1) models, so the threaded AR(1) code (src/p_thread.R) is used: same
# model and log density as brms. Speed test (8 Dec, 114,136 rows): 10 threads per chain is 4.2x faster
# than plain brms with one core per chain (76 vs 320 s per 1000 gradient steps). New folder brms3/run_<UTC>; reuses the environment of the brms round-1 run.
# Options: MODELS="C1 C2" (C1 Student-t + AR(1), C2 Gaussian + AR(1), C3 Student-t without AR(1)); FINAL=1 fits all casts instead
# (no held-out scoring); DRY_ONLY=1 checks without submitting.
set -euo pipefail
root=/ibex/user/meleg/DCM_MODEL
cd "$root"
src=$(cat logs/latest_brms1_run.txt)
[ -f "$src/settings.sh" ] && [ -f "$src/ibex_environment.sh" ] || { echo "brms round-1 run folder not found ($src)"; exit 1; }
models=${MODELS:-"C1 C2"}; final=${FINAL:-0}
run=$root/brms3/run_$(date -u +%Y%m%dT%H%M%SZ)$([ "$final" = 1 ] && echo _final || true); mkdir -p "$run/logs"
cp "$src/ibex_environment.sh" "$run/"
{ grep -v "^export BACKEND" "$src/settings.sh"; echo "export OUT_DIR=$run/results FINAL=$final BACKEND=cmdstanr CHAINS=4 THREADS=10 ITER=2000 WARMUP=1000 ADAPT_DELTA=0.95 TREEDEPTH=12 SCORE_DRAWS=400 CURVE_DRAWS=400 NREP=5 NEAR_KM=2"; } > "$run/settings.sh"
echo "run dir:  $run"; echo "models:   $models  (FINAL=$final)"
cat > "$run/brms2.R" <<'EOF_R'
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
# Cruise of each cast (round 17): DeepCTDID prefix of two letters + 4 digits (HA1305028 -> HA1305), else runs
# of dates within an Ocean at most 10 days apart. cruise_g = one Region visit of one cruise.
cruise_of<-function(d) {
  id<-vapply(strsplit(as.character(d$cast_key),"\034",fixed=TRUE),function(z)if(length(z)>=3)z[3] else "",character(1))
  out<-ifelse(grepl("^[A-Za-z]{2}[0-9]{4}",id),toupper(substr(id,1,6)),NA_character_)
  dt<-as.Date(as.character(d$date));i<-is.na(out)
  for(o in unique(as.character(d$Ocean[i]))){j<-which(i&as.character(d$Ocean)==o);u<-sort(unique(dt[j]));run<-cumsum(c(1,diff(as.numeric(u))>10))
    st<-tapply(u,run,min);out[j]<-paste0("dates_from_",format(as.Date(st[as.character(run[match(dt[j],u)])],origin="1970-01-01"),"%Y-%m-%d"))}
  out
}
features<-function(d) {
  d$chl_norm<-as.numeric(d$chl_norm);d$depth<-as.numeric(d$depth)
  d$ratio<-pmax(d$chl_norm+1,0.01);d$log_ratio<-log(d$ratio);d$log10_ratio<-log10(d$ratio)
  d$cat<-1L+as.integer(rowSums(outer(d$chl_norm,TH,">")))
  d$Region<-as.character(d$Region);d$Ocean<-as.character(d$Ocean);d$enso<-as.character(d$enso)
  d$date_g<-paste(d$Ocean,d$Region,as.character(d$date),sep=":");d$cast_g<-as.character(d$cast_key)
  d$cruise_g<-paste(d$Ocean,d$Region,cruise_of(d),sep=":")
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
RS<-paste0("Rs",2:8,collapse=" + ")   # sum-to-zero Region coding (8 regions)
# Date and cast effects. EFFECTS=bumps (default): a smooth random depth profile per date and per cast,
# 6 Gaussian bumps (centres BUMP_C, width BUMP_W m) times a10 (anchored at the surface), one SD per
# bump (round 14). EFFECTS=slope: anchored offset a10 + slope a10_s (rounds 12-13). SDs separate for
# each level of EFF_BY (Region, default since round 14, or Ocean).
EFFECTS<-env("EFFECTS","bumps");EFF_BY<-env("EFF_BY","Region");BUMP_C<-c(30,55,80,105,130,155);BUMP_W<-20   # Region won round 14 (G4r)
EFF<-if(EFFECTS=="bumps")paste0("e",seq_along(BUMP_C)) else c("a10","a10_s")
if(!EFFECTS%in%c("bumps","slope")||!EFF_BY%in%c("Ocean","Region"))stop("EFFECTS must be bumps or slope, EFF_BY Ocean or Region")
RE_TXT<-sprintf("+ (0 + %s || gr(date_f, by = %s)) + (0 + %s || gr(cast_f, by = %s))",paste(EFF,collapse=" + "),EFF_BY,paste(EFF,collapse=" + "),EFF_BY)
# AR(1) date profiles (DATE_AR=1, default; mgcv round 19 model BH7). Red Sea Regions: independent date profiles, one
# term per Region (date factor dR<k>_f = the date in that Region, "other" elsewhere; covariates q<k>x<j> = bump j in
# that Region, 0 elsewhere), so each has its own SDs as in B. Pacific / Equatorial Regions: the date profiles are not
# in the brms formula; they are added in the Stan code (p_thread.R, add_date_ar) from the date table (date_ar_table).
DATE_AR<-env("DATE_AR","1")=="1";DATE_R<-as.numeric(env("DATE_R","7"))
RSR<-c("Central RS","North RS","South RS")
if(DATE_AR) {
  if(EFFECTS!="bumps"||EFF_BY!="Region")stop("DATE_AR=1 needs EFFECTS=bumps and EFF_BY=Region")
  RE_TXT<-paste(paste(sprintf("+ (0 + %s || dR%d_f)",vapply(seq_along(RSR),function(k)paste(sprintf("q%dx%d",k,seq_along(BUMP_C)),collapse=" + "),""),seq_along(RSR)),collapse=" "),
    sprintf("+ (0 + %s || gr(cast_f, by = %s))",paste(EFF,collapse=" + "),EFF_BY))
}
# Cruise random profile (CRUISE=1, default; round 17 model BC): each Region visit of a Pacific cruise gets its own
# 6-bump profile shift (covariates p1..p6 = the bumps on Pacific rows, 0 in the Red Sea, which has one cruise per Region).
CRUISE<-env("CRUISE","0")=="1";if(CRUISE&&DATE_AR)stop("use CRUISE=1 with DATE_AR=0");if(CRUISE&&EFFECTS!="bumps")stop("CRUISE=1 needs EFFECTS=bumps")
PCOL<-paste0("p",seq_along(BUMP_C));CRU_RE<-sprintf("(0 + %s || cruise_f)",paste(PCOL,collapse=" + "))
PACIFIC<-c("NWHI","Samoa","Mariana","Hawiian","Equatorial","Pacific")
IS_M<-as.integer(env("IS_M","200"))   # importance samples per cast and draw (Student-t held-out elpd)
MU<-paste(RS,"+ s(depth, by = Region, k = 15, bs = 'cr') + s(dT, by = Ocean, k = 8, bs = 'ps', m = c(2, 1)) + s(depth, by = dT_RS, k = 10, bs = 'cr') + s(depth, by = dT_P, k = 10, bs = 'cr')",
  "+ s(ldist, by = Ocean, k = 5, bs = 'ps', m = c(2, 1)) + s(depth, by = ld_RS, k = 8, bs = 'cr') + s(depth, by = ld_P, k = 8, bs = 'cr')",
  RE_TXT,if(CRUISE)paste("+",CRU_RE) else "")
SIG<-paste("sigma ~",RS,"+ s(depth, by = Region, k = 8, bs = 'cr')")
ARX<-" + ar(time = depth, gr = cast_f, p = 1)"
P_C<-c("normal(0, 5)|b","student_t(3, 0, 2.5)|Intercept","student_t(3, 0, 1)|sd","student_t(3, 0, 2.5)|sds",
  "normal(0, 2)|b|sigma","student_t(3, 0, 2.5)|Intercept|sigma","student_t(3, 0, 2.5)|sds|sigma")
MODELS<-list(
  C1=list(what="Student-t, sigma by Region x depth, AR(1) within cast",family="student",ar=TRUE),
  C2=list(what="Gaussian, sigma by Region x depth, AR(1) within cast",family="gaussian",ar=TRUE),
  C3=list(what="Student-t, sigma by Region x depth, no AR(1)",family="student",ar=FALSE))
make_formula<-function(m)brms::bf(as.formula(paste("log_ratio ~",MU,if(m$ar)ARX else "")),as.formula(SIG))
make_prior<-function(p)do.call(c,lapply(strsplit(p,"|",fixed=TRUE),function(z)brms::set_prior(z[1],class=z[2],dpar=if(length(z)>2)z[3] else "")))
family_of<-function(m)if(m$family=="student")brms::student() else stats::gaussian()
prep<-function(d,regs,oce) {
  d$Region<-factor(as.character(d$Region),levels=regs);d$Ocean<-factor(as.character(d$Ocean),levels=oce)
  for(k in seq_along(regs)[-1])d[[paste0("Rs",k)]]<-as.numeric(d$Region==regs[k])-as.numeric(d$Region==regs[1])
  rs<-as.character(d$Ocean)=="RedSea";d$dT_RS<-d$dT*rs;d$dT_P<-d$dT*!rs;d$ld_RS<-d$ldist*rs;d$ld_P<-d$ldist*!rs
  for(j in seq_along(BUMP_C))d[[paste0("e",j)]]<-d$a10*exp(-0.5*((d$depth-BUMP_C[j])/BUMP_W)^2)
  d$date_f<-factor(d$date_g);d$cast_f<-factor(d$cast_g);d$cruise_f<-factor(d$cruise_g)
  for(j in seq_along(BUMP_C))d[[PCOL[j]]]<-d[[paste0("e",j)]]*!rs
  d$day<-as.numeric(as.Date(as.character(d$date)))
  for(k in seq_along(RSR)){r<-as.character(d$Region)==RSR[k];d[[paste0("dR",k,"_f")]]<-factor(ifelse(r,d$date_g,"other"))
    for(j in seq_along(BUMP_C))d[[sprintf("q%dx%d",k,j)]]<-d[[paste0("e",j)]]*r}
  d<-d[order(d$cast_g,d$depth),,drop=FALSE];d$pos<-ave(d$depth,d$cast_g,FUN=seq_along)   # row number within the cast (AR order)
  d
}

# ---------------------------------------------------------------- posterior pieces
# Per draw: mean without random effects and without the AR term (eta), residual scale (sigma),
# df (nu), AR coefficient (phi), and V[draw, group, k] = variance (date + cast, both new) of a new
# cast's effect on column k of Z (the effect columns EFF); grp = EFF_BY group of each row.
clean<-function(x)gsub("[^A-Za-z0-9]","",x)
re_var<-function(dm,levs,coef){V<-matrix(0,nrow(dm),length(levs));cn<-colnames(dm)
  for(i in seq_along(levs))for(g in c("date_f","cast_f")){pre<-sprintf("sd_%s__%s",g,coef)
    nm<-cn[startsWith(cn,paste0(pre,":"))&clean(sub("^[^:]*:","",cn))==clean(paste0(EFF_BY,levs[i]))];if(!length(nm))nm<-intersect(pre,cn)
    if(!length(nm))stop(sprintf("no SD found for %s %s in %s",g,coef,levs[i]));V[,i]<-V[,i]+as.numeric(dm[,nm[1]])^2}
  V}
# DATE_AR: the Red Sea date SDs (sd_dR<k>_f__q<k>x<j>) are added for Red Sea Regions; the Pacific AR(1) date part
# comes from date_ar_parts.
re_var_ar<-function(dm,levs,j){V<-matrix(0,nrow(dm),length(levs));cn<-colnames(dm)
  for(i in seq_along(levs)){pre<-sprintf("sd_cast_f__%s",EFF[j])
    nm<-cn[startsWith(cn,paste0(pre,":"))&clean(sub("^[^:]*:","",cn))==clean(paste0(EFF_BY,levs[i]))];if(!length(nm))nm<-intersect(pre,cn)
    if(!length(nm))stop(sprintf("no cast SD found for %s in %s",EFF[j],levs[i]));V[,i]<-as.numeric(dm[,nm[1]])^2
    k<-match(levs[i],RSR);if(!is.na(k)){v<-sprintf("sd_dR%d_f__q%dx%d",k,k,j);if(!v%in%cn)stop("no SD found: ",v);V[,i]<-V[,i]+as.numeric(dm[,v])^2}}
  V}
# Pacific AR(1) date effects of the casts in nd. date = "cond": each cast's date effect given the training dates of
# its Region (an OU process is Markov, so only the nearest training date on each side matters): mean
# wL D[left] + wR D[right], variance sd^2 v (v = 0 for a training date). date = "new": mean 0, variance sd^2.
# Returns M[draw, cast, bump] (mean) and W[draw, cast, bump] (variance); Red Sea casts get 0.
date_ar_parts<-function(fit,nd,ids,date="cond") {
  tab<-fit$date_ar;if(is.null(tab))stop("fit has no AR(1) date table (fit$date_ar)")
  ci<-as.integer(factor(nd$cast_g));C<-max(ci);f<-match(seq_len(C),ci);reg<-as.character(nd$Region[f]);day<-nd$day[f]
  nb<-length(BUMP_C);S<-length(ids);M<-W<-array(0,c(S,C,nb))
  pc<-which(!reg%in%RSR);if(!length(pc))return(list(M=M,W=W))
  sd_<-posterior::as_draws_matrix(fit,variable="sda")[ids,,drop=FALSE];np<-max(tab$reg)
  sdv<-function(r,j)as.numeric(sd_[,sprintf("sda[%d,%d]",r,j)])
  D<-if(date=="cond")posterior::as_draws_matrix(fit,variable="Dar")[ids,,drop=FALSE] else NULL
  for(c in pc){x<-tab[tab$Region==reg[c],];if(!nrow(x))stop("no training dates for ",reg[c]);r<-x$reg[1]
    if(date=="cond"){l<-max(c(0,which(x$day<=day[c])));u<-min(c(nrow(x)+1,which(x$day>=day[c])))
      if(l>0&&x$day[l]==day[c]){wl<-1;wu<-0;v<-0;u<-0} else {
        ra<-if(l>0)exp(-(day[c]-x$day[l])/DATE_R) else 0;rb<-if(u<=nrow(x))exp(-(x$day[u]-day[c])/DATE_R) else 0
        dt<-1-ra^2*rb^2;wl<-ra*(1-rb^2)/dt;wu<-rb*(1-ra^2)/dt;v<-1-wl*ra-wu*rb}
      for(j in seq_len(nb)){m<-0
        if(l>0&&wl!=0)m<-m+wl*as.numeric(D[,sprintf("Dar[%d,%d]",x$idx[l],j)])
        if(u>0&&u<=nrow(x)&&wu!=0)m<-m+wu*as.numeric(D[,sprintf("Dar[%d,%d]",x$idx[u],j)])
        M[,c,j]<-m;W[,c,j]<-sdv(r,j)^2*max(v,0)}
    } else for(j in seq_len(nb))W[,c,j]<-sdv(r,j)^2}
  list(M=M,W=W)
}
# cruise = "known": the cast's cruise effect is in eta (held-out casts of cruises in the training data; a cruise
# absent from training gets a new effect drawn per draw); "new": a new cruise, its variance added to V (Pacific).
draw_parts<-function(fit,m,nd,ids,cruise="known",date="cond") {
  if(DATE_AR)return(draw_parts_ar(fit,m,nd,ids,date))
  vars<-posterior::variables(fit);levs<-levels(nd[[EFF_BY]])
  dm<-posterior::as_draws_matrix(fit,variable=grep("^(sd_(date|cast|cruise)_f__|nu$|ar\\[1\\]$)",vars,value=TRUE))[ids,,drop=FALSE]
  g<-function(v)if(v%in%colnames(dm))as.numeric(dm[,v]) else rep(0,length(ids))
  V<-array(0,c(length(ids),length(levs),length(EFF)));for(k in seq_along(EFF))V[,,k]<-re_var(dm,levs,EFF[k])
  if(CRUISE&&cruise=="new"){pg<-which(levs%in%PACIFIC);for(k in seq_along(EFF)){v<-g(sprintf("sd_cruise_f__%s",PCOL[k]))^2;for(i in pg)V[,i,k]<-V[,i,k]+v}}
  rf<-if(CRUISE&&cruise=="known")as.formula(paste("~",CRU_RE)) else NA
  list(eta=brms::posterior_linpred(fit,newdata=nd,re_formula=rf,allow_new_levels=TRUE,sample_new_levels="gaussian",dpar="mu",incl_autocor=FALSE,draw_ids=ids),
    sigma=brms::posterior_linpred(fit,newdata=nd,re_formula=NA,dpar="sigma",transform=TRUE,draw_ids=ids),
    nu=if(m$family=="student")g("nu") else rep(Inf,length(ids)),phi=if(m$ar)g("ar[1]") else rep(0,length(ids)),
    V=V,grp=as.integer(nd[[EFF_BY]]),Z=as.matrix(nd[,EFF,drop=FALSE]))
}
# DATE_AR version: V and grp per cast (V[draw, cast, k]), the Pacific date mean in eta.
draw_parts_ar<-function(fit,m,nd,ids,date) {
  vars<-posterior::variables(fit);levs<-levels(nd[[EFF_BY]])
  dm<-posterior::as_draws_matrix(fit,variable=grep("^(sd_(dR[0-9]+|cast)_f__|nu$|ar\\[1\\]$)",vars,value=TRUE))[ids,,drop=FALSE]
  g<-function(v)if(v%in%colnames(dm))as.numeric(dm[,v]) else rep(0,length(ids))
  ci<-as.integer(factor(nd$cast_g));C<-max(ci);cg<-as.integer(nd[[EFF_BY]])[match(seq_len(C),ci)]
  da<-date_ar_parts(fit,nd,ids,date);V<-da$W
  for(k in seq_along(EFF)){Vg<-re_var_ar(dm,levs,k);V[,,k]<-V[,,k]+Vg[,cg,drop=FALSE]}
  Z<-as.matrix(nd[,EFF,drop=FALSE]);pz<-as.matrix(nd[,PCOL,drop=FALSE])
  eta<-brms::posterior_linpred(fit,newdata=nd,re_formula=NA,dpar="mu",incl_autocor=FALSE,draw_ids=ids)
  for(k in seq_along(EFF))eta<-eta+matrix(da$M[,ci,k],nrow=length(ids))*rep(pz[,k],each=length(ids))
  list(eta=eta,sigma=brms::posterior_linpred(fit,newdata=nd,re_formula=NA,dpar="sigma",transform=TRUE,draw_ids=ids),
    nu=if(m$family=="student")g("nu") else rep(Inf,length(ids)),phi=if(m$ar)g("ar[1]") else rep(0,length(ids)),V=V,grp=ci,Z=Z)
}
# Simulated new profiles for the casts in nd (sorted by cast and depth, nd$pos = row in cast):
# for draw s, nrep replicates per cast; returns an (nrow(nd) x nrep) matrix of y.
sim_profiles<-function(p,s,nd,nrep) {
  n<-nrow(nd);ci<-as.integer(factor(nd$cast_g));C<-max(ci);cg<-p$grp[match(seq_len(C),ci)]   # group of each cast
  eps<-matrix(if(is.finite(p$nu[s]))rt(n*nrep,p$nu[s]) else rnorm(n*nrep),n)*p$sigma[s,]
  e<-eps
  if(p$phi[s]!=0)for(k in 2:max(nd$pos)){i<-which(nd$pos==k);e[i,]<-p$phi[s]*e[i-1,,drop=FALSE]+eps[i,,drop=FALSE]}
  y<-p$eta[s,]+e
  for(k in seq_along(EFF)){B<-matrix(rnorm(C*nrep),C)*sqrt(p$V[s,cg,k]);y<-y+B[ci,,drop=FALSE]*p$Z[,k]}
  y
}
# log p(profile) of one held-out cast for one draw, with its new effects b ~ N(0, diag(v)) integrated
# out; r = residuals from eta, Z = effect columns (both AR-transformed: x_t - phi x_(t-1), first row
# as is). Gaussian: exact (Woodbury). Student-t: Laplace mode and curvature, then importance sampling
# with a multivariate t(4) proposal (IS_M draws).
cast_logint<-function(r,Z,sigma,nu,v) {
  n<-length(r);lsig<-sum(log(sigma));keep<-v>1e-12&colSums(Z^2)>0
  ld0<-function(e)if(is.finite(nu))sum(dt(e,nu,log=TRUE)) else sum(dnorm(e,log=TRUE))
  if(!any(keep))return(ld0(r/sigma)-lsig)
  Z<-Z[,keep,drop=FALSE];v<-v[keep];K<-ncol(Z)
  if(!is.finite(nu)){w<-1/sigma^2;H<-crossprod(Z*w,Z)+diag(1/v,K);R<-chol(H);u<-backsolve(R,crossprod(Z*w,r),transpose=TRUE)
    return(-0.5*(n*log(2*pi)+2*lsig+sum(log(v))+2*sum(log(diag(R)))+sum(w*r^2)-sum(u^2)))}
  b<-rep(0,K)
  for(it in 1:12){e<-(r-Z%*%b)/sigma;w<-as.numeric((nu+1)/(nu+e^2))/sigma^2;H<-crossprod(Z*w,Z)+diag(1/v,K);b<-as.numeric(solve(H,crossprod(Z*w,r)))}
  e<-as.numeric((r-Z%*%b)/sigma);w<-(nu+1)*(nu-e^2)/(nu+e^2)^2/sigma^2   # observed information at the mode
  H2<-crossprod(Z*pmax(w,0),Z)+diag(1/v,K);R<-tryCatch(chol(H2),error=function(z)chol(H))
  df<-4;X<-matrix(rnorm(K*IS_M),K)/rep(sqrt(rchisq(IS_M,df)/df),each=K);Bs<-b+backsolve(R,X)
  E<-(r-Z%*%Bs)/sigma
  lp<-colSums(dt(E,nu,log=TRUE))-lsig+colSums(dnorm(Bs,0,sqrt(v),log=TRUE))
  lq<-lgamma((df+K)/2)-lgamma(df/2)-K/2*log(df*pi)+sum(log(diag(R)))-(df+K)/2*log1p(colSums(X^2)/df)
  lse(lp-lq)-log(IS_M)
}
ar_tf<-function(x,first,phi){if(phi==0)return(x);y<-x-phi*c(0,x[-length(x)]);y[first]<-x[first];y}

score_set<-function(fit,m,hold,ids,set) {
  hold<-hold[order(hold$cast_g,hold$depth),];n<-nrow(hold);first<-hold$pos==1
  cuts<-c(log1p(TH),log(c(10,20)))   # 1.5x .. 6x, 10x, 20x on the y scale
  below<-numeric(n);exc<-matrix(0,n,length(cuts));cs<-split(seq_len(n),hold$cast_g);ll<-matrix(NA_real_,length(cs),length(ids))
  for(ch in split(names(cs),ceiling(seq_along(cs)/40))) {   # 40 casts at a time (memory)
    i<-unlist(cs[ch]);sub<-hold[i,];p<-draw_parts(fit,m,sub,ids);sc<-split(seq_along(i),sub$cast_g)
    for(s in seq_along(ids)) {
      Y<-sim_profiles(p,s,sub,NREP)
      below[i]<-below[i]+rowSums(Y<sub$log_ratio);for(j in seq_along(cuts))exc[i,j]<-exc[i,j]+rowSums(Y>cuts[j])
      r<-sub$log_ratio-p$eta[s,]
      for(c in names(sc)){k<-sc[[c]];f<-sub$pos[k]==1
        Zk<-matrix(apply(p$Z[k,,drop=FALSE],2,ar_tf,first=f,phi=p$phi[s]),nrow=length(k))
        ll[match(c,names(cs)),s]<-cast_logint(ar_tf(r[k],f,p$phi[s]),Zk,p$sigma[s,k],p$nu[s],p$V[s,p$grp[k[1]],])}
    }
  }
  tot<-length(ids)*NREP;pit<-below/tot;P<-exc/tot
  jac<-tapply(log(hold$ratio),hold$cast_g,sum)[names(cs)]
  elpd<-apply(ll,1,function(x)lse(x)-log(length(x)))-jac
  I<-outer(hold$chl_norm,TH,">")*1;PB<-P[,1:6]
  band<-paste(hold$Region,floor(hold$depth/10));cal<-function(j)mean(abs(tapply(PB[,j],band,mean)-tapply(I[,j],band,mean)))
  sh<-hold$depth<=20;dp<-hold$depth>=140;in90<-pit>0.05&pit<0.95
  mid<-hold$depth>=30&hold$depth<=130;rg<-as.character(hold$Region)
  hi<-data.frame(Region=sort(unique(rg[mid])),pred10=as.numeric(tapply(P[mid,7],rg[mid],mean)),obs10=as.numeric(tapply(hold$ratio[mid]>10,rg[mid],mean)),
    pred20=as.numeric(tapply(P[mid,8],rg[mid],mean)),obs20=as.numeric(tapply(hold$ratio[mid]>20,rg[mid],mean)))
  score<-data.frame(model=MODEL,dataset=set,casts=length(cs),rows=n,elpd_cast=sum(elpd),cov50=mean(pit>0.25&pit<0.75),cov90=mean(in90),
    below5=mean(pit<=0.05),above95=mean(pit>=0.95),brier15=mean((PB[,1]-I[,1])^2),rps=mean(rowSums((PB-I)^2))/6,
    pred15_surface=mean(PB[sh,1]),obs15_surface=mean(I[sh,1]),pred15_deep=mean(PB[dp,1]),obs15_deep=mean(I[dp,1]),calib15=cal(1),calib3=cal(3),calib6=cal(6))
  casts<-data.frame(cast_g=names(cs),date_g=as.character(tapply(hold$date_g,hold$cast_g,function(x)x[1])[names(cs)]),
    Region=as.character(tapply(rg,hold$cast_g,function(x)x[1])[names(cs)]),rows=as.numeric(lengths(cs)),elpd=as.numeric(elpd),
    brier15=as.numeric(tapply((PB[,1]-I[,1])^2,hold$cast_g,sum)[names(cs)]),rps=as.numeric(tapply(rowSums((PB-I)^2)/6,hold$cast_g,sum)[names(cs)]))
  list(score=score,casts=casts,hi=hi,cov_depth=tapply(in90,cut(hold$depth,c(9,20,60,100,151)),mean),cov_ocean=tapply(in90,as.character(hold$Ocean),mean))
}

# Curves for the population of casts in pool, per draw: eta (typical cast), exceedance and quantiles
# of chl / surface for a new cast, by Region x depth.
curve_draws<-function(fit,m,pool,ids) {
  pool<-pool[order(pool$cast_g,pool$depth),];key<-paste(pool$Region,pool$depth,sep="\r");G<-sort(unique(key));gi<-match(key,G);cnt<-tabulate(gi,length(G))
  S<-length(ids);eta<-matrix(NA_real_,S,length(G));exc<-array(NA_real_,c(S,length(G),length(KGRID)));qnt<-array(NA_real_,c(S,length(G),length(QP)))
  lk<-log(KGRID);ord<-order(gi);gs<-split(seq_along(gi),gi)
  for(ch in split(seq_len(S),ceiling(seq_len(S)/50))) {   # 50 draws at a time (memory)
    p<-draw_parts(fit,m,pool,ids[ch],cruise="new",date="new")
    for(a in seq_along(ch)){s<-ch[a]
      eta[s,]<-as.numeric(rowsum(p$eta[a,],gi,reorder=TRUE))/cnt
      Y<-sim_profiles(p,a,pool,NREP)
      for(j in seq_along(lk))exc[s,,j]<-as.numeric(rowsum(rowSums(Y>lk[j]),gi,reorder=TRUE))/(cnt*NREP)
      qnt[s,,]<-t(vapply(gs,function(i)exp(quantile(Y[i,],QP,names=FALSE,type=7)),numeric(length(QP))))}
  }
  k<-do.call(rbind,strsplit(G,"\r"))
  list(grid=data.frame(Region=k[,1],depth=as.numeric(k[,2]),casts=cnt),KGRID=KGRID,QP=QP,eta=eta,exc=exc,qnt=qnt,draw_ids=ids)
}
summ<-function(x)c(mean=mean(x),q05=quantile(x,.05,names=FALSE),q95=quantile(x,.95,names=FALSE))
curve_csv<-function(cd,label) {
  g<-cd$grid
  ty<-cbind(g[,1:2],t(apply(exp(cd$eta),2,summ)));names(ty)[3:5]<-c("typical_ratio","typical_q05","typical_q95")
  ex<-do.call(rbind,lapply(seq_along(cd$KGRID),function(j)cbind(g[,1:2],threshold=cd$KGRID[j],t(apply(cd$exc[,,j],2,summ)))))
  qn<-do.call(rbind,lapply(seq_along(cd$QP),function(j)cbind(g[,1:2],quantile=cd$QP[j],t(apply(cd$qnt[,,j],2,summ)))))
  write.csv(ty,file.path(OUT_DIR,"curves",paste0(label,"_typical.csv")),row.names=FALSE)
  write.csv(ex,file.path(OUT_DIR,"curves",paste0(label,"_exceedance.csv")),row.names=FALSE)
  write.csv(qn,file.path(OUT_DIR,"curves",paste0(label,"_quantiles.csv")),row.names=FALSE)
  list(ty=ty,ex=ex,qn=qn)
}

# ---------------------------------------------------------------- threaded AR(1)
# brms will not split a chain across threads (reduce_sum) for a model with ar() on a Gaussian or
# Student-t family ("Threading is not supported for this ARMA model", brms 2.23). The AR(1) here is
# brms's default form (cov = FALSE): each row's mean gets ar[1] x the residual of the metre above in the
# same cast. That only needs whole casts inside one slice, so: take brms's threaded code for the model
# WITHOUT ar(), make reduce_sum slice over casts instead of rows, and add the AR term inside each slice.
# The ar declaration and any prior on it are copied from brms's own code for the AR model, so the log
# density is identical (checked to 1e-6 on a test model). The draws go into an empty brmsfit of the AR
# model, so everything downstream (draw names, posterior_epred, scoring) is unchanged.
# AR(1) date profiles (DATE_AR=1): data, parameters (standard normal zda, SDs sda per Pacific Region x bump, prior as
# brms's sd prior), the OU recursion Dar (non-centred), and the row term Eb_a[row] * Dar[date of row]' added to mu
# inside each slice before the AR(1) residual term.
date_ar_table<-function(d){p<-!(as.character(d$Region)%in%RSR)
  x<-unique(data.frame(Region=as.character(d$Region[p]),date_g=as.character(d$date_g[p]),day=d$day[p],stringsAsFactors=FALSE))
  x<-x[order(x$Region,x$day),];rownames(x)<-NULL;x$idx<-seq_len(nrow(x));x$reg<-as.integer(factor(x$Region))
  same<-c(FALSE,x$Region[-1]==x$Region[-nrow(x)]);gap<-c(0,diff(x$day))
  if(any(same&gap<=0))stop("AR(1) dates: two dates of one Region on the same day");x$phi<-ifelse(same,exp(-gap/DATE_R),0);x}
date_ar_data<-function(d,tab){i<-match(as.character(d$date_g),tab$date_g);i[is.na(i)]<-0L
  if(any(i==0&!(as.character(d$Region)%in%RSR)))stop("AR(1) dates: Pacific rows without a date in the table")
  list(Nda=nrow(tab),Npa=max(tab$reg),NBa=length(BUMP_C),dreg_a=tab$reg,dphi_a=tab$phi,didx_a=as.integer(i),Eb_a=as.matrix(d[,PCOL,drop=FALSE]))}
thread_ar_code<-function(code,code_ar) {
  sub1<-function(pat,rep,x){if(!grepl(pat,x,fixed=TRUE)){l<-strsplit(x,"\n")[[1]];cat("Stan code block lines:\n",paste(grep("\\{$|lprior|target \\+=",l,value=TRUE)[1:60],collapse="\n"),"\n")
    stop("threaded AR: pattern not found: ",pat)};sub(pat,rep,x,fixed=TRUE)}
  la<-strsplit(code_ar,"\n")[[1]];decl<-grep("\\[Kar\\] ar;",la,value=TRUE);if(length(decl)!=1)stop("threaded AR: ar declaration not found")
  decl<-sub("[Kar]","[1]",decl,fixed=TRUE);arpr<-grep("lprior \\+= .*\\(ar \\|",la,value=TRUE)
  # Stan's old "int[] x" argument syntax (brms < 2.21) is rejected by CmdStan >= 2.33; write the new
  # "array[] int x" form throughout so the code compiles with either brms version.
  code<-gsub("(^|[(, ])int\\[\\] ","\\1array[] int ",code)
  code<-gsub("\n(\\s+)int ([A-Za-z_][A-Za-z0-9_]*)\\[([^]]+)\\]( =|;)","\n\\1array[\\3] int \\2\\4",code)
  DA<-if(DATE_AR)"matrix Dar, data array[] int didx_a, data matrix Eb_a, " else ""
  code<-sub1("real partial_log_lik_lpmf(array[] int seq, int start, int end, data vector Y,",
    paste0("real partial_log_lik_lpmf(array[] int seq, int cstart, int cend, vector ar, ",DA,"data array[] int cast_start, data array[] int cast_end, data array[] int cast_first, data vector Y,"),code)
  code<-sub1("    real ptarget = 0;\n    int N = end - start + 1;","    real ptarget = 0;\n    int start = cast_start[cstart];\n    int end = cast_end[cend];\n    int N = end - start + 1;",code)
  m<-regexpr("\n    ptarget \\+= [a-z_]+_lpdf\\(Y\\[start:end\\]",code);if(m<0)stop("threaded AR: likelihood line not found")
  dat<-if(DATE_AR)"\n    for (n in 1:N) {\n      int nn = n + start - 1;\n      if (didx_a[nn] > 0) mu[n] += Eb_a[nn] * Dar[didx_a[nn]]';\n    }" else ""
  code<-paste0(substr(code,1,m-1),dat,"\n    {\n      vector[N] err = Y[start:end] - mu;\n      for (n in 2:N) {\n        if (cast_first[n + start - 1] == 0) mu[n] += ar[1] * err[n - 1];\n      }\n    }",substring(code,m))
  code<-sub1("  int<lower=1> N;  // total number of observations\n","  int<lower=1> N;  // total number of observations\n  int<lower=1> Ncast;  // casts (rows sorted by cast, then depth)\n  array[Ncast] int cast_start;\n  array[Ncast] int cast_end;\n  array[N] int cast_first;  // 1 on the first row of each cast\n",code)
  if(DATE_AR) {
    code<-sub1("  array[N] int cast_first;  // 1 on the first row of each cast\n",paste0("  array[N] int cast_first;  // 1 on the first row of each cast\n",
      "  int<lower=1> Nda;  // Pacific dates (AR(1) date profiles)\n  int<lower=1> Npa;  // Pacific Regions\n  int<lower=1> NBa;  // bumps\n",
      "  array[Nda] int<lower=1> dreg_a;\n  vector<lower=0, upper=1>[Nda] dphi_a;  // exp(-gap / R) to the previous date of the Region, 0 at its first date\n",
      "  array[N] int<lower=0> didx_a;  // date of each row (0 = Red Sea)\n  matrix[N, NBa] Eb_a;  // bumps on Pacific rows\n"),code)
    code<-sub1("\nparameters {\n","\nparameters {\n  matrix[Nda, NBa] zda;\n  matrix<lower=0>[Npa, NBa] sda;\n",code)
    # Placed so it does not depend on how a brms version words its own lines: Dar is declared first in transformed
    # parameters and computed at the end of that block; its priors go at the end of the model block.
    code<-sub1("\ntransformed parameters {\n","\ntransformed parameters {\n  matrix[Nda, NBa] Dar;  // AR(1) date profiles\n",code)
    code<-sub1("\n}\nmodel {\n",paste0("\n  for (j in 1:NBa) {\n    real x = 0;\n    for (d in 1:Nda) {\n      x = dphi_a[d] * x + sqrt(1 - square(dphi_a[d])) * zda[d, j];\n      Dar[d, j] = sda[dreg_a[d], j] * x;\n    }\n  }\n}\nmodel {\n"),code)
    code<-sub1("\n}\ngenerated quantities {\n",paste0("\n  target += student_t_lpdf(to_vector(sda) | 3, 0, 1) - Npa * NBa * student_t_lccdf(0 | 3, 0, 1);\n  target += std_normal_lpdf(to_vector(zda));\n}\ngenerated quantities {\n"),code)
  }
  code<-sub1("transformed data {\n","transformed data {\n  array[Ncast] int seq_cast = sequence(1, Ncast);\n",code)
  code<-sub1("\nparameters {\n",paste0("\nparameters {\n",decl,"\n"),code)
  lp<-"  real lprior = 0;  // prior contributions to the log posterior\n"
  if(length(arpr))code<-sub1(lp,paste0(lp,paste(arpr,collapse="\n"),"\n"),code)
  sub1("target += reduce_sum(partial_log_lik_lpmf, seq, grainsize, Y,",paste0("target += reduce_sum(partial_log_lik_lpmf, seq_cast, grainsize, ar, ",if(DATE_AR)"Dar, didx_a, Eb_a, " else "","cast_start, cast_end, cast_first, Y,"),code)
}
cast_data<-function(g){g<-as.character(g);n<-length(g);first<-c(TRUE,g[-1]!=g[-n]);if(any(duplicated(g[first])))stop("threaded AR: rows must be sorted by cast")
  s<-which(first);list(Ncast=length(s),cast_start=s,cast_end=c(s[-1]-1L,n),cast_first=as.integer(first))}
# Read CmdStan CSV files into a brmsfit of form (with ar()), keeping the same Stan variables brms keeps
# (brms:::exclude_pars drops the z_ helpers, centred intercepts, etc.). brms's reader is the one brms uses after
# every cmdstanr fit. Fallback: rstan's reader, on copies whose true/false header values are rewritten as 1/0
# (CmdStan >= 2.33 writes words there, which rstan 2.32 cannot parse).
csv_to_brmsfit<-function(files,form,data,family,prior,stan_vars=NULL) {
  fit<-brms::brm(form,data=data,family=family,prior=prior,empty=TRUE)
  keep<-if(is.null(stan_vars))NULL else tryCatch(setdiff(stan_vars,brms:::exclude_pars(fit)),error=function(e)stan_vars[!grepl("^(z_|zs_)",stan_vars)])
  sf<-tryCatch(brms:::read_csv_as_stanfit(files,variables=keep),error=function(e){
    say("brms CSV reader failed (",conditionMessage(e),"); using rstan::read_stan_csv")
    fx<-file.path(tempdir(),paste0("rs_",basename(files)))
    for(i in seq_along(files)){l<-readLines(files[i]);h<-startsWith(l,"#");l[h]<-sub("= true( \\(Default\\))?$","= 1\\1",sub("= false( \\(Default\\))?$","= 0\\1",l[h]));writeLines(l,fx[i])}
    rstan::read_stan_csv(fx)})
  fit$fit<-sf;brms::rename_pars(fit)
}
# Fit the AR model with threads; returns a brmsfit of form (with ar()) holding the draws.
fit_threaded_ar<-function(form,form_no,data,family,prior,threads,chains,iter,warmup,control,out_dir,backend="cmdstanr",seed=1234) {
  thr<-brms::threading(threads)
  code<-thread_ar_code(brms::make_stancode(form_no,data=data,family=family,prior=prior,threads=thr),brms::make_stancode(form,data=data,family=family,prior=prior))
  writeLines(code,file.path(out_dir,"threaded_ar.stan"))
  sd<-c(unclass(brms::make_standata(form_no,data=data,family=family,prior=prior,threads=thr)),cast_data(data$cast_f))
  tab<-NULL;if(DATE_AR){tab<-date_ar_table(data);sd<-c(sd,date_ar_data(data,tab));say(sprintf("AR(1) date profiles: %d Pacific dates in %d Regions, range %g days",nrow(tab),max(tab$reg),DATE_R))}
  # brms sets grainsize in rows (N / (2 x threads)); here reduce_sum slices casts, so count casts instead
  sd$grainsize<-max(1L,as.integer(ceiling(sd$Ncast/(2*threads))))
  if(backend=="cmdstanr") {
    mod<-cmdstanr::cmdstan_model(cmdstanr::write_stan_file(code,dir=out_dir),cpp_options=list(stan_threads=TRUE))
    fc<-mod$sample(data=sd,chains=chains,parallel_chains=chains,threads_per_chain=threads,iter_warmup=warmup,iter_sampling=iter-warmup,
      adapt_delta=control$adapt_delta,max_treedepth=control$max_treedepth,init=0,seed=seed,refresh=20,output_dir=out_dir)
    fit<-csv_to_brmsfit(fc$output_files(),form,data,family,prior,stan_vars=setdiff(fc$metadata()$stan_variables,"zda"));fit$date_ar<-tab;fit
  } else {
    fit<-brms::brm(form,data=data,family=family,prior=prior,empty=TRUE)
    fit$fit<-rstan::stan(model_code=code,data=sd,chains=chains,cores=chains,iter=iter,warmup=warmup,init=0,seed=seed,refresh=0,control=control)
    fit<-brms::rename_pars(fit);fit$date_ar<-tab;fit
  }
}

# ---------------------------------------------------------------- plots
OCEAN<-list(pacific=c("Samoa","Mariana","Equatorial","NWHI","Hawiian"),redsea=c("North RS","Central RS","South RS"))
have_gg<-requireNamespace("ggplot2",quietly=TRUE)
LW<-if(have_gg&&utils::packageVersion("ggplot2")>="3.4.0")"linewidth" else "size"
gline<-function(width,...){a<-list(...);a[[LW]]<-width;do.call(ggplot2::geom_line,a)}
obs_quant<-function(pool){key<-paste(pool$Region,pool$depth,sep="\r")
  q<-do.call(rbind,tapply(pool$ratio,key,function(x)quantile(x,QP,names=FALSE)));k<-do.call(rbind,strsplit(rownames(q),"\r"))
  data.frame(Region=k[,1],depth=as.numeric(k[,2]),q05=q[,1],q50=q[,3],q95=q[,5])}
plot_dist<-function(cs,ob,file,title) {   # predictive median and 50% / 90% bands, typical-cast curve with its 90% credible band
  if(!have_gg)return(invisible())
  library(ggplot2)
  qn<-reshape(cs$qn[,c("Region","depth","quantile","mean")],idvar=c("Region","depth"),timevar="quantile",direction="wide");names(qn)<-c("Region","depth","q05","q25","q50","q75","q95")
  for(o in names(OCEAN)){t<-qn[qn$Region%in%OCEAN[[o]],];ty<-cs$ty[cs$ty$Region%in%OCEAN[[o]],];b<-ob[ob$Region%in%OCEAN[[o]],];if(!nrow(t))next
    for(v in c("t","ty","b"))assign(v,within(get(v),Region<-factor(Region,levels=OCEAN[[o]])))
    g<-ggplot(t,aes(x=depth))+geom_hline(yintercept=c(1,1.5,3,6,10,20),colour="grey80",linetype=3)+
      geom_ribbon(aes(ymin=q05,ymax=q95),fill="#74add1",alpha=0.3)+geom_ribbon(aes(ymin=q25,ymax=q75),fill="#4575b4",alpha=0.4)+
      geom_ribbon(data=ty,aes(ymin=typical_q05,ymax=typical_q95),fill="#d73027",alpha=0.35)+gline(0.7,data=ty,aes(y=typical_ratio),colour="#a50026")+
      geom_point(data=b,aes(y=q50),size=0.45,colour="black")+geom_point(data=b,aes(y=q05),size=0.3,colour="grey45")+geom_point(data=b,aes(y=q95),size=0.3,colour="grey45")+
      facet_wrap(~Region,ncol=3)+coord_flip()+scale_x_reverse()+scale_y_log10(breaks=c(0.3,1,1.5,3,6,10,20,50,100))+
      labs(x="Depth (m)",y="Chl / surface chl (log scale)",title=title,
        subtitle="red = typical cast with 90% credible band; blue = 50% and 90% of new casts; points = observed median (black), 5% / 95% (grey)")+theme_minimal(base_size=11)
    ggsave(file.path(OUT_DIR,"plots",paste0(file,"_",o,".png")),g,width=11.8,height=8.5,dpi=110,bg="white")}
}
plot_exc<-function(cs,obs,file,title,ks=c(1.5,3,6,10)) {   # P(chl / surface > k) with 90% credible bands
  if(!have_gg)return(invisible())
  library(ggplot2)
  for(o in names(OCEAN)){t<-cs$ex[cs$ex$Region%in%OCEAN[[o]]&cs$ex$threshold%in%ks,];b<-obs[obs$Region%in%OCEAN[[o]]&obs$threshold%in%ks,];if(!nrow(t))next
    t$k<-factor(paste0("> ",t$threshold,"x"),levels=paste0("> ",ks,"x"));b$k<-factor(paste0("> ",b$threshold,"x"),levels=levels(t$k))
    g<-ggplot(t,aes(x=depth))+geom_ribbon(aes(ymin=q05,ymax=q95,fill=k),alpha=0.3)+gline(0.7,aes(y=mean,colour=k))+geom_point(data=b,aes(y=prob,colour=k),size=0.5)+
      facet_wrap(~factor(Region,levels=OCEAN[[o]]),ncol=3)+coord_flip()+scale_x_reverse()+ylim(0,1)+
      labs(x="Depth (m)",y="Probability (new cast)",fill=NULL,colour=NULL,title=title,subtitle="line = posterior mean, band = 90% credible interval, points = observed share")+theme_minimal(base_size=11)
    ggsave(file.path(OUT_DIR,"plots",paste0(file,"_",o,".png")),g,width=11.8,height=8.5,dpi=110,bg="white")}
}

# ---------------------------------------------------------------- compare (no data needed)
if(MODE=="compare") {
  dg<-list.files(file.path(OUT_DIR,"diag"),pattern="_diagnostics\\.csv$",full.names=TRUE)
  if(length(dg)){cat("-- diagnostics\n");print(do.call(rbind,lapply(dg,read.csv)),row.names=FALSE)}
  f<-list.files(file.path(OUT_DIR,"diag"),pattern="_scores\\.csv$",full.names=TRUE)
  if(length(f)){sc<-do.call(rbind,lapply(f,read.csv,stringsAsFactors=FALSE));num<-sapply(sc,is.numeric);sc[num]<-lapply(sc[num],function(v)round(v,4))
    cat("-- held-out scores (elpd_cast higher is better; cov50/cov90 should be 0.50/0.90; brier15/rps lower is better)\n");print(sc,row.names=FALSE)
    ids<-unique(sc$model);out<-list()
    for(set in c("validation","reserve"))for(a in ids)for(b in ids)if(a<b)for(mt in c("elpd","brier15","rps")){
      fa<-file.path(OUT_DIR,"casts",paste0(a,"_",set,".csv"));fb<-file.path(OUT_DIR,"casts",paste0(b,"_",set,".csv"));if(!file.exists(fa)||!file.exists(fb))next
      j<-merge(read.csv(fa),read.csv(fb),by=c("cast_g","date_g"));d<-j[[paste0(mt,".x")]]-j[[paste0(mt,".y")]];ds<-tapply(d,j$date_g,sum)
      out[[length(out)+1]]<-data.frame(set=set,metric=mt,model=a,reference=b,difference=round(sum(d),1),se=round(sqrt(length(ds))*sd(ds),1))}
    if(length(out)){cat("-- paired differences (model - reference; * = |difference| > 2 se)\n");o<-do.call(rbind,out);o$clear<-ifelse(abs(o$difference)>2*o$se,"*","");print(o,row.names=FALSE)}}
  for(fn in list.files(file.path(OUT_DIR,"diag"),pattern="_extra\\.txt$",full.names=TRUE)){cat("--",basename(fn),"\n");cat(readLines(fn),sep="\n")}
  for(fn in list.files(file.path(OUT_DIR,"diag"),pattern="_near\\.txt$",full.names=TRUE)){cat("--",basename(fn),"\n");cat(readLines(fn),sep="\n")}
  for(ps in list.files(file.path(OUT_DIR,"diag"),pattern="_priorsense\\.csv$",full.names=TRUE)){cat("-- priorsense",basename(ps),": flagged\n");p<-read.csv(ps);print(p[p$diagnosis!="-",,drop=FALSE],row.names=FALSE)}
  quit(save="no")
}

# ---------------------------------------------------------------- data
suppressPackageStartupMessages({library(brms);library(posterior)})
if(!MODEL%in%names(MODELS))stop("unknown MODEL ",MODEL)
m<-MODELS[[MODEL]]
sets<-c(training=TRAIN,if(!FINAL)c(validation="primary_validation",reserve="primary_reserve"))
say("brms round 3 (continuous, AR(1) date profiles outside the Red Sea):",MODEL,"-",m$what,"| backend",env("BACKEND","cmdstanr"),if(FINAL)"| FINAL fit on all casts" else "")
tt<-env_table(CTD_INPUT);if(is.null(tt))stop("needs the raw CTD csv: set CTD_INPUT")
raw<-lapply(sets,function(n){d<-add_env(features(read_set(n)),tt,n);d[is.finite(d$dT),,drop=FALSE]})
regs<-sort(unique(as.character(raw$training$Region)));oce<-sort(unique(as.character(raw$training$Ocean)))
train<-prep(raw$training,regs,oce)
if(THIN>1){train<-prep(train[round(train$depth)%%THIN==0,,drop=FALSE],regs,oce);say("TEST ONLY: training thinned to every",THIN,"m")}
holds<-lapply(raw[names(raw)!="training"],function(d)prep(d[as.character(d$Region)%in%regs,,drop=FALSE],regs,oce))
nsub<-as.integer(env("SUBSAMPLE_CASTS","0"))
if(nsub>0){keep<-unlist(tapply(as.character(train$cast_g),train$Region,function(x)head(unique(x),nsub)));train<-prep(train[train$cast_g%in%keep,,drop=FALSE],regs,oce)
  holds<-lapply(holds,function(d){k<-unlist(tapply(as.character(d$cast_g),d$Region,function(x)head(unique(x),2)));prep(d[d$cast_g%in%k,,drop=FALSE],regs,oce)})
  say("SMOKE TEST: training cut to",nsub,"casts per region")}
say(sprintf("training (every 1 m row): %d rows, %d casts, %d dates; held out: %s",nrow(train),nlevels(train$cast_f),nlevels(train$date_f),
  if(length(holds))paste(sprintf("%s %d rows / %d casts",names(holds),sapply(holds,nrow),sapply(holds,function(d)length(unique(d$cast_g)))),collapse=", ") else "none (FINAL)"))
say(sprintf("depth gaps inside casts: %d of %d steps are not 1 m",sum(diff(train$depth)!=1&train$pos[-1]>1),sum(train$pos>1)))
mid<-train$depth>=30&train$depth<=130
say("training chl / surface at 30-130 m by Region (median, 99%, max):",paste(sprintf("%s %.2f/%.1f/%.1f",regs,tapply(train$ratio[mid],train$Region[mid],median),
  tapply(train$ratio[mid],train$Region[mid],quantile,.99),tapply(train$ratio[mid],train$Region[mid],max)),collapse=", "))
form<-make_formula(m);pri<-make_prior(P_C)
if(env("DRY","0")=="1") {
  for(id in names(MODELS)){code<-brms::make_stancode(make_formula(MODELS[[id]]),data=train,family=family_of(MODELS[[id]]),prior=pri)
    say(sprintf("Stan code OK: %-3s %4d lines | %s",id,length(strsplit(code,"\n")[[1]]),MODELS[[id]]$what))
    if(MODELS[[id]]$ar){tc<-thread_ar_code(brms::make_stancode(make_formula(modifyList(MODELS[[id]],list(ar=FALSE))),data=train,family=family_of(MODELS[[id]]),prior=pri,threads=threading(2)),code)
      cd<-cast_data(train$cast_f);say(sprintf("   threaded AR(1) code OK: %d lines, reduce_sum over %d casts",length(strsplit(tc,"\n")[[1]]),cd$Ncast))}}
  print(form);print(pri)
  for(p in c("cmdstanr","priorsense","ggplot2"))say(p,"installed:",requireNamespace(p,quietly=TRUE))
  if(requireNamespace("cmdstanr",quietly=TRUE)){if(nzchar(env("CMDSTAN","")))cmdstanr::set_cmdstan_path(env("CMDSTAN",""));say("CmdStan",as.character(cmdstanr::cmdstan_version()))}
  say("brms",as.character(utils::packageVersion("brms")));say("DRY run OK");quit(save="no")
}

# ---------------------------------------------------------------- fit
fit_file<-file.path(OUT_DIR,"fits",paste0(MODEL,".rds"))
if(MODE=="fit") {
  if(file.exists(fit_file))stop("fit exists: ",fit_file," (use MODE=score or MODE=curves)")
  backend<-env("BACKEND","cmdstanr");threads<-as.integer(env("THREADS","4"));chains<-as.integer(env("CHAINS","4"))
  if(backend=="cmdstanr"&&nzchar(env("CMDSTAN","")))cmdstanr::set_cmdstan_path(env("CMDSTAN",""))
  capture.output(print(form),pri,file=file.path(OUT_DIR,"diag",paste0(MODEL,"_model.txt")))
  t0<-proc.time()[["elapsed"]]
  args<-list(formula=form,data=train,family=family_of(m),prior=pri,backend=backend,chains=chains,cores=chains,
    iter=as.integer(env("ITER","2000")),warmup=as.integer(env("WARMUP","1000")),init=0,seed=1234,refresh=20,
    control=list(adapt_delta=as.numeric(env("ADAPT_DELTA","0.95")),max_treedepth=as.integer(env("TREEDEPTH","12"))))
  TAG<-env("TAG","");csvdir<-file.path(OUT_DIR,"fits",paste0(MODEL,TAG,"_csv"));dir.create(csvdir,showWarnings=FALSE)
  # AR(1) models cannot use brms's own threading: THREADS > 0 uses the threaded AR(1) code (p_thread.R),
  # THREADS = 0 plain brms with one core per chain.
  thr_ar<-m$ar&&threads>0
  if(DATE_AR&&!thr_ar)stop("DATE_AR=1 needs an AR(1) model (C1 or C2) and THREADS > 0 (the date profiles live in the threaded code)")
  say(sprintf("fit %s: %d chains, %s",MODEL,chains,if(thr_ar)sprintf("threaded AR(1) code, %d threads per chain",threads) else if(threads>0)sprintf("brms threading, %d threads per chain",threads) else "plain brms, one core per chain"))
  if(thr_ar) {
    fit<-fit_threaded_ar(form,make_formula(modifyList(m,list(ar=FALSE))),train,family_of(m),pri,threads,chains,args$iter,args$warmup,args$control,csvdir,backend=backend);rm(args)
  } else {
    if(backend=="cmdstanr"){if(threads>0)args$threads<-threading(threads);args$output_dir<-csvdir}
    fit<-do.call(brm,args);rm(args)
  }
  secs<-proc.time()[["elapsed"]]-t0
  if(env("BENCH","0")=="1") {   # speed test: seconds per 1000 gradient evaluations (leapfrog steps), then stop
    # Read straight from the CmdStan CSV files (same for both setups): elapsed warm-up / sampling time per chain,
    # and the leapfrog steps of the saved (post-warm-up) draws, so time and steps come from the same phase.
    cf<-list.files(csvdir,"\\.csv$",full.names=TRUE)
    tm<-t(sapply(cf,function(f){l<-readLines(f);h<-l[startsWith(l,"#")]
      g<-function(w)as.numeric(sub("^#\\s*(Elapsed Time:)?\\s*([0-9.eE+-]+) seconds.*$","\\2",grep(paste0("seconds \\(",w,"\\)"),h,value=TRUE)[1]))
      d<-utils::read.csv(text=l[!startsWith(l,"#")]);c(warm=g("Warm-up"),samp=g("Sampling"),lf=sum(d$n_leapfrog__),depth=mean(d$treedepth__))}))
    b<-data.frame(model=MODEL,setup=if(thr_ar)"threaded AR(1)" else "plain brms",threads_per_chain=max(threads,1),chains=chains,cpus=suppressWarnings(as.integer(env("SLURM_CPUS_PER_TASK","NA"))),
      node=Sys.info()[["nodename"]],cpu=tryCatch(sub("^.*:\\s*","",grep("^model name",readLines("/proc/cpuinfo"),value=TRUE)[1]),error=function(e)NA),rows=nrow(train),casts=nlevels(train$cast_f),iter=as.integer(env("ITER","2000")),warmup=as.integer(env("WARMUP","1000")),csv_files=nrow(tm),
      wall_min=round(secs/60,1),warmup_min_mean=round(mean(tm[,"warm"])/60,1),sampling_min_mean=round(mean(tm[,"samp"])/60,1),
      leapfrog_per_chain=round(mean(tm[,"lf"])),mean_treedepth=round(mean(tm[,"depth"]),2),sec_per_1000_leapfrog=round(1000*sum(tm[,"samp"])/sum(tm[,"lf"]),2))
    write.csv(b,file.path(OUT_DIR,"diag",paste0(MODEL,"_bench",TAG,".csv")),row.names=FALSE);say("BENCH");print(b,row.names=FALSE);quit(save="no")
  }
  invisible(posterior::as_draws_array(fit));saveRDS(fit,fit_file)
  say(sprintf("fitted in %.1f h; saved %s",secs/3600,fit_file))
  np<-nuts_params(fit);sm<-posterior::summarise_draws(posterior::as_draws_array(fit),"rhat","ess_bulk","ess_tail")
  sm<-sm[!grepl("^(lp__|lprior|r_|z_|zs_|Intercept|err)",sm$variable),]
  dg<-data.frame(model=MODEL,what=m$what,hours=round(secs/3600,2),rows=nrow(train),max_rhat=round(max(sm$rhat,na.rm=TRUE),4),
    min_ess_bulk=round(min(sm$ess_bulk,na.rm=TRUE)),min_ess_tail=round(min(sm$ess_tail,na.rm=TRUE)),
    divergences=sum(np$Value[np$Parameter=="divergent__"]),treedepth_hits=sum(np$Value[np$Parameter=="treedepth__"]>=as.integer(env("TREEDEPTH","12"))))
  write.csv(dg,file.path(OUT_DIR,"diag",paste0(MODEL,"_diagnostics.csv")),row.names=FALSE);print(dg,row.names=FALSE)
  key<-c(intersect(c("ar[1]","nu","b_Intercept","b_sigma_Intercept"),sm$variable),grep("^(sd_(date|cast|cruise|dR[0-9]+)_f__|sda\\[)",sm$variable,value=TRUE))
  print(as.data.frame(posterior::summarise_draws(posterior::as_draws_array(fit,variable=key))),digits=3)
  write.csv(as.data.frame(sm[order(-sm$rhat),][1:min(30,nrow(sm)),]),file.path(OUT_DIR,"diag",paste0(MODEL,"_worst_rhat.csv")),row.names=FALSE)
  rm(sm,np);invisible(gc())
} else fit<-readRDS(fit_file)

# ---------------------------------------------------------------- score, curves, priorsense
r<-tryCatch({
  if(MODE=="priorsense"){if(!requireNamespace("priorsense",quietly=TRUE))stop("priorsense is not installed")
    v<-grep("^(b_|sd_|sds_|ar|nu)",posterior::variables(fit),value=TRUE)
    ps<-as.data.frame(priorsense::powerscale_sensitivity(fit,variable=v));write.csv(ps,file.path(OUT_DIR,"diag",paste0(MODEL,"_priorsense.csv")),row.names=FALSE)
    print(ps[ps$diagnosis!="-",],row.names=FALSE);quit(save="no")}
  if(MODE!="curves"&&!FINAL) {
    S<-as.integer(env("SCORE_DRAWS","400"));set.seed(99);ids<-sort(sample(ndraws(fit),min(S,ndraws(fit))))
    res<-list();ex<-character(0)
    for(n in names(holds)){say("scoring",n,nrow(holds[[n]]),"rows");sc<-score_set(fit,m,holds[[n]],ids,n)
      write.csv(sc$casts,file.path(OUT_DIR,"casts",paste0(MODEL,"_",n,".csv")),row.names=FALSE);res[[n]]<-sc$score;print(sc$score,row.names=FALSE)
      ex<-c(ex,sprintf("%s %s: cov90 by depth %s | by Ocean %s",MODEL,n,paste(sprintf("%s %.3f",names(sc$cov_depth),sc$cov_depth),collapse=", "),paste(sprintf("%s %.3f",names(sc$cov_ocean),sc$cov_ocean),collapse=", ")),
        sprintf("%s %s: 30-130 m P(> 10x) and P(> 20x) predicted/observed: %s",MODEL,n,paste(sprintf("%s %.3f/%.3f, %.3f/%.3f",sc$hi$Region,sc$hi$pred10,sc$hi$obs10,sc$hi$pred20,sc$hi$obs20),collapse=" | ")))}
    write.csv(do.call(rbind,res),file.path(OUT_DIR,"diag",paste0(MODEL,"_scores.csv")),row.names=FALSE)
    writeLines(ex,file.path(OUT_DIR,"diag",paste0(MODEL,"_extra.txt")));cat(ex,sep="\n")
  }
  # Curves over all primary casts (training + held-out casts; FINAL: training = all casts), every 1 m row.
  parts<-c(list(train),holds);common<-Reduce(intersect,lapply(parts,names))
  pool<-prep(do.call(rbind,lapply(parts,function(d){d<-d[,common,drop=FALSE];d$date_f<-as.character(d$date_f);d$cast_f<-as.character(d$cast_f);d})),regs,oce)
  nc<-as.integer(env("CURVE_DRAWS","400"));set.seed(7);cids<-sort(sample(ndraws(fit),min(nc,ndraws(fit))))
  say("curves:",nrow(pool),"rows,",length(unique(pool$cast_g)),"casts,",length(cids),"draws x",NREP,"simulated profiles per cast")
  ob<-obs_quant(pool);oe<-do.call(rbind,lapply(KGRID,function(k){key<-paste(pool$Region,pool$depth,sep="\r");a<-tapply(pool$ratio>k,key,mean);kk<-do.call(rbind,strsplit(names(a),"\r"))
    data.frame(Region=kk[,1],depth=as.numeric(kk[,2]),threshold=k,prob=as.numeric(a))}))
  write.csv(oe,file.path(OUT_DIR,"curves","observed_exceedance.csv"),row.names=FALSE);write.csv(ob,file.path(OUT_DIR,"curves","observed_quantiles.csv"),row.names=FALSE)
  cd<-curve_draws(fit,m,pool,cids);cs<-curve_csv(cd,MODEL)
  plot_dist(cs,ob,paste0(MODEL,"_distribution"),paste0(MODEL,": chl / surface by depth, casts at their own distance"));plot_exc(cs,oe,paste0(MODEL,"_exceedance"),paste0(MODEL,": P(chl / surface > k), casts at their own distance"))
  pn<-pool;pn$ldist<-log10(NEAR_KM);pn$dist<-NEAR_KM;pn<-prep(pn,regs,oce)
  cn<-curve_draws(fit,m,pn,cids);csn<-curve_csv(cn,paste0(MODEL,"_near",NEAR_KM,"km"))
  plot_dist(csn,ob,paste0(MODEL,"_distribution_near",NEAR_KM,"km"),sprintf("%s: every cast moved to %g km from shore",MODEL,NEAR_KM))
  plot_exc(csn,oe,paste0(MODEL,"_exceedance_near",NEAR_KM,"km"),sprintf("%s: P(chl / surface > k), every cast at %g km from shore",MODEL,NEAR_KM))
  saveRDS(list(own=cd,near=cn,near_km=NEAR_KM,model=MODEL,what=m$what),file.path(OUT_DIR,"curves",paste0(MODEL,"_draws.rds")))
  # Near-reef minus own distance: ratio of the typical-cast curves, and change in P(> 1.5x), by Region x band.
  band<-cut(cd$grid$depth,BANDS);grp<-paste(cd$grid$Region,band,sep="\r");G<-sort(unique(grp))
  fac<-sapply(G,function(g){i<-grp==g;exp(rowMeans(cn$eta[,i,drop=FALSE]-cd$eta[,i,drop=FALSE]))})
  dp<-sapply(G,function(g){i<-grp==g;rowMeans(cn$exc[,i,3,drop=FALSE]-cd$exc[,i,3,drop=FALSE])})
  tab<-function(x,fmt){z<-do.call(rbind,strsplit(G,"\r"));v<-sprintf(fmt,colMeans(x),apply(x,2,quantile,.05),apply(x,2,quantile,.95))
    w<-tapply(v,list(z[,1],factor(z[,2],levels=levels(band))),function(s)s[1]);w[is.na(w)]<-"";noquote(w)}
  out<-c(sprintf("%s: typical-cast chl / surface at %g km divided by at own distance (mean [90%% interval])",MODEL,NEAR_KM),capture.output(print(tab(fac,"%.2f [%.2f,%.2f]"))),
    sprintf("%s: P(chl / surface > 1.5) at %g km minus at own distance (new cast)",MODEL,NEAR_KM),capture.output(print(tab(dp,"%+.3f [%+.3f,%+.3f]"))))
  writeLines(out,file.path(OUT_DIR,"diag",paste0(MODEL,"_near.txt")));cat(out,sep="\n")
  TRUE},error=function(e){say("SCORING/CURVES FAILED:",conditionMessage(e));writeLines(conditionMessage(e),file.path(OUT_DIR,"diag",paste0(MODEL,"_FAILED.txt")));FALSE})
say(if(isTRUE(r))"done" else "fit saved but scoring or curves failed: fix the script and rerun with MODE=score")
EOF_R
(cd "$run" && md5sum -c --quiet) <<SUMS || { echo "embedded brms2.R corrupted (bad download/upload?); nothing submitted"; exit 1; }
87f794551e1343c27684a44dca6bbedf  brms2.R
SUMS
for m in $models; do
cat > "$run/fit_$m.slurm" <<EOF_SLURM
#!/bin/bash
#SBATCH --job-name=dcm-bh7-$m
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=40
#SBATCH --mem=192G
#SBATCH --time=14-00:00:00
#SBATCH --output=$run/logs/${m}_%j.log
source $run/ibex_environment.sh
source $run/settings.sh
export MODEL=$m MODE=\${MODE:-fit}
date -u; hostname
Rscript --vanilla $run/brms2.R
date -u
EOF_SLURM
done
echo; echo "=== check (loads the data, writes the Stan code; nothing is fitted)"
source "$run/ibex_environment.sh" >/dev/null 2>&1
source "$run/settings.sh"
first=$(echo $models | cut -d' ' -f1)
if ! DRY=1 MODEL=$first Rscript --vanilla "$run/brms2.R"; then echo "CHECK FAILED: nothing submitted. Paste this output to Claude."; exit 3; fi
echo "$run" > logs/latest_brms3_run.txt
[ "${DRY_ONLY:-0}" = 1 ] && { echo "DRY_ONLY=1: nothing submitted"; exit 0; }
echo; echo "=== submitting"
for m in $models; do printf "%-4s " "$m"; sbatch "$run/fit_$m.slurm"; done
sleep 3; squeue -u "${USER:-$(whoami)}" -o "%.10i %.20j %.9T %.10M %.6C %R" | grep -E "JOBID|dcm-" || true
echo "=== END. Expect several days. Progress: bash 80_brms3_status.sh"
