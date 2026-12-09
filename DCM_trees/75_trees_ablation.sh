#!/bin/bash
# Drop-one / add-one covariate test with boosted trees (9 Dec 2026), the companion of 73_trees.sh. Answers "does
# covariate group X add skill?", which importance scores cannot (they share credit among correlated covariates).
#   drop-one  all candidate drivers (FULL = tier T3: B's covariates + CTD physics + time/place + surface chl), minus one
#             group at a time (distance, dT, temperature, MLD, stratification, salinity/N2, ENSO, season/year,
#             location, surface chl)
#   add-one   B's covariates (T0) plus one group at a time
# 20 variants x 2 fold schemes (round 17 date / cruise folds) x 5 folds = 200 mean-model fits (xgboost, as in 73),
# scored by the paired change in RMSE of the log ratio on the same held-out rows. Full method: end of ablate.R.
# What runs where: login node = set-up, md5 check, (xgboost source download if 73 has not installed it), sbatch;
# srun = xgboost compile if needed, the audit (fold check against round 17); sbatch = dcm-trees-ab array of 200
# (8 CPUs, 32 GB, <= 6 h; expect a few minutes each) + dcm-trees-abc combine (afterany).
# Writes only to trees/ablate_<UTC>. Options: CV_K=5, DRY_ONLY=1 (stop after the audit), FORCE_XGB=1.
set -euo pipefail
root=/ibex/user/meleg/DCM_MODEL
cd "$root"
src=$(cat logs/latest_family20_experiment.txt)
data=$(readlink -f "$src/data")
ctd=${CTD_INPUT:-$root/data/raw/CTD_NOAA_WHOI_KAUST.csv}
[ -f "$ctd" ] || ctd=$(find "$root" -maxdepth 4 -name 'CTD_NOAA_WHOI_KAUST.csv' 2>/dev/null | head -1 || true)
[ -n "$ctd" ] && [ -f "$ctd" ] || { echo "raw CTD csv not found; nothing created"; exit 1; }
[ -f "$data/primary_p100_all.rds" ] || { echo "missing $data/primary_p100_all.rds; nothing created"; exit 1; }
K=${CV_K:-5}; nab=$((20*2*K))
run="$root/trees/ablate_$(date -u +%Y%m%dT%H%M%SZ)"
mkdir -p "$run/results"
echo; echo "data:     $data"; echo "raw CTD:  $ctd"; echo "run dir:  $run"; echo "fits:     $nab"
cp "$src/ibex_environment.sh" "$run/ibex_environment.sh"
cat > "$run/ablate.R" <<'EOF_R'
#!/usr/bin/env Rscript
# =====================================================================================================================
# Boosted-tree covariate benchmark (9 Dec 2026), scripts 73_trees.sh / 74_trees_status.sh.
#
# Question: do the covariates of the reference model B (round 15 / round 17 B: Region depth curves, dT by Ocean,
# log10 distance by Ocean, date and cast random profiles, AR(1)) capture the predictable signal in
# y = log(chl / surface chl), or is there structure B misses, either (a) in the form of B (interactions or shapes
# that B's additive smooths cannot make from the same covariates) or (b) in covariates B does not use at all?
#
# Design. Gradient-boosted trees (xgboost) are flexible enough to find interactions and odd shapes on their own, so
# they serve as a diagnostic benchmark, not as a replacement for the Bayesian model:
#   T0  the covariates of B only (Region, depth, dT, log10 distance). No cast, date or cruise IDs.
#       T0 clearly better than B  -> B's functional form misses structure that its own covariates hold.
#       T0 about equal to B       -> B's form already extracts what those covariates offer.
#   T1  T0 + physical profile covariates from the CTD (surface temperature, temperature, MLD, thermal stratification
#       and thermocline depth, salinity and buoyancy frequency N2 where the Pacific casts have them)
#   T2  T1 + time and place (year, day of year, ENSO, latitude, longitude)
#   T3  T2 + log10 surface chl (observable from satellites, but it is the denominator of the response, so part of
#       any gain can be regression to the mean of a noisy surface value)
#   T4  T3 + dissolved oxygen (a co-response of the biology, not a driver: a gain here says DO tracks the DCM,
#       not that DO causes it)
#   Tk clearly better than T(k-1) -> the new block holds signal; SHAP values say which covariate.
#
# Folds: exactly those of round 17 (r17.R, md5 781a300dc48561a00a0c1522593269c4): pool primary_p100_all after the
# features + temperature join (1080 casts), 5 folds stratified by Region, two schemes:
#   date    whole dates held out (seed 1001); other dates of the same cruise stay in training
#   cruise  whole cruise visits held out where a Region has >= 2 visits, else dates (seed 2001)
# The data preparation and fold code below are copied verbatim from r17.R, so the folds are identical.
# Note: year and day of year (T2) can stand in for a cruise when other dates of that cruise are in training (date
# folds); the cruise folds are the honest test of whether time / ENSO carry signal beyond the cruise itself.
#
# B is refitted on each fold with the r17.R code (same fit, scoring the held-out rows as new casts, i.e. date and
# cast effects integrated out: mean mu, sd = sqrt(random-effect variance + residual variance)), because round 17 did
# not save row-level predictions. Both models are then scored with the same pointwise metrics:
#   rows    RMSE / MAE / bias of the log ratio, 50/80/90% interval coverage and width, pinball (quantile) loss at
#           5/10/25/50/75/90/95% (a proper score, the average approximates CRPS)
#   casts   error of the per-cast DCM: peak ratio (log), peak depth, integrated excess, from the predicted mean
#           profile against the observed profile (both smoothed +-2 m as in r17 dcm_metrics)
#   cruises per cruise visit: observed vs predicted median peak (the high Pacific cruises of the 8-9 Dec CV)
# Tree intervals: multi-quantile xgboost (objective reg:quantileerror; Koenker & Bassett 1978 loss), raw and after
# split conformalized quantile regression (CQR; Romano, Patterson & Candes 2019, NeurIPS) with a per-Ocean
# correction from an inner hold-out of whole dates / cruise visits of the training fold.
# Explanation: SHAP values (TreeSHAP, Lundberg et al. 2020, Nature Machine Intelligence 2:56-67) on held-out rows of
# every fold, and on a full-data fit per tier with SHAP dependence tables / plots (the partial-dependence view).
#
# MODE  audit    feature coverage, fold check (same counts as the round 17 audit), xgboost version; nothing fitted
#       tree     one tree task: SLURM_ARRAY_TASK_ID in 0 .. (tiers x 2 x K + tiers - 1); the last block of tasks
#                (one per tier) are the full-data explanation fits
#       b        one B refit: SLURM_ARRAY_TASK_ID in 0 .. 2K-1 (date folds 1-K, then cruise folds 1-K)
#       combine  all tables and plots from whatever has finished
# Settings: DATA_DIR, CTD_INPUT, OUT_DIR, NTHREADS, MODE, CV_POOL, CV_K (5), TIERS (T0,T1,T2,T3,T4), XGB_ETA (0.05),
#           XGB_DEPTHS (4,6,8), XGB_MAXROUNDS (4000), SHAP_ROWS (40000).
# =====================================================================================================================
# ---------------------------------------------------------------- copied verbatim from r17.R (md5 781a300dc48561a00a0c1522593269c4), lines 16-513
options(warn=1,width=250)
suppressMessages(library(mgcv))
env<-function(n,d)Sys.getenv(n,d)
DATA_DIR<-env("DATA_DIR","data");OUT_DIR<-env("OUT_DIR","round17_results");CTD_INPUT<-env("CTD_INPUT","data/raw/CTD_NOAA_WHOI_KAUST.csv");NTHREADS<-as.integer(env("NTHREADS","16"))
ONLY<-strsplit(env("ONLY",""),",")[[1]];TRAIN<-env("TRAIN","primary_p75_frozen")
BASE<-env("DCM_BASE","G4r");NSIM<-as.integer(env("NSIM","40"));NSIM_POOL<-as.integer(env("NSIM_POOL","10"));NB<-as.integer(env("NB","500"))   # not "BASE": Ibex sets that variable itself
set.seed(15)
dir.create(file.path(OUT_DIR,"curves"),recursive=TRUE,showWarnings=FALSE)
dir.create(file.path(OUT_DIR,"plots"),showWarnings=FALSE);dir.create(file.path(OUT_DIR,"casts"),showWarnings=FALSE)
say<-function(...)cat(format(Sys.time(),"%H:%M:%S"),...,"\n")
TH<-c(0.5,1,2,3,4,5)   # chl_norm thresholds of the old bins: 1.5x, 2x, 3x, 4x, 5x, 6x the surface value
BIN<-c("1.5X to <2X","2X to <3X","3X to <4X","4X to <5X","5X to <6X","6X to >6X")
HI<-c(9,19)            # extra thresholds: 10x and 20x the surface value
QP<-c(0.05,0.25,0.5,0.75,0.95)
BANDS<-c(9,20,40,60,80,100,120,140,151)

# ---------------------------------------------------------------- data
read_set<-function(name){p<-file.path(DATA_DIR,paste0(name,".rds"));if(!file.exists(p))stop("Missing data file: ",p)
  d<-readRDS(p);if(is.list(d)&&!is.data.frame(d)&&!is.null(d$model_data))d<-d$model_data;as.data.frame(d)}
# Temperature from the raw CTD file, matched to model rows by cast_key and depth. cast_key is
# rebuilt exactly as DCM_Ibex_workflow/01_prepare_data.R builds it.
# Temperature, salinity, density and PAR from the raw CTD file, matched to model rows by
# cast_key and depth. cast_key is rebuilt exactly as DCM_Ibex_workflow/01_prepare_data.R does.
VARS<-c("temp","sal","sig0","par")
# Per-cast extras from the raw CTD file: its own DCM columns (derivation undocumented), its surface
# value, and the cast time for a day / night split (clock time taken as UTC; solar hour = UTC + lon / 15).
TIME_COLS<-c("time","UTCDATE","UTCDate.x","UTCDate.y","date")
parse_hour<-function(x) {
  x<-trimws(as.character(x));h<-rep(NA_real_,length(x));x[is.na(x)]<-""
  r<-regexpr("[0-9]{1,2}:[0-9]{2}(:[0-9]{2})?",x);ok<-r>0
  if(any(ok)){s<-substring(x[ok],r[ok],r[ok]+attr(r,"match.length")[ok]-1)
    h[ok]<-vapply(strsplit(s,":"),function(v){v<-as.numeric(v);v[1]+v[2]/60+(if(length(v)>2)v[3]/3600 else 0)},numeric(1))}
  num<-suppressWarnings(as.numeric(x));nn<-!ok&is.finite(num)
  if(any(nn)){v<-num[nn];h[nn]<-if(all(v>=0&v<1))v*24 else if(all(v>=0&v<=24))v else if(all(v>=0&v<2400&v==round(v)))floor(v/100)+(v%%100)/60 else NA_real_}
  h[!is.finite(h)|h<0|h>=24]<-NA_real_;h
}
cast_extras<-function(raw,key,co,depth) {
  k<-sort(unique(key));out<-data.frame(cast_key=k,stringsAsFactors=FALSE)
  first<-function(x)tapply(x,key,function(z){z<-z[is.finite(z)];if(length(z))z[1] else NA_real_})[k]
  num<-function(v)if(v%in%names(raw))suppressWarnings(as.numeric(raw[[v]])) else rep(NA_real_,nrow(raw))
  for(v in c("DCM_depth","DCM_value","DCM_min_depth","DCM_max_depth","DCM_thickness","shallowest_chl"))out[[v]]<-as.numeric(first(num(v)))
  out$perc_max<-as.numeric(tapply(num("perc_of_surface"),key,function(z){z<-z[is.finite(z)];if(length(z))max(z) else NA_real_})[k])
  out$lon<-as.numeric(first(co(c("lon","Longitude"))))
  out$hour_utc<-NA_real_;out$time_col<-NA_character_
  for(v in intersect(TIME_COLS,names(raw))) {
    x<-as.character(tapply(as.character(raw[[v]]),key,function(z){z<-z[!is.na(z)&nzchar(trimws(z))];if(length(z))z[1] else NA_character_})[k])
    h<-parse_hour(x)
    say(sprintf("Cast time column %-10s examples: %s | read as a clock time for %.0f%% of casts",v,paste(head(unique(x[!is.na(x)]),3),collapse=" ; "),100*mean(is.finite(h))))
    if(all(is.na(out$time_col))&&mean(is.finite(h))>=0.5){out$hour_utc<-h;out$time_col<-v}
  }
  out$solar_hour<-(out$hour_utc+out$lon/15)%%24
  out$daynight<-ifelse(!is.finite(out$solar_hour),NA_character_,ifelse(out$solar_hour>=7&out$solar_hour<17,"day",ifelse(out$solar_hour>=19|out$solar_hour<5,"night","twilight")))
  out
}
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
  out$casts<-cast_extras(raw,key,co,depth)
  out$casts$par_surface<-as.numeric(out$par_surface[out$casts$cast_key])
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
# Cruise of each cast: the DeepCTDID prefix when it has the form of two letters + 4 digits (HA1305028 ->
# HA1305, HI1001_LEGI046 -> HI1001); otherwise runs of dates within an Ocean with gaps of at most CRUISE_GAP days.
CRUISE_GAP<-as.integer(env("CRUISE_GAP","10"))
cruise_of<-function(d) {
  id<-vapply(strsplit(as.character(d$cast_key),"\034",fixed=TRUE),function(z)if(length(z)>=3)z[3] else "",character(1))
  pre<-ifelse(grepl("^[A-Za-z]{2}[0-9]{4}",id),toupper(substr(id,1,6)),NA_character_)
  dt<-as.Date(as.character(d$date));out<-pre;i<-is.na(out)
  for(o in unique(as.character(d$Ocean[i]))){j<-which(i&as.character(d$Ocean)==o);u<-sort(unique(dt[j]));run<-cumsum(c(1,diff(as.numeric(u))>CRUISE_GAP))
    st<-tapply(u,run,min);out[j]<-paste0("dates_from_",format(as.Date(st[as.character(run[match(dt[j],u)])],origin="1970-01-01"),"%Y-%m-%d"))}
  out
}
features<-function(d) {
  d$chl_norm<-as.numeric(d$chl_norm);d$depth<-as.numeric(d$depth)
  d$ratio<-pmax(d$chl_norm+1,0.01);d$log_ratio<-log(d$ratio);d$log10_ratio<-log10(d$ratio)
  d$cat<-1L+as.integer(rowSums(outer(d$chl_norm,TH,">")))
  d$Region<-as.character(d$Region);d$Ocean<-as.character(d$Ocean);d$enso<-as.character(d$enso)
  d$date_g<-paste(d$Ocean,d$Region,as.character(d$date),sep=":");d$cast_g<-as.character(d$cast_key)
  d$cruise_g<-paste(d$Ocean,d$Region,cruise_of(d),sep=":")   # one Region visit of one cruise
  d$depth_s<-(d$depth-80)/50
  d$mld<-as.numeric(d$MLD_temp_MIX);d$ldist<-as.numeric(d$log10_distance);d$dist<-10^d$ldist
  d$dml<-pmin(pmax(d$depth-d$mld,-100),140)           # depth relative to the MLD (spread model)
  d$h<-pmin(pmax(d$depth-d$mld,0)/30,1)               # 0 in the mixed layer, 1 from 30 m below it
  d$h_s<-d$h*d$depth_s
  d$depth_half<-d$depth-0.5*d$mld
  d$a10<-pmin(pmax(d$depth-10,0)/20,1)                # 0 at the 10 m reference, 1 from 30 m
  d$a10_s<-d$a10*d$depth_s
  d$a10c_s<-d$a10*(pmin(d$depth,100)-80)/50          # anchored slope that stops growing below 100 m
  d$a10q<-d$a10*d$depth_s^2                          # anchored curvature
  d$a50<-pmin(pmax(d$depth-10,0)/40,1)                # 0 at 10 m, 1 from 50 m
  d$depth_q25<-d$depth-0.25*d$mld;d$depth_q75<-d$depth-0.75*d$mld;d$depth_full<-d$depth-d$mld
  d$lmld<-log(pmax(d$mld,1));d$mldc<-pmin(d$mld,150)
  d$depth_rel<-log(d$depth/pmax(d$mld,5))           # depth on a ratio scale relative to the MLD
  d<-d[is.finite(d$chl_norm)&is.finite(d$depth)&is.finite(d$mld)&is.finite(d$ldist),,drop=FALSE]
  d[order(d$cast_g,d$depth),,drop=FALSE]
}
enso_spec<-function(train) {
  x<-train[!duplicated(train$date_g),c("Ocean","phase")];x$Ocean<-as.character(x$Ocean)
  ref<-if("Neutral"%in%x$phase)"Neutral" else names(which.max(table(x$phase)))
  tp<-table(x$phase);sh<-setdiff(names(tp)[tp>=2],c(ref,"missing"))
  to<-table(paste(x$Ocean,x$phase,sep="\r"));to<-to[to>=2];oc<-lapply(strsplit(names(to),"\r"),identity);oc<-Filter(function(z)!z[2]%in%c(ref,"missing"),oc)
  list(ref=ref,sh=setNames(as.list(sh),if(length(sh))paste0("ES_",sh) else character(0)),oc=setNames(oc,vapply(oc,function(z)paste0("EO_",z[1],"_",z[2]),character(1))))
}
factorize<-function(d,train) {
  for(v in c("Region","Ocean"))d[[v]]<-factor(d[[v]],levels=sort(unique(train[[v]])))
  d$enso_f<-factor(d$enso,levels=sort(unique(train$enso)))
  # ENSO main effects: 0/1 indicators of each phase other than the reference (Neutral), shared
  # (ES_<phase>) or within each Ocean (EO_<Ocean>_<phase>), for phases with >= 2 training dates;
  # each gets its own depth curve (uncentred, so it carries its own level). A phase without an
  # indicator counts as the reference. Random effects: re_f = Region x phase; a combination
  # absent from training is NA, i.e. a new level whose variance is integrated over.
  sp<-enso_spec(train)
  for(v in names(sp$sh))d[[v]]<-as.numeric(d$phase==sp$sh[[v]])
  for(v in names(sp$oc))d[[v]]<-as.numeric(as.character(d$Ocean)==sp$oc[[v]][1]&d$phase==sp$oc[[v]][2])
  d$re_f<-factor(paste(d$Region,d$phase,sep=":"),levels=sort(unique(paste(train$Region,train$phase,sep=":"))))
  d$date_f<-factor(d$date_g,levels=sort(unique(train$date_g)))
  d$cast_f<-factor(d$cast_g,levels=sort(unique(train$cast_g)))
  d$cruise_f<-factor(d$cruise_g,levels=sort(unique(train$cruise_g)))
  # Region-specific random effects: per region k a date and a cast factor that is the date/cast
  # inside region k and "other" elsewhere, with covariates multiplied by (Region == k), so each
  # region gets its own random-effect variance.
  for(k in seq_along(REGS)){r<-as.character(d$Region)==REGS[k];rt<-as.character(train$Region)==REGS[k]
    d[[paste0("dateR",k,"_f")]]<-factor(ifelse(r,d$date_g,"other"),levels=c("other",sort(unique(train$date_g[rt]))))
    d[[paste0("castR",k,"_f")]]<-factor(ifelse(r,d$cast_g,"other"),levels=c("other",sort(unique(train$cast_g[rt]))))
    d[[paste0("a10R",k)]]<-d$a10*r;d[[paste0("a10sR",k)]]<-d$a10_s*r}
  rs<-as.character(d$Ocean)=="RedSea";d$a10_RS<-d$a10*rs;d$a10s_RS<-d$a10_s*rs;d$a10_P<-d$a10*!rs;d$a10s_P<-d$a10_s*!rs
  for(j in seq_along(BUMP_C)){b<-d$a10*exp(-0.5*((d$depth-BUMP_C[j])/BUMP_W)^2)
    d[[paste0("b",j,"_RS")]]<-b*rs;d[[paste0("b",j,"_P")]]<-b*!rs
    for(k in seq_along(REGS))d[[paste0("b",j,"R",k)]]<-b*(as.character(d$Region)==REGS[k])}
  for(s in names(BSETS))for(j in seq_along(BSETS[[s]]$C)){b<-d$a10*exp(-0.5*((d$depth-BSETS[[s]]$C[j])/BSETS[[s]]$W)^2)
    for(k in seq_along(REGS))d[[paste0(s,"_",j,"R",k)]]<-b*(as.character(d$Region)==REGS[k])}
  for(k in seq_along(REGS))d[[paste0("dTR",k)]]<-d$dT*(as.character(d$Region)==REGS[k])   # dT x depth by Region (BdR)
  d
}


# ---------------------------------------------------------------- models
CV<-function(v,k=15)c("Region",sprintf("s(%s,by=Region,k=%d,bs='cr')",v,k))
CURVE<-CV("depth")
RE_10<-c("s(date_f,a10,bs='re')","s(date_f,a10_s,bs='re')","s(cast_f,a10,bs='re')","s(cast_f,a10_s,bs='re')")
RE_10o<-c("s(date_f,a10,bs='re')","s(cast_f,a10,bs='re')")
BUMP_C<-c(30,55,80,105,130,155);BUMP_W<-20   # random-profile bumps: centres and width (m)
BSETS<-list(n9=list(C=seq(25,155,length.out=9),W=13),n12=list(C=seq(20,160,length.out=12),W=10))   # narrower bump sets (N9, N12)
RE_SET<-function(s)unlist(lapply(seq_along(BSETS[[s]]$C),function(j)unlist(lapply(1:8,function(k)c(sprintf("s(dateR%d_f,%s_%dR%d,bs='re')",k,s,j,k),sprintf("s(castR%d_f,%s_%dR%d,bs='re')",k,s,j,k))))))
RE_B_OC<-unlist(lapply(seq_along(BUMP_C),function(j)unlist(lapply(c("RS","P"),function(o)sprintf(c("s(date_f,b%d_%s,bs='re')","s(cast_f,b%d_%s,bs='re')"),j,o)))))
RE_B_REG<-unlist(lapply(seq_along(BUMP_C),function(j)unlist(lapply(1:8,function(k)c(sprintf("s(dateR%d_f,b%dR%d,bs='re')",k,j,k),sprintf("s(castR%d_f,b%dR%d,bs='re')",k,j,k))))))
RE_OC<-as.vector(outer(c("s(date_f,%s,bs='re')","s(cast_f,%s,bs='re')"),c("a10_RS","a10s_RS","a10_P","a10s_P"),sprintf))
RE_REG<-unlist(lapply(1:8,function(k)c(sprintf("s(dateR%d_f,a10R%d,bs='re')",k,k),sprintf("s(dateR%d_f,a10sR%d,bs='re')",k,k),
  sprintf("s(castR%d_f,a10R%d,bs='re')",k,k),sprintf("s(castR%d_f,a10sR%d,bs='re')",k,k))))
DT_BO<-c("s(dT,by=Ocean,k=8,bs='ps',m=c(2,1))","s(depth,by=dT_RS,k=10,bs='cr')","s(depth,by=dT_P,k=10,bs='cr')")
DIST_BO<-c("s(ldist,by=Ocean,k=5,bs='ps',m=c(2,1))","s(depth,by=ld_RS,k=8,bs='cr')","s(depth,by=ld_P,k=8,bs='cr')")
SPREAD<-"~ Region + s(depth,by=Region,k=8,bs='cr')"   # residual variance by Region and depth (log link)
M<-function(id,what,terms,family,spread=FALSE,ar=FALSE)list(id=id,what=what,terms=terms,family=family,spread=spread,ar=ar)
RE_BASE<-switch(BASE,G3=RE_OC,G3r=RE_REG,G4=RE_B_OC,G4r=RE_B_REG,stop("BASE must be one of G3, G3r, G4, G4r"))
MLD_BO<-c("s(mldc,by=Ocean,k=6,bs='ps',m=c(2,1))","s(depth,by=mld_RS,k=10,bs='cr')","s(depth,by=mld_P,k=10,bs='cr')")
# Cruise random profile (round 17): each Region visit of a Pacific cruise gets its own 6-bump profile shift (one SD per
# bump), on top of the date and cast profiles, so a cruise that runs high (NWHI HA1305, Samoa HA1201) is a level the model
# can learn. Pacific only: the Red Sea data are about one cruise per Region, so a Red Sea cruise SD would rest on 3-4
# levels that are the Regions themselves.
RE_CRUISE<-sprintf("s(cruise_f,b%d_P,bs='re')",seq_along(BUMP_C))
DT_BR<-c("s(dT,by=Ocean,k=8,bs='ps',m=c(2,1))",sprintf("s(depth,by=dTR%d,k=10,bs='cr')",1:8))
models<-list(
  M("B",sprintf("base %s: Region curves + dT + distance + random profiles (6 bumps, 20 m)",BASE),c(CURVE,DT_BO,DIST_BO,RE_BASE),"gaussian",spread=TRUE,ar=TRUE),
  M("N9","B with 9 random-profile bumps of 13 m",c(CURVE,DT_BO,DIST_BO,RE_SET("n9")),"gaussian",spread=TRUE,ar=TRUE),
  M("N12","B with 12 random-profile bumps of 10 m",c(CURVE,DT_BO,DIST_BO,RE_SET("n12")),"gaussian",spread=TRUE,ar=TRUE),
  M("BdR","B with dT x depth by Region",c(CURVE,DT_BR,DIST_BO,RE_BASE),"gaussian",spread=TRUE,ar=TRUE),
  M("BC","B + Pacific cruise random profile (6 bumps)",c(CURVE,DT_BO,DIST_BO,RE_BASE,RE_CRUISE),"gaussian",spread=TRUE,ar=TRUE))
PAIRS<-list(c("N9","B"),c("N12","B"),c("N12","N9"),c("BdR","B"))
response_of<-function(m)if(m$family=="ocat")"cat" else "log_ratio"
cast_start<-function(d)c(TRUE,d$cast_g[-1]!=d$cast_g[-nrow(d)])

fit_model<-function(m,train) {
  f<-as.formula(paste(response_of(m),"~",paste(m$terms,collapse=" + ")))
  if(!m$spread) {
    fit<-bam(f,data=train,family=switch(m$family,ocat=ocat(R=7),scat=scat(),gaussian()),discrete=TRUE,method="fREML",nthreads=NTHREADS)
    out<-list(fit=fit,rho=0)
    if(m$family=="gaussian")out$sig_const<-sqrt(fit$sig2)
    return(out)
  }
  # Location-scale in two steps: mean model, a Gamma (log link) model of the squared residuals by
  # Region and depth, the mean model refitted with weights 1 / predicted variance (three rounds).
  # AR(1): rho = lag-1 correlation of the standardised residuals of neighbouring metres in a cast,
  # then the mean model refitted with that AR(1) error structure. Residual variance of a row =
  # sig2 / weight = sig2 x predicted variance / its training mean (sig2 is the marginal variance,
  # also under AR(1), checked on simulated data).
  train$wt<-1;n<-nrow(train)
  spread_fit<-function(fit){r<-train$log_ratio-as.numeric(predict(fit,train,type="link"));train$r2<-pmax(r^2,1e-8)
    vf<-bam(as.formula(paste("r2",SPREAD)),data=train,family=Gamma(link="log"),discrete=TRUE,method="fREML",nthreads=NTHREADS)
    list(r=r,vfit=vf,v=as.numeric(predict(vf,train,type="response")))}
  for(it in 1:3) {
    fit<-bam(f,data=train,family=gaussian(),weights=wt,discrete=TRUE,method="fREML",nthreads=NTHREADS)
    sp<-spread_fit(fit);train$wt<-mean(sp$v)/sp$v
    say(sprintf("   spread round %d: residual sd at 10-20 / 40-60 / 90-110 / 140-150 m = %s",it,paste(sprintf("%.3f",
      sqrt(tapply(sp$v,cut(train$depth,c(9,20,39,60,89,110,139,151)),mean)[c(1,3,5,7)])),collapse=" / ")))
  }
  rho<-0;st<-cast_start(train);i<-which(!st&c(FALSE,diff(train$depth)==1))
  z<-sp$r/sqrt(sp$v);say(sprintf("   lag-1 correlation of standardised residuals between neighbouring metres (no AR term) = %.3f",cor(z[i-1],z[i])))
  if(m$ar){rho<-cor(z[i-1],z[i]);train$ARs<-st
    fit<-bam(f,data=train,family=gaussian(),weights=wt,discrete=TRUE,method="fREML",nthreads=NTHREADS,rho=rho,AR.start=train$ARs)
    r<-(train$log_ratio-as.numeric(predict(fit,train,type="link")))*sqrt(train$wt/fit$sig2);e<-r[i]-rho*r[i-1]
    say(sprintf("   AR(1) fitted with rho = %.3f; lag-1 correlation of the AR innovations %.3f (should be near 0)",rho,cor(e[-1],e[-length(e)])))
  } else fit<-bam(f,data=train,family=gaussian(),weights=wt,discrete=TRUE,method="fREML",nthreads=NTHREADS)   # final fit with the last weights
  list(fit=fit,vfit=sp$vfit,vmean=mean(sp$v),rho=rho)
}

# Random-effect smooths: grouping factor, covariate ("1" for an offset), variance.
re_terms<-function(fit) {
  out<-list()
  for(sm in fit$smooth)if(inherits(sm,"random.effect")) {
    grp<-grep("_f$",sm$term,value=TRUE);if(!length(grp))next
    z<-setdiff(sm$term,grp)
    out[[sm$label]]<-list(label=sm$label,group=grp,z=if(length(z))z else "1",var=as.numeric(fit$sig2/fit$sp[sm$first.sp]))
  }
  out
}
# Linear predictor without the "new" random effects, the variance those effects add, and the
# residual scale. mode "new": date and cast are new for every row (curves for a new cast);
# "ladder": only levels absent from training are new (held-out casts, possibly seen dates).
parts<-function(F,m,nd,train,mode) {
  fit<-F$fit;rt<-unname(re_terms(fit));n<-nrow(nd)
  isnew<-matrix(vapply(rt,function(t)if(mode=="new"&&grepl("^(date|cast)",t$group))rep(TRUE,n) else is.na(nd[[t$group]]),logical(n)),nrow=n)
  pat<-if(length(rt))apply(isnew,1,function(x)paste(as.integer(x),collapse="")) else rep("",n)
  mu<-numeric(n)
  for(p in unique(pat)) {
    i<-which(pat==p);sub<-nd[i,,drop=FALSE];newt<-rt[isnew[i[1],]]
    for(t in newt){v<-t$group;sub[[v]]<-factor(levels(train[[v]])[1],levels=levels(train[[v]]))}
    excl<-vapply(newt,function(t)t$label,character(1))
    mu[i]<-as.numeric(predict(fit,sub,exclude=if(length(excl))excl else NULL,type="link"))
  }
  comp<-list()
  if(length(rt))for(z in unique(vapply(rt,function(t)t$z,character(1)))) {
    k<-which(vapply(rt,function(t)t$z==z,logical(1)))
    v<-as.numeric(isnew[,k,drop=FALSE]%*%vapply(rt[k],function(t)t$var,numeric(1)))
    if(any(v>0))comp[[z]]<-list(z=if(z=="1")rep(1,n) else nd[[z]],var=v)
  }
  if(m$family=="ocat")return(list(mu=mu,comp=comp,theta=fit$family$getTheta(TRUE),kind="ocat"))
  if(m$family=="scat"){th<-fit$family$getTheta(TRUE);return(list(mu=mu,comp=comp,nu=th[1],sigma=rep(th[2],n),rho=0,kind="t"))}
  sigma<-if(!is.null(F$vfit))sqrt(fit$sig2*as.numeric(predict(F$vfit,nd,type="response"))/F$vmean) else rep(F$sig_const,n)
  list(mu=mu,comp=comp,nu=Inf,sigma=sigma,rho=F$rho,kind="gauss")
}
ghn<-function(n){J<-matrix(0,n,n);o<-sqrt(seq_len(n-1));J[cbind(1:(n-1),2:n)]<-o;J[cbind(2:n,1:(n-1))]<-o
  e<-eigen(J,symmetric=TRUE);list(x=e$values,w=e$vectors[1,]^2)}
GH20<-ghn(20);GH7<-ghn(7)
revar<-function(p)Reduce(`+`,lapply(p$comp,function(c)c$var*c$z^2),0*p$mu)   # variance of the new effects, per row
# Predictive CDF of y = log ratio at y (scalar or one value per row), new effects integrated out.
cdf_rows<-function(p,y){v<-revar(p)
  if(!is.finite(p$nu))return(pnorm((y-p$mu)/sqrt(v+p$sigma^2)))
  sv<-sqrt(v);Reduce(`+`,lapply(seq_along(GH20$x),function(k)GH20$w[k]*pt((y-p$mu-sv*GH20$x[k])/p$sigma,p$nu)))}
logdens_rows<-function(p,y){v<-revar(p)
  if(!is.finite(p$nu))return(dnorm(y,p$mu,sqrt(v+p$sigma^2),log=TRUE))
  sv<-sqrt(v);log(Reduce(`+`,lapply(seq_along(GH20$x),function(k)GH20$w[k]*dt((y-p$mu-sv*GH20$x[k])/p$sigma,p$nu)/p$sigma)))}
# P(chl_norm > each old threshold) per row.
exceed<-function(p,cuts=TH) {
  if(p$kind=="ocat"){v<-revar(p);sv<-sqrt(v);P<-matrix(0,length(p$mu),length(TH))
    for(j in seq_along(TH))for(k in seq_along(GH20$x))P[,j]<-P[,j]+GH20$w[k]*(1-plogis(p$theta[j]-p$mu-sv*GH20$x[k]))
    return(P)}
  matrix(vapply(cuts,function(cc)1-cdf_rows(p,log1p(cc)),numeric(length(p$mu))),ncol=length(cuts))
}
# Joint log density of one held-out cast (y scale).
# Gaussian: exact multivariate normal, covariance = new effects + AR(1) residuals in depth.
# Student-t: rows independent given the effects; adaptive Gauss-Hermite over the effects (round 11).
cast_logdens_gauss<-function(y,mu,comp,sigma,rho,depth) {
  S<-outer(sigma,sigma)*(if(rho!=0)rho^abs(outer(depth,depth,"-")) else diag(length(y)))
  for(c in comp)S<-S+c$var*outer(c$z,c$z)
  R<-chol(S);e<-backsolve(R,y-mu,transpose=TRUE)
  -0.5*sum(e^2)-sum(log(diag(R)))-0.5*length(y)*log(2*pi)
}
cast_logdens_t<-function(y,mu,comp,sigma,nu) {
  ld<-function(e)dt(e,nu,log=TRUE)
  r<-y-mu;n<-length(y);base<-function(res)sum(ld(res/sigma))-sum(log(sigma))
  comp<-Filter(function(c)c$var>0&&any(c$z!=0),comp)
  if(!length(comp))return(base(r))
  if(length(comp)>2)stop("more than two effect covariates")
  if(length(comp)==1)comp[[2]]<-list(z=rep(0,n),var=1)
  za<-comp[[1]]$z;zb<-comp[[2]]$z;sa<-sqrt(comp[[1]]$var);sb<-sqrt(comp[[2]]$var);ba<-bb<-0
  for(it in 1:8){e<-(r-ba*za-bb*zb)/sigma;w<-(nu+1)/(nu+e^2)/sigma^2
    a11<-sum(w*za^2)+1/sa^2;a12<-sum(w*za*zb);a22<-sum(w*zb^2)+1/sb^2;c1<-sum(w*za*r);c2<-sum(w*zb*r);det<-a11*a22-a12^2
    ba<-(a22*c1-a12*c2)/det;bb<-(a11*c2-a12*c1)/det}
  l11<-sqrt(a22/det);l21<-(-a12/det)/l11;l22<-sqrt(max(a11/det-l21^2,1e-300))
  g<-expand.grid(i=seq_along(GH7$x),j=seq_along(GH7$x))
  lw<-vapply(seq_len(nrow(g)),function(k){xi<-GH7$x[g$i[k]];xj<-GH7$x[g$j[k]]
    c0<-ba+l11*xi;c1<-bb+l21*xi+l22*xj
    base(r-c0*za-c1*zb)+dnorm(c0,0,sa,log=TRUE)+dnorm(c1,0,sb,log=TRUE)+
      log(GH7$w[g$i[k]])+log(GH7$w[g$j[k]])-dnorm(xi,log=TRUE)-dnorm(xj,log=TRUE)},numeric(1))
  mx<-max(lw);mx+log(sum(exp(lw-mx)))+log(l11*l22)
}

score_set<-function(F,m,train,hold,set_name) {
  p<-parts(F,m,hold,train,"new");P<-exceed(p)
  I<-outer(hold$chl_norm,TH,">")*1
  pc<-pmax(cbind(1-P[,1],P[,-ncol(P)]-P[,-1],P[,ncol(P)]),1e-12)
  band<-paste(hold$Region,floor(hold$depth/10))
  cal<-function(j)mean(abs(tapply(P[,j],band,mean)-tapply(I[,j],band,mean)))
  s<-hold$depth<=20;dp<-hold$depth>=140
  sc<-data.frame(dataset=set_name,casts=length(unique(hold$cast_g)),rows=nrow(hold),
    brier15=mean((P[,1]-I[,1])^2),rps=mean(rowSums((P-I)^2))/length(TH),logscore=mean(log(pc[cbind(seq_len(nrow(hold)),hold$cat)])),
    pred15_surface=mean(P[s,1]),obs15_surface=mean(I[s,1]),pred15_deep=mean(P[dp,1]),obs15_deep=mean(I[dp,1]),calib15=cal(1),calib3=cal(3),calib6=cal(6),
    elpd_cast=NA_real_,lpd_row=NA_real_,cov50=NA_real_,cov90=NA_real_,rs_cov90_60_100=NA_real_,rho=if(is.null(F$rho))NA_real_ else F$rho)
  ce<-rep(NA_real_,length(unique(hold$cast_g)));names(ce)<-sort(unique(hold$cast_g));extra<-NULL
  if(m$family!="ocat") {
    jac<-log(hold$ratio)   # density of chl_norm = density of y / ratio
    pit<-cdf_rows(p,hold$log_ratio);ld<-logdens_rows(p,hold$log_ratio)-jac
    sc$lpd_row<-mean(ld);sc$cov50<-mean(pit>0.25&pit<0.75);sc$cov90<-mean(pit>0.05&pit<0.95)
    rsd<-as.character(hold$Ocean)=="RedSea"&hold$depth>60&hold$depth<=100;if(any(rsd))sc$rs_cov90_60_100<-mean((pit>0.05&pit<0.95)[rsd])
    db<-cut(hold$depth,c(9,20,60,100,151))
    extra<-list(cov90_depth=tapply(pit>0.05&pit<0.95,db,mean),cov90_ocean=tapply(pit>0.05&pit<0.95,as.character(hold$Ocean),mean),
      cov50_ocean=tapply(pit>0.25&pit<0.75,as.character(hold$Ocean),mean),cov90_region=tapply(pit>0.05&pit<0.95,as.character(hold$Region),mean),
      cov90_band_ocean=tapply(pit>0.05&pit<0.95,list(as.character(hold$Ocean),db),mean),
      pit_tails=c(below5=mean(pit<0.05),above95=mean(pit>0.95)))
    mid<-hold$depth>=30&hold$depth<=130;PH<-exceed(p,HI)
    extra$hi<-data.frame(Region=sort(unique(as.character(hold$Region[mid]))),
      pred10=as.numeric(tapply(PH[mid,1],as.character(hold$Region[mid]),mean)),obs10=as.numeric(tapply(hold$chl_norm[mid]>HI[1],as.character(hold$Region[mid]),mean)),
      pred20=as.numeric(tapply(PH[mid,2],as.character(hold$Region[mid]),mean)),obs20=as.numeric(tapply(hold$chl_norm[mid]>HI[2],as.character(hold$Region[mid]),mean)))
    pl<-parts(F,m,hold,train,"ladder")   # held-out casts new; their dates may be known
    ce<-vapply(split(seq_len(nrow(hold)),hold$cast_g),function(i){cm<-lapply(pl$comp,function(c)list(z=c$z[i],var=c$var[i[1]]))
      (if(pl$kind=="gauss")cast_logdens_gauss(hold$log_ratio[i],pl$mu[i],cm,pl$sigma[i],pl$rho,hold$depth[i]) else
        cast_logdens_t(hold$log_ratio[i],pl$mu[i],cm,pl$sigma[i],pl$nu))-sum(jac[i])},numeric(1))
    sc$elpd_cast<-sum(ce)
  }
  cn<-names(tapply(hold$depth,hold$cast_g,length))
  list(score=sc,P=P,extra=extra,casts=data.frame(cast_g=cn,date_g=as.character(tapply(hold$date_g,hold$cast_g,function(x)x[1])),
      Region=as.character(tapply(as.character(hold$Region),hold$cast_g,function(x)x[1])),rows=as.numeric(tapply(hold$depth,hold$cast_g,length)),
      brier15=as.numeric(tapply((P[,1]-I[,1])^2,hold$cast_g,sum)),rps=as.numeric(tapply(rowSums((P-I)^2)/length(TH),hold$cast_g,sum)),
      logscore=as.numeric(tapply(log(pc[cbind(seq_len(nrow(hold)),hold$cat)]),hold$cast_g,sum)),elpd=as.numeric(ce[cn])))
}
# Quantiles of the predictive distribution of chl / surface for a new cast, per Region x depth:
# the mixture over the casts in nd (their covariates), new date and cast effects integrated out.
mix_quantiles<-function(p,nd,label) {
  key<-paste(nd$Region,nd$depth,sep="\r");G<-sort(unique(key));gi<-match(key,G);cnt<-tabulate(gi,length(G))
  grid<-seq(log(0.05),log(300),length.out=300);Fm<-matrix(NA_real_,length(G),length(grid))
  for(g in seq_along(grid))Fm[,g]<-as.numeric(rowsum(cdf_rows(p,grid[g]),gi,reorder=TRUE))/cnt
  q<-t(apply(Fm,1,function(f)exp(approx(f,grid,xout=QP,ties=mean,rule=2)$y)))
  k<-do.call(rbind,strsplit(G,"\r"))
  p6<-as.numeric(rowsum(1-cdf_rows(p,log(6)),gi,reorder=TRUE))/cnt
  data.frame(model=label,Region=k[,1],depth=as.numeric(k[,2]),q05=q[,1],q25=q[,2],q50=q[,3],q75=q[,4],q95=q[,5],p_gt6=p6,stringsAsFactors=FALSE)
}
obs_quantiles<-function(nd){key<-paste(nd$Region,nd$depth,sep="\r")
  q<-do.call(rbind,tapply(nd$ratio,key,function(x)quantile(x,QP,names=FALSE)));k<-do.call(rbind,strsplit(rownames(q),"\r"))
  data.frame(model="observed",Region=k[,1],depth=as.numeric(k[,2]),q05=q[,1],q25=q[,2],q50=q[,3],q75=q[,4],q95=q[,5],
    p_gt6=as.numeric(tapply(nd$ratio>6,key,mean)[rownames(q)]),stringsAsFactors=FALSE)}

# ---------------------------------------------------------------- DCM enhancement
# Metrics of profiles Y (profiles x depths, y = log ratio) on depths dep, using 10-150 m. With smooth,
# y gets a +-2 m running mean first (observed and simulated profiles alike), so single-metre spikes do
# not set the peak.
#   peak    max chl / surface             depth   depth of that maximum
#   fwhm    full width at half maximum of the enhancement (ratio - 1), with linear interpolation at the
#           crossings; NA when the profile does not fall to half within 10-150 m on both sides, or when
#           there is no peak (max ratio <= 1.02)
#   excess  integral of (ratio - 1) over depth (trapezoid on the unsmoothed profile), in metres
DCM_LO<-10;DCM_HI<-150;SMW<-2
dcm_metrics<-function(Y,dep,smooth=TRUE) {
  if(length(dim(Y))!=2)Y<-matrix(as.numeric(Y),nrow=1)   # a tapply result is a 1-d array, not a plain vector
  k<-dep>=DCM_LO&dep<=DCM_HI;Y<-Y[,k,drop=FALSE];dep<-as.numeric(dep[k]);n<-length(dep)
  if(n<5)return(NULL)
  Ys<-if(smooth){W<-outer(dep,dep,function(a,b)abs(a-b)<=SMW+1e-9)*1;W<-W/rowSums(W);Y%*%t(W)} else Y
  R<-exp(Ys);S<-nrow(R);im<-max.col(Ys,ties.method="first");pk<-R[cbind(seq_len(S),im)];half<-1+(pk-1)/2
  fw<-vapply(seq_len(S),function(s){if(pk[s]<=1.02)return(NA_real_);r<-R[s,];i<-im[s];lo<-i;hi<-i
    while(lo>1&&r[lo-1]>=half[s])lo<-lo-1
    while(hi<n&&r[hi+1]>=half[s])hi<-hi+1
    if(lo==1||hi==n)return(NA_real_)
    zl<-dep[lo-1]+(half[s]-r[lo-1])/(r[lo]-r[lo-1])*(dep[lo]-dep[lo-1])
    zh<-dep[hi]+(r[hi]-half[s])/(r[hi]-r[hi+1])*(dep[hi+1]-dep[hi]);zh-zl},numeric(1))
  E<-exp(Y)-1;ex<-as.numeric(((E[,-1,drop=FALSE]+E[,-n,drop=FALSE])/2)%*%diff(dep))
  data.frame(peak=pk,depth=dep[im],fwhm=fw,excess=ex)
}
good_cast<-function(dep)sum(dep>=DCM_LO&dep<=DCM_HI)>=120&&min(dep)<=15&&max(dep)>=140   # 10-150 m covered
# S simulated profiles of y for a new cast with the covariates of rows i (sorted by depth): the mean,
# a fresh date and cast random profile, and residuals with the fitted spread and AR(1) correlation.
sim_y<-function(p,i,S,dep) {
  n<-length(i);Y<-matrix(p$mu[i],S,n,byrow=TRUE)
  for(c in p$comp){v<-c$var[i[1]];if(v>0)Y<-Y+outer(rnorm(S,0,sqrt(v)),c$z[i])}
  rho<-if(is.null(p$rho))0 else p$rho;e<-matrix(0,S,n);e[,1]<-rnorm(S)
  if(n>1)for(t in 2:n){r<-rho^(dep[t]-dep[t-1]);e[,t]<-r*e[,t-1]+sqrt(1-r^2)*rnorm(S)}
  Y+e*rep(p$sigma[i],each=S)
}
crps_s<-function(x,y){x<-x[is.finite(x)];if(!length(x)||!is.finite(y))return(NA_real_);mean(abs(x-y))-0.5*mean(abs(outer(x,x,"-")))}
pit_s<-function(x,y){x<-x[is.finite(x)];if(!length(x)||!is.finite(y))return(NA_real_);mean(x<y)+0.5*mean(x==y)}
qs<-function(x,pr){x<-x[is.finite(x)];if(!length(x))return(rep(NA_real_,length(pr)));as.numeric(quantile(x,pr))}
f3<-function(x,d=1){q<-qs(x,c(.5,.1,.9));sprintf(paste0("%.",d,"f [%.",d,"f-%.",d,"f]"),q[1],q[2],q[3])}
# Observed DCM numbers of each cast with 10-150 m covered.
obs_dcm<-function(d) {
  idx<-split(seq_len(nrow(d)),d$cast_g)
  out<-lapply(names(idx),function(cg){i<-idx[[cg]];i<-i[order(d$depth[i])];dep<-d$depth[i];if(!good_cast(dep))return(NULL)
    m<-dcm_metrics(d$log_ratio[i],dep)
    data.frame(cast_g=cg,cast_key=as.character(d$cast_key[i[1]]),Region=as.character(d$Region[i[1]]),Ocean=as.character(d$Ocean[i[1]]),
      date_g=d$date_g[i[1]],dist=d$dist[i[1]],mld=d$mld[i[1]],surface_chl=if(is.null(d$surface_chl))NA_real_ else as.numeric(d$surface_chl[i[1]]),m,stringsAsFactors=FALSE)})
  do.call(rbind,out)
}
dcm_table<-function(o)do.call(rbind,lapply(sort(unique(o$Region)),function(r){x<-o[o$Region==r,]
  data.frame(Region=r,casts=nrow(x),peak=f3(x$peak),depth=f3(x$depth,0),fwhm=f3(x$fwhm,0),excess=f3(x$excess,0),
    p_gt2=round(mean(x$peak>2),2),p_gt10=round(mean(x$peak>10),2),fwhm_open=round(mean(!is.finite(x$fwhm)),2),stringsAsFactors=FALSE)}))
# Held-out DCM scoring: per cast (10-150 m covered) NSIM simulated new-cast profiles on the cast's own
# depths, against the observed profile; and the typical curve (mean of the predicted y over the held-out
# casts at each depth) against the held-out casts' geometric-mean curve, by Region.
dcm_score<-function(F,m,train,hold,S) {
  p<-parts(F,m,hold,train,"new");idx<-split(seq_len(nrow(hold)),hold$cast_g);rows<-list();sims<-list()
  for(cg in names(idx)){i<-idx[[cg]];i<-i[order(hold$depth[i])];dep<-hold$depth[i];if(!good_cast(dep))next
    ob<-dcm_metrics(hold$log_ratio[i],dep);sm<-dcm_metrics(sim_y(p,i,S,dep),dep);rg<-as.character(hold$Region[i[1]])
    rows[[cg]]<-data.frame(cast_g=cg,Region=rg,Ocean=as.character(hold$Ocean[i[1]]),obs_peak=ob$peak,obs_depth=ob$depth,obs_fwhm=ob$fwhm,obs_excess=ob$excess,
      pred_peak=median(sm$peak),pred_depth=median(sm$depth),pred_excess=median(sm$excess),
      pit_peak=pit_s(sm$peak,ob$peak),pit_depth=pit_s(sm$depth,ob$depth),pit_excess=pit_s(sm$excess,ob$excess),
      crps_lpeak=crps_s(log(sm$peak),log(ob$peak)),crps_depth=crps_s(sm$depth,ob$depth),crps_excess=crps_s(sm$excess,ob$excess),stringsAsFactors=FALSE)
    sims[[cg]]<-cbind(Region=rg,sm,stringsAsFactors=FALSE)}
  cs<-do.call(rbind,rows);sm<-do.call(rbind,sims)
  c80<-function(x)round(mean(x>0.1&x<0.9,na.rm=TRUE),2)
  tab<-do.call(rbind,lapply(sort(unique(cs$Region)),function(r){o<-cs[cs$Region==r,];s<-sm[sm$Region==r,]
    data.frame(Region=r,casts=nrow(o),peak_pred=f3(s$peak),peak_obs=f3(o$obs_peak),gt2=sprintf("%.2f/%.2f",mean(s$peak>2),mean(o$obs_peak>2)),
      depth_pred=f3(s$depth,0),depth_obs=f3(o$obs_depth,0),fwhm=sprintf("%.0f/%.0f",qs(s$fwhm,.5),qs(o$obs_fwhm,.5)),
      excess_pred=f3(s$excess,0),excess_obs=f3(o$obs_excess,0),cov80_peak=c80(o$pit_peak),cov80_depth=c80(o$pit_depth),cov80_excess=c80(o$pit_excess),stringsAsFactors=FALSE)}))
  key<-paste(hold$Region,hold$depth,sep="\r");rg<-tapply(as.character(hold$Region),key,function(x)x[1]);dp<-tapply(hold$depth,key,function(x)x[1])
  mo<-tapply(p$mu,key,mean);ob<-tapply(hold$log_ratio,key,mean);nc<-tapply(hold$cast_g,key,function(x)length(unique(x)))
  typ<-do.call(rbind,lapply(sort(unique(rg)),function(r){k<-names(rg)[rg==r&nc>=3];k<-k[order(dp[k])];a<-dcm_metrics(mo[k],dp[k]);b<-dcm_metrics(ob[k],dp[k])
    if(is.null(a)||is.null(b))return(NULL)
    data.frame(Region=r,peak=sprintf("%.2f/%.2f",a$peak,b$peak),depth=sprintf("%.0f/%.0f",a$depth,b$depth),fwhm=sprintf("%.0f/%.0f",a$fwhm,b$fwhm),excess=sprintf("%.0f/%.0f",a$excess,b$excess),stringsAsFactors=FALSE)}))
  summ<-c(dcm_casts=nrow(cs),crps_lpeak=sum(cs$crps_lpeak,na.rm=TRUE),crps_depth=sum(cs$crps_depth,na.rm=TRUE),crps_excess=sum(cs$crps_excess,na.rm=TRUE),
    cov80_peak=mean(cs$pit_peak>0.1&cs$pit_peak<0.9,na.rm=TRUE),cov80_depth=mean(cs$pit_depth>0.1&cs$pit_depth<0.9,na.rm=TRUE),cov80_excess=mean(cs$pit_excess>0.1&cs$pit_excess<0.9,na.rm=TRUE))
  list(casts=cs,tab=tab,typ=typ,summ=summ)
}
# Reference grid for the typical curve: one row per Region x depth (10-150 m), at the Region's median
# (or other quantile) dT at that depth and MLD over casts, and at a distance in km (NA = Region median).
at_dist<-function(d,km){if(!is.na(km)){d$ldist<-log10(km);d$dist<-km};rs<-as.character(d$Ocean)=="RedSea";d$ld_RS<-d$ldist*rs;d$ld_P<-d$ldist*!rs;d}
ref_grid<-function(pool,km,dT_q=0.5,mld_q=0.5) {
  g<-expand.grid(depth=DCM_LO:DCM_HI,Region=REGS,stringsAsFactors=FALSE)
  om<-tapply(as.character(pool$Ocean),as.character(pool$Region),function(x)x[1]);g$Ocean<-as.character(om[g$Region])
  qd<-tapply(pool$dT,paste(pool$Region,pool$depth),function(z)qs(z,dT_q));g$dT<-as.numeric(qd[paste(g$Region,g$depth)])
  for(r in REGS){i<-which(g$Region==r);ok<-is.finite(g$dT[i]);if(any(!ok)&&sum(ok)>=2)g$dT[i[!ok]]<-approx(g$depth[i][ok],g$dT[i][ok],g$depth[i][!ok],rule=2)$y}
  cl<-pool[!duplicated(pool$cast_g),];g$mld<-as.numeric(tapply(cl$mld,as.character(cl$Region),function(z)qs(z,mld_q))[g$Region])
  g$ldist<-as.numeric(tapply(cl$ldist,as.character(cl$Region),median)[g$Region]);g<-at_dist(g,km)
  rs<-g$Ocean=="RedSea";g$mldc<-pmin(g$mld,150);g$mld_RS<-(g$mldc-50)/50*rs;g$mld_P<-(g$mldc-50)/50*!rs;g$dT_RS<-g$dT*rs;g$dT_P<-g$dT*!rs
  g$depth_s<-(g$depth-80)/50;g$a10<-pmin(pmax(g$depth-10,0)/20,1);g$a10_s<-g$a10*g$depth_s
  g$date_g<-"new";g$cast_g<-"new";g$cruise_g<-"new";g$enso<-pool$enso[1];g$phase<-pool$phase[1]
  g
}
fixed_cols<-function(fit){rc<-unlist(lapply(fit$smooth,function(sm)if(inherits(sm,"random.effect"))sm$first.para:sm$last.para));setdiff(seq_along(coef(fit)),rc)}
lp_fixed<-function(fit,g,train){rt<-re_terms(fit);for(t in rt){v<-t$group;g[[v]]<-factor(levels(train[[v]])[1],levels=levels(train[[v]]))}
  X<-predict(fit,g,type="lpmatrix",exclude=vapply(rt,function(t)t$label,character(1)));X[,fixed_cols(fit),drop=FALSE]}
rmvn2<-function(n,mu,V){e<-eigen((V+t(V))/2,symmetric=TRUE);A<-e$vectors%*%diag(sqrt(pmax(e$values,0)),length(mu));sweep(matrix(rnorm(n*length(mu)),n)%*%t(A),2,mu,"+")}
s3<-function(x,d=2){x<-x[is.finite(x)];if(!length(x))return("NA");sprintf(paste0("%.",d,"f [%.",d,"f, %.",d,"f]"),median(x),quantile(x,.025),quantile(x,.975))}
# DCM numbers of each draw of the typical curve, by Region: L = grid rows x draws (y scale).
curve_dcm<-function(L,g)lapply(setNames(REGS,REGS),function(r){i<-which(g$Region==r);dcm_metrics(t(L[i,,drop=FALSE]),g$depth[i],smooth=FALSE)})
have_gg<-requireNamespace("ggplot2",quietly=TRUE)   # as r17.R line 524
# ---------------------------------------------------------------- copied verbatim from r17.R, lines 594-604 and 606-620 (pool and folds)
MODE<-env("MODE","audit")
CV_POOL<-env("CV_POOL","primary_p100_all");K<-as.integer(env("CV_K","5"))   # as r17.R line 589
FIXED<-c("primary_p75_frozen","primary_validation","primary_reserve");SEED<-c(date=1001,cruise=2001)   # as r17.R lines 590-591
have<-sub("\\.rds$","",list.files(DATA_DIR,pattern="\\.rds$"))
# All usable casts of a split file, prepared as in rounds 15/16. With trace, also counts casts per step.
prep_pool<-function(name,tt,trace=FALSE) {
  d0<-read_set(name);d1<-features(d0);d2<-add_env(d1,tt,name);d2<-d2[is.finite(d2$dT),,drop=FALSE]
  st<-if(trace)list(file=unique(as.character(d0$cast_key)),features=unique(as.character(d1$cast_key)),temperature=unique(as.character(d2$cast_key))) else NULL
  rs<-as.character(d2$Ocean)=="RedSea";d2$ld_RS<-d2$ldist*rs;d2$ld_P<-d2$ldist*!rs;d2$dT_RS<-d2$dT*rs;d2$dT_P<-d2$dT*!rs
  d2$mld_RS<-(d2$mldc-50)/50*rs;d2$mld_P<-(d2$mldc-50)/50*!rs
  e<-d2$enso;num<-suppressWarnings(as.numeric(unique(e)));isnum<-mean(is.finite(num))>0.9&&length(unique(e))>6
  d2$phase<-if(isnum){x<-as.numeric(e);ifelse(is.na(x),"missing",ifelse(x>=0.5,"ElNino",ifelse(x<=-0.5,"LaNina","Neutral")))} else ifelse(is.na(e)|e=="","missing",gsub("[^A-Za-z0-9]+","",e))
  list(d=d2,steps=st)
}
# as r17.R line 605, but the combine step needs no data, so it skips reading the raw CTD file
tt<-if(MODE=="combine")NULL else env_table(CTD_INPUT);if(MODE!="combine"&&is.null(tt))stop("needs the raw CTD csv: set CTD_INPUT")
if(!CV_POOL%in%have){say("Pool file",CV_POOL,"not found: pooling the fixed split files instead");CV_POOL<-"FIXED"}
pool_of<-function(trace=FALSE){if(CV_POOL!="FIXED")return(prep_pool(CV_POOL,tt,trace))
  ps<-lapply(FIXED,prep_pool,tt=tt,trace=trace);cm<-Reduce(intersect,lapply(ps,function(p)names(p$d)))
  list(d=do.call(rbind,lapply(ps,function(p)p$d[,cm,drop=FALSE])),steps=if(trace)lapply(c(file="file",features="features",temperature="temperature"),function(s)unique(unlist(lapply(ps,function(p)p$steps[[s]])))) else NULL)}
CRUISE_MIN<-as.integer(env("CRUISE_MIN","2"))
# Fold units: date_g, or (scheme cruise) cruise_g for Regions with >= CRUISE_MIN cruise visits (default 2: one
# cruise is held out while the Region's other cruise stays in training). Units are shuffled within each
# Region and dealt to the fold with the fewest casts so far.
unit_of<-function(pool,scheme){if(scheme=="date")return(pool$date_g)
  nv<-tapply(pool$cruise_g,as.character(pool$Region),function(z)length(unique(z)));ifelse(nv[as.character(pool$Region)]>=CRUISE_MIN,pool$cruise_g,pool$date_g)}
make_folds<-function(pool,K,seed,scheme){set.seed(seed);pool$unit<-unit_of(pool,scheme);cl<-pool[!duplicated(pool$cast_g),c("cast_g","unit","Region")]
  nd<-table(cl$unit);out<-c()
  for(r in sort(unique(cl$Region))){ds<-sample(unique(cl$unit[cl$Region==r]));load<-rep(0,K)
    for(d in ds){f<-which(load==min(load));f<-if(length(f)>1)sample(f,1) else f;out[d]<-f;load[f]<-load[f]+nd[[d]]}}
  list(fold=out,unit=pool$unit)}
# =====================================================================================================================
# ---------------------------------------------------------------- tree benchmark: settings
# (everything above this line is copied verbatim from r17.R; everything below is new)
# =====================================================================================================================
MODE<-env("MODE","audit")
TIERS<-strsplit(env("TIERS","T0,T1,T2,T3,T4"),",")[[1]]
SCHEMES<-c("date","cruise")
QA<-c(0.05,0.10,0.25,0.50,0.75,0.90,0.95)               # quantile levels of the interval models
LEV<-list(c50=c(0.25,0.75),c80=c(0.10,0.90),c90=c(0.05,0.95))   # central intervals built from them
XGB_ETA<-as.numeric(env("XGB_ETA","0.05"))
XGB_DEPTHS<-as.integer(strsplit(env("XGB_DEPTHS","4,6,8"),",")[[1]])
XGB_MAXROUNDS<-as.integer(env("XGB_MAXROUNDS","4000"))
SHAP_ROWS<-as.integer(env("SHAP_ROWS","40000"))
FD<-file.path(OUT_DIR,"folds");dir.create(FD,recursive=TRUE,showWarnings=FALSE)
say(sprintf("Tree benchmark: MODE %s | pool %s | %d folds | tiers %s | data %s",MODE,CV_POOL,K,paste(TIERS,collapse=","),DATA_DIR))

# Covariate tiers, cumulative. Names are columns made by add_tree_features() below; "Region" and "phase" are
# expanded to 0/1 columns (one per level), whose SHAP values are summed back into one group.
TIER_ADD<-list(
  T0=c("Region","depth","dT","ldist"),                                                  # = the covariates of B
  T1=c("temp_surface","temp","mld","depth_mld","strat_T","z_thermo","depth_thermo","strat_max","dT150",
       "sal_surface","dS","N2","z_pyc","depth_pyc","N2_max"),                           # physics of the cast
  T2=c("year","doy_sin","doy_cos","enso_num","phase","lat","lon"),                      # time and place
  T3=c("lchl_surface"),                                                                 # surface chl (satellite-observable)
  T4=c("do","do_surface","dDO"))                                                        # dissolved oxygen (co-response)
tier_feats<-function(t){i<-match(t,names(TIER_ADD));if(is.na(i))stop("unknown tier ",t);unlist(TIER_ADD[seq_len(i)])}

# ---------------------------------------------------------------- extra covariates from the raw CTD file
# Read once more (env_table above keeps only temperature, salinity, density and PAR). Rows are matched to the model
# rows by the same cast_key @ depth key as env_table / add_env, so no row can be matched to the wrong cast.
raw_extras<-function(path) {
  raw<-read.csv(path,stringsAsFactors=FALSE,check.names=FALSE)
  pick<-function(a){h<-intersect(a,names(raw));if(!length(h))stop("Raw CTD lacks ",paste(a,collapse="/"));raw[[h[1]]]}
  co<-function(a){x<-rep(NA_real_,nrow(raw));for(h in intersect(a,names(raw))){v<-suppressWarnings(as.numeric(raw[[h]]));i<-is.na(x)&is.finite(v);x[i]<-v[i]};x}
  # cast_key exactly as env_table builds it (r17.R): LocationCode, Region, DeepCTDID, Ocean, date, separated by \034
  region<-trimws(as.character(pick(c("Region.x","Region"))));region[region=="Hawaiian"&!is.na(region)]<-"Hawiian"
  loc<-trimws(as.character(raw$LocationCode));loc[is.na(loc)|!nzchar(loc)|tolower(loc)=="not specified"]<-"<missing:LocationCode>"
  ocean<-ifelse(region%in%c("North RS","Central RS","South RS","KAUST"),"RedSea",
    ifelse(region%in%c("NWHI","Samoa","Mariana","Hawiian","Equatorial"),"Pacific","Other"))
  date<-as.character(as.Date(substr(as.character(pick(c("UTCDate.x","date_raw","date"))),1,10)))
  key<-paste(loc,region,as.character(pick(c("DeepCTDID","cast_id"))),ocean,date,sep="\034")
  depth<-suppressWarnings(as.numeric(pick(c("Depth_m","depth"))))
  # Dissolved oxygen in mL/L; mg/L converted with 1 mL O2 = 1.429 mg (O2 density at STP). %-saturation is not mixed in.
  do<-co("DO_mL_per_L");mg<-co("DO_mg_per_L");i<-!is.finite(do)&is.finite(mg);do[i]<-mg[i]/1.429
  do[!(do>0&do<15)]<-NA
  chl<-co("Chl");chl[!(chl>0)]<-NA            # the chl column of the model data (Gage, 9 Dec: Chl, not Upoly_fluorometer)
  lat<-co(c("lat","Latitude"));lon<-co(c("lon","Longitude"))
  ok<-is.finite(depth);rowkey<-paste(key[ok],sprintf("%.3f",depth[ok]),sep="@")
  f<-is.finite(do[ok]);s<-ok&depth>=5&depth<=15
  med<-function(x,g){i<-is.finite(x);if(!any(i))return(setNames(numeric(0),character(0)));tapply(x[i],g[i],median)}
  list(do=if(any(f))tapply(do[ok][f],rowkey[f],mean) else setNames(numeric(0),character(0)),
    do_surface=med(ifelse(s,do,NA),key),chl_surface=med(ifelse(s,chl,NA),key),
    lat=med(lat,key),lon=med(lon,key),
    cover=sprintf("raw rows %d | DO on %.1f%% of rows (columns: %s) | Chl on %.1f%% | lat/lon on %.1f%%",nrow(raw),100*mean(is.finite(do)),
      paste(intersect(c("DO_mL_per_L","DO_mg_per_L"),names(raw)),collapse="+"),100*mean(is.finite(chl)),100*mean(is.finite(lat)&is.finite(lon))))
}

# Running mean over +-w m within one cast (z sorted), ignoring missing values; NA where the window holds none.
run_mean<-function(z,x,w=5){W<-outer(z,z,function(a,b)abs(a-b)<=w+1e-9)*1;g<-is.finite(x);x0<-ifelse(g,x,0)
  n<-as.numeric(W%*%g);out<-as.numeric(W%*%x0)/n;out[n==0]<-NA;out}
# Centred derivative d x / d z (one-sided at the ends).
grad_z<-function(z,x){n<-length(x);if(n<3)return(rep(NA_real_,n));g<-numeric(n)
  g[2:(n-1)]<-(x[3:n]-x[1:(n-2)])/(z[3:n]-z[1:(n-2)]);g[1]<-(x[2]-x[1])/(z[2]-z[1]);g[n]<-(x[n]-x[n-1])/(z[n]-z[n-1]);g}

# All tree covariates. d = the prepared pool (prep_pool of r17.R: has temp, temp_surface, sal, sal_surface, sig0,
# dT, dS, mld, ldist, enso, phase, date, Region, Ocean, cast_key, cast_g). ex = raw_extras().
add_tree_features<-function(d,ex) {
  d<-d[order(d$cast_g,d$depth),,drop=FALSE];ck<-as.character(d$cast_key)
  k<-paste(ck,sprintf("%.3f",as.numeric(d$depth)),sep="@")
  # DO at the row, gaps inside a cast filled by linear interpolation over depth (as add_env does for temperature)
  x<-as.numeric(ex$do[k]);for(c in unique(ck[!is.finite(x)])){i<-which(ck==c);g<-is.finite(x[i])
    if(sum(g)>=2&&any(!g))x[i[!g]]<-approx(d$depth[i][g],x[i][g],d$depth[i][!g],rule=2)$y}
  d$do<-x;d$do_surface<-as.numeric(ex$do_surface[ck]);d$dDO<-d$do-d$do_surface
  d$lchl_surface<-log10(as.numeric(ex$chl_surface[ck]));d$lat<-as.numeric(ex$lat[ck]);d$lon<-as.numeric(ex$lon[ck])
  # Time: decimal year and day of year on the circle (so 31 Dec and 1 Jan are neighbours)
  dt<-as.Date(as.character(d$date));doy<-as.numeric(format(dt,"%j"))
  d$year<-as.numeric(format(dt,"%Y"))+(doy-1)/365.25;d$doy_sin<-sin(2*pi*doy/365.25);d$doy_cos<-cos(2*pi*doy/365.25)
  # ENSO: the numeric index when the data carry one (prep_pool reads it as numeric when > 90% parse and > 6 values),
  # always the phase (El Nino / La Nina / Neutral / missing) as 0/1 columns
  e<-suppressWarnings(as.numeric(as.character(d$enso)));d$enso_num<-if(mean(is.finite(e))>0.9&&length(unique(e))>6)e else NA_real_
  d$depth_mld<-d$depth-d$mld
  # Profile descriptors of each cast, from its own 1 m profile smoothed +-5 m:
  #   strat_T   thermal stratification -dT/dz (deg C per m, > 0 where it cools with depth), at the row
  #   z_thermo  thermocline depth = depth of the largest strat_T within 10-150 m; depth_thermo = depth - z_thermo
  #   strat_max that largest value; dT150 = dT at the deepest metre <= 150 m (total stratification of the layer)
  #   N2        buoyancy frequency squared g / rho0 * d sigma0 / dz (s^-2), only where density exists (Pacific casts);
  #             z_pyc, depth_pyc, N2_max as for temperature
  d$strat_T<-d$N2<-NA_real_;cast_cols<-c("z_thermo","strat_max","dT150","z_pyc","N2_max");for(v in cast_cols)d[[v]]<-NA_real_
  for(i in split(seq_len(nrow(d)),d$cast_g)){z<-d$depth[i]
    sT<--grad_z(z,run_mean(z,d$temp[i]));d$strat_T[i]<-sT
    w<-z>=10&z<=150&is.finite(sT);if(any(w)){j<-which(w)[which.max(sT[w])];d$z_thermo[i]<-z[j];d$strat_max[i]<-sT[j]}
    l<-which(z<=150&is.finite(d$dT[i]));if(length(l))d$dT150[i]<-d$dT[i][l[which.max(z[l])]]
    if(mean(is.finite(d$sig0[i]))>=0.5){N2<-9.81/1025*grad_z(z,run_mean(z,d$sig0[i]));d$N2[i]<-N2
      w<-z>=10&z<=150&is.finite(N2);if(any(w)){j<-which(w)[which.max(N2[w])];d$z_pyc[i]<-z[j];d$N2_max[i]<-N2[j]}}}
  d$depth_thermo<-d$depth-d$z_thermo;d$depth_pyc<-d$depth-d$z_pyc
  d
}
# Coverage of each covariate (share of rows with a value), by Ocean.
feature_cover<-function(d,feats){f<-setdiff(feats,c("Region","phase"))
  t(sapply(f,function(v)tapply(is.finite(d[[v]]),as.character(d$Ocean),mean)))}

# Numeric design matrix for xgboost. Factor-like covariates become 0/1 columns with levels fixed from the whole
# pool (so train and held-out matrices have the same columns). NA stays NA: xgboost learns a default branch for it.
design<-function(d,feats,lv) {
  cols<-list()
  for(v in feats) {
    if(v%in%names(lv)){for(l in lv[[v]])cols[[paste0(v,"=",l)]]<-as.numeric(as.character(d[[v]])==l)}
    else cols[[v]]<-as.numeric(d[[v]])
  }
  X<-do.call(cbind,cols);colnames(X)<-names(cols);X
}
group_of<-function(cn)sub("=.*$","",cn)   # "Region=NWHI" -> "Region"

# ---------------------------------------------------------------- xgboost helpers (work with xgboost 1.7 and 3.x)
xgb_train<-function(params,dtr,nrounds,dval=NULL,es=100) {
  a<-list(params=params,data=dtr,nrounds=nrounds,verbose=0)
  if(!is.null(dval)){wl<-if("evals"%in%names(formals(xgboost::xgb.train)))"evals" else "watchlist";a[[wl]]<-list(val=dval);a$early_stopping_rounds<-es}
  do.call(xgboost::xgb.train,a)
}
# Best round from the evaluation log (1-based), read directly so the 0/1-based best_iteration attribute of the
# different xgboost versions does not matter.
xgb_best<-function(b){el<-attributes(b)$evaluation_log;if(is.null(el))el<-b$evaluation_log;el<-as.data.frame(el)
  v<-el[[ncol(el)]];list(iter=as.integer(el$iter[which.min(v)]),score=min(v))}
dmat<-function(X,y=NULL,nth)if(is.null(y))xgboost::xgb.DMatrix(X,missing=NA,nthread=nth) else xgboost::xgb.DMatrix(X,label=y,missing=NA,nthread=nth)
# Shared tree settings. min_child_weight 50: the 1 m rows of a cast are strongly autocorrelated (AR(1) rho ~0.9), so
# a leaf needs about a third of a cast before it counts as evidence; subsample / colsample add randomness against
# overfitting single casts.
xgb_params<-function(md,nth,obj="reg:squarederror",extra=list())c(list(objective=obj,eta=XGB_ETA,max_depth=md,min_child_weight=50,
  subsample=0.7,colsample_bytree=0.8,lambda=1,tree_method="hist",nthread=nth),extra)

# Fit one tier on a training set.
#   inner split: whole units (dates, or cruise visits in the cruise scheme) of the training fold held out with
#   make_folds (inner fold 1 of 5) -> early stopping, choice of max_depth, conformal calibration
#   mean model: squared error; max_depth chosen on the inner hold-out, then refitted on all training rows with
#   1.1 x the best number of rounds (more data supports a few more rounds)
#   quantile model: one multi-quantile booster (reg:quantileerror, all levels QA at once) on the inner-training rows,
#   early-stopped on the inner hold-out; it is NOT refitted, so the inner hold-out stays a clean calibration set
#   CQR: for each central interval [q_lo, q_hi] the score E = max(q_lo - y, y - q_hi) on the calibration rows of each
#   Ocean; the interval is widened (or narrowed) by the ceiling((n+1)(1-a))/n empirical quantile of E
fit_tier<-function(tr,feats,lv,sc,seed,nth) {
  fi<-make_folds(tr,K,seed,sc);iv<-fi$fold[fi$unit]==1
  X<-design(tr,feats,lv);y<-tr$log_ratio
  dA<-dmat(X[!iv,,drop=FALSE],y[!iv],nth);dV<-dmat(X[iv,,drop=FALSE],y[iv],nth)
  grid<-do.call(rbind,lapply(XGB_DEPTHS,function(md){t0<-proc.time()[["elapsed"]]
    b<-xgb_train(xgb_params(md,nth,extra=list(eval_metric="rmse")),dA,XGB_MAXROUNDS,dV);bb<-xgb_best(b)
    data.frame(max_depth=md,rounds=bb$iter,val_rmse=bb$score,sec=round(proc.time()[["elapsed"]]-t0))}))
  say("   inner hold-out (",sum(iv)," rows,",length(unique(tr$cast_g[iv])),"casts): ",paste(sprintf("depth %d: %d rounds, rmse %.4f (%ds)",grid$max_depth,grid$rounds,grid$val_rmse,grid$sec),collapse=" | "))
  g<-grid[which.min(grid$val_rmse),];nr<-max(10L,as.integer(ceiling(1.1*g$rounds)))
  mean_fit<-xgb_train(xgb_params(g$max_depth,nth),dmat(X,y,nth),nr)
  qf<-xgb_train(xgb_params(g$max_depth,nth,"reg:quantileerror",list(quantile_alpha=QA,eval_metric="quantile")),dA,XGB_MAXROUNDS,dV)
  qb<-xgb_best(qf);say(sprintf("   quantile model: %d rounds, inner hold-out pinball %.4f",qb$iter,qb$score))
  qf<-xgb_train(xgb_params(g$max_depth,nth,"reg:quantileerror",list(quantile_alpha=QA)),dA,max(10L,qb$iter))   # exactly the best number of rounds
  qv<-qpred(qf,X[iv,,drop=FALSE],nth);oc<-as.character(tr$Ocean[iv]);yv<-y[iv]
  cqr<-lapply(LEV,function(l){a<-1-(l[2]-l[1]);E<-pmax(qv[,match(l[1],QA)]-yv,yv-qv[,match(l[2],QA)])
    sapply(split(E,oc),function(e){n<-length(e);as.numeric(quantile(e,min(1,ceiling((n+1)*(1-a))/n),type=1))})})
  say("   CQR corrections (log scale; > 0 widens):",paste(vapply(names(cqr),function(n)paste0(n," ",paste(sprintf("%s %+.3f",names(cqr[[n]]),cqr[[n]]),collapse=" ")),""),collapse=" | "))
  list(mean=mean_fit,q=qf,cqr=cqr,grid=grid,best=g,rounds=nr,qrounds=qb$iter,cols=colnames(X))
}
qpred<-function(qf,X,nth){q<-predict(qf,dmat(X,nth=nth));q<-matrix(q,nrow=nrow(X));t(apply(q,1,sort))}   # sorted: no crossing quantiles
# Row predictions of a fitted tier on new rows: mean, raw quantiles, CQR intervals (per Ocean correction).
predict_tier<-function(T,d,feats,lv,nth) {
  X<-design(d,feats,lv);mu<-predict(T$mean,dmat(X,nth=nth));q<-qpred(T$q,X,nth);oc<-as.character(d$Ocean)
  out<-data.frame(mean=mu);for(j in seq_along(QA))out[[sprintf("q%02d",round(100*QA[j]))]]<-q[,j]
  for(n in names(LEV)){l<-LEV[[n]];cor<-as.numeric(T$cqr[[n]][oc]);cor[!is.finite(cor)]<-0
    out[[paste0(n,"lo")]]<-q[,match(l[1],QA)]-cor;out[[paste0(n,"hi")]]<-q[,match(l[2],QA)]+cor}
  out
}
# Mean |SHAP| per covariate group (one-hot columns summed first), overall and by Ocean; and the SHAP matrix by group.
shap_groups<-function(model,X,nth){S<-predict(model,dmat(X,nth=nth),predcontrib=TRUE);S<-S[,seq_len(ncol(X)),drop=FALSE]   # drop the intercept column
  gr<-group_of(colnames(X));G<-sapply(unique(gr),function(g)rowSums(S[,gr==g,drop=FALSE]));if(!is.matrix(G))G<-matrix(G,nrow=nrow(X),dimnames=list(NULL,unique(gr)));G}
# has_<Ocean> = share of those rows where the covariate has a value. A covariate that is missing in one Ocean (salinity,
# N2 and the pycnocline are absent from the Red Sea casts) can still carry SHAP there: its "missing" branch then
# works as an Ocean flag, which says nothing about salinity itself. Read those SHAP values with has_<Ocean> in view.
shap_table<-function(G,oc,d){
  out<-data.frame(feature=colnames(G),all=colMeans(abs(G)),stringsAsFactors=FALSE)
  for(o in sort(unique(oc)))out[[o]]<-colMeans(abs(G[oc==o,,drop=FALSE]))
  for(o in sort(unique(oc)))out[[paste0("has_",o)]]<-vapply(out$feature,function(f)if(f%in%c("Region","phase"))1 else mean(is.finite(as.numeric(d[[f]][oc==o]))),0)
  out[order(-out$all),]
}
row_out<-function(model,sc,fold,d,pr)data.frame(model=model,scheme=sc,fold=fold,cast_g=d$cast_g,cruise_g=d$cruise_g,Region=as.character(d$Region),
  Ocean=as.character(d$Ocean),depth=d$depth,y=d$log_ratio,pr,stringsAsFactors=FALSE)
wcsv<-function(x,f)write.csv(x,f,row.names=FALSE)
wgz<-function(x,f){z<-gzfile(f,"w");write.csv(x,z,row.names=FALSE);close(z)}

# ---------------------------------------------------------------- the pool (identical to round 17) + tree covariates
need_pool<-MODE%in%c("audit","tree","b")
if(need_pool) {
  P<-pool_of();pool<-P$d;REGS<-sort(unique(as.character(pool$Region)))
  ex<-raw_extras(CTD_INPUT);say("Extras:",ex$cover)
  pool<-add_tree_features(pool,ex)
  # levels of the 0/1 covariates, fixed over the whole pool
  LV<-list(Region=REGS,phase=sort(unique(as.character(pool$phase))))
  say(sprintf("Pool: %d rows, %d casts, %d dates, %d cruise visits",nrow(pool),length(unique(pool$cast_g)),length(unique(pool$date_g)),length(unique(pool$cruise_g))))
}

# ---------------------------------------------------------------- audit (no fitting)
if(MODE=="audit") {
  ok<-requireNamespace("xgboost",quietly=TRUE)
  say("xgboost installed:",ok,if(ok)paste("version",as.character(utils::packageVersion("xgboost"))) else "")
  say("Share of rows with a value, by Ocean, for every tree covariate (0 = absent; trees treat NA as its own branch):")
  print(round(feature_cover(pool,tier_feats(TIERS[length(TIERS)])),3))
  say("ENSO:",if(all(is.na(pool$enso_num)))"no numeric index in the data; phase only" else "numeric index used",
    "| phases:",paste(sprintf("%s %d dates",names(table(pool$phase[!duplicated(pool$date_g)])),table(pool$phase[!duplicated(pool$date_g)])),collapse=", "))
  cl<-pool[!duplicated(pool$cast_g),]
  say(sprintf("Cast-level profile covariates (median [10%%-90%%]) by Ocean: z_thermo %s | strat_max %s | dT150 %s | z_pyc %s | lchl_surface %s",
    paste(tapply(cl$z_thermo,as.character(cl$Ocean),f3,d=0),collapse=" / "),paste(tapply(cl$strat_max,as.character(cl$Ocean),f3,d=3),collapse=" / "),
    paste(tapply(cl$dT150,as.character(cl$Ocean),f3,d=1),collapse=" / "),paste(tapply(cl$z_pyc,as.character(cl$Ocean),f3,d=0),collapse=" / "),
    paste(tapply(cl$lchl_surface,as.character(cl$Ocean),f3,d=2),collapse=" / ")))
  for(sc in SCHEMES){fo<-make_folds(pool,K,SEED[[sc]],sc);u<-fo$unit[!duplicated(pool$cast_g)];t<-table(cl$Region,factor(fo$fold[u],levels=1:K))
    say(sprintf("Fold check, %s scheme (must equal the round 17 audit): held-out casts by Region in folds 1-%d: %s",sc,K,paste(sprintf("%s %s",rownames(t),apply(t,1,paste,collapse="/")),collapse=" | ")))}
  for(t in TIERS)say(sprintf("Tier %s: %d covariates -> %d matrix columns: %s",t,length(tier_feats(t)),ncol(design(pool[1:2,],tier_feats(t),LV)),paste(tier_feats(t),collapse=", ")))
  if(!ok){say("AUDIT FAILED: xgboost is not installed");quit(save="no",status=3)}
  say("AUDIT OK");quit(save="no")
}

# ---------------------------------------------------------------- one tree task
if(MODE=="tree") {
  suppressMessages(library(xgboost))
  task<-as.integer(env("SLURM_ARRAY_TASK_ID",env("TREE_TASK","0")));nf<-length(TIERS)*length(SCHEMES)*K
  if(task<nf) {   # a cross-validation fit: tier, scheme, fold
    tier<-TIERS[task%/%(length(SCHEMES)*K)+1];sc<-SCHEMES[(task%/%K)%%length(SCHEMES)+1];fold<-task%%K+1
    tag<-sprintf("%s_%s_f%d",tier,sc,fold);feats<-tier_feats(tier)
    fo<-make_folds(pool,K,SEED[[sc]],sc);ho<-fo$fold[fo$unit]==fold;train<-pool[!ho,];hold<-pool[ho,]
    say(sprintf("task %d = tier %s, %s folds, fold %d: training %d casts, held out %d casts / %d dates / %d cruise visits (%d not in training)",task,tier,sc,fold,
      length(unique(train$cast_g)),length(unique(hold$cast_g)),length(unique(hold$date_g)),length(unique(hold$cruise_g)),length(setdiff(unique(hold$cruise_g),train$cruise_g))))
    t0<-proc.time()[["elapsed"]];T<-fit_tier(train,feats,LV,sc,SEED[[sc]]+100*fold,NTHREADS);secs<-proc.time()[["elapsed"]]-t0
    pr<-predict_tier(T,hold,feats,LV,NTHREADS)
    wgz(row_out(tier,sc,fold,hold,pr),file.path(FD,paste0(tag,"_rows.csv.gz")))
    X<-design(hold,feats,LV);G<-shap_groups(T$mean,X,NTHREADS)
    wcsv(cbind(tier=tier,scheme=sc,fold=fold,shap_table(G,as.character(hold$Ocean),hold)),file.path(FD,paste0(tag,"_shap.csv")))
    e<-hold$log_ratio-pr$mean
    sm<-data.frame(model=tier,scheme=sc,fold=fold,features=length(feats),columns=length(T$cols),max_depth=T$best$max_depth,rounds=T$rounds,q_rounds=T$qrounds,
      fit_min=round(secs/60,1),rmse=sqrt(mean(e^2)),cov90_raw=mean(hold$log_ratio>pr$q05&hold$log_ratio<pr$q95),cov90_cqr=mean(hold$log_ratio>pr$c90lo&hold$log_ratio<pr$c90hi))
    wcsv(sm,file.path(FD,paste0(tag,"_summary.csv")));print(sm,row.names=FALSE);say("TREE DONE",tag);quit(save="no")
  }
  # an explanation fit: one tier on all casts (inner split for depth / rounds on the date scheme, seed 3001)
  tier<-TIERS[task-nf+1];if(is.na(tier))stop("task ",task," is beyond the last explanation fit")
  feats<-tier_feats(tier);say(sprintf("task %d = explanation fit of tier %s on all %d casts",task,tier,length(unique(pool$cast_g))))
  T<-fit_tier(pool,feats,LV,"date",3001,NTHREADS)
  set.seed(7);i<-sort(sample(nrow(pool),min(SHAP_ROWS,nrow(pool))));d<-pool[i,];X<-design(d,feats,LV);G<-shap_groups(T$mean,X,NTHREADS)
  imp<-tryCatch({x<-as.data.frame(xgboost::xgb.importance(model=T$mean));x$group<-group_of(x$Feature);aggregate(Gain~group,x,sum)},error=function(e)NULL)
  st<-shap_table(G,as.character(d$Ocean),d);if(!is.null(imp))st$gain<-imp$Gain[match(st$feature,imp$group)]
  wcsv(cbind(tier=tier,st),file.path(OUT_DIR,sprintf("explain_%s_importance.csv",tier)))
  # SHAP dependence (the partial-dependence view): the SHAP value of a covariate against its value. Table = mean SHAP in
  # deciles of the covariate, by Ocean, for every covariate of the tier; sample of points for the plots.
  dep<-do.call(rbind,lapply(setdiff(colnames(G),c("Region","phase")),function(v){x<-as.numeric(d[[v]]);do.call(rbind,lapply(sort(unique(as.character(d$Ocean))),function(o){
    k<-as.character(d$Ocean)==o&is.finite(x);if(sum(k)<50)return(NULL);br<-unique(quantile(x[k],seq(0,1,0.1)));if(length(br)<3)return(NULL)
    b<-cut(x[k],br,include.lowest=TRUE);data.frame(tier=tier,feature=v,Ocean=o,bin=levels(b),x_mid=as.numeric(tapply(x[k],b,median)),shap=as.numeric(tapply(G[k,v],b,mean)),
      n=as.numeric(table(b)),stringsAsFactors=FALSE)}))}))
  wcsv(dep,file.path(OUT_DIR,sprintf("explain_%s_dependence.csv",tier)))
  set.seed(8);j<-sample(nrow(d),min(8000,nrow(d)))
  pts<-cbind(data.frame(Region=as.character(d$Region[j]),Ocean=as.character(d$Ocean[j]),depth=d$depth[j]),
    setNames(as.data.frame(lapply(setdiff(colnames(G),c("Region","phase")),function(v)as.numeric(d[[v]][j]))),paste0("x_",setdiff(colnames(G),c("Region","phase")))),
    setNames(as.data.frame(G[j,,drop=FALSE]),paste0("s_",colnames(G))))
  wgz(cbind(tier=tier,pts),file.path(OUT_DIR,sprintf("explain_%s_points.csv.gz",tier)))
  # Region x depth SHAP of depth + Region together: the tier's own "typical curve" component, for a look at shape
  wcsv(cbind(tier=tier,T$grid,chosen=T$grid$max_depth==T$best$max_depth,mean_rounds=T$rounds,q_rounds=T$qrounds),file.path(OUT_DIR,sprintf("explain_%s_tuning.csv",tier)))
  say("Mean |SHAP| (log-ratio units) by covariate, all rows and by Ocean:");print(st[,setdiff(names(st),"tier")],row.names=FALSE,digits=3)
  say("EXPLAIN DONE",tier);quit(save="no")
}

# ---------------------------------------------------------------- one B refit (r17.R code), row predictions
if(MODE=="b") {
  task<-as.integer(env("SLURM_ARRAY_TASK_ID",env("B_TASK","0")));sc<-SCHEMES[task%/%K+1];fold<-task%%K+1;tag<-sprintf("B_%s_f%d",sc,fold)
  m<-Filter(function(x)x$id=="B",models)[[1]]
  fo<-make_folds(pool,K,SEED[[sc]],sc);ho<-fo$fold[fo$unit]==fold;train<-pool[!ho,];hold<-pool[ho,]
  say(sprintf("task %d = model B, %s folds, fold %d: training %d casts, held out %d casts",task,sc,fold,length(unique(train$cast_g)),length(unique(hold$cast_g))))
  train<-factorize(train,train);hold<-factorize(hold,train)
  t0<-proc.time()[["elapsed"]];F<-fit_model(m,train);secs<-proc.time()[["elapsed"]]-t0;say(sprintf("fitted B in %.1f min, rho %.3f",secs/60,F$rho))
  # held-out rows as new casts (date and cast effects new, integrated out): Gaussian predictive on the log scale
  p<-parts(F,m,hold,train,"new");s<-sqrt(revar(p)+p$sigma^2)
  pr<-data.frame(mean=p$mu);for(j in seq_along(QA))pr[[sprintf("q%02d",round(100*QA[j]))]]<-p$mu+s*qnorm(QA[j])
  for(n in names(LEV)){l<-LEV[[n]];pr[[paste0(n,"lo")]]<-p$mu+s*qnorm(l[1]);pr[[paste0(n,"hi")]]<-p$mu+s*qnorm(l[2])}
  wgz(row_out("B",sc,fold,hold,pr),file.path(FD,paste0(tag,"_rows.csv.gz")))
  e<-hold$log_ratio-p$mu
  sm<-data.frame(model="B",scheme=sc,fold=fold,features=4,columns=NA,max_depth=NA,rounds=NA,q_rounds=NA,fit_min=round(secs/60,1),rmse=sqrt(mean(e^2)),
    cov90_raw=mean(hold$log_ratio>pr$c90lo&hold$log_ratio<pr$c90hi),cov90_cqr=NA)
  wcsv(sm,file.path(FD,paste0(tag,"_summary.csv")));print(sm,row.names=FALSE);say("B DONE",tag);quit(save="no")
}

# ---------------------------------------------------------------- combine: B vs the tree tiers
if(MODE=="combine") {
  # read and stack all files of one kind (columns missing in a file are filled with NA, so a rerun task with a newer
  # script version still stacks)
  rd<-function(pat){f<-list.files(FD,pat,full.names=TRUE);if(!length(f))return(NULL);L<-lapply(f,read.csv,stringsAsFactors=FALSE)
    cn<-unique(unlist(lapply(L,names)));do.call(rbind,lapply(L,function(x){for(v in setdiff(cn,names(x)))x[[v]]<-NA;x[,cn]}))}
  sm<-rd("_summary\\.csv$");if(is.null(sm)){say("no finished fits yet");quit(save="no")}
  nexp<-(length(TIERS)+1)*length(SCHEMES)*K
  say(sprintf("%d of %d cross-validation fits finished (B + %d tiers x %d schemes x %d folds)",nrow(sm),nexp,length(TIERS),length(SCHEMES),K))
  sm<-sm[order(sm$scheme,sm$fold,match(sm$model,c("B",TIERS))),]
  print(data.frame(scheme=sm$scheme,fold=sm$fold,model=sm$model,max_depth=sm$max_depth,rounds=sm$rounds,q_rounds=sm$q_rounds,fit_min=sm$fit_min,
    rmse=round(sm$rmse,4),cov90_raw=round(sm$cov90_raw,3),cov90_cqr=round(sm$cov90_cqr,3)),row.names=FALSE)
  rows<-rd("_rows\\.csv\\.gz$");MOD<-intersect(c("B",TIERS),unique(rows$model))
  qn<-sprintf("q%02d",round(100*QA))
  # Pointwise metrics of a set of rows (one model). Pinball loss averaged over the 7 quantile levels: lower = better
  # (a proper scoring rule for quantiles; 2 x its mean over many levels approximates the CRPS).
  pin<-function(x){L<-sapply(seq_along(QA),function(j){u<-x$y-x[[qn[j]]];pmax(QA[j]*u,(QA[j]-1)*u)});mean(L)}
  cov<-function(x,lo,hi)mean(x$y>x[[lo]]&x$y<x[[hi]])
  met<-function(x){e<-x$y-x$mean;data.frame(rows=nrow(x),casts=length(unique(x$cast_g)),rmse=sqrt(mean(e^2)),mae=mean(abs(e)),bias=mean(-e),
    pinball=pin(x),cov50=cov(x,"c50lo","c50hi"),cov80=cov(x,"c80lo","c80hi"),cov90=cov(x,"c90lo","c90hi"),cov90_raw=cov(x,"q05","q95"),width90=mean(x$c90hi-x$c90lo))}
  rnd<-function(z){for(v in names(z))if(is.numeric(z[[v]]))z[[v]]<-round(z[[v]],if(v%in%c("rows","casts"))0 else 4);z}
  wide<-function(t,v){w<-tapply(t[[v]],list(t$Region,factor(t$model,levels=MOD)),function(z)z[1]);w<-round(w,if(v=="bias")3 else 4);noquote(format(w))}
  # Per-cast DCM: peak ratio, peak depth, FWHM, integrated excess of the observed profile vs the predicted mean
  # profile (log ratio), casts with 10-150 m covered (good_cast), both smoothed +-2 m (dcm_metrics of r17.R).
  cast_dcm<-function(x){x<-x[order(x$cast_g,x$depth),];do.call(rbind,lapply(split(seq_len(nrow(x)),x$cast_g),function(i){dep<-x$depth[i];if(!good_cast(dep))return(NULL)
    o<-dcm_metrics(x$y[i],dep);p<-dcm_metrics(x$mean[i],dep)
    data.frame(cast_g=x$cast_g[i[1]],cruise_g=x$cruise_g[i[1]],Region=x$Region[i[1]],Ocean=x$Ocean[i[1]],obs_peak=o$peak,pred_peak=p$peak,obs_depth=o$depth,pred_depth=p$depth,
      obs_excess=o$excess,pred_excess=p$excess,stringsAsFactors=FALSE)}))}
  all_tab<-list();all_cast<-list()
  for(sc in intersect(SCHEMES,unique(rows$scheme))) {
    x<-rows[rows$scheme==sc,];mods<-intersect(MOD,unique(x$model))
    # paired: only casts that every model has scored (folds still running are left out of all models alike)
    have<-tapply(x$model,x$cast_g,function(z)length(unique(z)));keep<-names(have)[have==length(mods)];x<-x[x$cast_g%in%keep,]
    say(sprintf("=================== %s folds (%s): %d casts scored by all of %s",sc,if(sc=="date")"other dates of the same cruise in training" else "whole cruise visits held out where a Region has >= 2",
      length(keep),paste(mods,collapse=", ")))
    say("Rows, all Regions: RMSE / MAE / bias of the log ratio (bias > 0 = predicted too high), pinball (lower = better), interval coverage (trees: CQR; cov90_raw = trees' quantiles before CQR) and mean 90% width:")
    t0<-do.call(rbind,lapply(mods,function(m)cbind(model=m,met(x[x$model==m,]))));print(rnd(t0),row.names=FALSE)
    tr<-do.call(rbind,lapply(split(x,list(x$Region,x$model),drop=TRUE),function(z)cbind(Region=z$Region[1],model=z$model[1],met(z))))
    tr$scheme<-sc;all_tab[[sc]]<-tr
    say("RMSE by Region:");print(wide(tr,"rmse"));say("Bias by Region (predicted - observed mean log ratio):");print(wide(tr,"bias"))
    say("Pinball loss by Region:");print(wide(tr,"pinball"));say("90% coverage by Region (target 0.90):");print(wide(tr,"cov90"))
    # Paired change in mean squared error, row-weighted, with a standard error from casts as the independent units
    # (rows within a cast are strongly correlated, so a row-level se would be far too small).
    pair<-function(a,b,z){w<-merge(z[z$model==a,c("cast_g","depth","y","mean","Ocean")],z[z$model==b,c("cast_g","depth","mean")],by=c("cast_g","depth"),suffixes=c("_a","_b"))
      s<-tapply((w$y-w$mean_a)^2-(w$y-w$mean_b)^2,w$cast_g,sum);N<-nrow(w);mb<-mean((w$y-w$mean_b)^2)
      c(dMSE=sum(s)/N,se=sd(s)*sqrt(length(s))/N,pct_rmse=100*(sqrt(mb+sum(s)/N)/sqrt(mb)-1))}
    cmp<-list();for(m in setdiff(mods,"B"))cmp[[length(cmp)+1]]<-c(m,"B");tt<-setdiff(mods,"B");if(length(tt)>1)for(j in 2:length(tt))cmp[[length(cmp)+1]]<-c(tt[j],tt[j-1])
    say("Paired comparisons (same rows): change in MSE of the log ratio (negative = first model better), se over casts, and % change in RMSE; all Regions / Pacific / Red Sea:")
    pc<-do.call(rbind,lapply(cmp,function(p){r<-lapply(list(all=x,Pacific=x[x$Ocean=="Pacific",],RedSea=x[x$Ocean=="RedSea",]),function(z)if(nrow(z))pair(p[1],p[2],z) else c(NA,NA,NA))
      data.frame(comparison=paste(p[1],"-",p[2]),all=sprintf("%+.4f (%.4f) %+.1f%%",r$all[1],r$all[2],r$all[3]),Pacific=sprintf("%+.4f (%.4f) %+.1f%%",r$Pacific[1],r$Pacific[2],r$Pacific[3]),
        RedSea=sprintf("%+.4f (%.4f) %+.1f%%",r$RedSea[1],r$RedSea[2],r$RedSea[3]),stringsAsFactors=FALSE)}));print(pc,row.names=FALSE)
    say("RMSE by Ocean and depth band:")
    bl<-c(0,10,20,40,60,80,100,120,151);x$band<-cut(x$depth,bl,labels=sprintf("%d-%d m",bl[-length(bl)]+1,bl[-1]))
    bt<-tapply(x$y-x$mean,list(factor(paste(x$Ocean,x$band),levels=as.vector(t(outer(sort(unique(x$Ocean)),levels(x$band),paste)))),factor(x$model,levels=mods)),function(e)sqrt(mean(e^2)))
    print(noquote(format(round(bt[rowSums(is.finite(bt))>0,,drop=FALSE],3))))
    # DCM of each held-out cast
    cd<-do.call(rbind,lapply(mods,function(m)cbind(model=m,cast_dcm(x[x$model==m,]))));cd$scheme<-sc;all_cast[[sc]]<-cd
    say("Per-cast DCM from the predicted mean profile vs the observed profile, by Region: RMSE of log(pred / obs peak), median pred/obs peak ratio, mean |depth error| (m), median |excess error| (m):")
    ct<-do.call(rbind,lapply(split(cd,list(cd$Region,cd$model),drop=TRUE),function(z)data.frame(Region=z$Region[1],model=z$model[1],casts=nrow(z),
      lpeak_rmse=sqrt(mean(log(z$pred_peak/z$obs_peak)^2)),peak_ratio=median(z$pred_peak/z$obs_peak),depth_mae=mean(abs(z$pred_depth-z$obs_depth)),
      excess_mae=median(abs(z$pred_excess-z$obs_excess)),stringsAsFactors=FALSE)))
    ct<-ct[order(ct$Region,match(ct$model,mods)),];print(rnd(ct),row.names=FALSE)
    say("Per cruise visit (Pacific; Red Sea Regions are one 2011 cruise each): observed median cast peak vs each model's median predicted peak:")
    pv<-cd[cd$Ocean=="Pacific",]
    if(nrow(pv)){cv<-do.call(rbind,lapply(split(pv,pv$cruise_g),function(z){o<-z[z$model==mods[1],];r<-data.frame(cruise=z$cruise_g[1],casts=nrow(o),obs=round(median(o$obs_peak),2))
      for(m in mods)r[[m]]<-round(median(z$pred_peak[z$model==m]),2);r}));print(cv[order(cv$cruise),],row.names=FALSE)}
  }
  tab<-do.call(rbind,all_tab);cst<-do.call(rbind,all_cast)
  wcsv(tab,file.path(OUT_DIR,"trees_metrics_by_region.csv"));wcsv(cst,file.path(OUT_DIR,"trees_cast_dcm.csv"))
  # SHAP on the held-out rows of every fold, mean over folds
  sh<-rd("_shap\\.csv$")
  if(!is.null(sh)){for(sc in unique(sh$scheme))for(t in intersect(TIERS,unique(sh$tier))){z<-sh[sh$scheme==sc&sh$tier==t,];oc<-intersect(c("all","Pacific","RedSea","has_Pacific","has_RedSea"),names(z))
    a<-aggregate(z[,oc],list(feature=z$feature),mean);a<-a[order(-a$all),];a$folds<-as.numeric(table(z$feature)[a$feature])
    say(sprintf("Mean |SHAP| on held-out rows, %s folds, tier %s (mean over %d folds; log-ratio units; has_ = share of rows with a value, a covariate absent in an Ocean acts there as an Ocean flag), top 12:",sc,t,max(a$folds)));print(head(rnd(a),12),row.names=FALSE)}}
  # full-data explanation fits
  for(t in TIERS){f<-file.path(OUT_DIR,sprintf("explain_%s_importance.csv",t));if(file.exists(f)){a<-read.csv(f,stringsAsFactors=FALSE)
    say(sprintf("Full-data fit, tier %s: mean |SHAP| (and xgboost gain share), top 12:",t));print(head(rnd(a[,setdiff(names(a),"tier")]),12),row.names=FALSE)}}
  # ---------------------------------------------------------------- plots
  if(have_gg) {
    library(ggplot2);pd<-file.path(OUT_DIR,"plots");dir.create(pd,showWarnings=FALSE)
    tab$model<-factor(tab$model,levels=MOD)
    g<-ggplot(tab,aes(x=rmse,y=Region,colour=model,shape=model))+geom_point(size=2.4)+facet_wrap(~scheme)+theme_minimal(base_size=11)+
      labs(x="RMSE of log(chl / surface), held-out rows",y=NULL,title="B vs boosted trees by covariate tier",
        subtitle="T0 = B's covariates; T1 + physics; T2 + time/place; T3 + surface chl; T4 + DO")
    ggsave(file.path(pd,"trees_rmse_by_region.png"),g,width=10,height=5.5,dpi=110,bg="white")
    cst$model<-factor(cst$model,levels=MOD)
    g<-ggplot(cst,aes(x=obs_peak,y=pred_peak,colour=Ocean))+geom_abline(slope=1,intercept=0,colour="grey50")+geom_point(size=0.6,alpha=0.6)+
      facet_grid(scheme~model)+scale_x_log10()+scale_y_log10()+theme_minimal(base_size=10)+
      labs(x="Observed cast peak (chl / surface)",y="Predicted peak (mean profile)",title="Per-cast DCM peak, held-out casts")
    ggsave(file.path(pd,"trees_peak_pred_vs_obs.png"),g,width=14,height=6,dpi=110,bg="white")
    for(t in TIERS){f<-file.path(OUT_DIR,sprintf("explain_%s_importance.csv",t));if(!file.exists(f))next
      a<-read.csv(f,stringsAsFactors=FALSE);oc<-intersect(c("all","Pacific","RedSea"),names(a))
      l<-do.call(rbind,lapply(oc,function(o)data.frame(feature=a$feature,set=o,v=a[[o]])));l$feature<-factor(l$feature,levels=rev(a$feature))
      g<-ggplot(l,aes(x=v,y=feature))+geom_col(fill="#4575b4")+facet_wrap(~set,nrow=1)+theme_minimal(base_size=11)+
        labs(x="mean |SHAP| (log-ratio units)",y=NULL,title=sprintf("Tier %s, fit on all casts: covariate importance",t))
      ggsave(file.path(pd,sprintf("explain_%s_importance.png",t)),g,width=11,height=1.2+0.28*nrow(a),dpi=110,bg="white")
      pf<-file.path(OUT_DIR,sprintf("explain_%s_points.csv.gz",t));if(!file.exists(pf))next
      p<-read.csv(pf,stringsAsFactors=FALSE);top<-head(setdiff(a$feature,c("Region","phase")),9)
      l<-do.call(rbind,lapply(top,function(v)if(paste0("x_",v)%in%names(p))data.frame(feature=v,x=p[[paste0("x_",v)]],shap=p[[paste0("s_",v)]],Ocean=p$Ocean,Region=p$Region)))
      l<-l[is.finite(l$x),];l$feature<-factor(l$feature,levels=top)   # a covariate absent in an Ocean has no x there
      g<-ggplot(l,aes(x=x,y=shap,colour=Ocean))+geom_hline(yintercept=0,colour="grey60")+geom_point(size=0.4,alpha=0.35)+facet_wrap(~feature,scales="free_x")+
        theme_minimal(base_size=10)+labs(x="covariate value",y="SHAP (contribution to the log ratio)",title=sprintf("Tier %s: SHAP dependence of the 9 most important covariates (after Region)",t))
      ggsave(file.path(pd,sprintf("explain_%s_dependence.png",t)),g,width=12,height=9,dpi=110,bg="white")}
  }
  say("Files: trees_metrics_by_region.csv, trees_cast_dcm.csv, explain_<tier>_*.csv, plots/trees_*.png, plots/explain_*.png in",OUT_DIR)
  say("COMBINE DONE")
}

# =====================================================================================================================
# ---------------------------------------------------------------- drop-one / add-one covariate test (75_trees_ablation.sh)
# Everything above is trees.R of 73_trees.sh unchanged (its MODE blocks do nothing for MODE ablate / ablate_combine).
#
# Why: importance scores (gain, SHAP) share credit among correlated covariates (dT, MLD, stratification, temperature
# are all one water column; Strobl et al. 2008, BMC Bioinformatics 9:307), so they cannot show that a covariate ADDS
# skill. The test here measures skill directly, on the same folds as rounds 17 and 73:
#   drop-one  start from ALL candidate drivers (FULL = tier T3: B's covariates + physics + time/place + surface chl;
#             DO is left out as a co-response) and remove one covariate group at a time. A large loss = the group
#             holds signal that no other covariate carries.
#   add-one   start from B's covariates (T0) and add one group at a time. A gain = the group adds signal beyond
#             Region, depth, dT and distance (e.g. "MLD adds nothing once dT is in", round 15, tested model-free).
# Mean models only (squared error, max_depth from the inner hold-out as in 73), no quantile models or SHAP, so each
# task takes minutes. Scores: paired change in MSE / RMSE of the log ratio over the same held-out rows, se over casts,
# all / Pacific / Red Sea, by scheme (date folds, cruise folds), and per Region.
# =====================================================================================================================
AB_GROUPS<-list(
  distance=c("ldist"),
  dT=c("dT"),
  temperature=c("temp_surface","temp"),
  MLD=c("mld","depth_mld"),
  stratification=c("strat_T","z_thermo","depth_thermo","strat_max","dT150"),
  salinity_N2=c("sal_surface","dS","N2","z_pyc","depth_pyc","N2_max"),       # Pacific casts only
  ENSO=c("enso_num","phase"),
  season_year=c("year","doy_sin","doy_cos"),
  location=c("lat","lon"),
  surface_chl=c("lchl_surface"))
AB_FULL<-tier_feats("T3")
# Variants: "FULL", "T0", "FULL - <group>" for every group, "T0 + <group>" for every group not already in T0.
ab_variants<-function(){v<-list(FULL=AB_FULL,T0=tier_feats("T0"))
  for(g in names(AB_GROUPS))v[[paste0("FULL-",g)]]<-setdiff(AB_FULL,AB_GROUPS[[g]])
  for(g in names(AB_GROUPS))if(!all(AB_GROUPS[[g]]%in%tier_feats("T0")))v[[paste0("T0+",g)]]<-c(tier_feats("T0"),AB_GROUPS[[g]])
  v}
AB<-ab_variants()

if(MODE=="ablate") {
  suppressMessages(library(xgboost))
  P<-pool_of();pool<-P$d;REGS<-sort(unique(as.character(pool$Region)))
  ex<-raw_extras(CTD_INPUT);pool<-add_tree_features(pool,ex);LV<-list(Region=REGS,phase=sort(unique(as.character(pool$phase))))
  task<-as.integer(env("SLURM_ARRAY_TASK_ID",env("AB_TASK","0")));nv<-length(AB)
  vi<-task%/%(length(SCHEMES)*K)+1;sc<-SCHEMES[(task%/%K)%%length(SCHEMES)+1];fold<-task%%K+1
  if(vi>nv)stop("task ",task," is beyond the last variant (",nv," variants x ",length(SCHEMES)," schemes x ",K," folds)")
  vn<-names(AB)[vi];feats<-AB[[vi]];tag<-sprintf("ab%02d_%s_f%d",vi,sc,fold)
  fo<-make_folds(pool,K,SEED[[sc]],sc);ho<-fo$fold[fo$unit]==fold;train<-pool[!ho,];hold<-pool[ho,]
  say(sprintf("task %d = variant %s (%d covariates), %s folds, fold %d: training %d casts, held out %d casts",task,vn,length(feats),sc,fold,
    length(unique(train$cast_g)),length(unique(hold$cast_g))))
  # mean model exactly as fit_tier() of 73: inner hold-out (inner fold 1 of make_folds, same seed) for max_depth and
  # rounds, then refit on all training rows with 1.1 x the best rounds
  fi<-make_folds(train,K,SEED[[sc]]+100*fold,sc);iv<-fi$fold[fi$unit]==1
  X<-design(train,feats,LV);y<-train$log_ratio;dA<-dmat(X[!iv,,drop=FALSE],y[!iv],NTHREADS);dV<-dmat(X[iv,,drop=FALSE],y[iv],NTHREADS)
  t0<-proc.time()[["elapsed"]]
  grid<-do.call(rbind,lapply(XGB_DEPTHS,function(md){b<-xgb_train(xgb_params(md,NTHREADS,extra=list(eval_metric="rmse")),dA,XGB_MAXROUNDS,dV);bb<-xgb_best(b)
    data.frame(max_depth=md,rounds=bb$iter,val_rmse=bb$score)}))
  g<-grid[which.min(grid$val_rmse),];nr<-max(10L,as.integer(ceiling(1.1*g$rounds)))
  fit<-xgb_train(xgb_params(g$max_depth,NTHREADS),dmat(X,y,NTHREADS),nr);secs<-proc.time()[["elapsed"]]-t0
  mu<-predict(fit,dmat(design(hold,feats,LV),nth=NTHREADS))
  wgz(data.frame(variant=vn,scheme=sc,fold=fold,cast_g=hold$cast_g,Region=as.character(hold$Region),Ocean=as.character(hold$Ocean),depth=hold$depth,
    y=hold$log_ratio,mean=mu,stringsAsFactors=FALSE),file.path(FD,paste0(tag,"_rows.csv.gz")))
  sm<-data.frame(variant=vn,scheme=sc,fold=fold,covariates=length(feats),max_depth=g$max_depth,rounds=nr,fit_min=round(secs/60,1),rmse=sqrt(mean((hold$log_ratio-mu)^2)))
  wcsv(sm,file.path(FD,paste0(tag,"_summary.csv")));print(sm,row.names=FALSE);say("ABLATE DONE",tag);quit(save="no")
}

if(MODE=="ablate_combine") {
  rd<-function(pat){f<-list.files(FD,pat,full.names=TRUE);if(!length(f))return(NULL);do.call(rbind,lapply(f,read.csv,stringsAsFactors=FALSE))}
  sm<-rd("^ab.*_summary\\.csv$");if(is.null(sm)){say("no finished fits yet");quit(save="no")}
  say(sprintf("%d of %d fits finished (%d variants x %d schemes x %d folds)",nrow(sm),length(AB)*length(SCHEMES)*K,length(AB),length(SCHEMES),K))
  say("Variants:");for(v in names(AB))say(sprintf("  %-22s %2d covariates",v,length(AB[[v]])))
  rows<-rd("^ab.*_rows\\.csv\\.gz$")
  # Paired change in MSE of variant a vs reference b on the same held-out rows; se from casts as independent units.
  pair<-function(a,b,z){w<-merge(z[z$variant==a,c("cast_g","depth","y","mean")],z[z$variant==b,c("cast_g","depth","mean")],by=c("cast_g","depth"),suffixes=c("_a","_b"))
    if(!nrow(w))return(c(NA,NA,NA,NA));s<-tapply((w$y-w$mean_a)^2-(w$y-w$mean_b)^2,w$cast_g,sum);N<-nrow(w);mb<-mean((w$y-w$mean_b)^2)
    c(dMSE=sum(s)/N,se=sd(s)*sqrt(length(s))/N,pct=100*(sqrt(mb+sum(s)/N)/sqrt(mb)-1),z=(sum(s)/N)/(sd(s)*sqrt(length(s))/N))}
  fmt<-function(r)if(!is.finite(r[1]))"NA" else sprintf("%+.1f%% (%+.4f, z %+.1f)",r[3],r[1],r[4])
  out<-list()
  for(sc in intersect(SCHEMES,unique(rows$scheme))) {
    x<-rows[rows$scheme==sc,];have<-tapply(x$variant,x$cast_g,function(z)length(unique(z)));keep<-names(have)[have==max(have)];x<-x[x$cast_g%in%keep,]
    say(sprintf("=================== %s folds: %d casts scored by all %d finished variants",sc,length(keep),max(have)))
    say("RMSE of the log ratio by variant (all / Pacific / Red Sea):")
    r0<-do.call(rbind,lapply(intersect(names(AB),unique(x$variant)),function(v){z<-x[x$variant==v,];e<-z$y-z$mean
      data.frame(variant=v,all=sqrt(mean(e^2)),Pacific=sqrt(mean(e[z$Ocean=="Pacific"]^2)),RedSea=sqrt(mean(e[z$Ocean=="RedSea"]^2)))}));print(transform(r0,all=round(all,4),Pacific=round(Pacific,4),RedSea=round(RedSea,4)),row.names=FALSE)
    for(kind in c("drop","add")) {
      ref<-if(kind=="drop")"FULL" else "T0";vs<-grep(if(kind=="drop")"^FULL-" else "^T0\\+",intersect(names(AB),unique(x$variant)),value=TRUE)
      if(!length(vs)||!ref%in%x$variant)next
      say(if(kind=="drop")"DROP-ONE from FULL: % change in RMSE when the group is removed (> 0 = the group holds signal no other covariate carries), dMSE, z = dMSE / se over casts:"
          else "ADD-ONE to T0 (B's covariates): % change in RMSE when the group is added (< 0 = the group adds signal beyond Region, depth, dT, distance):")
      t<-do.call(rbind,lapply(vs,function(v){p<-lapply(list(all=x,Pacific=x[x$Ocean=="Pacific",],RedSea=x[x$Ocean=="RedSea",]),function(z)pair(v,ref,z))
        data.frame(variant=v,all=fmt(p$all),Pacific=fmt(p$Pacific),RedSea=fmt(p$RedSea),pct_all=p$all[3],z_all=p$all[4],stringsAsFactors=FALSE)}))
      t<-t[order(if(kind=="drop")-t$pct_all else t$pct_all),];print(t[,c("variant","all","Pacific","RedSea")],row.names=FALSE)
      out[[paste(sc,kind)]]<-cbind(scheme=sc,kind=kind,reference=ref,t)
      say(sprintf("%% change in RMSE by Region (%s):",if(kind=="drop")"drop-one, vs FULL" else "add-one, vs T0"))
      rg<-sort(unique(x$Region));m<-sapply(vs,function(v)sapply(rg,function(r)pair(v,ref,x[x$Region==r,])[3]));m<-matrix(m,nrow=length(rg),dimnames=list(rg,vs))
      print(noquote(format(round(m,1))))
    }
  }
  if(length(out))wcsv(do.call(rbind,out),file.path(OUT_DIR,"ablation_results.csv"))
  say("ABLATE COMBINE DONE")
}
EOF_R
(cd "$run" && md5sum -c --quiet) <<'SUMS' || { echo "embedded ablate.R corrupted (bad download/upload?); nothing submitted"; exit 1; }
011c80c23b1f7d4c6972460a6c7811b2  ablate.R
SUMS
source "$run/ibex_environment.sh" >/dev/null 2>&1

# ---------------------------------------------------------------- xgboost: install into the project R library if missing
# The library is the first .libPaths() entry of the R module (here /ibex/user/meleg/DCM_MODEL/software/R-4.5, where
# priorsense went on 5 Dec). Sources of xgboost and any missing dependency are downloaded on the login node into a
# local CRAN-like folder; the compile and install run in a short srun job, so they do not depend on internet access
# from compute nodes.
lib=$(Rscript --vanilla -e 'cat(.libPaths()[1])')
have=$(Rscript --vanilla -e 'cat(if(requireNamespace("xgboost",quietly=TRUE))as.character(packageVersion("xgboost")) else "no")')
if [ "$have" != no ] && [ "${FORCE_XGB:-0}" != 1 ]; then
  echo "xgboost $have already installed"
else
  pk="$root/software/src_pkgs_xgboost"; mkdir -p "$pk/src/contrib"
  echo; echo "=== downloading xgboost sources (and missing dependencies) to $pk"
  Rscript --vanilla -e 'r<-"https://cloud.r-project.org";ap<-available.packages(repos=r,type="source")
    need<-c(tools::package_dependencies("xgboost",db=ap,recursive=TRUE)[[1]],"xgboost")
    need<-c(intersect(setdiff(need,c(rownames(installed.packages()),"xgboost")),rownames(ap)),"xgboost")
    cat("to install:",need,"\n");download.packages(need,destdir="'"$pk"'/src/contrib",repos=r,type="source")
    tools::write_PACKAGES("'"$pk"'/src/contrib",type="source")'
  echo "=== compiling and installing xgboost (srun, 4 CPUs, up to 1 h)"
  srun -p batch -c 4 --mem=16G --time=01:00:00 -J dcm-trees-inst bash -c "source $run/ibex_environment.sh >/dev/null 2>&1; MAKEFLAGS=-j4 Rscript --vanilla -e 'install.packages(\"xgboost\",repos=\"file://$pk\",type=\"source\",Ncpus=4);cat(\"xgboost\",as.character(packageVersion(\"xgboost\")),\"installed\n\")'" 2>&1 | tail -20
  [ -d "$lib/xgboost" ] || { echo "XGBOOST INSTALL FAILED: nothing submitted. Paste this output to Claude."; exit 2; }
fi

# ---------------------------------------------------------------- Slurm scripts
common="export DATA_DIR=$data CTD_INPUT=$ctd OUT_DIR=$run/results CV_K=$K"
cat > "$run/run_ablate.slurm" <<EOF_SLURM
#!/bin/bash
#SBATCH --job-name=dcm-trees-ab
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=06:00:00
#SBATCH --array=0-$((nab-1))
#SBATCH --output=$run/ab_%a_%A.log
source $run/ibex_environment.sh
$common MODE=ablate NTHREADS=8
Rscript --vanilla $run/ablate.R
EOF_SLURM
cat > "$run/run_ablate_combine.slurm" <<EOF_SLURM
#!/bin/bash
#SBATCH --job-name=dcm-trees-abc
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --output=$run/ablate_combine_%j.log
source $run/ibex_environment.sh
$common MODE=ablate_combine NTHREADS=2
Rscript --vanilla $run/ablate.R
EOF_SLURM

# ---------------------------------------------------------------- audit (srun; nothing fitted) and fold check
echo; echo "=== audit: covariates, fold check (srun, 2 CPUs, up to 30 min; nothing is fitted)"
if ! srun -p batch -c 2 --mem=48G --time=00:30:00 -J dcm-trees-audit bash -c "source $run/ibex_environment.sh >/dev/null 2>&1; $common MODE=audit NTHREADS=2; Rscript --vanilla $run/ablate.R" 2>&1 | tee "$run/audit.log"; then
  echo "AUDIT FAILED: nothing submitted. Paste this output to Claude."; exit 3
fi
grep -q "AUDIT OK" "$run/audit.log" || { echo "AUDIT FAILED: nothing submitted. Paste this output to Claude."; exit 3; }
r17=$(cat logs/latest_round17_run.txt 2>/dev/null || true)
if [ -n "$r17" ] && [ -f "$r17/r17_audit.log" ]; then
  a=$(grep "Fold check" "$run/audit.log" | sed 's/^.*Fold check, \([a-z]*\) scheme.*held-out casts/\1 held-out casts/')
  b=$(grep "Fold check" "$r17/r17_audit.log" | sed 's/^.*Fold check, \([a-z]*\) scheme.*held-out casts/\1 held-out casts/')
  if [ "$a" = "$b" ]; then echo "Fold check: identical to the round 17 audit ($r17)"
  else echo "FOLDS DIFFER from round 17 ($r17/r17_audit.log): nothing submitted. Paste this output to Claude."; echo "ablate: $a"; echo "r17:    $b"; exit 4; fi
else echo "WARNING: no round 17 audit log found, folds not compared"; fi
echo "$run" > logs/latest_trees_ablate_run.txt
[ "${DRY_ONLY:-0}" = 1 ] && { echo "DRY_ONLY=1: nothing submitted"; exit 0; }

# ---------------------------------------------------------------- submit
echo; echo "=== submitting $nab fits and the combine step"
arr=$(sbatch --parsable "$run/run_ablate.slurm")
sbatch --dependency=afterany:$arr "$run/run_ablate_combine.slurm"
sleep 3; squeue -u "${USER:-$(whoami)}" -n dcm-trees-ab,dcm-trees-abc -o "%.18i %.14j %.9T %.10M %.6C %R" | head -8 || true
echo "=== END. Progress: bash 76_trees_ablation_status.sh"
