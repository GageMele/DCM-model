#!/bin/bash
# Round 26 (mgcv): the cast random effect back in. 8 models: RR-R and RR-YR, each without a cast effect and with an
# anchored cast offset with one SD (C1), SD by Ocean (CO) or SD by Region (CR). Same 5 date folds as rounds 17-25 and the
# in-sample yardstick from full-data fits. Nothing runs on the login node: the audit runs via srun on a compute node,
# then two Slurm arrays (40 fold fits and 8 full-data fits; 16 CPUs, 128 GB, up to 12 h each, expect minutes) and two
# summary jobs. Writes only to round26/<new run>.
set -euo pipefail
root=/ibex/user/meleg/DCM_MODEL
cd "$root"
src=$(cat logs/latest_family20_experiment.txt)
data=$(readlink -f "$src/data")
ctd=${CTD_INPUT:-$root/data/raw/CTD_NOAA_WHOI_KAUST.csv}
[ -f "$ctd" ] || ctd=$(find "$root" -maxdepth 4 -name 'CTD_NOAA_WHOI_KAUST.csv' 2>/dev/null | head -1 || true)
[ -n "$ctd" ] && [ -f "$ctd" ] || { echo "raw CTD csv not found; nothing created"; exit 1; }
[ -f "$data/primary_p100_all.rds" ] || { echo "missing $data/primary_p100_all.rds; nothing created"; exit 1; }
K=5; last=$((8*K-1))
run="$root/round26/run_$(date -u +%Y%m%dT%H%M%SZ)"
mkdir -p "$run/results"
echo; echo "data:     $data"; echo "raw CTD:  $ctd"; echo "run dir:  $run"
cp "$src/ibex_environment.sh" "$run/ibex_environment.sh"
cat > "$run/r26.R" <<'EOF_R'
#!/usr/bin/env Rscript
# Round 26 (mgcv, 15 Dec 2026): CAST RANDOM EFFECT BACK IN. The simple models (rounds 23-25) dropped the per-cast effect
# together with the bumps; it was never tested on its own. Gage asked to add it back, on its own or nested in Region or
# Ocean (each cast belongs to one Region and one date, so the nesting only changes how many SDs there are). The cast
# term is an anchored random offset like the date offset (0 at 10 m, full from 30 m), on top of RR-R and RR-YR:
#   -C1  one cast offset, one SD for all casts
#   -CO  one cast offset, SD by Ocean (Pacific, Red Sea)
#   -CR  one cast offset, SD by Region
# Casts on the same date share the date offset; the cast offset is how far each cast sits from its date. Predictions
# for a new cast on a new date integrate out both (in-sample yardstick); held-out casts in the date folds are new casts.
# The cast term should mainly widen the spread of individual cast peaks (cast-peak cov80; simple models ~0.60, B 0.70).
# Same 5 date folds as rounds 17-25 and the in-sample yardstick from full-data fits.
# The rest of this file is round 25's code (round 24's, 23's, 21's); its notes follow.
# Round 25 (mgcv, 14 Dec 2026): ENSO AND YEAR RANDOM EFFECTS. Gage dropped the depth-varying date SD (too hard to
# explain) and keeps RR-R: Region depth curves, dT and distance by Region, one anchored random offset per date with its
# SD by Region, spread (residual SD by Region x depth), AR(1) in cast. He asked to add ENSO state and / or year as
# random effects. All extra terms are anchored random offsets like the date offset (0 at 10 m, full from 30 m):
#   E   ENSO phase (El Nino / La Nina / Neutral), one offset per phase shared by all Regions
#   ER  Region x ENSO phase, one offset per combination
#   Y   sampling year, one offset per year shared by all Regions
#   YR  Region x year, one offset per combination (close to a cruise effect: most Regions have 1-3 sampling years)
#   EY  E + Y;  ERYR  ER + YR
# Dates are nested in year and in ENSO phase, so these terms can only explain what dates in the same year / phase
# share. "New cast on a new date" predictions keep the fitted year / ENSO level when it is in the data (in-sample
# yardstick) and integrate it out when it is not. Typical curves set all random effects to zero. The audit prints
# casts by Region x year and Region x ENSO phase, so the confounding is visible. Same 5 date folds as rounds 17-24.
# The rest of this file is round 24's code (round 23's, round 21's); its notes follow.
# Round 24 (mgcv, 14 Dec 2026): DEPTH-VARYING DATE SD. Round 23 picked simple no-bump models (Region depth curves, dT,
# distance, one anchored random offset per date with its SD by Region, spread, AR(1) in cast). Their weak spots vs B:
# Pacific P(> 1.5x) at 20-60 m too high and cast-peak intervals too narrow, likely because one date offset has the same
# SD at every depth below 30 m. Gage wants RR-R (dT and distance by Region) unless there is a good reason not to, and a
# comparison of RR-R, RO-R and OO-R, each with a depth-varying date SD. Grid of 9 = covariates x date term:
#   covariates RR = dT and distance by Region | RO = dT by Region, distance by Ocean | OO = both by Ocean (as round 23)
#   date       R = anchored offset a(d) * u_t (round 23)
#              T = offset + tilt a(d) * (u_t + v_t * (d - 80)/50), v_t its own SD by Region (G3r-style; SD smallest
#                  near 80 m, larger above and below)
#              D = offset + deep ramp a(d) * u_t + r(d) * w_t, r(d) = 0 above 30 m, rising to 1 at 130 m, w_t its own
#                  SD by Region (date-to-date variability can grow with depth)
#   all date terms independent between dates (no AR over days), SDs by Region; no cast effects, no bumps.
# RR-R is the reference for paired differences. Same 5 date folds as rounds 17-23 (overfitting check) and the
# IN-SAMPLE gap from full-data fits (Gage's yardstick). New: implied date SD by Region and depth, and typical-curve
# DCM peak and depth at 2 km and 5 km from the full-data fits (with the number of casts that close to shore).
# The rest of this file is round 23's code (which is round 21's); its notes follow.
# Round 23 (mgcv, 14 Dec 2026): SIMPLE MODELS WITHOUT THE BUMPS. Gage: drop the bell-shaped random profiles if the
# Region curves still look right; try dT and distance by Region instead of by Ocean; distance as a random effect; and
# date as a random effect nested in Ocean or in Region, with or without AR(1) over days. A relatively simple model
# that works, no complexity for its own sake. Every grid model has:
#   Region depth curves (k = 15), spread (residual SD by Region x depth), AR(1) between neighbouring metres of a cast
#   dT        O = by Ocean (as B: smooth of dT + depth-varying dT slope per Ocean) | R = the same per Region
#   distance  O = by Ocean (as B) | R = per Region | E = one common effect + Region random slopes (anchored offset and
#             tilt per Region, shrunk towards the common effect)
#   date      a random offset per date, faded in from 0 at 10 m to full at 30 m (chl/surface is 0 at the surface by
#             construction, so an unanchored date offset would move the surface too; see N0 in round 21), with its SD
#             O = by Ocean | R = by Region; "A" = dates linked by AR(1) over calendar days (7-day range) within a
#             Region, otherwise dates independent
#   No cast-level random effects and no bumps.
# Model id = dT + distance + "-" + date, e.g. "RE-RA" = dT by Region, distance random, date by Region with AR(1).
# 24 grid models, plus B (round 21 recommendation: 6-bump date and cast profiles) as the reference and RR-0 (no date
# effect at all). Scores as round 21: same 5 date folds (overfitting check) and the IN-SAMPLE gap from full-data fits
# (Gage's yardstick), plus each full fit's effective degrees of freedom and fit time (simplicity), and the average
# score of every choice across the grid (main effects). MODE=audit / fold / combine / plot / plotcombine as round 21.
# The rest of this file is round 21's code; its notes follow.
# Round 21 (mgcv, 14 Dec 2026): HEAD-TO-HEAD of the main formulas (10 models) tried since 2 Dec, all refitted on the same 5 date
# folds (seed 1001, as rounds 17-20) with the same covariates (Region depth curves, dT and log distance by Ocean) and
# the same scores, so they can finally be ranked against each other (Gage: "a comparison of all of the formulas ...
# what the best performers are and the pros and cons of each model"). The models differ only in response family,
# residual structure and random effects:
#   N0   original-notebook form on the log scale: one residual SD, rows independent, unanchored date offset
#   Q1   ordinal (enhancement bins), anchored date and cast offsets (rounds 4-5, F1)
#   G2   anchored offset + slope random effects (one SD each), spread by Region x depth, AR(1) in cast (round 12)
#   G3r  G2 with the effect SDs by Region (round 13; closest Pacific deep medians)
#   B    6-bump random profiles, SDs by Region (round 14 G4r, rounds 15-17 B)
#   BC   B + Pacific cruise random profile (round 17)
#   BH7  B with AR(1)-over-days date profiles outside the Red Sea (round 19, current model)
#   BH7S BH7 + G3r's anchored offset + slope by Region (new: does the slope bring the Pacific deep medians back?)
#   BH7R BH7 with dT x depth by Region instead of by Ocean (Gage: does Equatorial, with no DCM, drag the other Pacific
#        Regions' dT effect at depth down?)
#   BH7D BH7 without the per-cast bumps: date bumps only, casts differ only through AR(1) and the spread (Gage: do we
#        need per-cast bumps when only the Region-level probabilities matter?)
# Gage (14 Dec): the model should above all reproduce the data it was fitted to (likelihood of events by Region and
# depth, controlling for covariates); prediction of unseen data is secondary. So plotcombine also prints an IN-SAMPLE
# score: mean |predicted - observed| P(> 1.5x ... 6x) over Region x 1 m depth cells, full-data fits, new cast on a
# new date (the compare plots in numbers). The date folds stay as a check against overfitting.
# Common scores for all 8: per-cast Brier (1.5x), RPS and log score of the 7 enhancement bins (the only scores the
# ordinal model shares), predicted vs observed P(> 1.5x, 3x, 6x) by Region x depth band. Continuous models also: elpd
# per cast (paired, se over casts), row PIT by Region x depth band, DCM peak / depth / excess 80% coverage, typical
# curves. MODE=fold: array task 0..8K-1 = model x fold; MODE=combine: tables; MODE=audit: fold check; MODE=plot (task
# 0-7 = model, fit to all casts) and MODE=plotcombine: the enhancement-level and comparison plots.
# Round 20 (mgcv, 12 Dec 2026): does the model need the 10 m anchor on its random profiles? (Gage: "rely on the spread
# and variability of the data" instead of anchoring.) Since round 12 every date / cast random profile is multiplied by
# a10 (0 at 10 m, 1 from 30 m), which forces each cast's random part to zero at the surface. Here, on the same 5 date
# folds (seed 1001), all with BH7's structure (AR(1) date profiles outside the Red Sea, spread by Region x depth,
# AR(1) within cast):
#   BH7   anchored, 6 bumps at 30-155 m (round 19 model, refitted so every model has the new surface scores)
#   U6    no anchor: the same 6 bumps, not multiplied by a10 (the 30 m bump then reaches the surface at 0.6)
#   U7    no anchor, plus a 7th bump centred at 10 m, so the data set the near-surface random variance themselves
#   BH7s  anchored, spread (residual SD by Region x depth) with k = 12 instead of 8, more freedom near the surface
# New scores: predicted vs observed P(chl / surface > 1.5) at 10-15 m and 16-20 m, by Region, for held-out casts.
# Tasks (SLURM_ARRAY_TASK_ID 0..4K-1): model x fold. MODE=audit (DRY=1): fold check; MODE=combine: side by side.
# Settings: DATA_DIR, CTD_INPUT, OUT_DIR, NTHREADS, MODE, CV_POOL, CV_K (5), NSIM (40), NB (300).
options(warn=1,width=250)
suppressMessages(library(mgcv))
env<-function(n,d)Sys.getenv(n,d)
DATA_DIR<-env("DATA_DIR","data");OUT_DIR<-env("OUT_DIR","round20_results");CTD_INPUT<-env("CTD_INPUT","data/raw/CTD_NOAA_WHOI_KAUST.csv");NTHREADS<-as.integer(env("NTHREADS","16"))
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
  d$year_g<-substr(as.character(d$date),1,4)   # round 25: sampling year
  d$day<-as.numeric(as.Date(as.character(d$date)))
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
  for(j in seq_along(BUMP_C)){b<-(if(ANCH)d$a10 else 1)*exp(-0.5*((d$depth-BUMP_C[j])/BUMP_W)^2)
    d[[paste0("b",j,"_RS")]]<-b*rs;d[[paste0("b",j,"_P")]]<-b*!rs
    for(k in seq_along(REGS))d[[paste0("b",j,"R",k)]]<-b*(as.character(d$Region)==REGS[k])}
  for(s in names(BSETS))for(j in seq_along(BSETS[[s]]$C)){b<-d$a10*exp(-0.5*((d$depth-BSETS[[s]]$C[j])/BSETS[[s]]$W)^2)
    for(k in seq_along(REGS))d[[paste0(s,"_",j,"R",k)]]<-b*(as.character(d$Region)==REGS[k])}
  for(k in seq_along(REGS))d[[paste0("dTR",k)]]<-d$dT*(as.character(d$Region)==REGS[k])   # dT x depth by Region (BdR)
  if(!is.null(POOL_DATES))for(k in seq_along(REGS)){lv<-POOL_DATES$date_g[POOL_DATES$Region==REGS[k]]
    d[[paste0("dM",k,"_f")]]<-factor(ifelse(as.character(d$Region)==REGS[k],d$date_g,"other"),levels=sort(c("other",lv)))}   # sorted: mgcv mrf orders coefficients by sorted level names
  for(k in seq_along(REGS))d[[paste0("ldR",k)]]<-d$ldist*(as.character(d$Region)==REGS[k])   # round 23: distance x depth by Region
  d$ldA<-d$ldist*d$a10;d$ldAs<-d$ldist*d$a10_s   # round 23: anchored distance offset and tilt (Region random slopes)
  d$rp<-pmin(pmax(d$depth-30,0)/100,1)   # round 24: deep ramp, 0 above 30 m, 1 from 130 m
  d$year_f<-factor(d$year_g,levels=sort(unique(train$year_g)))   # round 25: year and Region x year (NA = not in training: integrated out)
  d$ry_f<-factor(paste(d$Region,d$year_g,sep=":"),levels=sort(unique(paste(train$Region,train$year_g,sep=":"))))
  for(k in seq_along(REGS)){r<-as.character(d$Region)==REGS[k];d[[paste0("rpR",k)]]<-d$rp*r;d[[paste0("a10sR",k)]]<-d$a10_s*r;d[[paste0("a10R",k)]]<-d$a10*r}
  for(o in seq_along(OCS)){oo<-as.character(d$Ocean)==OCS[o];d[[paste0("a10O",o)]]<-d$a10*oo   # round 23: date offsets with an SD per Ocean
    if(!is.null(POOL_DATES)){lv<-POOL_DATES$date_g[POOL_DATES$Ocean==OCS[o]]
      d[[paste0("dO",o,"_f")]]<-factor(ifelse(oo,d$date_g,"other"),levels=sort(c("other",lv)))}}
  d
}


# ---------------------------------------------------------------- models
CV<-function(v,k=15)c("Region",sprintf("s(%s,by=Region,k=%d,bs='cr')",v,k))
CURVE<-CV("depth")
RE_10<-c("s(date_f,a10,bs='re')","s(date_f,a10_s,bs='re')","s(cast_f,a10,bs='re')","s(cast_f,a10_s,bs='re')")
RE_10o<-c("s(date_f,a10,bs='re')","s(cast_f,a10,bs='re')")
BUMP_C<-c(30,55,80,105,130,155);BUMP_W<-20   # random-profile bumps: centres and width (m)
ANCH<-TRUE   # round 20: FALSE = bumps not multiplied by a10 (no 10 m anchor)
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
# AR(1) over dates (round 18): penalty = precision matrix of an Ornstein-Uhlenbeck process (unit variance) over the
# Region's dates in time order, plus an isolated "other" level for rows of other Regions (their bump covariate is 0).
POOL_DATES<-NULL;KNOTS<-NULL   # KNOTS: all date levels per mrf factor (the model frame drops levels absent from training)
ou_prec<-function(day,R){n<-length(day);if(n==1)return(matrix(1,1,1));ph<-exp(-diff(day)/R)
  L<-diag(n);L[cbind(2:n,1:(n-1))]<--ph;D<-c(1,1/(1-ph^2));crossprod(L*sqrt(D))}
QL<-list()
set_dates<-function(pool,R){x<-pool[!duplicated(pool$date_g),c("date_g","Region","Ocean","day")];x<-x[order(x$Region,x$day),];x$Region<-as.character(x$Region);x$Ocean<-as.character(x$Ocean)
  POOL_DATES<<-x;QL<<-lapply(seq_along(REGS),function(k){y<-x[x$Region==REGS[k],];Q<-ou_prec(y$day,R);Q<-rbind(0,cbind(0,Q));Q[1,1]<-1
    dimnames(Q)<-list(c("other",y$date_g),c("other",y$date_g));Q})
  KNOTS<<-setNames(lapply(QL,function(Q)factor(sort(rownames(Q)),levels=sort(rownames(Q)))),paste0("dM",seq_along(REGS),"_f"))
  # round 23: one AR(1) date term per Ocean = block-diagonal OU precision (one block per Region, no links between Regions)
  OCS<<-sort(unique(x$Ocean))
  QO<<-lapply(OCS,function(o){bl<-lapply(sort(unique(x$Region[x$Ocean==o])),function(r){y<-x[x$Region==r,];Q<-ou_prec(y$day,R);dimnames(Q)<-list(y$date_g,y$date_g);Q})
    nm<-c("other",unlist(lapply(bl,rownames)));Q<-matrix(0,length(nm),length(nm),dimnames=list(nm,nm));Q[1,1]<-1
    for(b in bl)Q[rownames(b),colnames(b)]<-b;Q})
  KNOTS_O<<-setNames(lapply(QO,function(Q)factor(sort(rownames(Q)),levels=sort(rownames(Q)))),paste0("dO",seq_along(OCS),"_f"))}
OCS<-NULL;QO<-list();KNOTS_O<-NULL;KNOTS_R<-NULL
RE_BT<-function()c(unlist(lapply(seq_along(BUMP_C),function(j)unlist(lapply(seq_along(REGS),function(k)c(sprintf("s(dM%d_f,by=b%dR%d,bs='mrf',xt=list(penalty=QL[[%d]]))",k,j,k,k),
  sprintf("s(castR%d_f,b%dR%d,bs='re')",k,j,k)))))))
# Round 19 hybrid: AR(1) date terms only where AR_REG(REGS) is TRUE (not the Red Sea); elsewhere B's independent ones.
AR_REG<-function(r)!grepl(" RS$",r)
RE_BH<-function()c(unlist(lapply(seq_along(BUMP_C),function(j)unlist(lapply(seq_along(REGS),function(k)c(
  if(AR_REG(REGS[k]))sprintf("s(dM%d_f,by=b%dR%d,bs='mrf',xt=list(penalty=QL[[%d]]))",k,j,k,k) else sprintf("s(dateR%d_f,b%dR%d,bs='re')",k,j,k),
  sprintf("s(castR%d_f,b%dR%d,bs='re')",k,j,k)))))))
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
    fit<-bam(f,data=train,knots=KNOTS,drop.unused.levels=is.null(KNOTS),family=switch(m$family,ocat=ocat(R=7),scat=scat(),gaussian()),discrete=TRUE,method="fREML",nthreads=NTHREADS)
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
    fit<-bam(f,data=train,knots=KNOTS,drop.unused.levels=is.null(KNOTS),family=gaussian(),weights=wt,discrete=TRUE,method="fREML",nthreads=NTHREADS)
    sp<-spread_fit(fit);train$wt<-mean(sp$v)/sp$v
    say(sprintf("   spread round %d: residual sd at 10-20 / 40-60 / 90-110 / 140-150 m = %s",it,paste(sprintf("%.3f",
      sqrt(tapply(sp$v,cut(train$depth,c(9,20,39,60,89,110,139,151)),mean)[c(1,3,5,7)])),collapse=" / ")))
  }
  rho<-0;st<-cast_start(train);i<-which(!st&c(FALSE,diff(train$depth)==1))
  z<-sp$r/sqrt(sp$v);say(sprintf("   lag-1 correlation of standardised residuals between neighbouring metres (no AR term) = %.3f",cor(z[i-1],z[i])))
  if(m$ar){rho<-cor(z[i-1],z[i]);train$ARs<-st
    fit<-bam(f,data=train,knots=KNOTS,drop.unused.levels=is.null(KNOTS),family=gaussian(),weights=wt,discrete=TRUE,method="fREML",nthreads=NTHREADS,rho=rho,AR.start=train$ARs)
    r<-(train$log_ratio-as.numeric(predict(fit,train,type="link")))*sqrt(train$wt/fit$sig2);e<-r[i]-rho*r[i-1]
    say(sprintf("   AR(1) fitted with rho = %.3f; lag-1 correlation of the AR innovations %.3f (should be near 0)",rho,cor(e[-1],e[-length(e)])))
  } else fit<-bam(f,data=train,knots=KNOTS,drop.unused.levels=is.null(KNOTS),family=gaussian(),weights=wt,discrete=TRUE,method="fREML",nthreads=NTHREADS)   # final fit with the last weights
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
  for(sm in fit$smooth)if(inherits(sm,"mrf.smooth")) {   # AR(1)-over-dates terms: posterior variance at held-out dates
    f<-sm$term;lv<-levels(nd[[f]]);cc<-sm$first.para:sm$last.para;pv<-diag(fit$Vp)[cc]
    if(length(pv)!=length(lv))stop("mrf levels and coefficients differ for ",sm$label)
    v<-pv[match(as.character(nd[[f]]),lv)]*!(as.character(nd[[f]])%in%as.character(train[[f]]))
    if(any(v>0)){z<-sm$by;comp[[paste0(z,"|",f)]]<-list(z=nd[[z]],var=v)}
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
  g$date_g<-"new";g$cast_g<-"new";g$cruise_g<-"new";g$year_g<-"new";g$enso<-pool$enso[1];g$phase<-pool$phase[1]
  g
}
fixed_cols<-function(fit){rc<-unlist(lapply(fit$smooth,function(sm)if((inherits(sm,"random.effect")&&any(grepl("_f$",sm$term)))||inherits(sm,"mrf.smooth"))sm$first.para:sm$last.para));setdiff(seq_along(coef(fit)),rc)}   # Region random slopes (no *_f factor) stay in the typical curve
lp_fixed<-function(fit,g,train){rt<-re_terms(fit);for(t in rt){v<-t$group;g[[v]]<-factor(levels(train[[v]])[1],levels=levels(train[[v]]))}
  mr<-Filter(function(sm)inherits(sm,"mrf.smooth"),fit$smooth);for(sm in mr)g[[sm$term]]<-factor("other",levels=levels(train[[sm$term]]))
  X<-predict(fit,g,type="lpmatrix",exclude=c(vapply(rt,function(t)t$label,character(1)),vapply(mr,function(sm)sm$label,character(1))));X[,fixed_cols(fit),drop=FALSE]}
rmvn2<-function(n,mu,V){e<-eigen((V+t(V))/2,symmetric=TRUE);A<-e$vectors%*%diag(sqrt(pmax(e$values,0)),length(mu));sweep(matrix(rnorm(n*length(mu)),n)%*%t(A),2,mu,"+")}
s3<-function(x,d=2){x<-x[is.finite(x)];if(!length(x))return("NA");sprintf(paste0("%.",d,"f [%.",d,"f, %.",d,"f]"),median(x),quantile(x,.025),quantile(x,.975))}
# DCM numbers of each draw of the typical curve, by Region: L = grid rows x draws (y scale).
curve_dcm<-function(L,g)lapply(setNames(REGS,REGS),function(r){i<-which(g$Region==r);dcm_metrics(t(L[i,,drop=FALSE]),g$depth[i],smooth=FALSE)})

# ---------------------------------------------------------------- plots
curve_table<-function(d,P,label) {   # mean P per Region x depth, long format
  key<-paste(d$Region,d$depth,sep="\r")
  out<-lapply(seq_along(TH),function(j){a<-tapply(P[,j],key,mean)
    k<-do.call(rbind,strsplit(names(a),"\r"))
    data.frame(model=label,Region=k[,1],depth=as.numeric(k[,2]),threshold=TH[j],bin=BIN[j],prob=as.numeric(a),stringsAsFactors=FALSE)})
  do.call(rbind,out)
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
    ggsave(file.path(OUT_DIR,"plots",paste0(file,"_",o,".pdf")),g,width=11.8,height=8.5,bg="white")
    ggsave(file.path(OUT_DIR,"plots",paste0(file,"_",o,".png")),g,width=11.8,height=8.5,dpi=110,bg="white")
  }
}
plot_compare<-function(all,th,file,keep=NULL) {   # observed vs models, one threshold
  if(!have_gg)return(invisible())
  library(ggplot2)
  t<-all[all$threshold==th&(is.null(keep)|all$model%in%c("observed",keep)),];if(length(unique(t$model))<2)return(invisible())
  t$model<-factor(t$model,levels=unique(c("observed",unique(t$model))))
  g<-ggplot(t,aes(x=depth,y=prob,colour=model))+gline(0.6,data=t[t$model!="observed",])+gline(1.6,data=t[t$model=="observed",])+
    facet_wrap(~Region,ncol=4)+coord_flip()+scale_x_reverse()+
    scale_colour_manual(values=c(observed="black",setNames(grDevices::hcl.colors(nlevels(t$model)-1,"Dark 3"),setdiff(levels(t$model),"observed"))))+
    ylim(0,1)+labs(x="Depth (m)",y=sprintf("P(chl > %gx surface)",1+th),colour=NULL,
      title=sprintf("Probability of chl > %gx the surface value: observed (black) vs models",1+th))+theme_minimal(base_size=11)
  ggsave(file.path(OUT_DIR,"plots",paste0(file,".png")),g,width=14,height=8.5,dpi=110,bg="white")
}
# Predictive distribution of chl / surface by depth: 50% and 90% bands and median, observed
# quantiles as points (log scale, so enhancement of 10-100x stays readable).
plot_quant<-function(q,ob,file,title) {
  if(!have_gg)return(invisible())
  library(ggplot2)
  for(o in names(OCEAN)){t<-q[q$Region%in%OCEAN[[o]],];b<-ob[ob$Region%in%OCEAN[[o]],];if(!nrow(t))next
    t$Region<-factor(t$Region,levels=OCEAN[[o]]);b$Region<-factor(b$Region,levels=OCEAN[[o]])
    g<-ggplot(t,aes(x=depth))+geom_hline(yintercept=c(1,1.5,3,6,10,20),colour="grey80",linetype=3)+
      geom_ribbon(aes(ymin=q05,ymax=q95),fill="#74add1",alpha=0.35)+geom_ribbon(aes(ymin=q25,ymax=q75),fill="#4575b4",alpha=0.45)+
      gline(0.8,aes(y=q50),colour="#20255c")+
      geom_point(data=b,aes(y=q50),size=0.5,colour="black")+geom_point(data=b,aes(y=q05),size=0.35,colour="grey45")+geom_point(data=b,aes(y=q95),size=0.35,colour="grey45")+
      facet_wrap(~Region,ncol=3)+coord_flip()+scale_x_reverse()+scale_y_log10(breaks=c(0.3,1,1.5,3,6,10,20,50,100))+
      labs(x="Depth (m)",y="Chl / surface chl (log scale)",title=title,
        subtitle="line = predicted median, dark band = 50%, light band = 90% of new casts; points = observed median (black) and 5% / 95% (grey)")+
      theme_minimal(base_size=11)
    ggsave(file.path(OUT_DIR,"plots",paste0(file,"_",o,".png")),g,width=11.8,height=8.5,dpi=110,bg="white")}
}

# Typical curves (date and cast effects at zero) with 95% intervals, at the Region's median distance,
# 2 km and 5 km, and the observed geometric-mean curve of all primary casts (points).
plot_typical<-function(tc,og,file,title) {
  if(!have_gg)return(invisible())
  library(ggplot2)
  for(o in names(OCEAN)){t<-tc[tc$Region%in%OCEAN[[o]],];b<-og[og$Region%in%OCEAN[[o]],];if(!nrow(t))next
    t$Region<-factor(t$Region,levels=OCEAN[[o]]);b$Region<-factor(b$Region,levels=OCEAN[[o]])
    g<-ggplot(t,aes(x=depth))+geom_hline(yintercept=c(1,2,5,10),colour="grey80",linetype=3)+
      geom_ribbon(aes(ymin=lo,ymax=hi,fill=setting),alpha=0.25)+gline(0.8,aes(y=med,colour=setting))+
      geom_point(data=b,aes(y=gm),size=0.4,colour="black")+facet_wrap(~Region,ncol=3)+coord_flip()+scale_x_reverse()+
      scale_y_log10(breaks=c(0.3,0.5,1,2,3,5,10,20))+labs(x="Depth (m)",y="Chl / surface chl (log scale)",title=title,colour="Distance",fill="Distance",
        subtitle="typical curve (date and cast effects at zero, median dT and MLD) with 95% interval; points = observed geometric mean of all casts")+theme_minimal(base_size=11)
    ggsave(file.path(OUT_DIR,"plots",paste0(file,"_",o,".png")),g,width=11.8,height=8.5,dpi=110,bg="white")}
}

# ---------------------------------------------------------------- setup
MODE<-env("MODE",if(env("DRY","0")=="1")"audit" else "fold")
CV_POOL<-env("CV_POOL","primary_p100_all");K<-as.integer(env("CV_K","5"));NB<-as.integer(env("NB","300"))
FIXED<-c("primary_p75_frozen","primary_validation","primary_reserve")
SEED<-c(date=1001,cruise=2001)
FD<-file.path(OUT_DIR,"folds");dir.create(FD,recursive=TRUE,showWarnings=FALSE)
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
tt<-env_table(CTD_INPUT);if(is.null(tt))stop("needs the raw CTD csv: set CTD_INPUT")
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

# ---------------------------------------------------------------- round 23
DT_R<-c("s(dT,by=Region,k=8,bs='ps',m=c(2,1))",sprintf("s(depth,by=dTR%d,k=10,bs='cr')",1:8))
DI_R<-c("s(ldist,by=Region,k=5,bs='ps',m=c(2,1))",sprintf("s(depth,by=ldR%d,k=8,bs='cr')",1:8))
DI_E<-c("s(ldist,k=5,bs='ps',m=c(2,1))","s(depth,by=ldist,k=8,bs='cr')","s(Region,ldA,bs='re')","s(Region,ldAs,bs='re')")
DATE_T<-function(nest,ar){if(nest=="0")return(character(0))
  if(nest=="O"){o<-seq_along(OCS);if(ar)sprintf("s(dO%d_f,by=a10O%d,bs='mrf',xt=list(penalty=QO[[%d]]))",o,o,o) else sprintf("s(date_f,a10O%d,bs='re')",o)}
  else{k<-seq_along(REGS);if(ar)sprintf("s(dM%d_f,by=a10R%d,bs='mrf',xt=list(penalty=QL[[%d]]))",k,k,k) else sprintf("s(dateR%d_f,a10R%d,bs='re')",k,k)}}
NAMES_DT<-c(O="by Ocean",R="by Region");NAMES_DI<-c(O="by Ocean",R="by Region")
# ---------------------------------------------------------------- round 25
DATE_R<-sprintf("s(dateR%d_f,a10R%d,bs='re')",1:8,1:8)
EXTRA<-c(E="s(enso_f,a10,bs='re')",ER="s(re_f,a10,bs='re')",Y="s(year_f,a10,bs='re')",YR="s(ry_f,a10,bs='re')")
GRID25<-data.frame(id=c("RR-R","RR-E","RR-ER","RR-Y","RR-YR","RR-EY","RR-ERYR"),enso=c("none","E","ER","none","none","E","ER"),year=c("none","none","none","Y","YR","Y","YR"),stringsAsFactors=FALSE)
MODELS26<-GRID25$id   # RR-R first: the reference
NAMES_X<-c(E="ENSO phase offset",ER="Region x ENSO phase offset",Y="year offset",YR="Region x year offset")
build_model<-function(id){
  ANCH<<-TRUE;BUMP_C<<-c(30,55,80,105,130,155);SPREAD<<-"~ Region + s(depth,by=Region,k=8,bs='cr')";KNOTS<<-NULL
  g<-GRID25[GRID25$id==id,];if(nrow(g)!=1)stop("unknown model ",id)
  x<-setdiff(c(g$enso,g$year),"none")
  M(id,sprintf("RR-R (dT and distance by Region, date offset SD by Region, spread, AR(1) in cast)%s",if(length(x))paste0(" + ",paste(NAMES_X[x],collapse=" + ")) else ""),
    c(CURVE,DT_R,DI_R,DATE_R,unname(EXTRA[x])),"gaussian",spread=TRUE,ar=TRUE)
}
# ---------------------------------------------------------------- round 26
CAST_T<-function(x){if(x=="CO"&&!length(OCS))stop("cast SD by Ocean: Oceans not set yet (set_dates)")
  switch(x,none=character(0),C1="s(cast_f,a10,bs='re')",CO=sprintf("s(cast_f,a10O%d,bs='re')",seq_along(OCS)),CR=sprintf("s(castR%d_f,a10R%d,bs='re')",1:8,1:8))}
GRID26<-data.frame(id=c("RR-R","RR-R-C1","RR-R-CO","RR-R-CR","RR-YR","RR-YR-C1","RR-YR-CO","RR-YR-CR"),base=rep(c("RR-R","RR-YR"),each=4),
  cast=rep(c("none","C1","CO","CR"),2),stringsAsFactors=FALSE)
MODELS26<-GRID26$id   # RR-R first: the reference
NAMES_C<-c(none="",C1=" + cast offset (one SD)",CO=" + cast offset (SD by Ocean)",CR=" + cast offset (SD by Region)")
build_model<-function(id){
  ANCH<<-TRUE;BUMP_C<<-c(30,55,80,105,130,155);SPREAD<<-"~ Region + s(depth,by=Region,k=8,bs='cr')";KNOTS<<-NULL
  g<-GRID26[GRID26$id==id,];if(nrow(g)!=1)stop("unknown model ",id)
  M(id,sprintf("%s (dT and distance by Region, date offset SD by Region%s, spread, AR(1) in cast)%s",g$base,if(g$base=="RR-YR")", Region x year offset" else "",NAMES_C[[g$cast]]),
    c(CURVE,DT_R,DI_R,DATE_R,if(g$base=="RR-YR")unname(EXTRA["YR"]) else character(0),CAST_T(g$cast)),"gaussian",spread=TRUE,ar=TRUE)
}
say(sprintf("Round 26: MODE %s | pool %s | %d date folds (seed 1001, as rounds 17-21) | %d models | data %s",MODE,CV_POOL,K,length(MODELS26),DATA_DIR))
prep_all<-function(){P<-pool_of();pool<-P$d;REGS<<-sort(unique(as.character(pool$Region)));set_dates(pool,7);KNOTS_R<<-KNOTS;pool}
XB<-c(9,15,20,60,100,120,151)   # depth bands for the exceedance table
XT<-c(1,3,6)                    # thresholds TH[XT] = 1.5x, 3x, 6x

if(MODE=="audit") {
  pd<-prep_all();fo<-make_folds(pd,K,SEED[["date"]],"date");cl<-pd[!duplicated(pd$cast_g),];t<-table(cl$Region,factor(fo$fold[fo$unit[!duplicated(pd$cast_g)]],levels=1:K))
  say("Fold check (identical to rounds 17-20 date folds):",paste(sprintf("%s %s",rownames(t),apply(t,1,paste,collapse="/")),collapse=" | "))
  say("Casts by Region and sampling year (all usable casts):")
  print(table(cl$Region,cl$year_g))
  say("Casts by Region and ENSO phase:");print(table(cl$Region,cl$phase))
  say(sprintf("Levels: %d years, %d ENSO phases, %d Region x year, %d Region x phase, %d dates",length(unique(cl$year_g)),length(unique(cl$phase)),
    length(unique(paste(cl$Region,cl$year_g))),length(unique(paste(cl$Region,cl$phase))),length(unique(cl$date_g))))
  say(sprintf("Casts per date by Region (median / max): %s",paste(sapply(split(cl,cl$Region),function(x){n<-table(x$date_g);sprintf("%s %g/%d",x$Region[1],median(n),max(n))}),collapse=", ")))
  for(id in MODELS26){m<-build_model(id);say(sprintf("  %-9s %s | %d terms | family %s",id,m$what,length(m$terms),m$family))}
  say("AUDIT OK");quit(save="no")
}

if(MODE=="fold") {
  task<-as.integer(env("SLURM_ARRAY_TASK_ID",env("CV_TASK","0")));id<-MODELS26[task%/%K+1];fold<-task%%K+1;sc<-"date"
  tag<-sprintf("%s_%s_f%d",id,sc,fold)
  pool<-prep_all();m<-build_model(id);say("model",id,":",m$what)
  fo<-make_folds(pool,K,SEED[[sc]],sc);ho<-fo$fold[fo$unit]==fold
  train<-pool[!ho,];hold<-pool[ho,]
  say(sprintf("task %d = model %s, date folds, fold %d: training %d casts / %d dates, held out %d casts / %d dates",task,id,fold,
    length(unique(train$cast_g)),length(unique(train$date_g)),length(unique(hold$cast_g)),length(unique(hold$date_g))))
  train<-factorize(train,train);hold<-factorize(hold,train)
  t0<-proc.time()[["elapsed"]];F<-fit_model(m,train);secs<-proc.time()[["elapsed"]]-t0
  say(sprintf("fitted %s in %.1f min, rho %.3f",id,secs/60,F$rho))
  fit<-F$fit;mr<-Filter(function(sm)inherits(sm,"mrf.smooth"),fit$smooth)
  rv<-data.frame(model=character(0),fold=integer(0),term=character(0),sd=numeric(0),stringsAsFactors=FALSE)
  if(length(mr))rv<-rbind(rv,data.frame(model=id,fold=fold,term=vapply(mr,function(sm)sm$label,""),sd=sqrt(fit$sig2/fit$sp[vapply(mr,function(sm)sm$first.sp,0)]),stringsAsFactors=FALSE))
  rt<-re_terms(fit);if(length(rt))rv<-rbind(rv,data.frame(model=id,fold=fold,term=vapply(rt,function(t)t$label,""),sd=sqrt(vapply(rt,function(t)t$var,0)),stringsAsFactors=FALSE))
  r<-score_set(F,m,train,hold,tag);cs<-r$casts;p<-parts(F,m,hold,train,"new");PX<-exceed(p)
  xb<-as.character(cut(hold$depth,XB))
  ex<-do.call(rbind,lapply(split(seq_len(nrow(hold)),list(as.character(hold$Region),xb),drop=TRUE),function(i)do.call(rbind,lapply(XT,function(j)
    data.frame(model=id,fold=fold,Region=as.character(hold$Region[i[1]]),band=xb[i[1]],threshold=TH[j]+1,rows=length(i),pred=mean(PX[i,j]),obs=mean(hold$chl_norm[i]>TH[j]),stringsAsFactors=FALSE)))))
  cont<-m$family!="ocat";cov90<-NA_real_;bands<-NULL;typ<-NULL;dsum<-c(dcm_casts=NA,crps_lpeak=NA,crps_depth=NA,crps_excess=NA,cov80_peak=NA,cov80_depth=NA,cov80_excess=NA)
  if(cont){pit<-cdf_rows(p,hold$log_ratio);cov90<-mean(pit>0.05&pit<0.95)
    hold$pit<-pit;hold$band<-as.character(cut(hold$depth,c(9,20,60,100,120,151)))
    bands<-do.call(rbind,lapply(split(hold,list(as.character(hold$Region),hold$band),drop=TRUE),function(x)data.frame(model=id,fold=fold,Region=as.character(x$Region[1]),band=x$band[1],
      rows=nrow(x),pit_mean=mean(x$pit),in90=sum(x$pit>0.05&x$pit<0.95),stringsAsFactors=FALSE)))
    cin<-tapply(pit>0.05&pit<0.95,hold$cast_g,mean);cs$cov90<-as.numeric(cin[cs$cast_g])
    dc<-dcm_score(F,m,train,hold,NSIM);dsum<-dc$summ
    cs<-merge(cs,dc$casts[,setdiff(names(dc$casts),c("Region","Ocean"))],by="cast_g",all.x=TRUE)
    fx<-fixed_cols(fit);B<-rmvn2(NB,coef(fit)[fx],fit$Vp[fx,fx])
    typ<-do.call(rbind,lapply(c(NA,2,5),function(km){g<-ref_grid(pool,km);g$day<-median(pool$day);L<-lp_fixed(fit,factorize(g,train),train)%*%t(B);cd<-curve_dcm(L,g)
      do.call(rbind,lapply(REGS,function(rg){Mx<-cd[[rg]];data.frame(model=id,fold=fold,setting=if(is.na(km))"median distance" else sprintf("%g km",km),Region=rg,
        peak=qs(Mx$peak,.5),depth=qs(Mx$depth,.5),fwhm=qs(Mx$fwhm,.5),excess=qs(Mx$excess,.5),stringsAsFactors=FALSE)}))}))}
  cs$model<-id;cs$fold<-fold
  I<-outer(hold$chl_norm,TH,">")*1;s<-hold$depth<=15;dp<-hold$depth>100
  sm<-data.frame(model=id,fold=fold,train_casts=length(unique(train$cast_g)),hold_casts=length(unique(hold$cast_g)),fit_min=round(secs/60,1),rho=F$rho,
    elpd_per_cast=if(cont)mean(cs$elpd) else NA_real_,brier15=mean((PX[,1]-I[,1])^2),logscore_cast=mean(cs$logscore),cov90=cov90,
    surf_pred=mean(PX[s,1]),surf_obs=mean(I[s,1]),deep_pred=mean(PX[dp,1]),deep_obs=mean(I[dp,1]),as.list(dsum),stringsAsFactors=FALSE)
  for(x in list(list(cs,"casts"),list(bands,"bands"),list(typ,"typical"),list(sm,"summary"),list(rv,"revar"),list(ex,"exceed")))
    if(!is.null(x[[1]]))write.csv(x[[1]],file.path(FD,sprintf("%s_%s.csv",tag,x[[2]])),row.names=FALSE)
  print(sm,row.names=FALSE);say("FOLD DONE",tag);quit(save="no")
}

if(MODE=="combine") {
  rd<-function(kind){f<-list.files(FD,paste0("_date_f[0-9]+_",kind,"\\.csv$"),full.names=TRUE);if(!length(f))return(NULL)
    x<-lapply(f,read.csv,stringsAsFactors=FALSE);cm<-unique(unlist(lapply(x,names)))
    do.call(rbind,lapply(x,function(z){for(v in setdiff(cm,names(z)))z[[v]]<-NA;z[,cm,drop=FALSE]}))}
  sm<-rd("summary");if(is.null(sm)){say("no finished folds yet");quit(save="no")}
  cs<-rd("casts");bd<-rd("bands");ty<-rd("typical");ex<-rd("exceed")
  MO<-intersect(MODELS26,unique(sm$model));REF<-if("B"%in%MO)"B" else MO[1]
  say(sprintf("%d of %d fits finished (%d models; same date folds as rounds 17-25)",nrow(sm),length(MODELS26)*K,length(MO)))
  miss<-setdiff(as.vector(outer(MODELS26,seq_len(K),paste)),paste(sm$model,sm$fold));if(length(miss))say("MISSING model fold:",paste(miss,collapse=", "))
  c80<-function(x)mean(x>0.1&x<0.9,na.rm=TRUE);wm<-function(v,w)sum(v*w,na.rm=TRUE)/sum(w[is.finite(v)])
  say("DATE FOLDS (overfitting check). Overall, all held-out casts (higher elpd / logscore = better; lower brier = better; cov90 should be 0.90, cov80 0.80):")
  ov<-do.call(rbind,lapply(MO,function(mo){z<-cs[cs$model==mo,];s<-sm[sm$model==mo,];h<-s$hold_casts
    data.frame(model=mo,folds=nrow(s),fit_min=round(median(s$fit_min),1),casts=nrow(z),elpd=round(sum(z$elpd)),logscore=round(sum(z$logscore)),
      brier15=round(sum(z$brier15),1),cov90=round(wm(s$cov90,h),3),cov80_peak=round(c80(z$pit_peak),2),cov80_depth=round(c80(z$pit_depth),2),
      surf_pred=round(wm(s$surf_pred,h),3),surf_obs=round(wm(s$surf_obs,h),3),deep_pred=round(wm(s$deep_pred,h),3),deep_obs=round(wm(s$deep_obs,h),3))}))
  print(ov[order(-ov$elpd),],row.names=FALSE)
  say("  (surf = P(> 1.5x) at 10-15 m, deep = P(> 1.5x) below 100 m, held-out rows)")
  pd<-function(a,b,v){w<-merge(cs[cs$model==a,c("cast_g","Region",v)],cs[cs$model==b,c("cast_g",v)],by="cast_g",suffixes=c("_a","_b"));if(!nrow(w))return(NULL)
    w$d<-w[[paste0(v,"_a")]]-w[[paste0(v,"_b")]];w}
  s2<-function(w)if(is.null(w))c(NA,NA) else c(sum(w$d),sd(w$d)*sqrt(nrow(w)))
  say(sprintf("Paired differences vs %s on the same held-out casts (sum over casts, se over casts; elpd / logscore: + = better than %s; brier: - = better):",REF,REF))
  pt<-do.call(rbind,lapply(setdiff(MO,REF),function(mo){e<-s2(pd(mo,REF,"elpd"));l<-s2(pd(mo,REF,"logscore"));b<-s2(pd(mo,REF,"brier15"))
    data.frame(model=mo,d_elpd=round(e[1]),se=round(e[2]),d_logscore=round(l[1]),se_l=round(l[2]),d_brier15=round(b[1],1),se_b=round(b[2],1))}))
  if(!is.null(pt))print(pt[order(-pt$d_elpd),],row.names=FALSE)
  g<-GRID26[GRID26$id%in%MO,]
  if(nrow(g)){g$elpd<-ov$elpd[match(g$id,ov$model)];g$brier15<-ov$brier15[match(g$id,ov$model)]
    say("Grid main effects on the date folds: mean total elpd and brier15 of the grid models with each choice (higher elpd / lower brier = better):")
    for(v in c("base","cast")){e<-tapply(g$elpd,g[[v]],mean);b<-tapply(g$brier15,g[[v]],mean)
      say(sprintf("   %-5s %s",v,paste(sprintf("%s: elpd %.0f, brier %.1f",names(e),e,b[names(e)]),collapse=" | ")))}}
  say("elpd per held-out cast by Region (rows) and model (columns):")
  print(round(tapply(cs$elpd,list(cs$Region,factor(cs$model,levels=MO)),mean),1))
  x<-ex[ex$threshold==1.5,];k<-paste(x$Region,x$band)
  say("Predicted P(chl / surface > 1.5x) by Region and depth band, held-out rows (columns: observed, then each model):")
  o<-tapply(seq_len(nrow(x)),k,function(i)sum(x$obs[i]*x$rows[i])/sum(x$rows[i]))
  tab<-data.frame(Region=tapply(x$Region,k,function(z)z[1]),band=tapply(x$band,k,function(z)z[1]),observed=round(as.numeric(o),3),stringsAsFactors=FALSE)
  for(mo in MO){i<-x$model==mo;v<-tapply(seq_len(sum(i)),k[i],function(j){z<-x[i,][j,];sum(z$pred*z$rows)/sum(z$rows)});tab[[mo]]<-round(as.numeric(v[rownames(tab)]),3)}
  tab<-tab[order(tab$Region,as.numeric(sub("^\\(([0-9]+),.*$","\\1",tab$band))),];print(tab,row.names=FALSE)
  if(!is.null(bd)){say("Row PIT bias by model: mean |PIT - 0.5| over Region x depth-band cells (0 = no bias) and the worst cell:")
    b<-do.call(rbind,lapply(split(bd,list(bd$Region,bd$band,bd$model),drop=TRUE),function(z)data.frame(Region=z$Region[1],band=z$band[1],model=z$model[1],v=sum(z$pit_mean*z$rows)/sum(z$rows),stringsAsFactors=FALSE)))
    pb<-do.call(rbind,lapply(split(b,b$model),function(z){i<-which.max(abs(z$v-0.5));data.frame(model=z$model[1],mean_abs_bias=round(mean(abs(z$v-0.5)),3),worst_cell=sprintf("%s %s %.2f",z$Region[i],z$band[i],z$v[i]),stringsAsFactors=FALSE)}))
    print(pb[order(match(pb$model,MO)),],row.names=FALSE)}
  if(!is.null(ty)){x<-ty[ty$setting=="2 km",]
    for(v in c("peak","depth")){say(sprintf("Typical-curve DCM %s at 2 km, median over the 5 folds (rows: Region; columns: model):",v))
      print(round(tapply(x[[v]],list(x$Region,factor(x$model,levels=MO)),median,na.rm=TRUE),if(v=="peak")2 else 0))}}
  write.csv(cs,file.path(OUT_DIR,"r26_casts.csv"),row.names=FALSE);write.csv(ov,file.path(OUT_DIR,"r26_overall.csv"),row.names=FALSE)
  say("COMBINE DONE")
}

# ---------------------------------------------------------------- plots: every model fitted to all casts
parts_marg<-function(F,m,nd,train) {   # parts() for a new cast on a new date: also integrates out the AR(1) date terms
  p<-parts(F,m,nd,train,"new");fit<-F$fit
  for(sm in fit$smooth)if(inherits(sm,"mrf.smooth")) {
    f<-sm$term;lv<-levels(nd[[f]]);cc<-sm$first.para:sm$last.para;z<-nd[[sm$by]]
    if(length(cc)!=length(lv))stop("mrf levels and coefficients differ for ",sm$label)
    p$mu<-p$mu-as.numeric(coef(fit)[cc][match(as.character(nd[[f]]),lv)])*z   # remove the fitted date effect
    p$comp[[paste0(sm$by,"|",f)]]<-list(z=z,var=rep(fit$sig2/fit$sp[sm$first.sp],nrow(nd)))   # add its marginal variance
  }
  p
}
plot_typN<-function(tc,og,file) {   # typical curves (2 km) of the continuous models overlaid, BH7 with its 95% interval
  if(!have_gg)return(invisible())
  library(ggplot2)
  ms<-intersect(MODELS26,unique(tc$model));cols<-setNames(grDevices::hcl.colors(length(ms),"Dark 3"),ms)
  for(o in names(OCEAN)){t<-tc[tc$Region%in%OCEAN[[o]],];b<-og[og$Region%in%OCEAN[[o]],];if(!nrow(t))next
    t$Region<-factor(t$Region,levels=OCEAN[[o]]);b$Region<-factor(b$Region,levels=OCEAN[[o]]);t$model<-factor(t$model,levels=ms)
    g<-ggplot(t,aes(x=depth))+geom_hline(yintercept=c(1,2,5,10),colour="grey80",linetype=3)+
      geom_ribbon(data=t[t$model==RIB,],aes(ymin=lo,ymax=hi),fill="grey60",alpha=0.3)+gline(0.7,aes(y=med,colour=model))+
      geom_point(data=b,aes(y=gm),size=0.4,colour="black")+facet_wrap(~Region,ncol=3)+coord_flip()+scale_x_reverse()+scale_colour_manual(values=cols)+
      scale_y_log10(breaks=c(0.3,0.5,1,2,3,5,10,20))+labs(x="Depth (m)",y="Chl / surface chl (log scale)",colour=NULL,
        title="Typical curve at 2 km from shore: continuous models",subtitle=paste0("grey band = ",RIB," 95% interval (best in-sample model); points = observed geometric mean of all casts"))+
      theme_minimal(base_size=11)+theme(legend.position="bottom")
    ggsave(file.path(OUT_DIR,"plots",paste0(file,"_",o,".png")),g,width=11.8,height=8.5,dpi=110,bg="white")
    ggsave(file.path(OUT_DIR,"plots",paste0(file,"_",o,".pdf")),g,width=11.8,height=8.5,bg="white")}
}
if(MODE=="plot") {
  task<-as.integer(env("SLURM_ARRAY_TASK_ID",env("CV_TASK","0")));id<-MODELS26[task+1]
  pool<-prep_all();m<-build_model(id);say("model",id,":",m$what)
  train<-factorize(pool,pool);say(sprintf("fitting %s to all %d casts / %d rows",id,length(unique(train$cast_g)),nrow(train)))
  t0<-proc.time()[["elapsed"]];F<-fit_model(m,train);fm<-(proc.time()[["elapsed"]]-t0)/60;say(sprintf("fitted %s in %.1f min, rho %.3f, edf %.0f",id,fm,F$rho,sum(F$fit$edf)))
  rt<-re_terms(F$fit);if(length(rt))write.csv(data.frame(model=id,term=vapply(rt,function(t)t$label,""),sd=sqrt(vapply(rt,function(t)t$var,0)),stringsAsFactors=FALSE),
    file.path(OUT_DIR,"curves",paste0(id,"_resd.csv")),row.names=FALSE)
  write.csv(data.frame(model=id,edf=sum(F$fit$edf),coefs=length(coef(F$fit)),fit_min=round(fm,1),rho=F$rho),file.path(OUT_DIR,"curves",paste0(id,"_info.csv")),row.names=FALSE)
  p<-parts_marg(F,m,train,train)
  dv<-Reduce(`+`,lapply(p$comp,function(c)c$var*c$z^2),0*train$depth);key<-paste(train$Region,train$depth,sep="\r");i1<-which(!duplicated(key))
  write.csv(data.frame(model=id,Region=as.character(train$Region[i1]),depth=train$depth[i1],date_sd=sqrt(dv[i1]),resid_sd=p$sigma[i1],stringsAsFactors=FALSE),
    file.path(OUT_DIR,"curves",paste0(id,"_datesd.csv")),row.names=FALSE)
  ct<-curve_table(train,exceed(p),id);write.csv(ct,file.path(OUT_DIR,"curves",paste0(id,".csv")),row.names=FALSE)
  s<-train$depth<=15;s2<-train$depth>15&train$depth<=20;P15<-exceed(p)[,1]
  say(sprintf("P(> 1.5x) all casts, predicted / observed: 10-15 m %.3f / %.3f, 16-20 m %.3f / %.3f, below 100 m %.3f / %.3f",mean(P15[s]),mean(train$chl_norm[s]>0.5),
    mean(P15[s2]),mean(train$chl_norm[s2]>0.5),mean(P15[train$depth>100]),mean(train$chl_norm[train$depth>100]>0.5)))
  if(m$family!="ocat"){
    obsq<-obs_quantiles(train);q<-mix_quantiles(p,train,id);write.csv(q,file.path(OUT_DIR,"curves",paste0(id,"_quantiles.csv")),row.names=FALSE)
    plot_quant(q,obsq,paste0(id,"_quantiles"),sprintf("%s: %s",id,m$what))
    fit<-F$fit;fx<-fixed_cols(fit);B<-rmvn2(NB,coef(fit)[fx],fit$Vp[fx,fx])
    gm<-tapply(train$log_ratio,paste(train$Region,train$depth,sep="\r"),mean);k<-do.call(rbind,strsplit(names(gm),"\r"))
    og<-data.frame(Region=k[,1],depth=as.numeric(k[,2]),gm=exp(as.numeric(gm)),stringsAsFactors=FALSE);og<-og[og$depth>=DCM_LO&og$depth<=DCM_HI,]
    TD<-NULL
    TC<-lapply(c(NA,2,5),function(km){g<-ref_grid(pool,km);g$day<-median(pool$day);L<-lp_fixed(fit,factorize(g,train),train)%*%t(B)
      if(!is.na(km)){cd<-curve_dcm(L,g);TD<<-rbind(TD,do.call(rbind,lapply(REGS,function(rg){Mx<-cd[[rg]];data.frame(model=id,setting=sprintf("%g km",km),Region=rg,
        peak=qs(Mx$peak,.5),peak_lo=qs(Mx$peak,.025),peak_hi=qs(Mx$peak,.975),depth=qs(Mx$depth,.5),stringsAsFactors=FALSE)})))}
      data.frame(model=id,setting=if(is.na(km))"median distance" else sprintf("%g km",km),Region=g$Region,depth=g$depth,
        med=exp(apply(L,1,median)),lo=exp(apply(L,1,quantile,.025)),hi=exp(apply(L,1,quantile,.975)),stringsAsFactors=FALSE)})
    tc<-do.call(rbind,TC);write.csv(TD,file.path(OUT_DIR,"curves",paste0(id,"_typdcm.csv")),row.names=FALSE);write.csv(tc,file.path(OUT_DIR,"curves",paste0(id,"_typical_curves.csv")),row.names=FALSE)
    write.csv(og,file.path(OUT_DIR,"curves","observed_geomean.csv"),row.names=FALSE)
    plot_typical(tc[,-1],og,paste0(id,"_typical"),sprintf("%s: typical curve by Region",id))}
  say("PLOT DONE",id);quit(save="no")
}
if(MODE=="plotcombine") {
  pool<-prep_all()
  obs<-curve_table(pool,outer(pool$chl_norm,TH,">")*1,"observed");write.csv(obs,file.path(OUT_DIR,"curves","observed.csv"),row.names=FALSE)
  plot_style(obs,"Observed share of casts at each enhancement level by depth","observed_levels")
  fs<-file.path(OUT_DIR,"curves",paste0(MODELS26,".csv"));ok<-file.exists(fs);MO<-MODELS26[ok]
  say("models with curves:",paste(MO,collapse=", "),if(any(!ok))paste("| MISSING:",paste(MODELS26[!ok],collapse=", ")) else "")
  all<-do.call(rbind,c(list(obs),lapply(fs[ok],read.csv,stringsAsFactors=FALSE)))
  ab<-all[all$model!="observed",];ob<-all[all$model=="observed",];k<-function(z)paste(z$Region,z$depth,z$threshold)
  ab$obs<-ob$prob[match(k(ab),k(ob))];ab$gap<-abs(ab$prob-ab$obs)
  t1<-tapply(ab$gap,list(factor(ab$model,levels=MO),paste0(ab$threshold+1,"x")),mean);t1<-cbind(t1,all_thresholds=tapply(ab$gap,factor(ab$model,levels=MO),mean))
  t1<-as.data.frame(round(t1,4))
  fi<-file.path(OUT_DIR,"curves",paste0(MO,"_info.csv"));info<-do.call(rbind,lapply(fi[file.exists(fi)],read.csv,stringsAsFactors=FALSE))
  if(!is.null(info)){t1$edf<-round(info$edf[match(rownames(t1),info$model)]);t1$fit_min<-info$fit_min[match(rownames(t1),info$model)]}
  t1<-t1[order(t1$all_thresholds),,drop=FALSE]
  say("IN-SAMPLE FIT (Gage's yardstick): mean |predicted - observed| P(> threshold) over Region x 1 m depth cells, 10-150 m, all casts, new cast on a new date (lower = better); edf = effective degrees of freedom of the full fit (complexity), fit_min = its fit time:")
  print(t1)
  g<-GRID26[GRID26$id%in%MO,]
  if(nrow(g)){g$gap<-t1[g$id,"all_thresholds"];if(!is.null(t1$edf))g$edf<-t1[g$id,"edf"] else g$edf<-NA
    say("   grid main effects: mean in-sample gap (and mean edf) of the grid models with each choice:")
    for(v in c("base","cast")){e<-tapply(g$gap,g[[v]],mean);f<-tapply(g$edf,g[[v]],mean)
      say(sprintf("   %-5s %s",v,paste(sprintf("%s: %.4f (edf %.0f)",names(e),e,f[names(e)]),collapse=" | ")))}}
  say("   by Region (all thresholds):");print(round(tapply(ab$gap,list(ab$Region,factor(ab$model,levels=MO)),mean),4))
  say("   by depth band, Pacific Regions only (all thresholds):");pa<-!grepl(" RS$",ab$Region)
  print(round(tapply(ab$gap[pa],list(cut(ab$depth[pa],c(9,20,60,100,150)),factor(ab$model[pa],levels=MO)),mean),4))
  say("   by depth band, Red Sea Regions only (all thresholds):")
  print(round(tapply(ab$gap[!pa],list(cut(ab$depth[!pa],c(9,20,60,100,150)),factor(ab$model[!pa],levels=MO)),mean),4))
  write.csv(ab,file.path(OUT_DIR,"insample_gaps.csv"),row.names=FALSE);write.csv(t1,file.path(OUT_DIR,"insample_table.csv"))
  for(bb in list(c(10,20),c(100,150))){s<-all$depth>=bb[1]&all$depth<=bb[2]&all$threshold==0.5
    say(sprintf("P(> 1.5x) at %d-%d m, mean over Region x depth cells (observed and each model; new cast on a new date):",bb[1],bb[2]))
    print(round(tapply(all$prob[s],list(all$Region[s],factor(all$model[s],levels=c("observed",MO))),mean),3))}
  top<-head(rownames(t1),6);keep<-MO;RIB<-top[1]
  fd<-file.path(OUT_DIR,"curves",paste0(MO,"_datesd.csv"));ds<-do.call(rbind,lapply(fd[file.exists(fd)],read.csv,stringsAsFactors=FALSE))
  if(!is.null(ds)){ds<-ds[ds$depth%in%c(20,40,60,100,140),]
    say("Implied date SD (log scale) of a new date by Region and depth, full-data fits (residual SD of a single row in the last block, for scale):")
    for(dd in c(20,40,60,100,140)){z<-ds[ds$depth==dd,];say(sprintf("   date SD at %d m:",dd));print(round(tapply(z$date_sd,list(z$Region,factor(z$model,levels=MO)),mean),3))}
    z<-ds[ds$depth%in%c(40,140),];say("   residual SD at 40 m and 140 m (RR-R; the same spread model in every fit):")
    z<-z[z$model==MO[1],];print(round(tapply(z$resid_sd,list(z$Region,z$depth),mean),3))}
  fr<-file.path(OUT_DIR,"curves",paste0(MO,"_resd.csv"));rs<-do.call(rbind,lapply(fr[file.exists(fr)],read.csv,stringsAsFactors=FALSE))
  if(!is.null(rs)){say("Random-effect SDs (log scale, full from 30 m down) in the full-data fits (rows: term; columns: model):")
    print(round(tapply(rs$sd,list(factor(rs$term,levels=unique(rs$term)),factor(rs$model,levels=MO)),mean),3))}
  ft2<-file.path(OUT_DIR,"curves",paste0(MO,"_typdcm.csv"));td<-do.call(rbind,lapply(ft2[file.exists(ft2)],read.csv,stringsAsFactors=FALSE))
  if(!is.null(td)){cl<-pool[!duplicated(pool$cast_g),]
    say("Casts within 2 km / 5 km of shore by Region (typical curves at those distances rest on these):",paste(sprintf("%s %d/%d",sort(unique(as.character(cl$Region))),
      tapply(cl$dist<=2,as.character(cl$Region),sum),tapply(cl$dist<=5,as.character(cl$Region),sum)),collapse=" | "))
    for(st in c("2 km","5 km"))for(v in c("peak","depth")){z<-td[td$setting==st,]
      say(sprintf("Typical-curve DCM %s at %s, full-data fits (rows: Region; columns: model):",v,st));print(round(tapply(z[[v]],list(z$Region,factor(z$model,levels=MO)),mean),if(v=="peak")2 else 0))}
    z<-td[td$setting=="2 km",];say("   95% interval of the 2 km peak (lo-hi):")
    print(tapply(sprintf("%.1f-%.1f",z$peak_lo,z$peak_hi),list(z$Region,factor(z$model,levels=MO)),function(x)x[1]))}
  say("plots compare all models:",paste(keep,collapse=", "))
  for(th in TH)plot_compare(all,th,sprintf("compare_%gx",1+th),keep=keep)
  ft<-file.path(OUT_DIR,"curves",paste0(keep,"_typical_curves.csv"));tc<-do.call(rbind,lapply(ft[file.exists(ft)],read.csv,stringsAsFactors=FALSE))
  og<-file.path(OUT_DIR,"curves","observed_geomean.csv")
  if(!is.null(tc)&&file.exists(og))plot_typN(tc[tc$setting=="2 km",],read.csv(og,stringsAsFactors=FALSE),"typical_best_2km")
  pl<-list.files(file.path(OUT_DIR,"plots"),full.names=TRUE);say(length(pl),"plot files")
  z<-file.path(dirname(OUT_DIR),"round26_plots.zip");old<-setwd(file.path(OUT_DIR,"plots"))
  r<-tryCatch(utils::zip(z,basename(pl),flags="-q"),error=function(e)1);setwd(old)
  if(!identical(as.integer(r),0L)||!file.exists(z)){z<-sub("zip$","tar.gz",z);old<-setwd(OUT_DIR);utils::tar(z,"plots",compression="gzip");setwd(old)}
  say("zip:",z);say("PLOTCOMBINE DONE")
}
EOF_R
(cd "$run" && md5sum -c --quiet) <<'SUMS' || { echo "embedded r26.R corrupted (bad download/upload?); nothing submitted"; exit 1; }
b83267a8d6c2e01909158937f7399d21  r26.R
SUMS
common="export DATA_DIR=$data CTD_INPUT=$ctd OUT_DIR=$run/results CV_K=$K"
mk() {  # name array cpus mem time mode log
cat > "$run/$1.slurm" <<EOF_SLURM
#!/bin/bash
#SBATCH --job-name=$1
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --cpus-per-task=$3
#SBATCH --mem=$4
#SBATCH --time=$5
${2:+#SBATCH --array=$2}
#SBATCH --output=$run/$7
source $run/ibex_environment.sh
$common MODE=$6 NTHREADS=$3
Rscript --vanilla $run/r26.R
EOF_SLURM
}
mk dcm-r26 "0-$last" 16 128G 12:00:00 fold 'r26_fold_%a_%A.log'
mk dcm-r26-comb "" 2 32G 02:00:00 combine 'r26_combine_%j.log'
mk dcm-r26p "0-7" 16 128G 12:00:00 plot 'r26p_fit_%a_%A.log'
mk dcm-r26p-comb "" 2 32G 02:00:00 plotcombine 'r26p_combine_%j.log'

echo; echo "=== fold check and model list (nothing is fitted)"
echo "(audit runs on a compute node via srun; waits for a slot)"
if ! srun --partition=batch --job-name=dcm-r26-audit --nodes=1 --ntasks=1 --cpus-per-task=2 --mem=32G --time=00:30:00 \
  bash -c "source '$run/ibex_environment.sh' >/dev/null 2>&1; MODE=audit DATA_DIR='$data' CTD_INPUT='$ctd' OUT_DIR='$run/results' CV_K=$K Rscript --vanilla '$run/r26.R'" 2>&1 | tee "$run/r26_audit.log"; then
  echo "AUDIT FAILED: nothing submitted. Paste this output to Claude."; exit 3
fi
grep -q "AUDIT OK" "$run/r26_audit.log" || { echo "AUDIT did not finish: nothing submitted. Paste this output to Claude."; exit 3; }
echo "$run" > logs/latest_round26_run.txt
echo; echo "=== submitting $((last+1)) fold fits + summary, and 8 full-data plot fits + plots"
arr=$(sbatch --parsable "$run/dcm-r26.slurm")
sbatch --dependency=afterany:$arr "$run/dcm-r26-comb.slurm"
parr=$(sbatch --parsable "$run/dcm-r26p.slurm")
sbatch --dependency=afterany:$parr "$run/dcm-r26p-comb.slurm"
sleep 3; squeue -u "${USER:-$(whoami)}" -n dcm-r26,dcm-r26-comb,dcm-r26p,dcm-r26p-comb -o "%.18i %.14j %.9T %.10M %.6C %R" || true
echo "=== END. Progress: bash 103_round26_status.sh"
