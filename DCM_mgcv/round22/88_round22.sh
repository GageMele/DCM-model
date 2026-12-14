#!/bin/bash
# Round 22 (mgcv): depth binning test. 1 m reference + 2, 5, 10 m bins x mean / geometric mean / median / bin-centre row,
# each fitted to all casts with N0, G3r and BH7 (39 fits); every fit is scored against the observed 1 m data
# (P(> 1.5x ... 6x) by Region x 1 m depth) with its fit time. Nothing runs on the login node: the binning check runs
# via srun on a compute node, then one Slurm array (39 fits; 16 CPUs, 128 GB, up to 1 day each) and a summary job.
# Writes only to round22/<new run>.
set -euo pipefail
root=/ibex/user/meleg/DCM_MODEL
cd "$root"
src=$(cat logs/latest_family20_experiment.txt)
data=$(readlink -f "$src/data")
ctd=${CTD_INPUT:-$root/data/raw/CTD_NOAA_WHOI_KAUST.csv}
[ -f "$ctd" ] || ctd=$(find "$root" -maxdepth 4 -name 'CTD_NOAA_WHOI_KAUST.csv' 2>/dev/null | head -1 || true)
[ -n "$ctd" ] && [ -f "$ctd" ] || { echo "raw CTD csv not found; nothing created"; exit 1; }
[ -f "$data/primary_p100_all.rds" ] || { echo "missing $data/primary_p100_all.rds; nothing created"; exit 1; }
K=5; last=38
run="$root/round22/run_$(date -u +%Y%m%dT%H%M%SZ)"
mkdir -p "$run/results"
echo; echo "data:     $data"; echo "raw CTD:  $ctd"; echo "run dir:  $run"
cp "$src/ibex_environment.sh" "$run/ibex_environment.sh"
cat > "$run/r22.R" <<'EOF_R'
#!/usr/bin/env Rscript
# Round 22 (mgcv, 14 Dec 2026): DEPTH BINNING TEST. Gage: can binning / averaging the 1 m rows make the fits faster
# without losing the ability to show the probability of enhancement at depth? Every cast's 1 m rows are binned into
# 2, 5 or 10 m depth bins from 10 m, and each bin's chl/surface is taken by one of four methods:
#   mean    arithmetic mean of chl in the bin (/ surface)
#   gmean   geometric mean (mean of log chl/surface)
#   median  median chl in the bin
#   mid     the single 1 m row at the bin centre (thinning: 11, 13, ... m for 2 m bins; 12, 17, ... for 5 m; 15, 25, ...
#           for 10 m)
# plus the 1 m reference (every row), 13 settings in all, each fitted with three formulas of increasing structure:
#   N0   original-notebook form on the log scale: one residual SD, rows independent, unanchored date offset
#   G3r  anchored offset + slope random effects by Region, spread by Region x depth, AR(1) in cast (round 13)
#   BH7  current model: 6-bump random profiles, AR(1) date profiles outside the Red Sea, spread, AR(1) in cast
# 39 full-data fits (MODE=fit, array task = formula x setting). The yardstick is the same for all: every fit predicts
# P(chl/surface > 1.5x ... 6x) for ALL 1 m depths of all casts (new cast on a new date) and is compared with the
# observed 1 m data by Region x 1 m depth (Gage's in-sample yardstick, as round 21), so binning cannot hide what it
# loses. Also: fit time and speed-up over 1 m, AR(1) rho between neighbouring bins, typical-curve peak and depth at
# 2 km vs the 1 m fit, and the enhancement-level and observed-vs-model plots. MODE=audit: binning check, nothing fitted;
# MODE=combine: tables and plots. The rest of this file is round 21's code (data preparation, models, scores); its
# notes follow.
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
BIN_W<-1               # depth bin width of the fitted rows (round 22 sets it per task)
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
set_dates<-function(pool,R){x<-pool[!duplicated(pool$date_g),c("date_g","Region","day")];x<-x[order(x$Region,x$day),];x$Region<-as.character(x$Region)
  POOL_DATES<<-x;QL<<-lapply(seq_along(REGS),function(k){y<-x[x$Region==REGS[k],];Q<-ou_prec(y$day,R);Q<-rbind(0,cbind(0,Q));Q[1,1]<-1
    dimnames(Q)<-list(c("other",y$date_g),c("other",y$date_g));Q})
  KNOTS<<-setNames(lapply(QL,function(Q)factor(sort(rownames(Q)),levels=sort(rownames(Q)))),paste0("dM",seq_along(REGS),"_f"))}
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
  rho<-0;st<-cast_start(train);i<-which(!st&c(FALSE,diff(train$depth)>0&diff(train$depth)<=1.5*BIN_W))   # neighbouring metres, or neighbouring bins (round 22)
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
  g$date_g<-"new";g$cast_g<-"new";g$cruise_g<-"new";g$enso<-pool$enso[1];g$phase<-pool$phase[1]
  g
}
fixed_cols<-function(fit){rc<-unlist(lapply(fit$smooth,function(sm)if(inherits(sm,"random.effect")||inherits(sm,"mrf.smooth"))sm$first.para:sm$last.para));setdiff(seq_along(coef(fit)),rc)}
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

# ---------------------------------------------------------------- round 21
MODELS21<-c("N0","Q1","G2","G3r","B","BC","BH7","BH7S","BH7R","BH7D")
KNOTS_AR<-NULL
build_model<-function(id){
  ANCH<<-TRUE;BUMP_C<<-c(30,55,80,105,130,155);SPREAD<<-"~ Region + s(depth,by=Region,k=8,bs='cr')"
  KNOTS<<-if(id%in%c("BH7","BH7S","BH7R","BH7D"))KNOTS_AR else NULL   # mrf date factors only in the AR(1)-date models
  base<-c(CURVE,DT_BO,DIST_BO)
  switch(id,
    N0=M(id,"original-notebook form, log scale: one residual SD, rows independent, unanchored date offset",c(base,"s(date_f,bs='re')"),"gaussian"),
    Q1=M(id,"ordinal F1 / Q1: enhancement bins, anchored date and cast offsets",c(base,RE_10o),"ocat"),
    G2=M(id,"round 12 G2: anchored offset + slope (one SD each), spread, AR(1)",c(base,RE_10),"gaussian",spread=TRUE,ar=TRUE),
    G3r=M(id,"round 13 G3r: anchored offset + slope, SDs by Region, spread, AR(1)",c(base,RE_REG),"gaussian",spread=TRUE,ar=TRUE),
    B=M(id,"B (G4r): 6-bump random profiles, SDs by Region, spread, AR(1)",c(base,RE_B_REG),"gaussian",spread=TRUE,ar=TRUE),
    BC=M(id,"round 17 BC: B + Pacific cruise random profile",c(base,RE_B_REG,RE_CRUISE),"gaussian",spread=TRUE,ar=TRUE),
    BH7=M(id,"round 19 BH7: B with AR(1) date profiles outside the Red Sea",c(base,RE_BH()),"gaussian",spread=TRUE,ar=TRUE),
    BH7S=M(id,"BH7 + anchored offset + slope by Region (G3r's effects)",c(base,RE_BH(),RE_REG),"gaussian",spread=TRUE,ar=TRUE),
    BH7R=M(id,"BH7 with the dT x depth effect by Region instead of by Ocean",c(CURVE,DT_BR,DIST_BO,RE_BH()),"gaussian",spread=TRUE,ar=TRUE),
    BH7D=M(id,"BH7 without the per-cast bumps (date bumps only; casts via AR(1) and spread)",c(base,grep("castR",RE_BH(),value=TRUE,invert=TRUE)),"gaussian",spread=TRUE,ar=TRUE),
    stop("unknown model ",id))
}
COMBOS<-lapply(MODELS21,function(x)c(x,"7"))
prep_all<-function(){P<-pool_of();pool<-P$d;REGS<<-sort(unique(as.character(pool$Region)));set_dates(pool,7)
  KNOTS_AR<<-KNOTS[paste0("dM",which(AR_REG(REGS)),"_f")];pool}
XB<-c(9,15,20,60,100,120,151)   # depth bands for the exceedance table
XT<-c(1,3,6)                    # thresholds TH[XT] = 1.5x, 3x, 6x

# ---------------------------------------------------------------- round 22: depth binning
SET22<-c("1m",as.vector(t(outer(c(2,5,10),c("mean","gmean","median","mid"),function(w,mt)paste0(w,"m_",mt)))))
FORM22<-c("N0","G3r","BH7")
METHOD_TXT<-c(mean="arithmetic mean of chl in the bin",gmean="geometric mean (mean of log chl/surface)",median="median chl in the bin",mid="the single 1 m row at the bin centre (thinning)")
say(sprintf("Round 22: MODE %s | pool %s | settings %s | formulas %s | data %s",MODE,CV_POOL,paste(SET22,collapse=", "),paste(FORM22,collapse=", "),DATA_DIR))
# Bin each cast's rows into depth bins of W m from 10 m: [10,10+W), [10+W,10+2W), ...; a bin keeps the rows it has
# (a cast with gaps gives partial bins; the last bin, 150 m, may hold one row). chl/surface of the bin by the method;
# depth = mean depth of the rows in the bin (mid: the row's own depth); every other numeric column = mean over the
# bin (dT, temperature, ...; cast-level columns are constant). Depth-derived columns (anchor, bumps, ...) are rebuilt
# from the bin depth by features() and factorize().
bin_pool<-function(d,W,method) {
  if(W<=1)return(d)
  b<-floor((d$depth-10)/W);key<-paste(d$cast_g,b,sep="\r");g<-match(key,unique(key))
  if(method=="mid"){tgt<-10+b*W+floor(W/2);o<-order(g,abs(d$depth-tgt),d$depth);keep<-o[!duplicated(g[o])]
    out<-d[sort(keep),,drop=FALSE];return(out[order(out$cast_g,out$depth),,drop=FALSE])}
  first<-which(!duplicated(g));out<-d[first,,drop=FALSE]
  num<-names(d)[vapply(d,is.numeric,logical(1))]
  for(v in num){x<-d[[v]];ok<-is.finite(x);s<-rowsum(ifelse(ok,x,0),g,reorder=FALSE);n<-rowsum(as.numeric(ok),g,reorder=FALSE)
    out[[v]]<-ifelse(n[,1]>0,s[,1]/pmax(n[,1],1),NA_real_)}
  r<-pmax(as.numeric(d$chl_norm)+1,0.01);nr<-as.numeric(table(factor(g,levels=seq_along(first))))
  out$chl_norm<-switch(method,
    mean=rowsum(r,g,reorder=FALSE)[,1]/nr-1,
    gmean=exp(rowsum(log(r),g,reorder=FALSE)[,1]/nr)-1,
    median=as.numeric(tapply(r,factor(g,levels=seq_along(first)),median))-1,
    stop("unknown binning method ",method))
  out$bin_rows<-nr
  out<-features(out)
  out[order(out$cast_g,out$depth),,drop=FALSE]
}
setting_of<-function(s){if(s=="1m")return(list(W=1,method="none"));p<-strsplit(s,"m_")[[1]];list(W=as.numeric(p[1]),method=p[2])}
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
peak_of<-function(tc){do.call(rbind,lapply(split(tc,tc$Region),function(x){i<-which.max(x$med)
  data.frame(Region=x$Region[1],peak=x$med[i],peak_depth=x$depth[i],stringsAsFactors=FALSE)}))}

if(MODE=="audit") {
  pool<-prep_all();say(sprintf("1 m pool: %d casts, %d rows",length(unique(pool$cast_g)),nrow(pool)))
  for(s in SET22[-1]){st<-setting_of(s);t0<-proc.time()[["elapsed"]];b<-bin_pool(pool,st$W,st$method)
    say(sprintf("  %-10s %6d rows (%4.1f%% of 1 m) | casts %d | binned in %.1f s | P(>1.5x) below 100 m %.3f (1 m rows %.3f) | median rows per bin %s",
      s,nrow(b),100*nrow(b)/nrow(pool),length(unique(b$cast_g)),proc.time()[["elapsed"]]-t0,mean(b$chl_norm[b$depth>100]>0.5),
      mean(pool$chl_norm[pool$depth>100]>0.5),if(is.null(b$bin_rows))"1" else format(median(b$bin_rows))))
    if(any(!is.finite(b$log_ratio))||any(!is.finite(b$dT)))stop("non-finite values after binning ",s)}
  for(id in FORM22){m<-build_model(id);say(sprintf("  %-4s %s | %d terms",id,m$what,length(m$terms)))}
  say("AUDIT OK");quit(save="no")
}
if(MODE=="fit") {
  task<-as.integer(env("SLURM_ARRAY_TASK_ID",env("CV_TASK","0")));id<-FORM22[task%/%length(SET22)+1];s<-SET22[task%%length(SET22)+1]
  st<-setting_of(s);BIN_W<<-st$W;lab<-paste(id,s)
  pool<-prep_all();m<-build_model(id);pb<-bin_pool(pool,st$W,st$method)
  say(sprintf("%s: %s, setting %s (%s) | fitted to %d casts / %d rows (1 m: %d rows)",lab,m$what,s,if(st$W>1)METHOD_TXT[[st$method]] else "every 1 m row",
    length(unique(pb$cast_g)),nrow(pb),nrow(pool)))
  train<-factorize(pb,pb);t0<-proc.time()[["elapsed"]];F<-fit_model(m,train);fm<-(proc.time()[["elapsed"]]-t0)/60
  say(sprintf("fitted %s in %.1f min, rho %.3f",lab,fm,F$rho))
  # Predictions for every 1 m row of every cast (new cast on a new date), compared with the observed 1 m data.
  nd<-factorize(pool,pb);p<-parts_marg(F,m,nd,train);P<-exceed(p)
  ct<-curve_table(pool,P,lab);ct$formula<-id;ct$setting<-s
  write.csv(ct,file.path(OUT_DIR,"curves",paste0(id,"_",s,".csv")),row.names=FALSE)
  obs<-curve_table(pool,outer(pool$chl_norm,TH,">")*1,"observed");k<-function(z)paste(z$Region,z$depth,z$threshold)
  gap<-abs(ct$prob-obs$prob[match(k(ct),k(obs))])
  plot_style(ct,sprintf("%s fitted to %s data: predicted share of new casts at each enhancement level (1 m depths)",id,s),paste0(id,"_",s,"_levels"))
  ty<-NULL
  if(m$family!="ocat"){fit<-F$fit;fx<-fixed_cols(fit);B<-rmvn2(NB,coef(fit)[fx],fit$Vp[fx,fx]);g<-ref_grid(pool,2);g$day<-median(pool$day)
    L<-lp_fixed(fit,factorize(g,train),train)%*%t(B)
    ty<-data.frame(formula=id,setting=s,Region=g$Region,depth=g$depth,med=exp(apply(L,1,median)),lo=exp(apply(L,1,quantile,.025)),hi=exp(apply(L,1,quantile,.975)),stringsAsFactors=FALSE)
    write.csv(ty,file.path(OUT_DIR,"curves",paste0(id,"_",s,"_typical.csv")),row.names=FALSE)}
  sm<-data.frame(formula=id,setting=s,width=st$W,method=st$method,rows=nrow(pb),fit_min=fm,rho=F$rho,gap_all=mean(gap),
    gap15=mean(gap[ct$threshold==0.5]),gap3=mean(gap[ct$threshold==2]),gap6=mean(gap[ct$threshold==5]),
    surf_pred=mean(P[pool$depth<=15,1]),surf_obs=mean(pool$chl_norm[pool$depth<=15]>0.5),
    deep_pred=mean(P[pool$depth>100,1]),deep_obs=mean(pool$chl_norm[pool$depth>100]>0.5),stringsAsFactors=FALSE)
  write.csv(sm,file.path(OUT_DIR,"folds",paste0(id,"_",s,"_summary.csv")),row.names=FALSE)
  print(sm,row.names=FALSE);say("FIT DONE",lab);quit(save="no")
}
if(MODE=="combine") {
  pool<-prep_all()
  obs<-curve_table(pool,outer(pool$chl_norm,TH,">")*1,"observed");obs$formula<-"observed";obs$setting<-"observed"
  sf<-list.files(FD,"_summary\\.csv$",full.names=TRUE);sm<-do.call(rbind,lapply(sf,read.csv,stringsAsFactors=FALSE))
  say(sprintf("%d of %d fits finished",if(is.null(sm))0 else nrow(sm),length(SET22)*length(FORM22)))
  if(is.null(sm))quit(save="no")
  miss<-setdiff(as.vector(outer(FORM22,SET22,paste)),paste(sm$formula,sm$setting));if(length(miss))say("MISSING:",paste(miss,collapse=", "))
  sm$formula<-factor(sm$formula,levels=FORM22);sm$setting<-factor(sm$setting,levels=SET22);sm<-sm[order(sm$formula,sm$setting),]
  base<-sm[sm$setting=="1m",c("formula","fit_min","gap_all")];names(base)[2:3]<-c("fit_1m","gap_1m")
  sm<-merge(sm,base,by="formula",all.x=TRUE,sort=FALSE);sm<-sm[order(sm$formula,sm$setting),]
  sm$speedup<-sm$fit_1m/sm$fit_min;sm$gap_change<-sm$gap_all-sm$gap_1m
  say("IN-SAMPLE FIT against the observed 1 m data (Gage's yardstick): mean |predicted - observed| P(> threshold) over Region x 1 m depth cells,")
  say("every fit predicts all 1 m depths of all casts (new cast on a new date). gap_change = gap - the same formula's 1 m gap (+ = worse); speedup = 1 m fit time / this fit time")
  print(data.frame(formula=sm$formula,setting=sm$setting,rows=sm$rows,fit_min=round(sm$fit_min,1),speedup=round(sm$speedup,1),rho=round(sm$rho,3),
    gap_all=round(sm$gap_all,4),gap_change=sprintf("%+.4f",sm$gap_change),gap_1.5x=round(sm$gap15,4),gap_3x=round(sm$gap3,4),gap_6x=round(sm$gap6,4),
    surf_pred=round(sm$surf_pred,3),surf_obs=round(sm$surf_obs,3),deep_pred=round(sm$deep_pred,3),deep_obs=round(sm$deep_obs,3)),row.names=FALSE)
  write.csv(sm,file.path(OUT_DIR,"r22_summary.csv"),row.names=FALSE)
  cf<-file.path(OUT_DIR,"curves",paste0(as.vector(outer(FORM22,SET22,paste,sep="_")),".csv"));cf<-cf[file.exists(cf)];cu<-do.call(rbind,lapply(cf,read.csv,stringsAsFactors=FALSE))
  if(!is.null(cu)){k<-function(z)paste(z$Region,z$depth,z$threshold);cu$gap<-abs(cu$prob-obs$prob[match(k(cu),k(obs))])
    for(id in intersect(FORM22,unique(cu$formula))){x<-cu[cu$formula==id,]
      say(sprintf("   %s: in-sample gap by Region (all thresholds):",id));print(round(tapply(x$gap,list(x$Region,factor(x$setting,levels=SET22)),mean),4))
      pa<-!grepl(" RS$",x$Region);say(sprintf("   %s: in-sample gap by depth band, Pacific Regions only:",id))
      print(round(tapply(x$gap[pa],list(cut(x$depth[pa],c(9,20,60,100,150)),factor(x$setting[pa],levels=SET22)),mean),4))
      for(w in c(2,5,10)){keep<-c(paste(id,"1m"),paste(id,paste0(w,"m_",c("mean","gmean","median","mid"))))
        al<-rbind(obs[,c("model","Region","depth","threshold","bin","prob")],x[,c("model","Region","depth","threshold","bin","prob")])
        for(th in TH[c(1,3,6)])plot_compare(al,th,sprintf("compare_%s_%dm_%gx",id,w,1+th),keep)}}}
  tf<-list.files(file.path(OUT_DIR,"curves"),"_typical\\.csv$",full.names=TRUE);ty<-do.call(rbind,lapply(tf,read.csv,stringsAsFactors=FALSE))
  if(!is.null(ty)){say("Typical curve at 2 km (date and cast effects at zero): peak chl/surface and its depth by Region, each setting (1 m = reference)")
    for(id in intersect(FORM22,unique(ty$formula))){x<-ty[ty$formula==id,];pk<-do.call(rbind,lapply(split(x,x$setting),function(z)cbind(setting=z$setting[1],peak_of(z))))
      t1<-tapply(sprintf("%.2fx @%d",pk$peak,as.integer(pk$peak_depth)),list(pk$Region,factor(pk$setting,levels=SET22)),function(v)v[1])
      say(sprintf("   %s:",id));print(noquote(t1))
      r<-x[x$setting=="1m",];if(nrow(r)){kk<-paste(x$Region,x$depth);x$d<-abs(log(x$med)-log(r$med[match(kk,paste(r$Region,r$depth))]))
        say(sprintf("   %s: mean |log difference| of the typical curve from the 1 m fit, by Region (0.05 = 5%%):",id))
        print(round(tapply(x$d,list(x$Region,factor(x$setting,levels=SET22)),mean),3))}}}
  pl<-list.files(file.path(OUT_DIR,"plots"),full.names=TRUE);say(length(pl),"plot files")
  z<-file.path(dirname(OUT_DIR),"round22_plots.zip");old<-setwd(file.path(OUT_DIR,"plots"))
  r<-tryCatch(utils::zip(z,basename(pl),flags="-q"),error=function(e)1);setwd(old)
  if(!identical(as.integer(r),0L)||!file.exists(z)){z<-sub("zip$","tar.gz",z);old<-setwd(OUT_DIR);utils::tar(z,"plots",compression="gzip");setwd(old)}
  say("zip:",z);say("COMBINE DONE")
}
EOF_R
(cd "$run" && md5sum -c --quiet) <<'SUMS' || { echo "embedded r22.R corrupted (bad download/upload?); nothing submitted"; exit 1; }
82c028fc75e0270c1940c28749dcb269  r22.R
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
Rscript --vanilla $run/r22.R
EOF_SLURM
}
mk dcm-r22 "0-$last" 16 128G 1-00:00:00 fit 'r22_fit_%a_%A.log'
mk dcm-r22-comb "" 2 32G 02:00:00 combine 'r22_combine_%j.log'

echo; echo "=== binning check and model list (nothing is fitted)"
echo "(check runs on a compute node via srun; waits for a slot)"
if ! srun --partition=batch --job-name=dcm-r22-audit --nodes=1 --ntasks=1 --cpus-per-task=2 --mem=32G --time=00:30:00 \
  bash -c "source '$run/ibex_environment.sh' >/dev/null 2>&1; MODE=audit DATA_DIR='$data' CTD_INPUT='$ctd' OUT_DIR='$run/results' CV_K=$K Rscript --vanilla '$run/r22.R'" 2>&1 | tee "$run/r22_audit.log"; then
  echo "AUDIT FAILED: nothing submitted. Paste this output to Claude."; exit 3
fi
grep -q "AUDIT OK" "$run/r22_audit.log" || { echo "AUDIT did not finish: nothing submitted. Paste this output to Claude."; exit 3; }
echo "$run" > logs/latest_round22_run.txt
echo; echo "=== submitting $((last+1)) full-data fits (3 formulas x 13 settings) + summary and plots"
arr=$(sbatch --parsable "$run/dcm-r22.slurm")
sbatch --dependency=afterany:$arr "$run/dcm-r22-comb.slurm"
sleep 3; squeue -u "${USER:-$(whoami)}" -n dcm-r22,dcm-r22-comb -o "%.18i %.14j %.9T %.10M %.6C %R" || true
echo "=== END. Progress: bash 89_round22_status.sh"
