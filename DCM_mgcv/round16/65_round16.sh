#!/bin/bash
# Round 16 (mgcv): the two remaining misses of the chosen model B (round 15). Simulated Red Sea casts are
# too broad and not peaked enough, so N9 and N12 give each cast a random profile from narrower bumps
# (9 of 13 m, 12 of 10 m, against 6 of 20 m); the Pacific is too low at 120-150 m, so BdR lets the dT x depth
# effect differ by Region. Same DCM tables and held-out DCM scores as round 15.
# One Slurm job (16 CPUs, 160 GB, up to 1 day; expect ~2-3 h). Writes only to round16/<new run folder>.
set -euo pipefail
root=/ibex/user/meleg/DCM_MODEL
cd "$root"
src=$(cat logs/latest_family20_experiment.txt)
data=$(readlink -f "$src/data")
ctd=${CTD_INPUT:-$root/data/raw/CTD_NOAA_WHOI_KAUST.csv}
[ -f "$ctd" ] || ctd=$(find "$root" -maxdepth 4 -name 'CTD_NOAA_WHOI_KAUST.csv' 2>/dev/null | head -1 || true)
[ -n "$ctd" ] && [ -f "$ctd" ] || { echo "raw CTD csv not found (needed for temperature); nothing created"; exit 1; }
for f in primary_p75_frozen primary_validation primary_reserve; do
  [ -f "$data/$f.rds" ] || { echo "missing $data/$f.rds; nothing created"; exit 1; }
done
run="$root/round16/run_$(date -u +%Y%m%dT%H%M%SZ)"
mkdir -p "$run/results"
echo; echo "data:     $data"; echo "raw CTD:  $ctd"; echo "run dir:  $run"
cp "$src/ibex_environment.sh" "$run/ibex_environment.sh"
cat > "$run/round16.R" <<'EOF_R'
#!/usr/bin/env Rscript
# Round 16 (mgcv): the two misses of the round-15 model B (= G4r, kept after round 15 showed MLD adds
# nothing once dT is in). Base: Region depth curves, dT by Ocean, log10 distance x depth by Ocean, a smooth
# random profile per date and per cast made of 6 Gaussian bumps (width 20 m) with SDs by Region, residual
# spread by Region x depth, AR(1) within cast. Response y = log(chl / surface chl), all 1 m rows.
# Misses: (1) simulated Red Sea casts too broad and not peaked enough (FWHM 43 m vs 34 m observed, share of
# casts above 10x 0.57 vs 0.76): 20 m bumps cannot make a 20-30 m wide peak; (2) Pacific too low at
# 120-150 m (Mariana median 2.3 vs 3.2): the dT x depth effect is shared by all Pacific Regions.
# Models:
#   B    the base (round 15 B)
#   N9   B with 9 random-profile bumps of width 13 m (centres 25-155 m)
#   N12  B with 12 bumps of width 10 m (centres 20-160 m)
#   BdR  B with the dT x depth effect by Region instead of by Ocean
# The three DCM numbers agreed with Gage on 7 Dec, per Region, from profiles on 10-150 m after a +-2 m
# running mean of y (the same for observed and predicted profiles):
#   peak ratio (max chl / surface), peak depth, FWHM of the enhancement (ratio - 1, as in the 2025
#   notebook), and integrated excess = sum over depth of (ratio - 1) x 1 m.
#   1. typical curve: the Region's curve with date and cast effects at zero, at the Region's median dT
#      profile and MLD, at its median distance, 2 km and 5 km; 95% intervals from 500 draws of the
#      fixed coefficients (mgcv's Bayesian posterior).
#   2. per-cast peaks: profiles of new casts simulated with their random profile and AR(1) noise, for
#      every primary cast's covariates; quantiles by Region against the observed casts.
#   3. integrated excess, from both of the above.
# Held-out scoring (validation and reserve casts, date and cast effects new): elpd_cast and coverage as
# before, plus for each cast with 10-150 m covered: CRPS of log peak ratio, peak depth and excess from
# NSIM simulated profiles, and 80% coverage of each; by Region, predicted vs observed per-cast peaks and
# the typical curve against the held-out casts' geometric-mean curve.
# Data checks printed before any fit (also in the DRY run): observed per-cast DCM numbers by Region,
# the raw file's own DCM_* columns against them, a day / night split of casts (quenching), and the
# casts with peak ratios above 30x with their surface chl.
# Settings (environment variables): DATA_DIR, CTD_INPUT, OUT_DIR (default round16_results), NTHREADS (16),
# DCM_BASE (G4r, the shape of B), NSIM (40, held-out simulations per cast), NSIM_POOL (10), NB (500 coefficient draws), ONLY, DRY.
suppressPackageStartupMessages(library(mgcv))
options(warn=1,width=220)
env<-function(n,d)Sys.getenv(n,d)
DATA_DIR<-env("DATA_DIR","data");OUT_DIR<-env("OUT_DIR","round16_results");CTD_INPUT<-env("CTD_INPUT","data/raw/CTD_NOAA_WHOI_KAUST.csv");NTHREADS<-as.integer(env("NTHREADS","16"))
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
DT_BR<-c("s(dT,by=Ocean,k=8,bs='ps',m=c(2,1))",sprintf("s(depth,by=dTR%d,k=10,bs='cr')",1:8))
models<-list(
  M("B",sprintf("base %s: Region curves + dT + distance + random profiles (6 bumps, 20 m)",BASE),c(CURVE,DT_BO,DIST_BO,RE_BASE),"gaussian",spread=TRUE,ar=TRUE),
  M("N9","B with 9 random-profile bumps of 13 m",c(CURVE,DT_BO,DIST_BO,RE_SET("n9")),"gaussian",spread=TRUE,ar=TRUE),
  M("N12","B with 12 random-profile bumps of 10 m",c(CURVE,DT_BO,DIST_BO,RE_SET("n12")),"gaussian",spread=TRUE,ar=TRUE),
  M("BdR","B with dT x depth by Region",c(CURVE,DT_BR,DIST_BO,RE_BASE),"gaussian",spread=TRUE,ar=TRUE))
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
  g$date_g<-"new";g$cast_g<-"new";g$enso<-pool$enso[1];g$phase<-pool$phase[1]
  g
}
fixed_cols<-function(fit){rc<-unlist(lapply(fit$smooth,function(sm)if(inherits(sm,"random.effect"))sm$first.para:sm$last.para));setdiff(seq_along(coef(fit)),rc)}
lp_fixed<-function(fit,g,train){rt<-re_terms(fit);for(t in rt){v<-t$group;g[[v]]<-factor(levels(train[[v]])[1],levels=levels(train[[v]]))}
  X<-predict(fit,g,type="lpmatrix",exclude=vapply(rt,function(t)t$label,character(1)));X[,fixed_cols(fit),drop=FALSE]}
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

# ---------------------------------------------------------------- run
say("Round 16 (DCM enhancement; base",BASE,", all 1 m rows). Data:",DATA_DIR,"| training:",TRAIN,"| threads:",NTHREADS)
say("Split files present:",paste(sub("\\.rds$","",list.files(DATA_DIR,pattern="\\.rds$")),collapse=", "))
SPLITS<-list(primary=c(training=TRAIN,validation="primary_validation",reserve="primary_reserve"))
tt<-env_table(CTD_INPUT);if(is.null(tt))stop("Round 16 needs the raw CTD csv: set CTD_INPUT")
load_split<-function(sets){r<-lapply(names(sets),function(n){d<-add_env(features(read_set(sets[[n]])),tt,sets[[n]]);k<-is.finite(d$dT)
  if(any(!k))say(sprintf("   %s: %d rows without temperature dropped",n,sum(!k)));d[k,,drop=FALSE]});names(r)<-names(sets)
  for(n in names(r))say(sprintf("%-10s %-34s rows %6d casts %4d dates %4d",n,sets[[n]],nrow(r[[n]]),length(unique(r[[n]]$cast_g)),length(unique(r[[n]]$date_g))))
  r}
RAW<-lapply(SPLITS,load_split)
REGS<-sort(unique(as.character(RAW$primary$training$Region)))
# Exponential-decay distance terms: L = 25th/50th/75th percentile of training cast distances.
tr<-RAW$primary$training;cdist<-tapply(tr$dist,tr$cast_g,function(x)x[1]);LQ<-quantile(cdist,c(.25,.5,.75))
say(sprintf("Cast distance (as 10^log10_distance): min %.3g, quartiles %.3g / %.3g / %.3g, max %.3g; decay lengths L = %s",
  min(cdist),LQ[1],LQ[2],LQ[3],max(cdist),paste(signif(LQ,3),collapse=", ")))
for(sp in names(RAW))for(n in names(RAW[[sp]]))for(k in 1:3)RAW[[sp]][[n]][[paste0("eL",k)]]<-exp(-RAW[[sp]][[n]]$dist/LQ[k])
for(sp in names(RAW))for(n in names(RAW[[sp]])){d<-RAW[[sp]][[n]];rs<-as.character(d$Ocean)=="RedSea";RAW[[sp]][[n]]$ld_RS<-d$ldist*rs;RAW[[sp]][[n]]$ld_P<-d$ldist*!rs
  RAW[[sp]][[n]]$dT_RS<-d$dT*rs;RAW[[sp]][[n]]$dT_P<-d$dT*!rs
  RAW[[sp]][[n]]$mld_RS<-(d$mldc-50)/50*rs;RAW[[sp]][[n]]$mld_P<-(d$mldc-50)/50*!rs}
# ENSO: the data column is used as a phase factor. If it is numeric with many values (an index such
# as ONI), phases are El Nino (>= 0.5), La Nina (<= -0.5) and Neutral.
ev<-unique(unlist(lapply(RAW,function(r)unlist(lapply(r,function(d)d$enso)))))
num<-suppressWarnings(as.numeric(ev));ENSO_NUM<-mean(is.finite(num))>0.9&&length(unique(ev))>6
say(sprintf("ENSO column: %d distinct values (%s)%s",length(ev),paste(head(sort(ev),12),collapse=", "),if(ENSO_NUM)" -> numeric index, phases at +-0.5" else " -> used as phases"))
for(sp in names(RAW))for(n in names(RAW[[sp]])){e<-RAW[[sp]][[n]]$enso
  RAW[[sp]][[n]]$phase<-if(ENSO_NUM){x<-as.numeric(e);ifelse(is.na(x),"missing",ifelse(x>=0.5,"ElNino",ifelse(x<=-0.5,"LaNina","Neutral")))} else ifelse(is.na(e)|e=="","missing",gsub("[^A-Za-z0-9]+","",e))}
for(sp in names(RAW)){x<-do.call(rbind,lapply(RAW[[sp]],function(d)d[,c("cast_g","date_g","Region","phase")]));x<-x[!duplicated(x$cast_g),]
  say(sprintf("ENSO phase x Region, %s split (casts; dates in brackets):",sp))
  ct<-table(x$Region,x$phase);dt<-table(x$Region[!duplicated(x$date_g)],x$phase[!duplicated(x$date_g)])
  print(noquote(matrix(sprintf("%d (%d)",ct,dt[rownames(ct),colnames(ct)]),nrow(ct),dimnames=dimnames(ct))))}
x<-do.call(rbind,lapply(RAW$primary,function(d)d[,c("cast_g","Region","dist")]));cd<-tapply(x$dist,x$cast_g,function(z)z[1]);rg<-tapply(as.character(x$Region),x$cast_g,function(z)z[1])
say("Cast distance from shore by Region (min / median / max):",paste(sprintf("%s %.3g/%.3g/%.3g",sort(unique(rg)),tapply(cd,rg,min),tapply(cd,rg,median),tapply(cd,rg,max)),collapse=", "))
say("Casts within 2 / 5 / 10 / 20 km of shore (of all), by Region:",paste(sprintf("%s %d/%d/%d/%d (%d)",sort(unique(rg)),tapply(cd<=2,rg,sum),tapply(cd<=5,rg,sum),tapply(cd<=10,rg,sum),tapply(cd<=20,rg,sum),tapply(cd,rg,length)),collapse=", "))
raw<-RAW$primary;sets<-SPLITS$primary
common<-Reduce(intersect,lapply(raw,names))   # the split files carry different extra columns
pool<-do.call(rbind,lapply(raw,function(d)d[,common,drop=FALSE]))   # all primary casts: the population the curves describe
obs<-curve_table(pool,outer(pool$chl_norm,TH,">")*1,"observed")
write.csv(obs,file.path(OUT_DIR,"curves","observed.csv"),row.names=FALSE)
s<-pool$depth<=20;dp<-pool$depth>=140
say(sprintf("Observed share of rows > 1.5x surface: 10-20 m %.3f, 140-150 m %.3f, all depths %.3f",mean(pool$chl_norm[s]>0.5),mean(pool$chl_norm[dp]>0.5),mean(pool$chl_norm>0.5)))
print(round(tapply(pool$chl_norm>0.5,list(pool$Region,cut(pool$depth,c(9,20,40,60,80,100,120,140,151))),mean),3))
plot_style(obs,"Observed share of casts at each enhancement level by depth","observed")
# How far above the old 6x top bin the data go: ratio quantiles and shares at 30-130 m by Region.
mid<-pool$depth>=30&pool$depth<=130
qt<-t(sapply(split(pool$ratio[mid],as.character(pool$Region[mid])),function(x)c(quantile(x,c(.5,.9,.99)),max=max(x),gt6=mean(x>6),gt10=mean(x>10),gt20=mean(x>20))))
say("Observed chl / surface chl at 30-130 m by Region (median, 90%, 99%, max; share of rows above 6x, 10x, 20x):");print(round(qt,3))
obsq<-obs_quantiles(pool);write.csv(obsq,file.path(OUT_DIR,"curves","observed_quantiles.csv"),row.names=FALSE)

# ---- observed DCM numbers, the raw file's DCM columns, day / night, extreme ratios (no model)
OBS<-obs_dcm(pool);write.csv(OBS,file.path(OUT_DIR,"casts","observed_dcm.csv"),row.names=FALSE)
say(sprintf("Observed DCM numbers per cast (%d of %d primary casts cover 10-150 m), by Region: median [10%%-90%%] of the peak ratio (max chl / surface), its depth, FWHM (m) and integrated excess (m); share of casts with peak > 2x (Cornec et al. DCM criterion) and > 10x; share with the FWHM open at 10 or 150 m:",
  nrow(OBS),length(unique(pool$cast_g))))
print(dcm_table(OBS),row.names=FALSE)
X<-merge(OBS,tt$casts,by="cast_key",all.x=TRUE)
cmp<-function(a,b,lab){ok<-is.finite(a)&is.finite(b)&b!=0;if(sum(ok)<5)return(sprintf("  %-58s n = %d",lab,sum(ok)))
  sprintf("  %-58s n = %4d  Spearman r %.2f  median raw/ours %.2f  median |raw - ours| %.2f",lab,sum(ok),suppressWarnings(cor(a[ok],b[ok],method="spearman")),median(a[ok]/b[ok]),median(abs(a[ok]-b[ok])))}
say("Raw-file DCM columns (derivation undocumented) against this round's per-cast numbers:")
cat(cmp(X$DCM_depth,X$depth,"DCM_depth vs peak depth"),cmp(X$DCM_value,X$peak*X$surface_chl,"DCM_value vs peak chl (peak ratio x 5-15 m surface)"),
  cmp(X$shallowest_chl,X$surface_chl,"shallowest_chl vs 5-15 m surface chl"),cmp(X$DCM_value/X$shallowest_chl,X$peak,"DCM_value / shallowest_chl vs peak ratio"),
  cmp(X$perc_max/100,X$peak,"max perc_of_surface / 100 vs peak ratio"),cmp(X$perc_max/100,X$peak-1,"max perc_of_surface / 100 vs peak enhancement (ratio - 1)"),
  cmp(X$DCM_thickness,X$fwhm,"DCM_thickness vs FWHM"),cmp(X$DCM_max_depth-X$DCM_min_depth,X$fwhm,"DCM_max_depth - DCM_min_depth vs FWHM"),sep="\n")
if(any(is.finite(X$DCM_depth))){say("Median peak depth, ours / raw DCM_depth, by Region:")
  print(noquote(sapply(split(X,X$Region),function(x)sprintf("%.0f/%.0f (n %d)",median(x$depth),median(x$DCM_depth,na.rm=TRUE),sum(is.finite(x$DCM_depth))))))}
tc<-tt$casts$time_col[1]
if(any(!is.na(X$daynight))) {
  say(sprintf("Day / night from raw column '%s' (taken as UTC; solar hour = UTC + lon / 15; day 07-17 h, night 19-05 h, else twilight). Casts by solar hour (3 h bins) and Ocean:",tc))
  print(table(X$Ocean,3*floor(X$solar_hour/3),useNA="ifany"))
  if(any(is.finite(X$par_surface))){say("Check against light: casts with surface PAR (5-15 m median) > 1, by clock-based class:");print(table(X$daynight,ifelse(X$par_surface>1,"PAR>1","PAR<=1"),useNA="ifany"))}
  say("By Region and day / night: casts, median peak ratio, median surface chl, median peak chl (absolute), median peak depth. Daytime quenching lowers surface fluorescence and so raises the ratio:")
  dn<-do.call(rbind,lapply(split(X[!is.na(X$daynight),],list(X$Region[!is.na(X$daynight)],X$daynight[!is.na(X$daynight)]),drop=TRUE),function(x)
    data.frame(Region=x$Region[1],time=x$daynight[1],casts=nrow(x),peak=round(median(x$peak),2),surface_chl=signif(median(x$surface_chl),3),peak_chl=signif(median(x$peak*x$surface_chl),3),depth=median(x$depth))))
  print(dn[order(dn$Region,dn$time),],row.names=FALSE)
} else say("No cast time could be read from the raw file: no day / night split")
say("Casts with a peak ratio above 30x, by Region: count, and their median surface chl against all casts (a small surface value can make a large ratio):")
print(do.call(rbind,lapply(split(OBS,OBS$Region),function(x)data.frame(Region=x$Region[1],casts=nrow(x),above30=sum(x$peak>30),surface_chl_above30=signif(if(any(x$peak>30))median(x$surface_chl[x$peak>30]) else NA,3),
  surface_chl_all=signif(median(x$surface_chl),3),surface_chl_all_10pct=signif(qs(x$surface_chl,.1),3)))),row.names=FALSE)
say("The 10 largest peak ratios:");o<-OBS[order(-OBS$peak),][1:min(10,nrow(OBS)),]
print(data.frame(Region=o$Region,date=sub("^.*:","",o$date_g),peak=round(o$peak,1),depth=o$depth,surface_chl=signif(o$surface_chl,3),peak_chl=signif(o$peak*o$surface_chl,3)),row.names=FALSE)
if(env("DRY","0")=="1"){say("Models:");for(m in models){re<-grepl("bs='re'",m$terms);cat(sprintf("  %-4s %-8s spread %-5s AR %-5s %s ~ %s + %d random-effect terms\n",m$id,m$family,m$spread,m$ar,response_of(m),paste(m$terms[!re],collapse=" + "),sum(re)))};say("DRY run OK");quit(save="no")}

train<-factorize(RAW$primary$training,RAW$primary$training)
results_file<-file.path(OUT_DIR,"scores.csv");all_curves<-obs
for(m in models) {
  if(length(ONLY)&&nzchar(ONLY[1])&&!m$id%in%ONLY)next
  say("fit",m$id,"-",m$what);say("    terms:",paste(m$terms,collapse=" + "),if(m$spread)paste("| spread",SPREAD) else "")
  t0<-proc.time()[["elapsed"]]
  F<-tryCatch(fit_model(m,train),error=function(e){say("FAILED",m$id,conditionMessage(e));NULL})
  if(is.null(F))next
  secs<-proc.time()[["elapsed"]]-t0
  rt<-re_terms(F$fit);sds<-paste(vapply(rt,function(t)sprintf("%s=%.3f",t$label,sqrt(t$var)),character(1)),collapse=" ")
  say(sprintf("   fitted in %.1f min, edf %.0f, %d training rows",secs/60,sum(F$fit$edf),nrow(train)));say("   random-effect SDs:",sds)
  if(m$family=="scat")say(sprintf("   Student-t: df %.2f, scale %.3f",F$fit$family$getTheta(TRUE)[1],F$fit$family$getTheta(TRUE)[2]))
  out<-list();Ps<-list()
  for(n in setdiff(names(sets),"training")) {
    hold<-factorize(raw[[n]],train)
    r<-tryCatch(score_set(F,m,train,hold,n),error=function(e){say("   scoring failed",n,conditionMessage(e));NULL})
    if(is.null(r))next
    dc<-tryCatch(dcm_score(F,m,train,hold,NSIM),error=function(e){say("   DCM scoring failed",n,conditionMessage(e));NULL})
    for(v in c("dcm_casts","crps_lpeak","crps_depth","crps_excess","cov80_peak","cov80_depth","cov80_excess"))r$score[[v]]<-if(is.null(dc))NA_real_ else as.numeric(dc$summ[[v]])
    if(!is.null(dc)){r$casts<-merge(r$casts,dc$casts[,c("cast_g","crps_lpeak","crps_depth","crps_excess")],by="cast_g",all.x=TRUE)
      write.csv(dc$casts,file.path(OUT_DIR,"casts",paste0(m$id,"_",n,"_dcm.csv")),row.names=FALSE)}
    out[[n]]<-r$score;Ps[[n]]<-r$P
    write.csv(r$casts,file.path(OUT_DIR,"casts",paste0(m$id,"_",n,".csv")),row.names=FALSE)
    x<-r$score
    say(sprintf("   %-10s elpd_cast %.0f  lpd_row %.3f  cov50 %.3f  cov90 %.3f | brier15 %.4f  rps %.4f  logscore %.4f  P(>1.5x) 10-20 m %.3f (obs %.3f)  140-150 m %.3f (obs %.3f)  calib15/3/6 %.3f/%.3f/%.3f",
      n,x$elpd_cast,x$lpd_row,x$cov50,x$cov90,x$brier15,x$rps,x$logscore,x$pred15_surface,x$obs15_surface,x$pred15_deep,x$obs15_deep,x$calib15,x$calib3,x$calib6))
    if(!is.null(r$extra)){e<-r$extra
      say("      cov90 by depth:",paste(sprintf("%s %.3f",names(e$cov90_depth),e$cov90_depth),collapse=", "),"| by Ocean:",paste(sprintf("%s %.3f",names(e$cov90_ocean),e$cov90_ocean),collapse=", "),
        sprintf("| observed below the 5%% / above the 95%% predictive quantile: %.3f / %.3f",e$pit_tails[1],e$pit_tails[2]))
      say("      cov50 by Ocean:",paste(sprintf("%s %.3f",names(e$cov50_ocean),e$cov50_ocean),collapse=", "),"| cov90 by Region:",paste(sprintf("%s %.3f",names(e$cov90_region),e$cov90_region),collapse=", "))
      say("      cov90 by Ocean and depth band:");print(round(e$cov90_band_ocean,3))
      say("      30-130 m, P(> 10x) and P(> 20x) predicted / observed:",paste(sprintf("%s %.3f/%.3f, %.3f/%.3f",e$hi$Region,e$hi$pred10,e$hi$obs10,e$hi$pred20,e$hi$obs20),collapse=" | "))
      say(sprintf("      Red Sea cov90 at 60-100 m: %.3f",x$rs_cov90_60_100))}
    if(!is.null(dc)){
      say(sprintf("      DCM, %d casts covering 10-150 m: CRPS log peak ratio %.1f, peak depth %.0f, excess %.0f (sums over casts, lower is better); 80%% coverage of peak ratio / depth / excess %.2f / %.2f / %.2f (should be 0.80)",
        dc$summ[["dcm_casts"]],dc$summ[["crps_lpeak"]],dc$summ[["crps_depth"]],dc$summ[["crps_excess"]],dc$summ[["cov80_peak"]],dc$summ[["cov80_depth"]],dc$summ[["cov80_excess"]]))
      say("      DCM per cast, simulated new casts (pred) vs these held-out casts (obs): median [10%-90%]; gt2 = share of casts with peak > 2x, pred/obs; fwhm = median, pred/obs; cov80 should be 0.80:")
      print(dc$tab,row.names=FALSE)
      say("      typical curve, predicted (mean predicted log ratio over these casts) / observed (their geometric-mean curve):")
      print(dc$typ,row.names=FALSE)}
  }
  if(!length(out))next
  res<-cbind(data.frame(id=m$id,what=m$what,family=m$family,fit_min=round(secs/60,1),edf=round(sum(F$fit$edf),1),re_sd=sds),do.call(rbind,out),row.names=NULL)
  write.table(res,results_file,sep=",",row.names=FALSE,col.names=!file.exists(results_file),append=file.exists(results_file))
  # Curves for the whole population of primary casts (training casts included): bin probabilities,
  # and for the continuous models the quantiles of chl / surface, at own distance and at 2 km.
  tryCatch({pp<-factorize(pool,train);p<-parts(F,m,pp,train,"new")
    ct<-curve_table(pp,exceed(p),m$id);write.csv(ct,file.path(OUT_DIR,"curves",paste0(m$id,".csv")),row.names=FALSE)
    if(m$family!="ocat") {
      q<-mix_quantiles(p,pp,m$id);write.csv(q,file.path(OUT_DIR,"curves",paste0(m$id,"_quantiles.csv")),row.names=FALSE)
      plot_quant(q,obsq,paste0(m$id,"_quantiles"),paste0(m$id,": ",m$what))
      for(km in c(5,2)){p2<-factorize(at_dist(pool,km),train);pn<-parts(F,m,p2,train,"new")
        q2<-mix_quantiles(pn,p2,sprintf("%s_%gkm",m$id,km));write.csv(q2,file.path(OUT_DIR,"curves",sprintf("%s_quantiles_%gkm.csv",m$id,km)),row.names=FALSE)
        plot_quant(q2,obsq,sprintf("%s_quantiles_%gkm",m$id,km),sprintf("%s: every cast moved to %g km from shore",m$id,km))}
      b<-cut(q$depth,BANDS);say("   median chl / surface at 2 km minus at own distance, by Region and depth band:")
      print(round(tapply(q2$q50,list(q2$Region,b),mean)-tapply(q$q50,list(q$Region,b),mean),2))
      say("   predicted vs observed median chl / surface (own distance), by Region and depth band:")
      ob<-merge(q[,c("Region","depth","q50")],obsq[,c("Region","depth","q50")],by=c("Region","depth"))
      print(noquote(matrix(sprintf("%.2f/%.2f",tapply(ob$q50.x,list(ob$Region,cut(ob$depth,BANDS)),mean),tapply(ob$q50.y,list(ob$Region,cut(ob$depth,BANDS)),mean)),
        nrow=length(unique(ob$Region)),dimnames=list(sort(unique(ob$Region)),levels(cut(ob$depth,BANDS))))))
    }},error=function(e)say("   curves failed:",conditionMessage(e)))
  # ---- the three DCM numbers for reporting
  tryCatch({
    fit<-F$fit;fx<-fixed_cols(fit);B<-rmvn2(NB,coef(fit)[fx],fit$Vp[fx,fx])
    gm<-tapply(pool$log_ratio,paste(pool$Region,pool$depth,sep="\r"),mean);k<-do.call(rbind,strsplit(names(gm),"\r"))
    og<-data.frame(Region=k[,1],depth=as.numeric(k[,2]),gm=exp(as.numeric(gm)),stringsAsFactors=FALSE);og<-og[og$depth>=DCM_LO&og$depth<=DCM_HI,]
    TC<-list();TD<-list();TN<-list();SETS<-c(NA,5,2)
    lab_of<-function(km)if(is.na(km))"median distance" else sprintf("%g km",km)
    for(km in SETS){lab<-lab_of(km);g<-ref_grid(pool,km);L<-lp_fixed(fit,factorize(g,train),train)%*%t(B)
      TC[[lab]]<-data.frame(setting=lab,Region=g$Region,depth=g$depth,med=exp(apply(L,1,median)),lo=exp(apply(L,1,quantile,.025)),hi=exp(apply(L,1,quantile,.975)),stringsAsFactors=FALSE)
      cd<-curve_dcm(L,g)
      TD[[lab]]<-do.call(rbind,lapply(REGS,function(r){M<-cd[[r]];data.frame(setting=lab,Region=r,km=round(10^g$ldist[g$Region==r][1],1),peak=s3(M$peak),depth=s3(M$depth,0),
        fwhm=s3(M$fwhm,0),excess=s3(M$excess,0),p_peak_gt2=round(mean(M$peak>2),3),fwhm_open=round(mean(!is.finite(M$fwhm)),2),stringsAsFactors=FALSE)}))
      TN[[lab]]<-do.call(rbind,lapply(REGS,function(r)do.call(rbind,lapply(c("peak","depth","fwhm","excess"),function(v){x<-cd[[r]][[v]]
        data.frame(setting=lab,Region=r,metric=v,median=qs(x,.5),lo=qs(x,.025),hi=qs(x,.975),stringsAsFactors=FALSE)}))))}
    tc<-do.call(rbind,TC);td<-do.call(rbind,TD)
    write.csv(tc,file.path(OUT_DIR,"curves",paste0(m$id,"_typical_curves.csv")),row.names=FALSE)
    write.csv(do.call(rbind,TN),file.path(OUT_DIR,"curves",paste0(m$id,"_dcm_typical.csv")),row.names=FALSE)
    say(sprintf("   DCM numbers of the TYPICAL CURVE (date and cast effects at zero; Region median dT profile and MLD), median [95%% interval] over %d coefficient draws; km = distance used:",NB))
    print(td[order(td$Region,td$setting),],row.names=FALSE)
    plot_typical(tc,og,paste0(m$id,"_typical"),paste0(m$id,": typical curve by Region"))
    pg<-pool[pool$cast_g%in%OBS$cast_g,];PC<-list(observed=cbind(setting="observed casts",dcm_table(OBS),stringsAsFactors=FALSE))
    for(km in SETS){lab<-lab_of(km);pk<-factorize(at_dist(pg,km),train);pp2<-parts(F,m,pk,train,"new");idx<-split(seq_len(nrow(pk)),pk$cast_g)
      sm<-do.call(rbind,lapply(names(idx),function(cg){i<-idx[[cg]];i<-i[order(pk$depth[i])];dep<-pk$depth[i]
        cbind(Region=as.character(pk$Region[i[1]]),dcm_metrics(sim_y(pp2,i,NSIM_POOL,dep),dep),stringsAsFactors=FALSE)}))
      write.csv(sm,file.path(OUT_DIR,"curves",sprintf("%s_percast_sims_%s.csv",m$id,gsub(" ","",lab))),row.names=FALSE)
      PC[[lab]]<-cbind(setting=paste("new casts,",lab),dcm_table(sm),stringsAsFactors=FALSE)}
    pc<-do.call(rbind,PC);pc<-pc[order(pc$Region,pc$setting),];write.csv(pc,file.path(OUT_DIR,"curves",paste0(m$id,"_dcm_percast.csv")),row.names=FALSE)
    say(sprintf("   DCM numbers of INDIVIDUAL CASTS: observed casts vs simulated new casts (%d per primary cast covering 10-150 m, with its covariates), median [10%%-90%%]; casts column = casts covered:",NSIM_POOL))
    print(pc,row.names=FALSE)
    for(v in c(if(any(grepl("dT",m$terms)))"dT",if(any(grepl("mld",m$terms)))"mld")){
      g1<-if(v=="dT")ref_grid(pool,NA,dT_q=.25) else ref_grid(pool,NA,mld_q=.25);g2<-if(v=="dT")ref_grid(pool,NA,dT_q=.75) else ref_grid(pool,NA,mld_q=.75)
      c1<-curve_dcm(lp_fixed(fit,factorize(g1,train),train)%*%t(B),g1);c2<-curve_dcm(lp_fixed(fit,factorize(g2,train),train)%*%t(B),g2)
      ef<-do.call(rbind,lapply(REGS,function(r){a<-c1[[r]];b<-c2[[r]];i<-which(g1$Region==r&g1$depth==80)
        data.frame(Region=r,from=round(if(v=="dT")g1$dT[i] else g1$mld[i],1),to=round(if(v=="dT")g2$dT[i] else g2$mld[i],1),d_peak=s3(b$peak-a$peak),d_depth=s3(b$depth-a$depth,0),
          d_fwhm=s3(b$fwhm-a$fwhm,0),d_excess=s3(b$excess-a$excess,0),stringsAsFactors=FALSE)}))
      say(sprintf("   Change in the typical curve's DCM numbers from the Region's 25th to 75th percentile of %s (%s), median [95%% interval]:",v,
        if(v=="dT")"temperature drop below the surface, at each depth; from/to = value at 80 m" else "mixed-layer depth over casts, m"))
      print(ef,row.names=FALSE)}
  },error=function(e)say("   DCM report failed:",conditionMessage(e)))
  rm(F);gc(verbose=FALSE)
}
files<-list.files(file.path(OUT_DIR,"curves"),pattern="^[A-Za-z0-9]+\\.csv$",full.names=TRUE)
files<-files[!grepl("observed",files)]
all_curves<-do.call(rbind,c(list(obs),lapply(files,read.csv,stringsAsFactors=FALSE)))
for(th in c(0.5,2,5))plot_compare(all_curves,th,sprintf("compare_%gx",1+th))
if(file.exists(results_file)) {
  r<-read.csv(results_file,stringsAsFactors=FALSE)
  say("Summary (held-out casts). elpd_cast, lpd_row: higher is better. cov50/cov90 should be 0.50/0.90. DCM: CRPS sums over casts covering 10-150 m (lower is better), cov80 should be 0.80:")
  for(ds in c("validation","reserve")) {
    x<-r[r$dataset==ds,c("id","fit_min","elpd_cast","lpd_row","cov50","cov90","rs_cov90_60_100","rho","dcm_casts","crps_lpeak","crps_depth","crps_excess","cov80_peak","cov80_depth","cov80_excess","pred15_surface","obs15_surface")]
    cat("--",ds,"\n");print(format(x,digits=4),row.names=FALSE)
  }
}
# Paired differences, summed over casts, SE from per-date sums (casts on one date share effects).
delta<-function(id,ref,set,metric) {
  f<-function(x)file.path(OUT_DIR,"casts",paste0(x,"_",set,".csv"))
  if(!file.exists(f(id))||!file.exists(f(ref)))return(NULL)
  a<-read.csv(f(id),stringsAsFactors=FALSE);b<-read.csv(f(ref),stringsAsFactors=FALSE);j<-merge(a,b,by=c("cast_g","date_g"))
  d<-j[[paste0(metric,".x")]]-j[[paste0(metric,".y")]];k<-is.finite(d);if(!any(k))return(NULL);d<-d[k];j<-j[k,,drop=FALSE]
  ds<-tapply(d,j$date_g,sum)
  data.frame(set=set,metric=metric,model=id,reference=ref,difference=sum(d),se=sqrt(length(ds))*sd(ds),casts=nrow(j),dates=length(ds))
}
dl<-list()
for(set in c("validation","reserve"))for(mt in c("elpd","crps_lpeak","crps_depth","crps_excess"))for(pr in PAIRS)dl[[length(dl)+1]]<-delta(pr[1],pr[2],set,mt)
dl<-do.call(rbind,dl)
if(!is.null(dl)){write.csv(dl,file.path(OUT_DIR,"deltas.csv"),row.names=FALSE,quote=FALSE)
  say("Paired differences, model - reference (elpd higher and the DCM CRPS lower are better); about 2 SE or more is a clear difference:")
  dl$difference<-round(dl$difference,1);dl$se<-round(dl$se,1);print(dl[,c("set","metric","model","reference","difference","se","casts","dates")],row.names=FALSE)}
say("done")
EOF_R
(cd "$run" && md5sum -c --quiet) <<'SUMS' || { echo "embedded round16.R corrupted (bad download/upload?); nothing submitted"; exit 1; }
dab068c025f0e11aa231730990b244be  round16.R
SUMS
cat > "$run/run_round16.slurm" <<EOF_SLURM
#!/bin/bash
#SBATCH --job-name=dcm-round16
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=160G
#SBATCH --time=1-00:00:00
#SBATCH --output=$run/round16_%j.log
source $run/ibex_environment.sh
export DATA_DIR=$data CTD_INPUT=$ctd OUT_DIR=$run/results NTHREADS=16
Rscript --vanilla $run/round16.R
EOF_SLURM

echo; echo "=== data check (loads the data, joins temperature, lists the models; nothing is fitted)"
source "$run/ibex_environment.sh" >/dev/null 2>&1
if ! DRY=1 DATA_DIR="$data" CTD_INPUT="$ctd" OUT_DIR="$run/results" Rscript --vanilla "$run/round16.R"; then
  echo "DATA CHECK FAILED: nothing submitted. Paste this output to Claude."; exit 3
fi
echo "$run" > logs/latest_round16_run.txt
echo; echo "=== submitting"
sbatch "$run/run_round16.slurm"
sleep 3; squeue -u "${USER:-$(whoami)}" -n dcm-round16 -o "%.10i %.12j %.9T %.10M %.6C" || true
echo; echo "Observed plots are in $run/results/plots. To copy them to your PC, in PowerShell:"
echo "  scp -r meleg@ilogin.ibex.kaust.edu.sa:$run/results/plots \$HOME\\Downloads\\round16_plots"
echo "=== END. Progress: bash 66_round16_status.sh"
