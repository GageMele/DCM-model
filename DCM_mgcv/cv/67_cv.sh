#!/bin/bash
# Cast-subset cross-validation of model B (the round-15 model) plus an audit of left-out casts.
# 1. Audit (runs now, on the login node, nothing fitted): every cast in the raw CTD file, whether it is
#    used, usable but never in the fixed 810/108/108 split, or dropped (and at which step / why), with its
#    raw peak ratio; NWHI listed in full. Written to cv/<run>/results/audit_casts.csv.
# 2. Cross-validation (Slurm array of 15 jobs): all usable casts pooled, split into 5 groups by date
#    (stratified by Region), each group held out once while B is fitted on the other four; repeated with
#    3 different random splits. Each held-out cast gets elpd, 90% coverage, PIT by depth band and simulated
#    DCM scores (peak ratio, depth, excess).
# 3. Combine (a small job that starts when the array ends): per-Region results across the 15 fits, the
#    spread of the typical curve between splits, and how the high-chl casts are predicted when held out.
# Writes only to cv/<new run folder>.
set -euo pipefail
root=/ibex/user/meleg/DCM_MODEL
cd "$root"
src=$(cat logs/latest_family20_experiment.txt)
data=$(readlink -f "$src/data")
ctd=${CTD_INPUT:-$root/data/raw/CTD_NOAA_WHOI_KAUST.csv}
[ -f "$ctd" ] || ctd=$(find "$root" -maxdepth 4 -name 'CTD_NOAA_WHOI_KAUST.csv' 2>/dev/null | head -1 || true)
[ -n "$ctd" ] && [ -f "$ctd" ] || { echo "raw CTD csv not found; nothing created"; exit 1; }
for f in primary_p75_frozen primary_validation primary_reserve; do
  [ -f "$data/$f.rds" ] || { echo "missing $data/$f.rds; nothing created"; exit 1; }
done
K=${CV_K:-5}; REPS=${CV_REPS:-3}; last=$((K*REPS-1))
run="$root/cv/run_$(date -u +%Y%m%dT%H%M%SZ)"
mkdir -p "$run/results"
echo; echo "data:     $data"; echo "data files: $(cd "$data" && ls *.rds | tr '\n' ' ')"; echo "raw CTD:  $ctd"; echo "run dir:  $run"
cp "$src/ibex_environment.sh" "$run/ibex_environment.sh"
cat > "$run/cv.R" <<'EOF_R'
#!/usr/bin/env Rscript
# Cast-subset robustness (mgcv, 8 Dec 2026): does the chosen model hold up on other subsets of casts, not just
# the one fixed training / validation / reserve split used in rounds 12-16?
# MODE=audit  which casts never enter any analysis, by Region, with their raw peak ratio and the reason (not in
#             any split file, too shallow, no 5-15 m surface value, no MLD / distance / temperature). DRY=1 = audit.
# MODE=fold   one fit of grouped K-fold cross-validation: ALL usable casts (CV_POOL, default primary_p100_all, so
#             casts the fixed split never used are included) are split by DATE into K folds (all casts of a date
#             together, so the held-out dates are unseen), stratified by Region; fold f of repeat r is held out
#             and the model (CV_MODEL, default B = round-15 B) is fitted on the rest. Task = SLURM_ARRAY_TASK_ID
#             (0 .. K x CV_REPS - 1). Writes per-cast held-out scores, coverage by Region x depth band, and the
#             typical-curve DCM numbers of that fit.
# MODE=combine  collates all finished folds: scores by repeat and fold, by Region (all casts held out once per
#             repeat), the spread of each Region's typical-curve DCM numbers over the K x CV_REPS fits, and the
#             held-out high-chl casts.
# Response y = log(chl / surface chl), all 1 m rows; model terms and scoring as in round 15/16.
# Settings: DATA_DIR, CTD_INPUT, OUT_DIR, NTHREADS, MODE, CV_POOL, CV_MODEL, CV_K (5), CV_REPS (3), NSIM (40), NB (300).
options(warn=1,width=250)
suppressMessages(library(mgcv))
env<-function(n,d)Sys.getenv(n,d)
DATA_DIR<-env("DATA_DIR","data");OUT_DIR<-env("OUT_DIR","cv_results");CTD_INPUT<-env("CTD_INPUT","data/raw/CTD_NOAA_WHOI_KAUST.csv");NTHREADS<-as.integer(env("NTHREADS","16"))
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
# ---------------------------------------------------------------- cross-validation run
MODE<-env("MODE",if(env("DRY","0")=="1")"audit" else "fold")
CV_POOL<-env("CV_POOL","primary_p100_all");CV_MODEL<-env("CV_MODEL","B");K<-as.integer(env("CV_K","5"));REPS<-as.integer(env("CV_REPS","3"))
NB<-as.integer(env("NB","300"))
FIXED<-c("primary_p75_frozen","primary_validation","primary_reserve")
FD<-file.path(OUT_DIR,"folds");dir.create(FD,recursive=TRUE,showWarnings=FALSE)
say(sprintf("Cast-subset cross-validation: MODE %s | model %s | pool %s | %d folds x %d repeats | data %s",MODE,CV_MODEL,CV_POOL,K,REPS,DATA_DIR))
have<-sub("\\.rds$","",list.files(DATA_DIR,pattern="\\.rds$"))

# Raw CTD casts (same cast_key as the model data) with their own peak ratio: 1 m bins, surface = median at
# 5-15 m, +-2 m running mean of the log ratio, max over 10-150 m. "peak" uses Chl, the column the data prep
# (DCM_Ibex_workflow/01_prepare_data.R) builds chl_norm from; "peak_alt" uses the first other chl-like
# column that has data for the cast (chl, chla, fluorescence, ...), in case high casts sit in another column.
CHL_ALT<-c("chl","chla","fluorescence","Upoly_fluorometer","fluorescence_raw")
cast_peak<-function(z,c0){ok<-is.finite(z)&is.finite(c0);r<-c(n=sum(ok),min=NA,max=NA,sf=NA,peak=NA,pd=NA);if(!any(ok))return(r)
  r["min"]<-min(z[ok]);r["max"]<-max(z[ok]);s<-ok&z>=5&z<=15;if(!any(s))return(r);sf<-median(c0[s]);r["sf"]<-sf;if(!(sf>0))return(r)
  b<-tapply(c0[ok],round(z[ok]),mean);dep<-as.numeric(names(b));j<-dep>=10&dep<=150&b>0;if(sum(j)<5)return(r)
  y<-log(as.numeric(b[j])/sf);dj<-dep[j];ys<-vapply(seq_along(dj),function(t)mean(y[abs(dj-dj[t])<=2]),numeric(1));m<-which.max(ys)
  r["peak"]<-exp(ys[m]);r["pd"]<-dj[m];r}
raw_casts<-function(path) {
  raw<-read.csv(path,stringsAsFactors=FALSE,check.names=FALSE)
  pick<-function(a){h<-intersect(a,names(raw));if(!length(h))stop("Raw CTD lacks ",paste(a,collapse="/"));raw[[h[1]]]}
  region<-trimws(as.character(pick(c("Region.x","Region"))));region[region=="Hawaiian"&!is.na(region)]<-"Hawiian"
  loc<-trimws(as.character(raw$LocationCode));loc[is.na(loc)|!nzchar(loc)|tolower(loc)=="not specified"]<-"<missing:LocationCode>"
  ocean<-ifelse(region%in%c("North RS","Central RS","South RS","KAUST"),"RedSea",ifelse(region%in%c("NWHI","Samoa","Mariana","Hawiian","Equatorial"),"Pacific","Other"))
  date<-as.character(as.Date(substr(as.character(pick(c("UTCDate.x","date_raw","date"))),1,10)))
  id<-as.character(pick(c("DeepCTDID","cast_id")))
  key<-paste(loc,region,id,ocean,date,sep="\034")
  depth<-suppressWarnings(as.numeric(pick(c("Depth_m","depth"))))
  num<-function(v)if(v%in%names(raw))suppressWarnings(as.numeric(raw[[v]])) else rep(NA_real_,nrow(raw))
  ch<-num("Chl");alts<-intersect(CHL_ALT,names(raw));A<-lapply(setNames(alts,alts),num)
  say("Audit chl columns: Chl (used by the model) and, per cast, the first of",paste(alts,collapse=", "),"with data")
  idx<-split(seq_len(nrow(raw)),key)
  rc<-do.call(rbind,lapply(names(idx),function(k){i<-idx[[k]];z<-depth[i];p<-cast_peak(z,ch[i])
    pa<-c(n=0,min=NA,max=NA,sf=NA,peak=NA,pd=NA);ac<-NA_character_;has<-character(0)
    for(a in alts){q<-cast_peak(z,A[[a]][i]);if(q["n"]>=5){has<-c(has,a);if(is.na(ac)){pa<-q;ac<-a}}}
    data.frame(cast_key=k,Region=region[i[1]],date=date[i[1]],DeepCTDID=id[i[1]],rows=length(i),chl_rows=p[["n"]],min_depth=p[["min"]],max_depth=p[["max"]],
      surface_chl=p[["sf"]],peak=p[["peak"]],peak_depth=p[["pd"]],alt_col=ac,alt_max_depth=pa[["max"]],peak_alt=pa[["peak"]],peak_alt_depth=pa[["pd"]],
      other_cols=paste(has,collapse=" "),stringsAsFactors=FALSE)}))
  rc
}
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

# Folds: dates (date_g = Ocean:Region:date) are shuffled within each Region and dealt to the fold with the
# fewest casts so far, so every fold holds about 1/K of each Region and all casts of a date stay together.
make_folds<-function(pool,K,seed){set.seed(seed);cl<-pool[!duplicated(pool$cast_g),c("cast_g","date_g","Region")]
  nd<-table(cl$date_g);out<-c()
  for(r in sort(unique(cl$Region))){ds<-sample(unique(cl$date_g[cl$Region==r]));load<-rep(0,K)
    for(d in ds){f<-which(load==min(load));f<-if(length(f)>1)sample(f,1) else f;out[d]<-f;load[f]<-load[f]+nd[[d]]}}
  out}

# ---------------------------------------------------------------- audit
if(MODE=="audit") {
  say("Split files present:",paste(have,collapse=", "))
  rc<-raw_casts(CTD_INPUT);rc<-rc[rc$Region!=""&!is.na(rc$Region),]
  inf<-lapply(setNames(have,have),function(f)unique(as.character(read_set(f)$cast_key)))
  anyf<-unique(unlist(inf));fixed<-unique(unlist(inf[intersect(FIXED,have)]))
  P<-pool_of(TRUE);pk<-P$steps
  usable<-unique(P$d$cast_g)
  rc$in_any_file<-rc$cast_key%in%anyf;rc$in_pool_file<-rc$cast_key%in%pk$file;rc$in_fixed<-rc$cast_key%in%fixed;rc$usable<-rc$cast_key%in%usable
  rc$status<-ifelse(rc$usable&rc$in_fixed,"used (fixed split)",ifelse(rc$usable,"usable, never in the fixed split",
    ifelse(rc$in_pool_file&!rc$cast_key%in%pk$features,"dropped: no MLD / distance / chl_norm",ifelse(rc$in_pool_file,"dropped: no temperature match",
    ifelse(rc$in_any_file,"only in other split files","in no split file")))))
  rc$reason<-ifelse(rc$status!="in no split file","",ifelse(rc$Region=="KAUST","KAUST (excluded by the data prep)",ifelse(rc$chl_rows<5,"no Chl values",ifelse(!is.finite(rc$max_depth)|rc$max_depth<150,"deepest Chl < 150 m",
    ifelse(rc$min_depth>15,"nothing at 5-15 m",ifelse(!is.finite(rc$surface_chl)|rc$surface_chl<=0,"no surface chl","removed in the original data prep (reason not recorded)"))))))
  write.csv(rc,file.path(OUT_DIR,"audit_casts.csv"),row.names=FALSE)
  say(sprintf("Casts in the raw CTD file: %d. Casts in the model data that the raw file does not have: %d",nrow(rc),length(setdiff(anyf,rc$cast_key))))
  say("Casts by Region and status (raw file vs the model data; pool =",CV_POOL,"):");print(table(rc$Region,rc$status))
  say("Raw peak ratio (max / surface, 10-150 m, own computation from the raw file) by Region and status, from Chl (the model's column) and from the first other chl column with data: median [90th percentile], casts above 3x and 10x:")
  tb<-do.call(rbind,lapply(split(rc,list(rc$Region,rc$status),drop=TRUE),function(x)data.frame(Region=x$Region[1],status=x$status[1],casts=nrow(x),
    with_Chl=sum(is.finite(x$peak)),peak=sprintf("%.1f [%.1f]",qs(x$peak,.5),qs(x$peak,.9)),gt3=sum(x$peak>3,na.rm=TRUE),gt10=sum(x$peak>10,na.rm=TRUE),
    with_other=sum(is.finite(x$peak_alt)),other_col=paste(names(table(x$alt_col)),collapse="/"),peak_other=sprintf("%.1f [%.1f]",qs(x$peak_alt,.5),qs(x$peak_alt,.9)),
    gt3_other=sum(x$peak_alt>3,na.rm=TRUE),stringsAsFactors=FALSE)))
  print(tb[order(tb$Region,tb$status),],row.names=FALSE)
  say("Why casts are in no split file (by the raw profile), by Region:");x<-rc[rc$status=="in no split file",];if(nrow(x))print(table(x$Region,x$reason))
  ob<-obs_dcm(P$d);m<-merge(ob[,c("cast_key","peak")],rc[,c("cast_key","peak")],by="cast_key",suffixes=c("_model","_raw"))
  cc<-is.finite(m$peak_model)&is.finite(m$peak_raw)
  say(sprintf("Check of the raw Chl peak against the model data's peak (usable casts): n %d with both, Spearman r %.2f, median raw / model %.2f",sum(cc),
    if(sum(cc)>2)cor(m$peak_model[cc],m$peak_raw[cc],method="spearman") else NA,if(any(cc))median(m$peak_raw[cc]/m$peak_model[cc]) else NA))
  say("Chl-like columns with data (>= 5 values) per cast, by Region (a cast can have several):")
  oc<-strsplit(rc$other_cols," ");print(table(rep(rc$Region,lengths(oc)),unlist(oc)))
  rc$pk<-pmax(rc$peak,rc$peak_alt,na.rm=TRUE)
  lst<-function(x,n)print(head(data.frame(Region=x$Region,date=x$date,cast=x$DeepCTDID,status=x$status,reason=x$reason,Chl_depths=sprintf("%.0f-%.0f m",x$min_depth,x$max_depth),
    surface=signif(x$surface_chl,3),peak_Chl=round(x$peak,1),at=x$peak_depth,other_col=x$alt_col,other_deepest=x$alt_max_depth,peak_other=round(x$peak_alt,1),at_other=x$peak_alt_depth),n),row.names=FALSE)
  say("Casts NOT used in the fixed split with a raw peak above 3x in Chl or another chl column (all Regions), and every such NWHI cast above 2x, highest first:")
  x<-rc[rc$status!="used (fixed split)"&is.finite(rc$pk)&(rc$pk>3|(rc$Region=="NWHI"&rc$pk>2)),];x<-x[order(-x$pk),]
  if(nrow(x))lst(x,60) else say("   none")
  say("NWHI casts by status: raw peak ratio median [10%-90%] and max, from Chl and from the other chl column:");x<-rc[rc$Region=="NWHI",]
  for(s in unique(x$status)){y<-x[x$status==s,];say(sprintf("   %-36s %4d casts  Chl %s max %.1f | other %s max %.1f",s,nrow(y),f3(y$peak),suppressWarnings(max(y$peak,na.rm=TRUE)),
    f3(y$peak_alt),suppressWarnings(max(y$peak_alt,na.rm=TRUE))))}
  say("The 25 NWHI casts with the highest raw peak (either column), any status:");x<-x[order(-x$pk),];lst(x,25)
  pd<-P$d;cl<-pd[!duplicated(pd$cast_g),]
  say(sprintf("CV pool: %d rows, %d casts, %d dates. Casts (dates) by Region:",nrow(pd),nrow(cl),length(unique(cl$date_g))))
  print(noquote(sprintf("%s %d (%d)",names(table(cl$Region)),as.integer(table(cl$Region)),as.integer(tapply(cl$date_g,cl$Region,function(z)length(unique(z)))))))
  say(sprintf("Fold check: held-out casts by Region in each of the %d folds, for each of the %d repeats (all casts of a date share a fold):",K,REPS))
  for(rp in seq_len(REPS)){fo<-make_folds(pd,K,1000+rp);t<-table(cl$Region,factor(fo[cl$date_g],levels=1:K));say("   repeat",rp,": ",paste(sprintf("%s %s",rownames(t),apply(t,1,paste,collapse="/")),collapse=" | "))}
  if(REPS>1){fa<-sapply(1:2,function(rp)make_folds(pd,K,1000+rp)[cl$date_g]);a<-outer(fa[,1],fa[,1],"==")&upper.tri(diag(nrow(cl)));b<-outer(fa[,2],fa[,2],"==")
    say(sprintf("   pairs of casts held out together in repeat 1 that are again together in repeat 2: %.2f (same-date pairs always are; %.2f would be chance)",sum(a&b)/sum(a),1/K))}
  say(sprintf("Models available: %s; CV_MODEL = %s",paste(vapply(models,function(m)m$id,""),collapse=", "),CV_MODEL))
  say("AUDIT OK");quit(save="no")
}

# Date folds stratified by Region: each Region's dates in random order go to the fold with the fewest of
# that Region's casts so far.
# ---------------------------------------------------------------- one fold
if(MODE=="fold") {
  task<-as.integer(env("SLURM_ARRAY_TASK_ID",env("CV_TASK","0")));rp<-task%/%K+1;fold<-task%%K+1
  tag<-sprintf("r%d_f%d",rp,fold)
  m<-Filter(function(x)x$id==CV_MODEL,models);if(!length(m))stop("unknown CV_MODEL ",CV_MODEL);m<-m[[1]]
  P<-pool_of();pool<-P$d;REGS<-sort(unique(as.character(pool$Region)))
  cdist<-tapply(pool$dist,pool$cast_g,function(x)x[1]);LQ<-quantile(cdist,c(.25,.5,.75));for(k in 1:3)pool[[paste0("eL",k)]]<-exp(-pool$dist/LQ[k])
  fo<-make_folds(pool,K,1000+rp);hd<-names(fo)[fo==fold]
  train<-pool[!pool$date_g%in%hd,];hold<-pool[pool$date_g%in%hd,]
  say(sprintf("task %d = repeat %d, fold %d: training %d casts / %d dates, held out %d casts / %d dates",task,rp,fold,length(unique(train$cast_g)),length(unique(train$date_g)),
    length(unique(hold$cast_g)),length(unique(hold$date_g))))
  say("held-out casts by Region:",paste(sprintf("%s %d",names(table(hold$Region[!duplicated(hold$cast_g)])),table(hold$Region[!duplicated(hold$cast_g)])),collapse=", "))
  train<-factorize(train,train);hold<-factorize(hold,train)
  t0<-proc.time()[["elapsed"]];F<-fit_model(m,train);secs<-proc.time()[["elapsed"]]-t0
  say(sprintf("fitted %s in %.1f min, rho %.3f",m$id,secs/60,F$rho))
  r<-score_set(F,m,train,hold,tag);dc<-dcm_score(F,m,train,hold,NSIM)
  p<-parts(F,m,hold,train,"new");pit<-cdf_rows(p,hold$log_ratio)
  hold$pit<-pit;hold$band<-as.character(cut(hold$depth,c(9,20,60,100,120,151)))
  bands<-do.call(rbind,lapply(split(hold,list(as.character(hold$Region),hold$band),drop=TRUE),function(x)data.frame(rep=rp,fold=fold,Region=as.character(x$Region[1]),band=x$band[1],
    rows=nrow(x),pit_mean=mean(x$pit),in90=sum(x$pit>0.05&x$pit<0.95),in50=sum(x$pit>0.25&x$pit<0.75),stringsAsFactors=FALSE)))
  cin<-tapply(pit>0.05&pit<0.95,hold$cast_g,mean)
  cs<-merge(r$casts[,c("cast_g","date_g","Region","rows","elpd")],dc$casts[,setdiff(names(dc$casts),c("Region","Ocean"))],by="cast_g",all.x=TRUE)
  cs$cov90<-as.numeric(cin[cs$cast_g]);cs$rep<-rp;cs$fold<-fold
  fit<-F$fit;fx<-fixed_cols(fit);B<-rmvn2(NB,coef(fit)[fx],fit$Vp[fx,fx])
  typ<-do.call(rbind,lapply(c(NA,2),function(km){g<-ref_grid(pool,km);L<-lp_fixed(fit,factorize(g,train),train)%*%t(B);cd<-curve_dcm(L,g)
    do.call(rbind,lapply(REGS,function(rg){M<-cd[[rg]];data.frame(rep=rp,fold=fold,setting=if(is.na(km))"median distance" else sprintf("%g km",km),Region=rg,
      peak=qs(M$peak,.5),depth=qs(M$depth,.5),fwhm=qs(M$fwhm,.5),excess=qs(M$excess,.5),stringsAsFactors=FALSE)}))}))
  sm<-data.frame(rep=rp,fold=fold,model=m$id,train_casts=length(unique(train$cast_g)),hold_casts=length(unique(hold$cast_g)),hold_dates=length(hd),fit_min=round(secs/60,1),
    rho=F$rho,elpd_per_cast=mean(cs$elpd),cov90=mean(pit>0.05&pit<0.95),cov50=mean(pit>0.25&pit<0.75),as.list(dc$summ),stringsAsFactors=FALSE)
  for(x in list(list(cs,"casts"),list(bands,"bands"),list(typ,"typical"),list(sm,"summary")))write.csv(x[[1]],file.path(FD,sprintf("%s_%s.csv",tag,x[[2]])),row.names=FALSE)
  print(sm,row.names=FALSE);say("FOLD DONE",tag);quit(save="no")
}

# ---------------------------------------------------------------- combine
if(MODE=="combine") {
  rd<-function(kind){f<-list.files(FD,paste0("_",kind,"\\.csv$"),full.names=TRUE);if(!length(f))return(NULL);do.call(rbind,lapply(f,read.csv,stringsAsFactors=FALSE))}
  sm<-rd("summary");if(is.null(sm)){say("no finished folds yet");quit(save="no")}
  cs<-rd("casts");bd<-rd("bands");ty<-rd("typical")
  say(sprintf("%d of %d fits finished",nrow(sm),K*REPS))
  say("Each fit: held-out casts and dates, elpd per held-out cast (higher is better), row coverage of the 90% / 50% intervals (should be 0.90 / 0.50), 80% coverage of each cast's peak ratio, depth and excess (should be 0.80):")
  sm<-sm[order(sm$rep,sm$fold),];print(data.frame(rep=sm$rep,fold=sm$fold,train=sm$train_casts,held=sm$hold_casts,dates=sm$hold_dates,fit_min=sm$fit_min,rho=round(sm$rho,3),
    elpd_cast=round(sm$elpd_per_cast,1),cov90=round(sm$cov90,3),cov50=round(sm$cov50,3),cov80_peak=round(sm$cov80_peak,2),cov80_depth=round(sm$cov80_depth,2),cov80_excess=round(sm$cov80_excess,2)),row.names=FALSE)
  c80<-function(x)mean(x>0.1&x<0.9,na.rm=TRUE)
  say("By Region, every cast held out once per repeat (value = mean over repeats; sd over repeats in brackets): elpd per cast, row cov90, peak / depth / excess 80% coverage, observed vs predicted median peak of the held-out casts:")
  rr<-do.call(rbind,lapply(split(cs,list(cs$Region,cs$rep),drop=TRUE),function(x)data.frame(Region=x$Region[1],rep=x$rep[1],casts=nrow(x),elpd=mean(x$elpd),
    cov90=sum(x$cov90*x$rows)/sum(x$rows),c80p=c80(x$pit_peak),c80d=c80(x$pit_depth),c80e=c80(x$pit_excess),obs=median(x$obs_peak,na.rm=TRUE),pred=median(x$pred_peak,na.rm=TRUE))))
  ms<-function(v,d=2)sprintf(paste0("%.",d,"f (%.",d,"f)"),mean(v),if(length(v)>1)sd(v) else NA)
  print(do.call(rbind,lapply(split(rr,rr$Region),function(x)data.frame(Region=x$Region[1],casts=round(mean(x$casts)),elpd_cast=ms(x$elpd,1),cov90=ms(x$cov90,3),
    cov80_peak=ms(x$c80p),cov80_depth=ms(x$c80d),cov80_excess=ms(x$c80e),peak_obs=round(mean(x$obs),2),peak_pred=round(mean(x$pred),2)))),row.names=FALSE)
  say("Row PIT by Region and depth band, all repeats (mean PIT 0.50 = no bias; above 0.5 = observed higher than predicted) and 90% coverage:")
  b<-do.call(rbind,lapply(split(bd,list(bd$Region,bd$band),drop=TRUE),function(x)data.frame(Region=x$Region[1],band=x$band[1],v=sprintf("%.2f / %.2f",sum(x$pit_mean*x$rows)/sum(x$rows),sum(x$in90)/sum(x$rows)))))
  print(noquote(tapply(b$v,list(b$Region,factor(b$band,levels=c("(9,20]","(20,60]","(60,100]","(100,120]","(120,151]"))),function(z)z[1])))
  say(sprintf("Typical-curve DCM numbers at 2 km, across the %d fits (each trained on a different subset of casts): median [min - max]; the fixed-split round-15 B values for comparison: South RS 14.5x @63 m, North RS 9.2x @86, Central RS 8.1x @87, Mariana 2.4x @132, Samoa 2.3x @101, Hawaiian 2.2x @124, NWHI 1.5x @102",nrow(sm)))
  mm<-function(v,d=2)sprintf(paste0("%.",d,"f [%.",d,"f - %.",d,"f]"),median(v,na.rm=TRUE),min(v,na.rm=TRUE),max(v,na.rm=TRUE))
  for(s in unique(ty$setting)){x<-ty[ty$setting==s,];say("   setting:",s)
    print(do.call(rbind,lapply(split(x,x$Region),function(z)data.frame(Region=z$Region[1],fits=nrow(z),peak=mm(z$peak),depth=mm(z$depth,0),fwhm=mm(z$fwhm,0),excess=mm(z$excess,0)))),row.names=FALSE)}
  say("Held-out casts with high peaks (top 10% of their Region's observed peaks, and NWHI casts above 3x): observed peak, predicted median and PIT of the peak in each repeat (PIT above 0.9 = higher than the model's 80% interval):")
  q90<-tapply(cs$obs_peak,cs$Region,quantile,.9,na.rm=TRUE);hi<-cs[is.finite(cs$obs_peak)&(cs$obs_peak>=q90[cs$Region]|(cs$Region=="NWHI"&cs$obs_peak>3)),]
  if(nrow(hi)){h<-do.call(rbind,lapply(split(hi,hi$cast_g),function(x)data.frame(Region=x$Region[1],cast=strsplit(x$cast_g[1],"\034",fixed=TRUE)[[1]][3],date=sub("^.*:","",x$date_g[1]),
    obs_peak=round(x$obs_peak[1],1),obs_depth=x$obs_depth[1],pred_peak=paste(round(x$pred_peak[order(x$rep)],1),collapse="/"),pit_peak=paste(round(x$pit_peak[order(x$rep)],2),collapse="/"),stringsAsFactors=FALSE)))
    h<-h[order(h$Region,-h$obs_peak),];print(h,row.names=FALSE)
    say(sprintf("Share of these high casts above the 80%% interval (PIT > 0.9): %.2f overall; by Region: %s",mean(hi$pit_peak>0.9,na.rm=TRUE),
      paste(sprintf("%s %.2f",names(tapply(hi$pit_peak>0.9,hi$Region,mean)),tapply(hi$pit_peak>0.9,hi$Region,mean)),collapse=", ")))}
  write.csv(rr,file.path(OUT_DIR,"cv_by_region_rep.csv"),row.names=FALSE);write.csv(cs,file.path(OUT_DIR,"cv_casts.csv"),row.names=FALSE)
  say("COMBINE DONE")
}
EOF_R
(cd "$run" && md5sum -c --quiet) <<'SUMS' || { echo "embedded cv.R corrupted (bad download/upload?); nothing submitted"; exit 1; }
8ccc4fae1dcb6c28e68e55d3b714c884  cv.R
SUMS
common="export DATA_DIR=$data CTD_INPUT=$ctd OUT_DIR=$run/results CV_K=$K CV_REPS=$REPS"
cat > "$run/run_cv_fold.slurm" <<EOF_SLURM
#!/bin/bash
#SBATCH --job-name=dcm-cv
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=128G
#SBATCH --time=1-00:00:00
#SBATCH --array=0-$last
#SBATCH --output=$run/cv_fold_%a_%A.log
source $run/ibex_environment.sh
$common MODE=fold NTHREADS=16
Rscript --vanilla $run/cv.R
EOF_SLURM
cat > "$run/run_cv_combine.slurm" <<EOF_SLURM
#!/bin/bash
#SBATCH --job-name=dcm-cv-comb
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --output=$run/cv_combine_%j.log
source $run/ibex_environment.sh
$common MODE=combine NTHREADS=2
Rscript --vanilla $run/cv.R
EOF_SLURM

echo; echo "=== audit of left-out casts and fold check (nothing is fitted)"
source "$run/ibex_environment.sh" >/dev/null 2>&1
if ! MODE=audit DATA_DIR="$data" CTD_INPUT="$ctd" OUT_DIR="$run/results" CV_K=$K CV_REPS=$REPS Rscript --vanilla "$run/cv.R" 2>&1 | tee "$run/cv_audit.log"; then
  echo "AUDIT FAILED: nothing submitted. Paste this output to Claude."; exit 3
fi
echo "$run" > logs/latest_cv_run.txt
echo; echo "=== submitting $((last+1)) fold fits and the combine step"
arr=$(sbatch --parsable "$run/run_cv_fold.slurm")
sbatch --dependency=afterany:$arr "$run/run_cv_combine.slurm"
sleep 3; squeue -u "${USER:-$(whoami)}" -n dcm-cv,dcm-cv-comb -o "%.18i %.12j %.9T %.10M %.6C %R" || true
echo "=== END. Progress: bash 68_cv_status.sh"
