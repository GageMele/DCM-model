#!/bin/bash
# Round 14 (mgcv): smooth random depth profiles for each date and cast (6 Gaussian bumps, 20 m wide,
# anchored at the surface, one SD per bump) instead of offset + linear slope, whose variance was
# forced to be smallest at 80 m. SDs by Ocean (G4) or by Region (G4r), against round 13's G3 / G3r
# and the ordinal O0. Same scores, curves and plots as rounds 12-13.
# One Slurm job (16 CPUs, 128 GB, up to 1 day; expect ~1 h). Writes only to round14/<new run folder>.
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
run="$root/round14/run_$(date -u +%Y%m%dT%H%M%SZ)"
mkdir -p "$run/results"
echo; echo "data:     $data"; echo "raw CTD:  $ctd"; echo "run dir:  $run"
cp "$src/ibex_environment.sh" "$run/ibex_environment.sh"
cat > "$run/round14.R" <<'EOF_R'
#!/usr/bin/env Rscript
# Round 14 (mgcv): a new shape for the date and cast effects. Rounds 12-13 used an anchored offset
# plus a linear slope in depth (pivot 80 m) with independent SDs, so a cast's effect variance was
# va + vb ((depth - 80) / 50)^2: smallest at 80 m and largest at 30 m and 150 m, whatever the data
# say. That pinched the bands at 80-110 m (Red Sea under-covered there, cov90 ~0.70) and widened
# them at 20-60 m (Pacific cov90 ~0.99). Round 14 gives each date and cast a smooth random profile
# instead: 6 Gaussian bumps (centres 30, 55, 80, 105, 130, 155 m, width 20 m), each times a10 so the
# surface stays anchored, each bump with its own SD, so the spread between casts can take any shape
# in depth. Otherwise as round 12:
# Response y = log(chl / surface chl) = log(chl_norm + 1). Every model has the V0 structure:
# Region depth curves + dT by Ocean + log10 distance x depth by Ocean, and date and cast effects
# anchored at 10 m (offset + slope below 10 m, so the surface stays at ~0 for every cast).
#   O0   ordinal V0 (round 11), the bin model, for comparison on the bin scores only
#   G3   round 13: offset + slope effects, SDs by Ocean (residual spread by Region x depth, AR(1))
#   G3r  round 13: offset + slope effects, SDs by Region
#   G4   bump-profile effects, SDs by Ocean (24 SDs)
#   G4r  bump-profile effects, SDs by Region (96 SDs)
# Scores on the held-out validation and reserve casts, every 1 m row, the cast's date and cast
# effects treated as new and integrated out:
#   elpd_cast  joint log density of each cast's whole profile on the chl_norm scale (Gaussian:
#              exact multivariate normal, with the AR(1) correlation where fitted); higher = better
#   lpd_row    mean log predictive density per row (each row on its own)
#   cov50/cov90  share of rows inside the central 50% / 90% predictive interval (should be 0.50 / 0.90),
#              also by depth band and Ocean; PIT = predictive probability below the observed value
#   brier15, rps, logscore, calib15/3/6   from the implied P(> 1.5x ... 6x), comparable with O0
#   P(> 10x), P(> 20x) at 30-130 m, predicted vs observed by Region (beyond the old top bin)
# Curves without bins: for each Region and depth, quantiles (5, 25, 50, 75, 95%) of the predictive
# distribution of chl / surface for a new cast (mixture over the observed casts' covariates), at
# their own distance and at 2 km from shore, against the observed quantiles. curves/<id>_quantiles*.csv,
# plots/<id>_quantiles_*.png.
# Settings (environment variables): DATA_DIR, CTD_INPUT, OUT_DIR (default round14_results), NTHREADS (16), ONLY, DRY.
suppressPackageStartupMessages(library(mgcv))
options(warn=1,width=220)
env<-function(n,d)Sys.getenv(n,d)
DATA_DIR<-env("DATA_DIR","data");OUT_DIR<-env("OUT_DIR","round14_results");CTD_INPUT<-env("CTD_INPUT","data/raw/CTD_NOAA_WHOI_KAUST.csv");NTHREADS<-as.integer(env("NTHREADS","16"))
ONLY<-strsplit(env("ONLY",""),",")[[1]];TRAIN<-env("TRAIN","primary_p75_frozen")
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
  d$a10q<-d$a10*d$depth_s^2                          # anchored curvature
  d$a50<-pmin(pmax(d$depth-10,0)/40,1)                # 0 at 10 m, 1 from 50 m
  d$depth_q25<-d$depth-0.25*d$mld;d$depth_q75<-d$depth-0.75*d$mld;d$depth_full<-d$depth-d$mld
  d$lmld<-log(pmax(d$mld,1))
  d$depth_rel<-log(d$depth/pmax(d$mld,5))           # depth on a ratio scale relative to the MLD
  d<-d[is.finite(d$chl_norm)&is.finite(d$depth)&is.finite(d$mld)&is.finite(d$ldist),,drop=FALSE]
  d[order(d$cast_g,d$depth),,drop=FALSE]
}
enso_spec<-function(train) {
  x<-train[!duplicated(train$date_g),c("Ocean","phase")];x$Ocean<-as.character(x$Ocean)
  ref<-if("Neutral"%in%x$phase)"Neutral" else names(which.max(table(x$phase)))
  tp<-table(x$phase);sh<-setdiff(names(tp)[tp>=2],c(ref,"missing"))
  to<-table(paste(x$Ocean,x$phase,sep="\r"));to<-to[to>=2];oc<-lapply(strsplit(names(to),"\r"),identity);oc<-Filter(function(z)!z[2]%in%c(ref,"missing"),oc)
  list(ref=ref,sh=setNames(as.list(sh),paste0("ES_",sh)),oc=setNames(oc,vapply(oc,function(z)paste0("EO_",z[1],"_",z[2]),character(1))))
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
  d
}


# ---------------------------------------------------------------- models
CV<-function(v,k=15)c("Region",sprintf("s(%s,by=Region,k=%d,bs='cr')",v,k))
CURVE<-CV("depth")
RE_10<-c("s(date_f,a10,bs='re')","s(date_f,a10_s,bs='re')","s(cast_f,a10,bs='re')","s(cast_f,a10_s,bs='re')")
RE_10o<-c("s(date_f,a10,bs='re')","s(cast_f,a10,bs='re')")
BUMP_C<-c(30,55,80,105,130,155);BUMP_W<-20   # random-profile bumps: centres and width (m)
RE_B_OC<-unlist(lapply(seq_along(BUMP_C),function(j)unlist(lapply(c("RS","P"),function(o)sprintf(c("s(date_f,b%d_%s,bs='re')","s(cast_f,b%d_%s,bs='re')"),j,o)))))
RE_B_REG<-unlist(lapply(seq_along(BUMP_C),function(j)unlist(lapply(1:8,function(k)c(sprintf("s(dateR%d_f,b%dR%d,bs='re')",k,j,k),sprintf("s(castR%d_f,b%dR%d,bs='re')",k,j,k))))))
RE_OC<-as.vector(outer(c("s(date_f,%s,bs='re')","s(cast_f,%s,bs='re')"),c("a10_RS","a10s_RS","a10_P","a10s_P"),sprintf))
RE_REG<-unlist(lapply(1:8,function(k)c(sprintf("s(dateR%d_f,a10R%d,bs='re')",k,k),sprintf("s(dateR%d_f,a10sR%d,bs='re')",k,k),
  sprintf("s(castR%d_f,a10R%d,bs='re')",k,k),sprintf("s(castR%d_f,a10sR%d,bs='re')",k,k))))
DT_BO<-c("s(dT,by=Ocean,k=8,bs='ps',m=c(2,1))","s(depth,by=dT_RS,k=10,bs='cr')","s(depth,by=dT_P,k=10,bs='cr')")
DIST_BO<-c("s(ldist,by=Ocean,k=5,bs='ps',m=c(2,1))","s(depth,by=ld_RS,k=8,bs='cr')","s(depth,by=ld_P,k=8,bs='cr')")
SPREAD<-"~ Region + s(depth,by=Region,k=8,bs='cr')"   # residual variance by Region and depth (log link)
M<-function(id,what,terms,family,spread=FALSE,ar=FALSE)list(id=id,what=what,terms=terms,family=family,spread=spread,ar=ar)
MU<-c(CURVE,DT_BO,DIST_BO,RE_10);MUo<-c(CURVE,DT_BO,DIST_BO,RE_10o)
models<-list(
  M("O0","ordinal V0 (bins, round 11), for the bin scores only",MUo,"ocat"),
  M("G3","offset + slope effects, SDs by Ocean (round 13)",c(CURVE,DT_BO,DIST_BO,RE_OC),"gaussian",spread=TRUE,ar=TRUE),
  M("G3r","offset + slope effects, SDs by Region (round 13)",c(CURVE,DT_BO,DIST_BO,RE_REG),"gaussian",spread=TRUE,ar=TRUE),
  M("G4","bump-profile effects, SDs by Ocean",c(CURVE,DT_BO,DIST_BO,RE_B_OC),"gaussian",spread=TRUE,ar=TRUE),
  M("G4r","bump-profile effects, SDs by Region",c(CURVE,DT_BO,DIST_BO,RE_B_REG),"gaussian",spread=TRUE,ar=TRUE))
PAIRS<-list(c("G4","G3"),c("G4r","G3r"),c("G4r","G4"),c("G4","G3r"),c("O0","G4"),c("O0","G4r"))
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
    elpd_cast=NA_real_,lpd_row=NA_real_,cov50=NA_real_,cov90=NA_real_,rho=if(is.null(F$rho))NA_real_ else F$rho)
  ce<-rep(NA_real_,length(unique(hold$cast_g)));names(ce)<-sort(unique(hold$cast_g));extra<-NULL
  if(m$family!="ocat") {
    jac<-log(hold$ratio)   # density of chl_norm = density of y / ratio
    pit<-cdf_rows(p,hold$log_ratio);ld<-logdens_rows(p,hold$log_ratio)-jac
    sc$lpd_row<-mean(ld);sc$cov50<-mean(pit>0.25&pit<0.75);sc$cov90<-mean(pit>0.05&pit<0.95)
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

# ---------------------------------------------------------------- run
say("Round 14 (random-profile bump effects, all 1 m rows). Data:",DATA_DIR,"| training:",TRAIN,"| threads:",NTHREADS)
say("Split files present:",paste(sub("\\.rds$","",list.files(DATA_DIR,pattern="\\.rds$")),collapse=", "))
SPLITS<-list(primary=c(training=TRAIN,validation="primary_validation",reserve="primary_reserve"))
tt<-env_table(CTD_INPUT);if(is.null(tt))stop("Round 11 needs the raw CTD csv: set CTD_INPUT")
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
  RAW[[sp]][[n]]$dT_RS<-d$dT*rs;RAW[[sp]][[n]]$dT_P<-d$dT*!rs}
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
if(env("DRY","0")=="1"){say("Models:");for(m in models)cat(sprintf("  %-4s %-8s spread %-5s AR %-5s %s ~ %s\n",m$id,m$family,m$spread,m$ar,response_of(m),paste(m$terms,collapse=" + ")));say("DRY run OK");quit(save="no")}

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
      say("      30-130 m, P(> 10x) and P(> 20x) predicted / observed:",paste(sprintf("%s %.3f/%.3f, %.3f/%.3f",e$hi$Region,e$hi$pred10,e$hi$obs10,e$hi$pred20,e$hi$obs20),collapse=" | "))}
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
      p2<-pool;p2$ldist<-log10(2);p2$dist<-2;rs<-as.character(p2$Ocean)=="RedSea";p2$ld_RS<-p2$ldist*rs;p2$ld_P<-p2$ldist*!rs
      p2<-factorize(p2,train);pn<-parts(F,m,p2,train,"new")
      q2<-mix_quantiles(pn,p2,paste0(m$id,"_2km"));write.csv(q2,file.path(OUT_DIR,"curves",paste0(m$id,"_quantiles_2km.csv")),row.names=FALSE)
      plot_quant(q2,obsq,paste0(m$id,"_quantiles_2km"),paste0(m$id,": every cast moved to 2 km from shore"))
      b<-cut(q$depth,BANDS);say("   median chl / surface at 2 km minus at own distance, by Region and depth band:")
      print(round(tapply(q2$q50,list(q2$Region,b),mean)-tapply(q$q50,list(q$Region,b),mean),2))
      say("   predicted vs observed median chl / surface (own distance), by Region and depth band:")
      ob<-merge(q[,c("Region","depth","q50")],obsq[,c("Region","depth","q50")],by=c("Region","depth"))
      print(noquote(matrix(sprintf("%.2f/%.2f",tapply(ob$q50.x,list(ob$Region,cut(ob$depth,BANDS)),mean),tapply(ob$q50.y,list(ob$Region,cut(ob$depth,BANDS)),mean)),
        nrow=length(unique(ob$Region)),dimnames=list(sort(unique(ob$Region)),levels(cut(ob$depth,BANDS))))))
    }},error=function(e)say("   curves failed:",conditionMessage(e)))
  rm(F);gc(verbose=FALSE)
}
files<-list.files(file.path(OUT_DIR,"curves"),pattern="^[A-Za-z0-9]+\\.csv$",full.names=TRUE)
files<-files[!grepl("observed",files)]
all_curves<-do.call(rbind,c(list(obs),lapply(files,read.csv,stringsAsFactors=FALSE)))
for(th in c(0.5,2,5))plot_compare(all_curves,th,sprintf("compare_%gx",1+th))
if(file.exists(results_file)) {
  r<-read.csv(results_file,stringsAsFactors=FALSE)
  say("Summary (held-out casts, every 1 m row). elpd_cast and lpd_row: chl_norm scale, higher is better (not defined for O0). cov50/cov90 should be 0.50/0.90:")
  for(ds in c("validation","reserve")) {
    x<-r[r$dataset==ds,c("id","elpd_cast","lpd_row","cov50","cov90","rho","brier15","rps","logscore","pred15_surface","obs15_surface","pred15_deep","obs15_deep","calib15","calib3","calib6")]
    cat("--",ds,"\n");print(format(x,digits=4),row.names=FALSE)
  }
}
# Paired differences, summed over casts, SE from per-date sums (casts on one date share effects).
delta<-function(id,ref,set,metric) {
  f<-function(x)file.path(OUT_DIR,"casts",paste0(x,"_",set,".csv"))
  if(!file.exists(f(id))||!file.exists(f(ref)))return(NULL)
  a<-read.csv(f(id),stringsAsFactors=FALSE);b<-read.csv(f(ref),stringsAsFactors=FALSE);j<-merge(a,b,by=c("cast_g","date_g"))
  d<-j[[paste0(metric,".x")]]-j[[paste0(metric,".y")]];if(all(is.na(d)))return(NULL)
  ds<-tapply(d,j$date_g,sum)
  data.frame(set=set,metric=metric,model=id,reference=ref,difference=sum(d),se=sqrt(length(ds))*sd(ds),casts=nrow(j),dates=length(ds))
}
dl<-list()
for(set in c("validation","reserve"))for(mt in c("elpd","brier15","rps","logscore"))for(pr in PAIRS)dl[[length(dl)+1]]<-delta(pr[1],pr[2],set,mt)
dl<-do.call(rbind,dl)
if(!is.null(dl)){write.csv(dl,file.path(OUT_DIR,"deltas.csv"),row.names=FALSE,quote=FALSE)
  say("Paired differences, model - reference (elpd/logscore higher and brier15/rps lower are better); about 2 SE or more is a clear difference:")
  dl$difference<-round(dl$difference,1);dl$se<-round(dl$se,1);print(dl[,c("set","metric","model","reference","difference","se","casts","dates")],row.names=FALSE)}
say("done")
EOF_R
(cd "$run" && md5sum -c --quiet) <<'SUMS' || { echo "embedded round14.R corrupted (bad download/upload?); nothing submitted"; exit 1; }
fb479616a4efaa530739de9ad44a28f8  round14.R
SUMS
cat > "$run/run_round14.slurm" <<EOF_SLURM
#!/bin/bash
#SBATCH --job-name=dcm-round14
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=128G
#SBATCH --time=1-00:00:00
#SBATCH --output=$run/round14_%j.log
source $run/ibex_environment.sh
export DATA_DIR=$data CTD_INPUT=$ctd OUT_DIR=$run/results NTHREADS=16
Rscript --vanilla $run/round14.R
EOF_SLURM

echo; echo "=== data check (loads the data, joins temperature, lists the models; nothing is fitted)"
source "$run/ibex_environment.sh" >/dev/null 2>&1
if ! DRY=1 DATA_DIR="$data" CTD_INPUT="$ctd" OUT_DIR="$run/results" Rscript --vanilla "$run/round14.R"; then
  echo "DATA CHECK FAILED: nothing submitted. Paste this output to Claude."; exit 3
fi
echo "$run" > logs/latest_round14_run.txt
echo; echo "=== submitting"
sbatch "$run/run_round14.slurm"
sleep 3; squeue -u "${USER:-$(whoami)}" -n dcm-round14 -o "%.10i %.12j %.9T %.10M %.6C" || true
echo; echo "Observed plots are in $run/results/plots. To copy them to your PC, in PowerShell:"
echo "  scp -r meleg@ilogin.ibex.kaust.edu.sa:$run/results/plots \$HOME\\Downloads\\round14_plots"
echo "=== END. Progress: bash 60_round14_status.sh"
