#!/bin/bash
# Round 11 (mgcv): ENSO and the random-effect structure on top of the current best formula
# (V0 = mgcv version of brms B7v). ENSO shared (E1), by Ocean (E2), nested in Region as random
# effects (E3, E4), both (E5); random-effect variance by Region (H1); all also on unseen dates.
# Prints the ENSO phase x Region table, calibration at 3x and 6x, the Pacific > 3x misfit, curves
# at 2 km and per ENSO phase. One Slurm job (16 CPUs, 96 GB, up to 12 h; about 1 h).
# Reads the frozen shape150 split files and the raw CTD csv; writes only to round11/<new run
# folder>. Touches no running job.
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
run="$root/round11/run_$(date -u +%Y%m%dT%H%M%SZ)"
mkdir -p "$run/results"
echo; echo "data:     $data"; echo "raw CTD:  $ctd"; echo "run dir:  $run"
cp "$src/ibex_environment.sh" "$run/ibex_environment.sh"
cat > "$run/round11.R" <<'EOF_R'
#!/usr/bin/env Rscript
# Round 11 (mgcv): ENSO, and the random-effect structure, on top of the current best formula.
#   Q1   old reference (Region curves + dT + anchored date and cast offsets)
#   V0   new reference = mgcv version of brms B7v: Region curves + dT by Ocean (brms form) +
#        log10 distance x depth by Ocean (brms form) + anchored date and cast offsets
#   E1   V0 + ENSO phase, one shared depth curve per phase (0/1 indicator per phase other than
#        Neutral, s(depth, by = indicator), uncentred so it carries its own level)
#   E2   V0 + ENSO phase by Ocean (the same, one indicator per Ocean x phase)
#   E3   V0 + ENSO nested in Region, as random effects: each Region x phase gets its own
#        anchored offset, tilt and curvature below 10 m, shrunk toward zero
#   E4   V0 + random anchored offset per Region x phase only
#   E5   E2 + E3 (basin-level ENSO shape as main effect, region deviations random)
#   H1   V0 with the date and cast random-effect variance estimated separately per Region
#   d*   V0, E1-E5, H1 on unseen dates (vs dV0; dV0 vs dQ1)
# Extra outputs: calibration at 3x and 6x (not only 1.5x), a table of predicted minus observed
# P(> 3x) at 80-140 m by Region (the Pacific misfit seen in brms), curves at 2 km from shore
# for every distance model, and for the ENSO models curves with every cast set to each phase.
# deltas.csv: primary models vs Q1, d* vs dQ1 (brier15, rps, logscore), paired by cast, SE by date.
# Settings (environment variables): DATA_DIR, CTD_INPUT, OUT_DIR (default round11_results), NTHREADS (16), ONLY, DRY.
suppressPackageStartupMessages(library(mgcv))
options(warn=1,width=220)
env<-function(n,d)Sys.getenv(n,d)
DATA_DIR<-env("DATA_DIR","data");OUT_DIR<-env("OUT_DIR","round11_results");CTD_INPUT<-env("CTD_INPUT","data/raw/CTD_NOAA_WHOI_KAUST.csv");NTHREADS<-as.integer(env("NTHREADS","16"))
ONLY<-strsplit(env("ONLY",""),",")[[1]];TRAIN<-env("TRAIN","primary_p75_frozen")
dir.create(file.path(OUT_DIR,"curves"),recursive=TRUE,showWarnings=FALSE)
dir.create(file.path(OUT_DIR,"plots"),showWarnings=FALSE);dir.create(file.path(OUT_DIR,"casts"),showWarnings=FALSE)
say<-function(...)cat(format(Sys.time(),"%H:%M:%S"),...,"\n")
TH<-c(0.5,1,2,3,4,5)   # chl_norm thresholds: 1.5x, 2x, 3x, 4x, 5x, 6x the surface value
BIN<-c("1.5X to <2X","2X to <3X","3X to <4X","4X to <5X","5X to <6X","6X to >6X")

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
  d
}

# ---------------------------------------------------------------- models
CV<-function(v,k=15)c("Region",sprintf("s(%s,by=Region,k=%d,bs='cr')",v,k))
CURVE<-CV("depth");CURVE_HALF<-CV("depth_half")
RE<-c("s(date_f,bs='re')","s(date_f,depth_s,bs='re')","s(cast_f,bs='re')","s(cast_f,depth_s,bs='re')")
RE_10<-c("s(date_f,a10,bs='re')","s(date_f,a10_s,bs='re')","s(cast_f,a10,bs='re')","s(cast_f,a10_s,bs='re')")
RE_10o<-c("s(date_f,a10,bs='re')","s(cast_f,a10,bs='re')")
RE_10c<-c("s(date_f,a10,bs='re')","s(date_f,a10c_s,bs='re')","s(cast_f,a10,bs='re')","s(cast_f,a10c_s,bs='re')")
DT<-c("s(dT,k=8,bs='cr')","ti(depth,dT,k=c(10,6),bs='cr')")
TEMP<-c("s(temp,k=8,bs='cr')","ti(depth,temp,k=c(10,6),bs='cr')")
SPREAD<-"~ Region + s(depth,by=Region,k=8,bs='cr')"
RE_50o<-c("s(date_f,a50,bs='re')","s(cast_f,a50,bs='re')")
M<-function(id,what,terms,family,predict_mode="new",spread=FALSE,split="primary",thin=1,needs=NULL,ref="Q1")list(id=id,what=what,terms=terms,family=family,mode=predict_mode,spread=spread,split=split,thin=thin,needs=needs,ref=ref)
Q1T<-c(CURVE,DT,RE_10o)
RE_10o_R<-"@REG:a10";RE_10_R<-c("@REG:a10","@REG:a10s")
DIST_LOG<-c("s(ldist,k=5,bs='cr')","ti(depth,ldist,k=c(8,4),bs='cr')")
DIST_RAW<-c("s(dist,k=6,bs='cr')","ti(depth,dist,k=c(8,4),bs='cr')")
DEXP<-function(k)sprintf("s(depth,by=eL%d,k=8,bs='cr')",k)   # amplitude of exp(-distance/L), varying with depth
X<-function(v)c(sprintf("s(%s,k=8,bs='cr')",v),sprintf("ti(depth,%s,k=c(10,6),bs='cr')",v))
DT_OCE<-c("s(dT,by=Ocean,k=8,bs='cr')","ti(depth,dT,by=Ocean,k=c(10,6),bs='cr')")
DT_DEV<-c("s(dT,Region,bs='sz',k=6)","ti(depth,dT,Region,bs=c('cr','cr','re'),k=c(8,5,8))")
DT_B<-c("s(dT,k=8,bs='ps',m=c(2,1))","s(depth,by=dT,k=10,bs='cr')")
DT_BO<-c("s(dT,by=Ocean,k=8,bs='ps',m=c(2,1))","s(depth,by=dT_RS,k=10,bs='cr')","s(depth,by=dT_P,k=10,bs='cr')")
DIST_BO<-c("s(ldist,by=Ocean,k=5,bs='ps',m=c(2,1))","s(depth,by=ld_RS,k=8,bs='cr')","s(depth,by=ld_P,k=8,bs='cr')")
V0T<-c(CURVE,DT_BO,DIST_BO,RE_10o)
ENSO_SH<-"@ENSO_SH";ENSO_OC<-"@ENSO_OC"   # expanded at fit time from the training file's phases
ENSO_RE<-c("s(re_f,a10,bs='re')","s(re_f,a10_s,bs='re')","s(re_f,a10q,bs='re')")
T0<-list(Q1=Q1T,V0=V0T,E1=c(V0T,ENSO_SH),E2=c(V0T,ENSO_OC),E3=c(V0T,ENSO_RE),E4=c(V0T,ENSO_RE[1]),E5=c(V0T,ENSO_OC,ENSO_RE),
  H1=c(CURVE,DT_BO,DIST_BO,RE_10o_R))
W<-c(Q1="old reference: Region curves + dT + anchored date and cast offsets",V0="new reference: mgcv B7v (dT and distance x depth by Ocean)",
  E1="V0 + ENSO phase, shared depth effect",E2="V0 + ENSO phase by Ocean, depth effect",E3="V0 + random Region x ENSO profile (offset, tilt, curvature)",
  E4="V0 + random Region x ENSO offset",E5="E2 + E3 (ENSO by Ocean + random region deviations)",H1="V0 with random-effect variance by Region")
REF<-c(Q1=NA,V0="Q1",E1="V0",E2="V0",E3="V0",E4="V0",E5="V0",H1="V0")
DB<-"date_blocked"
models<-c(lapply(names(T0),function(n)M(n,W[[n]],T0[[n]],"ocat",ref=REF[[n]])),
  lapply(names(T0),function(n)M(paste0("d",n),paste("unseen dates:",n),T0[[n]],"ocat",split=DB,ref=if(is.na(REF[[n]]))NA else paste0("d",REF[[n]]))))
FIX<-list()   # filled below: every model with distance terms gets curves at 2 km
for(n in names(T0))if(any(grepl("ldist|ld_RS",T0[[n]])))FIX[[n]]<-list(label="at2km",var="ldist",value=log10(2))
PRINT_FIX<-c("V0","E2","E5")
ENSO_MODELS<-c("E1","E2","E3","E4","E5")
ENSO_SPEC<-list(ref="Neutral",sh=list(),oc=list())
response_of<-function(m)switch(m$family,gaussian_raw="chl_norm",gaussian_log10="log10_ratio",ocat="cat",bin="yb","log_ratio")
family_of<-function(m)switch(m$family,bin=binomial(),scat=scat(),gaussian=,gaussian_log10=,gaussian_raw=gaussian(),ocat=ocat(R=7))
# "@REG:<covariate>" expands to region-specific date and cast effects on <covariate>R1..R<n>.
expand_terms<-function(tm)unlist(lapply(tm,function(t)if(t%in%c("@ENSO_SH","@ENSO_OC")){v<-names(ENSO_SPEC[[if(t=="@ENSO_SH")"sh" else "oc"]])
  if(!length(v))character(0) else sprintf("s(depth,by=%s,k=8,bs='cr')",v)} else if(!startsWith(t,"@REG:"))t else {z<-sub("@REG:","",t)
  unlist(lapply(seq_along(REGS),function(k)sprintf(c("s(dateR%d_f,%sR%d,bs='re')","s(castR%d_f,%sR%d,bs='re')"),k,z,k)))}))
formula_of<-function(m)paste(response_of(m),"~",paste(expand_terms(m$terms),collapse=" + "))
short_formula<-function(m)paste(response_of(m),"~",paste(m$terms,collapse=" + "))

fit_model<-function(m,train) {
  if(m$family=="bin") {   # one model per threshold
    fb<-as.formula(sub("~ Region +","~ s(Region,bs='re') +",formula_of(m),fixed=TRUE))
    fits<-lapply(seq_along(TH),function(j){train$yb<-as.integer(train$chl_norm>TH[j])
      ft<-bam(fb,data=train,family=binomial(),discrete=TRUE,method="fREML",nthreads=NTHREADS)
      say(sprintf("     threshold %gx: share %.3f, edf %.0f",1+TH[j],mean(train$yb),sum(ft$edf)));ft})
    return(list(fit=fits[[1]],fits=fits,vfit=NULL))
  }
  ENSO_SPEC<<-enso_spec(train)
  if(any(c("@ENSO_SH","@ENSO_OC")%in%m$terms))say("   ENSO indicators (reference",ENSO_SPEC$ref,"):",paste(c(names(ENSO_SPEC$sh)[ "@ENSO_SH"%in%m$terms],names(ENSO_SPEC$oc)["@ENSO_OC"%in%m$terms]),collapse=", "))
  f<-as.formula(formula_of(m))
  disc<-!any(grepl("^t2\\(",m$terms))   # bam cannot discretize t2() terms: those fits run undiscretized on 5 m rows
  if(!m$spread)return(list(fit=bam(f,data=train,family=family_of(m),discrete=disc,method="fREML",nthreads=NTHREADS),vfit=NULL))
  # Two-step location-scale: mean model, then a Gamma (log link) model of the squared
  # residuals by depth relative to the MLD, then the mean model refitted with weights
  # 1 / predicted variance. Three rounds.
  train$wt<-1;vfit<-NULL
  for(it in 1:3) {
    fit<-bam(f,data=train,family=gaussian(),weights=wt,discrete=TRUE,method="fREML",nthreads=NTHREADS)
    train$r2<-pmax(residuals(fit,type="response")^2,1e-8)
    vfit<-bam(as.formula(paste("r2",SPREAD)),data=train,family=Gamma(link="log"),discrete=TRUE,method="fREML",nthreads=NTHREADS)
    v<-as.numeric(predict(vfit,train,type="response"));train$wt<-mean(v)/v
    say(sprintf("   spread round %d: residual sd at 10-20 / 40-60 / 90-110 / 140-150 m = %s",it,paste(sprintf("%.3f",
      sqrt(tapply(v,cut(train$depth,c(9,20,39,60,89,110,139,151)),mean)[c(1,3,5,7)])),collapse=" / ")))
  }
  fit<-bam(f,data=train,family=gaussian(),weights=wt,discrete=TRUE,method="fREML",nthreads=NTHREADS)
  list(fit=fit,vfit=vfit,vscale=mean(v))
}

# Random-effect smooths: grouping factor, covariate ("1" for an offset), variance.
re_terms<-function(fit) {
  out<-list()
  for(sm in fit$smooth)if(inherits(sm,"random.effect")) {
    grp<-grep("_f$",sm$term,value=TRUE);if(!length(grp))next   # s(Region, bs = "re") is a fixed part of the curve
    z<-setdiff(sm$term,grp)
    out[[sm$label]]<-list(label=sm$label,group=grp,z=if(length(z))z else "1",var=as.numeric(fit$sig2/fit$sp[sm$first.sp]))
  }
  out
}
# Linear predictor without the "new" random effects, the variance those effects add, and
# the residual scale. mode "new": date and cast are new for every row (regional probability);
# "ladder": only levels absent from training are new (elpd_cast); "notebook": every random
# effect left out and no variance added (as posterior_predict(re_formula = NA)).
parts<-function(F,m,nd,train,mode) {
  fit<-F$fit;rt<-unname(re_terms(fit));n<-nrow(nd)
  # isnew[r, t]: is random effect t unknown for row r (left out of mu, its variance added)?
  isnew<-matrix(vapply(rt,function(t)if(mode=="notebook"||(mode=="new"&&grepl("^(date|cast)",t$group)))rep(TRUE,n) else is.na(nd[[t$group]]),
    logical(n)),nrow=n)
  pat<-if(length(rt))apply(isnew,1,function(x)paste(as.integer(x),collapse="")) else rep("",n)
  mu<-numeric(n)
  for(p in unique(pat)) {   # one prediction per pattern of unknown effects
    i<-which(pat==p);sub<-nd[i,,drop=FALSE];newt<-rt[isnew[i[1],]]
    for(t in newt){v<-t$group;sub[[v]]<-factor(levels(train[[v]])[1],levels=levels(train[[v]]))}
    excl<-vapply(newt,function(t)t$label,character(1))
    mu[i]<-as.numeric(predict(fit,sub,exclude=if(length(excl))excl else NULL,type="link"))
  }
  comp<-list()
  if(mode!="notebook"&&length(rt))for(z in unique(vapply(rt,function(t)t$z,character(1)))) {
    k<-which(vapply(rt,function(t)t$z==z,logical(1)))
    v<-as.numeric(isnew[,k,drop=FALSE]%*%vapply(rt[k],function(t)t$var,numeric(1)))
    if(any(v>0))comp[[z]]<-list(z=if(z=="1")rep(1,n) else nd[[z]],var=v)
  }
  if(m$family=="ocat")return(list(mu=mu,comp=comp,theta=fit$family$getTheta(TRUE)))
  if(m$family=="bin")return(list(mu=mu,comp=comp))
  if(m$family=="scat"){th<-fit$family$getTheta(TRUE);nu<-th[1];sigma<-rep(th[2],nrow(nd))} else {nu<-Inf
    sigma<-if(!is.null(F$vfit))sqrt(fit$sig2*as.numeric(predict(F$vfit,nd,type="response"))/F$vscale) else rep(sqrt(fit$sig2),nrow(nd))}
  list(mu=mu,comp=comp,nu=nu,sigma=sigma)
}
ghn<-function(n){J<-matrix(0,n,n);o<-sqrt(seq_len(n-1));J[cbind(1:(n-1),2:n)]<-o;J[cbind(2:n,1:(n-1))]<-o
  e<-eigen(J,symmetric=TRUE);list(x=e$values,w=e$vectors[1,]^2)}
GH20<-ghn(20);GH7<-ghn(7)
# P(chl_norm > each threshold) per row, random effects integrated out.
# Binomial per threshold: P_j = E[plogis(mu_j + b)], b the new effects; then non-increasing in j.
exceed_bin<-function(F,m,nd,train,mode) {
  P<-sapply(seq_along(TH),function(j){p<-parts(list(fit=F$fits[[j]]),m,nd,train,mode)
    sv<-sqrt(Reduce(`+`,lapply(p$comp,function(c)c$var*c$z^2),0*p$mu))
    Reduce(`+`,lapply(seq_along(GH20$x),function(k)GH20$w[k]*plogis(p$mu+sv*GH20$x[k])))})
  P<-matrix(P,nrow=nrow(nd))
  for(j in 2:ncol(P))P[,j]<-pmin(P[,j],P[,j-1])
  P
}
exceed<-function(p,m) {
  v<-Reduce(`+`,lapply(p$comp,function(c)c$var*c$z^2),0*p$mu);sv<-sqrt(v)   # variance of the new effects, per row
  P<-matrix(0,length(p$mu),length(TH))
  if(m$family=="ocat") {
    for(j in seq_along(TH))for(k in seq_along(GH20$x))P[,j]<-P[,j]+GH20$w[k]*(1-plogis(p$theta[j]-p$mu-sv*GH20$x[k]))
    return(P)}
  cut<-switch(m$family,gaussian_raw=TH,gaussian_log10=log10(1+TH),log1p(TH))
  for(j in seq_along(TH)) {
    if(!is.finite(p$nu))P[,j]<-1-pnorm((cut[j]-p$mu)/sqrt(v+p$sigma^2)) else
      for(k in seq_along(GH20$x))P[,j]<-P[,j]+GH20$w[k]*(1-pt((cut[j]-p$mu-sv*GH20$x[k])/p$sigma,p$nu))
  }
  P
}
# log of the integral over the new effects of prod_r f(y_r | mu_r + sum_c b_c z_cr), at most
# two effect covariates (adaptive Gauss-Hermite on the conditional mode, as in the ladder).
cast_logdens<-function(y,mu,comp,sigma,nu) {
  ld<-function(e)if(is.finite(nu))dt(e,nu,log=TRUE) else dnorm(e,log=TRUE)
  r<-y-mu;n<-length(y);base<-function(res)sum(ld(res/sigma))-sum(log(sigma))
  comp<-Filter(function(c)c$var>0&&any(c$z!=0),comp)   # region-specific effects are zero outside their region
  if(!length(comp))return(base(r))
  if(length(comp)>2)stop("more than two effect covariates")
  if(length(comp)==1)comp[[2]]<-list(z=rep(0,n),var=1)
  za<-comp[[1]]$z;zb<-comp[[2]]$z;sa<-sqrt(comp[[1]]$var);sb<-sqrt(comp[[2]]$var);ba<-bb<-0
  for(it in 1:8){e<-(r-ba*za-bb*zb)/sigma;w<-if(is.finite(nu))(nu+1)/(nu+e^2)/sigma^2 else 1/sigma^2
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
  P<-if(m$family=="bin")exceed_bin(F,m,hold,train,"new") else exceed(parts(F,m,hold,train,if(m$mode=="notebook")"notebook" else "new"),m)
  I<-outer(hold$chl_norm,TH,">")*1
  pc<-pmax(cbind(1-P[,1],P[,-ncol(P)]-P[,-1],P[,ncol(P)]),1e-12)
  band<-paste(hold$Region,floor(hold$depth/10))
  cal<-mean(abs(tapply(P[,1],band,mean)-tapply(I[,1],band,mean)))
  cal3<-mean(abs(tapply(P[,3],band,mean)-tapply(I[,3],band,mean)));cal6<-mean(abs(tapply(P[,6],band,mean)-tapply(I[,6],band,mean)))
  s<-hold$depth<=20;dp<-hold$depth>=140
  elpd<-NA_real_;ce<-NA_real_
  if(!m$family%in%c("ocat","bin")&&set_name!="training") {
    pl<-parts(F,m,hold,train,if(m$mode=="notebook")"notebook" else "ladder")
    y<-hold[[response_of(m)]]
    # Jacobian to the chl_norm scale: y = ln(r) -> 1/r; y = log10(r) -> 1/(r ln 10)
    jac<-switch(m$family,gaussian_raw=0*hold$ratio,gaussian_log10=log(hold$ratio)+log(log(10)),log(hold$ratio))
    ce<-vapply(split(seq_len(nrow(hold)),hold$cast_g),function(i)
      cast_logdens(y[i],pl$mu[i],lapply(pl$comp,function(c)list(z=c$z[i],var=c$var[i[1]])),pl$sigma[i],pl$nu)-sum(jac[i]),numeric(1))
    elpd<-sum(ce)
  }
  list(score=data.frame(dataset=set_name,casts=length(unique(hold$cast_g)),rows=nrow(hold),
    brier15=mean((P[,1]-I[,1])^2),rps=mean(rowSums((P-I)^2))/length(TH),logscore=mean(log(pc[cbind(seq_len(nrow(hold)),hold$cat)])),
    pred15_surface=mean(P[s,1]),obs15_surface=mean(I[s,1]),pred15_deep=mean(P[dp,1]),obs15_deep=mean(I[dp,1]),calib15=cal,calib3=cal3,calib6=cal6,elpd_cast=elpd),
    P=P,casts=data.frame(cast_g=names(tapply(hold$depth,hold$cast_g,length)),
      date_g=as.character(tapply(hold$date_g,hold$cast_g,function(x)x[1])),Region=as.character(tapply(as.character(hold$Region),hold$cast_g,function(x)x[1])),
      rows=as.numeric(tapply(hold$depth,hold$cast_g,length)),brier15=as.numeric(tapply((P[,1]-I[,1])^2,hold$cast_g,sum)),
      rps=as.numeric(tapply(rowSums((P-I)^2)/length(TH),hold$cast_g,sum)),
      logscore=as.numeric(tapply(log(pc[cbind(seq_len(nrow(hold)),hold$cat)]),hold$cast_g,sum)),
      elpd=if(length(ce)>1||!is.na(ce[1]))as.numeric(ce[names(tapply(hold$depth,hold$cast_g,length))]) else NA_real_))
}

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
    ggsave(file.path(OUT_DIR,"plots",paste0(file,"_",o,".pdf")),g,width=11.8,height=8.5)
    ggsave(file.path(OUT_DIR,"plots",paste0(file,"_",o,".png")),g,width=11.8,height=8.5,dpi=110)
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
  ggsave(file.path(OUT_DIR,"plots",paste0(file,".pdf")),g,width=14,height=8.5)
  ggsave(file.path(OUT_DIR,"plots",paste0(file,".png")),g,width=14,height=8.5,dpi=110)
}

# ---------------------------------------------------------------- run
DB_CAND<-c("date_blocked_p75_frozen","date_blocked_p75_repeat_20261022","date_blocked_p20_repeat_20261022")
DB_TRAIN<-env("DB_TRAIN","");if(!nzchar(DB_TRAIN))DB_TRAIN<-c(Filter(function(x)file.exists(file.path(DATA_DIR,paste0(x,".rds"))),DB_CAND),"")[1]
say("Round 11. Data:",DATA_DIR,"| training:",TRAIN,"| unseen-dates training:",if(nzchar(DB_TRAIN))DB_TRAIN else "none found","| threads:",NTHREADS)
say("Split files present:",paste(sub("\\.rds$","",list.files(DATA_DIR,pattern="\\.rds$")),collapse=", "))
ALL<-env("ALL","primary_p100_all")
SPLITS<-list(primary=c(training=TRAIN,validation="primary_validation",reserve="primary_reserve"))
if(file.exists(file.path(DATA_DIR,paste0(ALL,".rds"))))SPLITS$all<-c(training=ALL) else say("No",ALL,"file: the all-casts fits are skipped")
if(nzchar(DB_TRAIN))SPLITS$date_blocked<-c(training=DB_TRAIN,validation="date_blocked_validation",reserve="date_blocked_reserve")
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
# Coverage of the extra variables by Region (share of casts with the variable at every depth).
for(v in c("dS","dRho","lpar")){x<-do.call(rbind,lapply(RAW$primary,function(d)d[,c("cast_g","Region",v)]))
  cc<-tapply(is.finite(x[[v]]),x$cast_g,all);rg<-tapply(as.character(x$Region),x$cast_g,function(z)z[1])
  say(sprintf("%-5s casts complete by Region: %s | all %.1f%%",v,paste(sprintf("%s %.0f%%",names(tapply(cc,rg,mean)),100*tapply(cc,rg,mean)),collapse=", "),100*mean(cc)))}
if(!is.null(RAW$date_blocked)){seen<-intersect(unique(RAW$date_blocked$training$date_g),unique(c(RAW$date_blocked$validation$date_g,RAW$date_blocked$reserve$date_g)))
  say(sprintf("Unseen-dates check: %d holdout dates also in its training file (should be 0)",length(seen)))}
models<-Filter(function(m)!is.null(SPLITS[[m$split]]),models)
raw<-RAW$primary;sets<-SPLITS$primary
common<-Reduce(intersect,lapply(raw,names))   # the split files carry different extra columns
pool<-do.call(rbind,lapply(raw,function(d)d[,common,drop=FALSE]))   # all primary casts: the population the curves describe
obs<-curve_table(pool,outer(pool$chl_norm,TH,">")*1,"observed")
write.csv(obs,file.path(OUT_DIR,"curves","observed.csv"),row.names=FALSE)
s<-pool$depth<=20;dp<-pool$depth>=140
say(sprintf("Observed share of rows > 1.5x surface: 10-20 m %.3f, 140-150 m %.3f, all depths %.3f",mean(pool$chl_norm[s]>0.5),mean(pool$chl_norm[dp]>0.5),mean(pool$chl_norm>0.5)))
print(round(tapply(pool$chl_norm>0.5,list(pool$Region,cut(pool$depth,c(9,20,40,60,80,100,120,140,151))),mean),3))
plot_style(obs,"Observed share of casts at each enhancement level by depth","observed")
if(env("DRY","0")=="1"){say("Models:");for(m in models)cat(sprintf("  %-5s %-7s %-12s %s\n",m$id,m$family,m$split,short_formula(m)));say("DRY run OK");quit(save="no")}

TRAINF<-lapply(RAW,function(r)factorize(r$training,r$training))
results_file<-file.path(OUT_DIR,"scores.csv");all_curves<-obs
for(m in models) {
  if(length(ONLY)&&nzchar(ONLY[1])&&!m$id%in%ONLY)next
  sets<-SPLITS[[m$split]];raw<-RAW[[m$split]];train<-TRAINF[[m$split]]
  if(length(m$needs)){keep<-function(d)Reduce(`&`,lapply(m$needs,function(v)is.finite(d[[v]])),rep(TRUE,nrow(d)))
    train<-train[keep(train),,drop=FALSE];train<-factorize(train,train)   # levels of the subset only (e.g. PAR only in some regions)
    tr_reg<-unique(as.character(train$Region));raw<-lapply(raw,function(d)d[keep(d)&as.character(d$Region)%in%tr_reg,,drop=FALSE])
    say(sprintf("   rows with %s: training %d rows / %d casts",paste(m$needs,collapse="+"),nrow(train),length(unique(train$cast_g))))
    if(nrow(train)<2000||length(unique(train$cast_g))<30){say("   too few rows: skipped");next}}
  if(m$thin>1){train<-train[round(train$depth)%%m$thin==0,,drop=FALSE];say(sprintf("   thinned to every %d m: %d training rows",m$thin,nrow(train)))}
  say("fit",m$id,"-",m$what);say("   ",short_formula(m),if(m$spread)paste("| spread",SPREAD) else "")
  t0<-proc.time()[["elapsed"]]
  F<-tryCatch(fit_model(m,train),error=function(e){say("FAILED",m$id,conditionMessage(e));NULL})
  if(is.null(F))next
  secs<-proc.time()[["elapsed"]]-t0
  edf<-if(is.null(F$fits))sum(F$fit$edf) else sum(sapply(F$fits,function(f)sum(f$edf)))
  rt<-re_terms(F$fit);sds<-paste(vapply(rt,function(t)sprintf("%s=%.3f",t$label,sqrt(t$var)),character(1)),collapse=" ")
  say(sprintf("   fitted in %.1f min, edf %.0f",secs/60,edf));say("   random-effect SDs:",sds)
  out<-list();Ps<-list()
  for(n in names(sets)) {
    hold<-factorize(raw[[n]],train)
    r<-tryCatch(score_set(F,m,train,hold,n),error=function(e){say("   scoring failed",n,conditionMessage(e));NULL})
    if(is.null(r))next
    out[[n]]<-r$score;Ps[[n]]<-r$P
    write.csv(r$casts,file.path(OUT_DIR,"casts",paste0(m$id,"_",n,".csv")),row.names=FALSE)
    say(sprintf("   %-10s brier15 %.4f  rps %.4f  logscore %.4f  P(>1.5x) 10-20 m %.3f (obs %.3f)  140-150 m %.3f (obs %.3f)  calib15 %.3f  calib3 %.3f  calib6 %.3f",
      n,r$score$brier15,r$score$rps,r$score$logscore,r$score$pred15_surface,r$score$obs15_surface,r$score$pred15_deep,r$score$obs15_deep,
      r$score$calib15,r$score$calib3,r$score$calib6))
  }
  if(!length(out))next
  res<-cbind(data.frame(id=m$id,what=m$what,family=m$family,split=m$split,fit_min=round(secs/60,1),edf=round(edf,1),re_sd=sds),do.call(rbind,out),row.names=NULL)
  write.table(res,results_file,sep=",",row.names=FALSE,col.names=!file.exists(results_file),append=file.exists(results_file))
  if(m$split!="date_blocked"&&length(Ps)==length(sets)) {
    cd<-if(length(m$needs))do.call(rbind,lapply(raw[names(sets)],function(d)d[,common,drop=FALSE])) else if(m$split=="primary")pool else raw$training   # the casts the probabilities belong to
    ct<-curve_table(cd,do.call(rbind,Ps[names(sets)]),m$id)
    write.csv(ct,file.path(OUT_DIR,"curves",paste0(m$id,".csv")),row.names=FALSE)
    plot_style(ct,paste0(m$id,": ",m$what),m$id)
    mf<-merge(ct[ct$threshold==2&ct$depth>=80&ct$depth<=140,],obs[obs$threshold==2,c("Region","depth","prob")],by=c("Region","depth"))
    say("   P(> 3x) at 80-140 m, predicted minus observed, by Region:",paste(sprintf("%s %+.3f",sort(unique(mf$Region)),tapply(mf$prob.x-mf$prob.y,mf$Region,mean)),collapse=", "))
    if(m$id%in%ENSO_MODELS)tryCatch({ph<-sort(unique(train$phase));base<-tapply(ct$prob[ct$threshold==0.5],list(ct$Region[ct$threshold==0.5],cut(ct$depth[ct$threshold==0.5],c(9,20,40,60,80,100,120,140,151))),mean)
      for(lv in ph){pf<-cd;pf$phase<-lv;pf<-factorize(pf,train);Pf<-exceed(parts(F,m,pf,train,"new"),m);cf<-curve_table(pf,Pf,paste0(m$id,"_",lv))
        write.csv(cf,file.path(OUT_DIR,"curves",paste0(m$id,"_phase_",lv,".csv")),row.names=FALSE)
        tb<-round(tapply(Pf[,1],list(pf$Region,cut(pf$depth,c(9,20,40,60,80,100,120,140,151))),mean)-base,3)
        seen<-unique(paste(train$Region,train$phase));tb[!paste(rownames(tb),lv)%in%seen,]<-NA   # regions never sampled in this phase: not shown
        say(sprintf("   P(>1.5x) with every cast set to %s minus averaged over casts, by Region and depth band (NA = region never sampled in %s):",lv,lv))
        print(tb)}},
      error=function(e)say("   phase curves failed:",conditionMessage(e)))
    fx<-FIX[[m$id]]
    if(!is.null(fx))tryCatch({pf<-cd;pf[[fx$var]]<-fx$value;pf<-factorize(pf,train)
      Pf<-exceed(parts(F,m,pf,train,"new"),m);cf<-curve_table(pf,Pf,paste0(m$id,"_",fx$label))
      write.csv(cf,file.path(OUT_DIR,"curves",paste0(m$id,"_",fx$label,".csv")),row.names=FALSE)
      plot_style(cf,sprintf("%s with %s held at %.3g (near reef)",m$id,fx$var,fx$value),paste0(m$id,"_",fx$label))
      b<-cut(pf$depth,c(9,20,40,60,80,100,120,140,151))
      if(m$id%in%PRINT_FIX){say(sprintf("   P(>1.5x) at %s minus averaged over casts, by Region and depth band:",fx$label))
        print(round(tapply(Pf[,1],list(pf$Region,b),mean)-tapply(do.call(rbind,Ps[names(sets)])[,1],list(cd$Region,b),mean),3))}},
      error=function(e)say("   reference-value curves failed:",conditionMessage(e)))
  }
  rm(F);gc(verbose=FALSE)
}
files<-list.files(file.path(OUT_DIR,"curves"),pattern="\\.csv$",full.names=TRUE)
all_curves<-do.call(rbind,lapply(files,read.csv,stringsAsFactors=FALSE))
prim<-vapply(Filter(function(m)m$split!="date_blocked",models),function(m)m$id,character(1))
for(th in c(0.5,2,5))plot_compare(all_curves,th,sprintf("compare_%gx",1+th),intersect(prim,c("V0","E2","E3","H1")))
if(file.exists(results_file)) {
  r<-read.csv(results_file,stringsAsFactors=FALSE)
  say("Summary (validation = held-out casts; training = in-sample check):")
  for(ds in c("validation","reserve","training")) {
    x<-r[r$dataset==ds,c("id","brier15","rps","logscore","pred15_surface","obs15_surface","pred15_deep","obs15_deep","calib15","calib3","calib6")]
    cat("--",ds,"\n");print(format(x,digits=4),row.names=FALSE)
  }
}
# Paired differences from a reference, SE from per-date sums (casts on one date share effects).
delta<-function(id,ref,set,metric) {
  f<-function(x)file.path(OUT_DIR,"casts",paste0(x,"_",set,".csv"))
  if(!file.exists(f(id))||!file.exists(f(ref)))return(NULL)
  a<-read.csv(f(id),stringsAsFactors=FALSE);b<-read.csv(f(ref),stringsAsFactors=FALSE);j<-merge(a,b,by=c("cast_g","date_g"))
  d<-j[[paste0(metric,".x")]]-j[[paste0(metric,".y")]];if(all(is.na(d)))return(NULL)
  ds<-tapply(d,j$date_g,sum)
  data.frame(set=set,metric=metric,model=id,reference=ref,difference=sum(d),se=sqrt(length(ds))*sd(ds),casts=nrow(j),dates=length(ds))
}
dl<-list()
for(set in c("validation","reserve"))for(mt in c("brier15","rps","logscore"))for(m in models)if(!is.na(m$ref)&&m$id!=m$ref)
  dl[[length(dl)+1]]<-delta(m$id,m$ref,set,mt)
dl<-do.call(rbind,dl)
if(!is.null(dl)){write.csv(dl,file.path(OUT_DIR,"deltas.csv"),row.names=FALSE,quote=FALSE)
  say("Paired differences (brier15/rps lower and logscore higher are better; d* vs dQ1: read validation only); about 2 SE or more is a clear difference:")
  dl$difference<-round(dl$difference,1);dl$se<-round(dl$se,1);print(dl[,c("set","metric","model","reference","difference","se","casts","dates")],row.names=FALSE)}
say("done")
EOF_R
(cd "$run" && md5sum -c --quiet) <<'SUMS' || { echo "embedded round11.R corrupted (bad download/upload?); nothing submitted"; exit 1; }
a59cda43faa2468f07ba58308a5ecc8a  round11.R
SUMS
cat > "$run/run_round11.slurm" <<EOF_SLURM
#!/bin/bash
#SBATCH --job-name=dcm-round11
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=96G
#SBATCH --time=12:00:00
#SBATCH --output=$run/round11_%j.log
source $run/ibex_environment.sh
export DATA_DIR=$data CTD_INPUT=$ctd OUT_DIR=$run/results NTHREADS=16
Rscript --vanilla $run/round11.R
EOF_SLURM

echo; echo "=== data check (loads the data, joins temperature, lists the models; nothing is fitted)"
source "$run/ibex_environment.sh" >/dev/null 2>&1
if ! DRY=1 DATA_DIR="$data" CTD_INPUT="$ctd" OUT_DIR="$run/results" Rscript --vanilla "$run/round11.R"; then
  echo "DATA CHECK FAILED: nothing submitted. Paste this output to Claude."; exit 3
fi
echo "$run" > logs/latest_round11_run.txt
echo; echo "=== submitting"
sbatch "$run/run_round11.slurm"
sleep 3; squeue -u "${USER:-$(whoami)}" -n dcm-round11 -o "%.10i %.12j %.9T %.10M %.6C" || true
echo; echo "Observed plots are in $run/results/plots. To copy them to your PC, in PowerShell:"
echo "  scp -r meleg@ilogin.ibex.kaust.edu.sa:$run/results/plots \$HOME\\Downloads\\round11_plots"
echo "=== END. Progress: bash 49_round11_status.sh"
