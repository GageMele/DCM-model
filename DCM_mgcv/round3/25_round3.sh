#!/bin/bash
# Round 3 (mgcv): 16 models. Fixes for the deep over-prediction of the anchored models (offset
# only, or a slope capped at 100 m), and alternatives to depth - MLD/2: no MLD, other fractions
# of MLD, log MLD, log(depth / MLD), temperature as the vertical axis, in-situ temperature.
# One Slurm job (16 CPUs, 96 GB, up to 12 h; about 1.5 h expected). See the header of round3.R.
# Reads the frozen shape150 split files and the raw CTD csv (temperature); writes only to
# round3/<new run folder>. Touches no running job.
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
run="$root/round3/run_$(date -u +%Y%m%dT%H%M%SZ)"
mkdir -p "$run/results"
echo; echo "data:     $data"; echo "raw CTD:  $ctd"; echo "run dir:  $run"
cp "$src/ibex_environment.sh" "$run/ibex_environment.sh"
cat > "$run/round3.R" <<'EOF_R'
#!/usr/bin/env Rscript
# Round 3 (mgcv): stop the deep over-prediction of the anchored models, and test whether the
# MLD/2 shift is needed or can be replaced by another form of MLD or by temperature.
#
# What round 2 showed: anchoring the random effects at 10 m (R3) is the clear elpd winner and
# fixes the surface (P(> 1.5x) at 10-20 m 0.09 vs 0.27). The anchored ordinal model (R6) has
# the surface right (0.044, observed 0.012) but predicts ~25% chance of > 6x at 140-150 m in
# Hawaii and Mariana (observed ~5%): the random slope a(depth) * depth_s keeps growing with
# depth, so its variance does too. Two fixes: anchored offset only (no slope), and a slope
# that stops growing below 100 m.
#
# On MLD: depth - MLD/2 shifts each cast's depth axis by half its mixed layer so the curves
# line up across casts; 1/2 was a guess. Here the fraction is varied (0, 1/4, 3/4, 1), MLD
# enters as a smooth of log MLD instead of a shift, depth is measured as log(depth / MLD),
# and MLD is dropped in favour of temperature alone (temperature drop below the surface as
# the vertical axis, or in-situ temperature).
#
# Models (75% training set, 1 m rows; every model has the 10 m anchored random effects):
#   R3ref Student-t on log ratio: Region curves in depth - MLD/2 + dT + anchored offset/slope (round 2 R3)
#   R5ref ordinal model, round 2 R5 (best Brier score; reference for the probability scores)
#   A1t   R3ref, anchored offset only (no slope)
#   A2t   R3ref, anchored slope capped at 100 m
#   O1    ordinal, A1t terms
#   O2    ordinal, A2t terms
#   B0    R3ref without MLD: Region curves in depth + dT
#   B1    Region curves in depth - MLD/4
#   B2    Region curves in depth - 3 MLD/4
#   B3    Region curves in depth - MLD
#   B4    Region curves in depth + smooth of log MLD and its interaction with depth
#   B4m   B4 with MLD instead of log MLD
#   B5    no MLD, Region curves in dT (temperature drop as the vertical axis) + a shared depth curve
#   B6    in-situ temperature instead of dT (curves in depth - MLD/2)
#   B7    no MLD and no temperature: Region curves in depth only
#   B8    Region curves in log(depth / MLD) + dT
#
# Scores, per-cast files and paired differences as in round2.R. deltas.csv: elpd_cast vs R3ref
# (higher is better), brier15 and logscore vs R5ref. About 2 SE or more is a clear difference.
#
# Settings (environment variables): DATA_DIR, CTD_INPUT (raw CTD csv, for temperature),
# OUT_DIR (default round3_results), NTHREADS (16), ONLY, TRAIN (primary_p75_frozen), DRY.
suppressPackageStartupMessages(library(mgcv))
options(warn=1,width=220)
env<-function(n,d)Sys.getenv(n,d)
DATA_DIR<-env("DATA_DIR","data");OUT_DIR<-env("OUT_DIR","round3_results");CTD_INPUT<-env("CTD_INPUT","data/raw/CTD_NOAA_WHOI_KAUST.csv");NTHREADS<-as.integer(env("NTHREADS","16"))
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
temperature_table<-function(path) {
  if(!file.exists(path)){say("No raw CTD file at",path,"- temperature models will be skipped.");return(NULL)}
  raw<-read.csv(path,stringsAsFactors=FALSE,check.names=FALSE)
  say("Raw CTD columns:",paste(names(raw),collapse=", "))
  pick<-function(a){h<-intersect(a,names(raw));if(!length(h))stop("Raw CTD lacks ",paste(a,collapse="/"));raw[[h[1]]]}
  region<-trimws(as.character(pick(c("Region.x","Region"))));region[region=="Hawaiian"&!is.na(region)]<-"Hawiian"
  loc<-trimws(as.character(raw$LocationCode));loc[is.na(loc)|!nzchar(loc)|tolower(loc)=="not specified"]<-"<missing:LocationCode>"
  ocean<-ifelse(region%in%c("North RS","Central RS","South RS","KAUST"),"RedSea",
    ifelse(region%in%c("NWHI","Samoa","Mariana","Hawiian","Equatorial"),"Pacific","Other"))
  date<-as.character(as.Date(substr(as.character(pick(c("UTCDate.x","date_raw","date"))),1,10)))
  key<-paste(loc,region,as.character(pick(c("DeepCTDID","cast_id"))),ocean,date,sep="\034")
  depth<-suppressWarnings(as.numeric(pick(c("Depth_m","depth"))));temp<-suppressWarnings(as.numeric(pick(c("Temp_DegC","temperature"))))
  ok<-is.finite(depth)&is.finite(temp)
  # Surface reference temperature: median of 5-15 m, like the chlorophyll baseline.
  s<-ok&depth>=5&depth<=15;surf<-tapply(temp[s],key[s],median)
  rowkey<-paste(key[ok],sprintf("%.3f",depth[ok]),sep="@")
  t<-tapply(temp[ok],rowkey,mean)
  list(temp=t,surface=surf)
}
add_temperature<-function(d,tt,name) {
  if(is.null(tt)){d$temp<-NA_real_;d$dT<-NA_real_;return(d)}
  k<-paste(as.character(d$cast_key),sprintf("%.3f",as.numeric(d$depth)),sep="@")
  d$temp<-as.numeric(tt$temp[k]);d$temp_surface<-as.numeric(tt$surface[as.character(d$cast_key)])
  miss<-sum(!is.finite(d$temp));casts_no_surface<-length(unique(d$cast_key[!is.finite(d$temp_surface)]))
  # Fill isolated gaps by linear interpolation over depth within the cast.
  if(miss>0)for(ck in unique(d$cast_key[!is.finite(d$temp)])) {
    i<-which(d$cast_key==ck);ok<-is.finite(d$temp[i])
    if(sum(ok)>=2)d$temp[i[!ok]]<-approx(d$depth[i][ok],d$temp[i][ok],d$depth[i][!ok],rule=2)$y
  }
  sf<-!is.finite(d$temp_surface)
  if(any(sf))d$temp_surface[sf]<-ave(d$temp,d$cast_key,FUN=function(x)x[1])[sf]   # no 5-15 m data: shallowest row
  d$dT<-d$temp_surface-d$temp   # temperature drop below the surface value (positive below the mixed layer)
  say(sprintf("Temperature %-32s rows %6d, matched %6.2f%%, interpolated %d, still missing %d, casts without 5-15 m temperature %d",
    name,nrow(d),100*(1-miss/nrow(d)),miss-sum(!is.finite(d$temp)),sum(!is.finite(d$temp)),casts_no_surface))
  d
}
features<-function(d) {
  d$chl_norm<-as.numeric(d$chl_norm);d$depth<-as.numeric(d$depth)
  d$ratio<-pmax(d$chl_norm+1,0.01);d$log_ratio<-log(d$ratio)
  d$cat<-1L+as.integer(rowSums(outer(d$chl_norm,TH,">")))
  d$Region<-as.character(d$Region);d$Ocean<-as.character(d$Ocean);d$enso<-as.character(d$enso)
  d$date_g<-paste(d$Ocean,d$Region,as.character(d$date),sep=":");d$cast_g<-as.character(d$cast_key)
  d$depth_s<-(d$depth-80)/50
  d$mld<-as.numeric(d$MLD_temp_MIX);d$ldist<-as.numeric(d$log10_distance)
  d$dml<-pmin(pmax(d$depth-d$mld,-100),140)           # depth relative to the MLD (spread model)
  d$h<-pmin(pmax(d$depth-d$mld,0)/30,1)               # 0 in the mixed layer, 1 from 30 m below it
  d$h_s<-d$h*d$depth_s
  d$depth_half<-d$depth-0.5*d$mld
  d$a10<-pmin(pmax(d$depth-10,0)/20,1)                # 0 at the 10 m reference, 1 from 30 m
  d$a10_s<-d$a10*d$depth_s
  d$a10c_s<-d$a10*(pmin(d$depth,100)-80)/50          # anchored slope that stops growing below 100 m
  d$depth_q25<-d$depth-0.25*d$mld;d$depth_q75<-d$depth-0.75*d$mld;d$depth_full<-d$depth-d$mld
  d$lmld<-log(pmax(d$mld,1))
  d$depth_rel<-log(d$depth/pmax(d$mld,5))           # depth on a ratio scale relative to the MLD
  d<-d[is.finite(d$chl_norm)&is.finite(d$depth)&is.finite(d$mld)&is.finite(d$ldist),,drop=FALSE]
  d[order(d$cast_g,d$depth),,drop=FALSE]
}
factorize<-function(d,train) {
  for(v in c("Region","Ocean"))d[[v]]<-factor(d[[v]],levels=sort(unique(train[[v]])))
  d$enso_f<-factor(d$enso,levels=sort(unique(train$enso)))
  d$date_f<-factor(d$date_g,levels=sort(unique(train$date_g)))
  d$cast_f<-factor(d$cast_g,levels=sort(unique(train$cast_g)))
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
M<-function(id,what,terms,family,predict_mode="new",spread=FALSE,group="")list(id=id,what=what,terms=terms,family=family,mode=predict_mode,spread=spread,group=group)
models<-list(
  M("R3ref","Student-t: curves in depth - MLD/2 + dT + anchored offset/slope (round 2 R3)",c(CURVE_HALF,DT,RE_10),"scat",group="AB"),
  M("R5ref","ordinal model, round 2 R5 (reference for probability scores)",c(CURVE_HALF,DT,RE),"ocat",group="A"),
  M("A1t","R3ref, anchored offset only (no slope)",c(CURVE_HALF,DT,RE_10o),"scat",group="A"),
  M("A2t","R3ref, anchored slope capped at 100 m",c(CURVE_HALF,DT,RE_10c),"scat",group="A"),
  M("O1","ordinal, anchored offset only",c(CURVE_HALF,DT,RE_10o),"ocat",group="A"),
  M("O2","ordinal, anchored slope capped at 100 m",c(CURVE_HALF,DT,RE_10c),"ocat",group="A"),
  M("B0","no MLD: curves in depth + dT",c(CURVE,DT,RE_10),"scat",group="B"),
  M("B1","curves in depth - MLD/4 + dT",c(CV("depth_q25"),DT,RE_10),"scat",group="B"),
  M("B2","curves in depth - 3 MLD/4 + dT",c(CV("depth_q75"),DT,RE_10),"scat",group="B"),
  M("B3","curves in depth - MLD + dT",c(CV("depth_full"),DT,RE_10),"scat",group="B"),
  M("B4","curves in depth + s(log MLD) + ti(depth, log MLD) + dT",c(CURVE,"s(lmld,k=6,bs='cr')","ti(depth,lmld,k=c(10,5),bs='cr')",DT,RE_10),"scat",group="B"),
  M("B4m","B4 with MLD instead of log MLD",c(CURVE,"s(mld,k=6,bs='cr')","ti(depth,mld,k=c(10,5),bs='cr')",DT,RE_10),"scat",group="B"),
  M("B5","no MLD: curves in dT + shared depth curve",c(CV("dT"),"s(depth,k=10,bs='cr')",RE_10),"scat",group="B"),
  M("B6","curves in depth - MLD/2 + in-situ temperature",c(CURVE_HALF,TEMP,RE_10),"scat",group="B"),
  M("B7","no MLD, no temperature: curves in depth",c(CURVE,RE_10),"scat",group="B"),
  M("B8","curves in log(depth / MLD) + dT",c(CV("depth_rel"),DT,RE_10),"scat",group="B"))
response_of<-function(m)switch(m$family,gaussian_raw="chl_norm",ocat="cat","log_ratio")
family_of<-function(m)switch(m$family,scat=scat(),gaussian=,gaussian_raw=gaussian(),ocat=ocat(R=7))
formula_of<-function(m)paste(response_of(m),"~",paste(m$terms,collapse=" + "))

fit_model<-function(m,train) {
  f<-as.formula(formula_of(m))
  if(!m$spread)return(list(fit=bam(f,data=train,family=family_of(m),discrete=TRUE,method="fREML",nthreads=NTHREADS),vfit=NULL))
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
    grp<-intersect(sm$term,c("cast_f","date_f","enso_f"));z<-setdiff(sm$term,grp)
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
  isnew<-matrix(vapply(rt,function(t)if(mode=="notebook"||(mode=="new"&&t$group%in%c("date_f","cast_f")))rep(TRUE,n) else is.na(nd[[t$group]]),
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
  if(m$family=="scat"){th<-fit$family$getTheta(TRUE);nu<-th[1];sigma<-rep(th[2],nrow(nd))} else {nu<-Inf
    sigma<-if(!is.null(F$vfit))sqrt(fit$sig2*as.numeric(predict(F$vfit,nd,type="response"))/F$vscale) else rep(sqrt(fit$sig2),nrow(nd))}
  list(mu=mu,comp=comp,nu=nu,sigma=sigma)
}
ghn<-function(n){J<-matrix(0,n,n);o<-sqrt(seq_len(n-1));J[cbind(1:(n-1),2:n)]<-o;J[cbind(2:n,1:(n-1))]<-o
  e<-eigen(J,symmetric=TRUE);list(x=e$values,w=e$vectors[1,]^2)}
GH20<-ghn(20);GH7<-ghn(7)
# P(chl_norm > each threshold) per row, random effects integrated out.
exceed<-function(p,m) {
  v<-Reduce(`+`,lapply(p$comp,function(c)c$var*c$z^2),0*p$mu);sv<-sqrt(v)   # variance of the new effects, per row
  P<-matrix(0,length(p$mu),length(TH))
  if(m$family=="ocat") {
    for(j in seq_along(TH))for(k in seq_along(GH20$x))P[,j]<-P[,j]+GH20$w[k]*(1-plogis(p$theta[j]-p$mu-sv*GH20$x[k]))
    return(P)}
  cut<-if(m$family=="gaussian_raw")TH else log1p(TH)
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
  comp<-Filter(function(c)c$var>0,comp)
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
  P<-exceed(parts(F,m,hold,train,if(m$mode=="notebook")"notebook" else "new"),m)
  I<-outer(hold$chl_norm,TH,">")*1
  pc<-pmax(cbind(1-P[,1],P[,-ncol(P)]-P[,-1],P[,ncol(P)]),1e-12)
  band<-paste(hold$Region,floor(hold$depth/10))
  cal<-mean(abs(tapply(P[,1],band,mean)-tapply(I[,1],band,mean)))
  s<-hold$depth<=20;dp<-hold$depth>=140
  elpd<-NA_real_;ce<-NA_real_
  if(m$family!="ocat"&&set_name!="training") {
    pl<-parts(F,m,hold,train,if(m$mode=="notebook")"notebook" else "ladder");log_scale<-m$family!="gaussian_raw"
    y<-if(log_scale)hold$log_ratio else hold$chl_norm
    ce<-vapply(split(seq_len(nrow(hold)),hold$cast_g),function(i)
      cast_logdens(y[i],pl$mu[i],lapply(pl$comp,function(c)list(z=c$z[i],var=c$var[i[1]])),pl$sigma[i],pl$nu)-
        if(log_scale)sum(log(hold$ratio[i])) else 0,numeric(1))
    elpd<-sum(ce)
  }
  list(score=data.frame(dataset=set_name,casts=length(unique(hold$cast_g)),rows=nrow(hold),
    brier15=mean((P[,1]-I[,1])^2),rps=mean(rowSums((P-I)^2))/length(TH),logscore=mean(log(pc[cbind(seq_len(nrow(hold)),hold$cat)])),
    pred15_surface=mean(P[s,1]),obs15_surface=mean(I[s,1]),pred15_deep=mean(P[dp,1]),obs15_deep=mean(I[dp,1]),calib15=cal,elpd_cast=elpd),
    P=P,casts=data.frame(cast_g=names(tapply(hold$depth,hold$cast_g,length)),
      date_g=as.character(tapply(hold$date_g,hold$cast_g,function(x)x[1])),Region=as.character(tapply(as.character(hold$Region),hold$cast_g,function(x)x[1])),
      rows=as.numeric(tapply(hold$depth,hold$cast_g,length)),brier15=as.numeric(tapply((P[,1]-I[,1])^2,hold$cast_g,sum)),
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
say("Round 3. Data:",DATA_DIR,"| training:",TRAIN,"| threads:",NTHREADS)
sets<-c(training=TRAIN,validation="primary_validation",reserve="primary_reserve")
tt<-temperature_table(CTD_INPUT);if(is.null(tt))stop("Round 3 needs temperature: set CTD_INPUT to the raw CTD csv")
raw<-lapply(names(sets),function(n){d<-add_temperature(features(read_set(sets[[n]])),tt,sets[[n]]);k<-is.finite(d$dT)
  if(any(!k))say(sprintf("   %s: %d rows without temperature dropped",n,sum(!k)));d[k,,drop=FALSE]});names(raw)<-names(sets)
for(n in names(raw))say(sprintf("%-10s %-22s rows %6d casts %4d dates %4d",n,sets[[n]],nrow(raw[[n]]),length(unique(raw[[n]]$cast_g)),length(unique(raw[[n]]$date_g))))
common<-Reduce(intersect,lapply(raw,names))   # the split files carry different extra columns
pool<-do.call(rbind,lapply(raw,function(d)d[,common,drop=FALSE]))   # all primary casts: the population the curves describe
obs<-curve_table(pool,outer(pool$chl_norm,TH,">")*1,"observed")
write.csv(obs,file.path(OUT_DIR,"curves","observed.csv"),row.names=FALSE)
s<-pool$depth<=20;dp<-pool$depth>=140
say(sprintf("Observed share of rows > 1.5x surface: 10-20 m %.3f, 140-150 m %.3f, all depths %.3f",mean(pool$chl_norm[s]>0.5),mean(pool$chl_norm[dp]>0.5),mean(pool$chl_norm>0.5)))
print(round(tapply(pool$chl_norm>0.5,list(pool$Region,cut(pool$depth,c(9,20,40,60,80,100,120,140,151))),mean),3))
plot_style(obs,"Observed share of casts at each enhancement level by depth","observed")
if(env("DRY","0")=="1"){say("Models:");for(m in models)cat(sprintf("  %-5s %-7s %s%s\n",m$id,m$family,formula_of(m),if(m$spread)paste("  | spread",SPREAD) else ""));say("DRY run OK");quit(save="no")}

train<-factorize(raw$training,raw$training)
results_file<-file.path(OUT_DIR,"scores.csv");all_curves<-obs
for(m in models) {
  if(length(ONLY)&&nzchar(ONLY[1])&&!m$id%in%ONLY)next
  say("fit",m$id,"-",m$what);say("   ",formula_of(m),if(m$spread)paste("| spread",SPREAD) else "")
  t0<-proc.time()[["elapsed"]]
  F<-tryCatch(fit_model(m,train),error=function(e){say("FAILED",m$id,conditionMessage(e));NULL})
  if(is.null(F))next
  secs<-proc.time()[["elapsed"]]-t0
  rt<-re_terms(F$fit);sds<-paste(vapply(rt,function(t)sprintf("%s=%.3f",t$label,sqrt(t$var)),character(1)),collapse=" ")
  say(sprintf("   fitted in %.1f min, edf %.0f",secs/60,sum(F$fit$edf)));say("   random-effect SDs:",sds)
  out<-list();Ps<-list()
  for(n in names(sets)) {
    hold<-factorize(raw[[n]],train)
    r<-tryCatch(score_set(F,m,train,hold,n),error=function(e){say("   scoring failed",n,conditionMessage(e));NULL})
    if(is.null(r))next
    out[[n]]<-r$score;Ps[[n]]<-r$P
    write.csv(r$casts,file.path(OUT_DIR,"casts",paste0(m$id,"_",n,".csv")),row.names=FALSE)
    say(sprintf("   %-10s brier15 %.4f  rps %.4f  logscore %.4f  P(>1.5x) 10-20 m %.3f (obs %.3f)  140-150 m %.3f (obs %.3f)  calib15 %.3f  elpd_cast %s",
      n,r$score$brier15,r$score$rps,r$score$logscore,r$score$pred15_surface,r$score$obs15_surface,r$score$pred15_deep,r$score$obs15_deep,
      r$score$calib15,if(is.na(r$score$elpd_cast))"-" else sprintf("%.0f",r$score$elpd_cast)))
  }
  if(!length(out))next
  res<-cbind(data.frame(id=m$id,what=m$what,family=m$family,spread=m$spread,fit_min=round(secs/60,1),edf=round(sum(F$fit$edf),1),re_sd=sds),do.call(rbind,out),row.names=NULL)
  write.table(res,results_file,sep=",",row.names=FALSE,col.names=!file.exists(results_file),append=file.exists(results_file))
  if(length(Ps)==length(sets)) {
    ct<-curve_table(pool,do.call(rbind,Ps[names(sets)]),m$id)
    write.csv(ct,file.path(OUT_DIR,"curves",paste0(m$id,".csv")),row.names=FALSE)
    plot_style(ct,paste0(m$id,": ",m$what),m$id)
  }
  rm(F);gc(verbose=FALSE)
}
files<-list.files(file.path(OUT_DIR,"curves"),pattern="\\.csv$",full.names=TRUE)
all_curves<-do.call(rbind,lapply(files,read.csv,stringsAsFactors=FALSE))
ids<-function(g)vapply(Filter(function(m)grepl(g,m$group),models),function(m)m$id,character(1))
for(g in c("A","B")){nm<-c(A="anchoring",B="mld")[[g]]
  plot_compare(all_curves,0.5,paste0("compare_",nm,"_1.5x"),ids(g));plot_compare(all_curves,2,paste0("compare_",nm,"_3x"),ids(g))
  plot_compare(all_curves,5,paste0("compare_",nm,"_6x"),ids(g))}
if(file.exists(results_file)) {
  r<-read.csv(results_file,stringsAsFactors=FALSE)
  say("Summary (validation = held-out casts; training = in-sample check):")
  for(ds in c("validation","reserve","training")) {
    x<-r[r$dataset==ds,c("id","brier15","rps","logscore","pred15_surface","obs15_surface","pred15_deep","obs15_deep","calib15","elpd_cast")]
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
for(set in c("validation","reserve"))for(m in models) {
  if(m$id!="R3ref")dl[[length(dl)+1]]<-delta(m$id,"R3ref",set,"elpd")
  if(m$id!="R5ref")for(mt in c("brier15","logscore"))dl[[length(dl)+1]]<-delta(m$id,"R5ref",set,mt)
}
dl<-do.call(rbind,dl)
if(!is.null(dl)){write.csv(dl,file.path(OUT_DIR,"deltas.csv"),row.names=FALSE,quote=FALSE)
  say("Paired differences (elpd: higher is better vs R3ref; brier15 lower and logscore higher are better vs R5ref); about 2 SE or more is a clear difference:")
  dl$difference<-round(dl$difference,1);dl$se<-round(dl$se,1);print(dl[,c("set","metric","model","reference","difference","se","casts","dates")],row.names=FALSE)}
say("done")
EOF_R
(cd "$run" && md5sum -c --quiet) <<'SUMS' || { echo "embedded round3.R corrupted (bad download/upload?); nothing submitted"; exit 1; }
030db9963b519d60b8fb5848ba450f6a  round3.R
SUMS
cat > "$run/run_round3.slurm" <<EOF_SLURM
#!/bin/bash
#SBATCH --job-name=dcm-round3
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=96G
#SBATCH --time=12:00:00
#SBATCH --output=$run/round3_%j.log
source $run/ibex_environment.sh
export DATA_DIR=$data CTD_INPUT=$ctd OUT_DIR=$run/results NTHREADS=16
Rscript --vanilla $run/round3.R
EOF_SLURM

echo; echo "=== data check (loads the data, joins temperature, lists the models; nothing is fitted)"
source "$run/ibex_environment.sh" >/dev/null 2>&1
if ! DRY=1 DATA_DIR="$data" CTD_INPUT="$ctd" OUT_DIR="$run/results" Rscript --vanilla "$run/round3.R"; then
  echo "DATA CHECK FAILED: nothing submitted. Paste this output to Claude."; exit 3
fi
echo "$run" > logs/latest_round3_run.txt
echo; echo "=== submitting"
sbatch "$run/run_round3.slurm"
sleep 3; squeue -u "${USER:-$(whoami)}" -n dcm-round3 -o "%.10i %.12j %.9T %.10M %.6C" || true
echo; echo "Observed plots are in $run/results/plots. To copy them to your PC, in PowerShell:"
echo "  scp -r meleg@ilogin.ibex.kaust.edu.sa:$run/results/plots \$HOME\\Downloads\\round3_plots"
echo "=== END. Progress: bash 26_round3_status.sh"
