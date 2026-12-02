#!/bin/bash
# Back-to-basics model ladder (mgcv GAMMs). One Slurm job (16 CPUs, 96 GB, up to 2 days) fits
# about 29 simple models in sequence, from "chl_norm varies with depth only" upwards, and scores
# each one on the same held-out casts. See the header of basics_ladder.R for the full list.
# Reads the frozen shape150 split files and the raw CTD csv (for temperature); writes only to
# basics/<new run folder>. Touches no running campaign. Re-submitting the same run resumes it.
set -euo pipefail
root=/ibex/user/meleg/DCM_MODEL
cd "$root"
src=$(cat logs/latest_family20_experiment.txt)
data=$(readlink -f "$src/data")
ctd=${CTD_INPUT:-$root/data/raw/CTD_NOAA_WHOI_KAUST.csv}
if [ ! -f "$ctd" ]; then
  found=$(find "$root" -maxdepth 4 -name 'CTD_NOAA_WHOI_KAUST.csv' 2>/dev/null | head -1 || true)
  if [ -n "$found" ]; then ctd=$found; else echo "NOTE: raw CTD csv not found; temperature models (D5, D6) will be skipped."; fi
fi
for f in primary_p75_frozen primary_p20_frozen date_blocked_p20_repeat_20261022 primary_validation primary_reserve date_blocked_validation date_blocked_reserve; do
  [ -f "$data/$f.rds" ] || { echo "missing $data/$f.rds; nothing created"; exit 1; }
done
run="$root/basics/run_$(date -u +%Y%m%dT%H%M%SZ)"
mkdir -p "$run/results"
echo; echo "data:     $data"; echo "raw CTD:  $ctd"; echo "run dir:  $run"
cp "$src/ibex_environment.sh" "$run/ibex_environment.sh"
cat > "$run/basics_ladder.R" <<'EOF_R'
#!/usr/bin/env Rscript
# DCM back-to-basics model ladder (mgcv GAMMs, frequentist / empirical Bayes).
#
# Question: how much does each ingredient of the chl_norm depth-profile model actually
# buy us? Start from "chl_norm varies with depth, nothing else" and add one thing at a time:
#   A  depth only, three likelihoods (Gaussian on chl_norm, lognormal, Student-t on log ratio)
#   B  where: Ocean curves, Region curves (fixed), Region curves as random smooths
#   C  random effects for the non-random sampling: date, cast (offset + depth slope), ENSO
#   D  one covariate at a time: log10 distance, raw distance, MLD, depth relative to MLD,
#      temperature, temperature drop below the surface value
#   E  the D terms that helped, together
#   P  the same models on the 20% training set, next to the brms fits (Bayesian vs not)
#   U  unseen dates (date-blocked 20% split)
#
# Every model is scored on the same held-out casts (primary validation and reserve; the
# date-blocked validation for U), on the chl_norm scale:
#   elpd_cast  sum over held-out casts of log p(whole cast profile). Random effects of
#              a new cast (and of a new date) are integrated out exactly (adaptive
#              Gauss-Hermite), so rows within a cast are not treated as independent.
#   rmse, mae  point prediction = median (exp(mu) - 1 for log-scale models), new-cast
#              and new-date effects at zero.
#   cov90      share of observed rows inside the 90% predictive interval (target 0.90).
#   dcm_mae    mean |predicted - observed| depth of the profile maximum (observed profile
#              smoothed with a 5-row running median), m.
# Predictions use the fitted (plug-in) parameters; no parameter uncertainty.
#
# Settings (environment variables):
#   DATA_DIR   frozen split files (primary_p75_frozen.rds, primary_validation.rds, ...)
#   CTD_INPUT  raw CTD csv with temperature (Temp_DegC); temperature models are skipped
#              with a message if it is missing
#   OUT_DIR    where results go (default: ./basics_results)
#   NTHREADS   threads for bam (default 16)
#   ONLY       comma-separated model ids to run (default: all)
#   SAVE_FITS  comma-separated model ids whose fitted objects are saved (default C6,E1,P4)
#   DRY        1 = load and check the data, list the models, fit nothing
suppressPackageStartupMessages(library(mgcv))
options(warn=1)
env<-function(n,d)Sys.getenv(n,d)
DATA_DIR<-env("DATA_DIR","data");CTD_INPUT<-env("CTD_INPUT","data/raw/CTD_NOAA_WHOI_KAUST.csv")
OUT_DIR<-env("OUT_DIR","basics_results");NTHREADS<-as.integer(env("NTHREADS","16"))
ONLY<-strsplit(env("ONLY",""),",")[[1]];SAVE_FITS<-strsplit(env("SAVE_FITS","C6,E1,P4"),",")[[1]]
dir.create(file.path(OUT_DIR,"casts"),recursive=TRUE,showWarnings=FALSE)
dir.create(file.path(OUT_DIR,"fits"),showWarnings=FALSE)
say<-function(...)cat(format(Sys.time(),"%H:%M:%S"),...,"\n")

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
  d$Region<-as.character(d$Region);d$Ocean<-as.character(d$Ocean);d$enso<-as.character(d$enso)
  d$date_g<-paste(d$Ocean,d$Region,as.character(d$date),sep=":");d$cast_g<-as.character(d$cast_key)
  d$depth_s<-(d$depth-80)/50
  d$mld<-as.numeric(d$MLD_temp_MIX);d$depth_half<-d$depth-0.5*d$mld
  d$ldist<-as.numeric(d$log10_distance)
  d$dist<-if("distance"%in%names(d))as.numeric(d$distance) else 10^d$ldist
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
KD<-"k=20,bs='cr'";KR<-"k=15,bs='cr'"
curves<-list(
  depth="s(depth,k=20,bs='cr')",
  ocean=c("Ocean","s(depth,by=Ocean,k=20,bs='cr')"),
  region=c("Region","s(depth,by=Region,k=15,bs='cr')"),
  region_random=c("s(depth,k=20,bs='cr')","s(depth,Region,bs='fs',xt='cr',k=15,m=1)"),
  ocean_region_random=c("Ocean","s(depth,by=Ocean,k=20,bs='cr')","s(depth,Region,bs='fs',xt='cr',k=15,m=1)"),
  region_half=c("Region","s(depth_half,by=Region,k=15,bs='cr')"),
  region_half_k7=c("Region","s(depth_half,by=Region,k=7,bs='cr')"))
re<-list(date="s(date_f,bs='re')",date_slope="s(date_f,depth_s,bs='re')",
  cast="s(cast_f,bs='re')",cast_slope="s(cast_f,depth_s,bs='re')",enso="s(enso_f,bs='re')")
RE_ALL<-unlist(re[c("date","date_slope","cast","cast_slope","enso")])
covariate<-list(
  D1=c("s(ldist,k=5,bs='cr')","ti(depth,ldist,k=c(10,5),bs='cr')"),
  D2=c("s(dist,k=5,bs='cr')","ti(depth,dist,k=c(10,5),bs='cr')"),
  D3=c("s(mld,k=5,bs='cr')","ti(depth,mld,k=c(10,5),bs='cr')"),
  D5=c("s(temp,k=8,bs='cr')","ti(depth,temp,k=c(10,6),bs='cr')"),
  D6=c("s(dT,k=8,bs='cr')","ti(depth,dT,k=c(10,6),bs='cr')"))
M<-function(id,step,what,terms,family="scat",train="primary_p75_frozen",split="primary",needs_temp=FALSE)
  list(id=id,step=step,what=what,terms=terms,family=family,train=train,split=split,needs_temp=needs_temp)
ladder<-list(
  M("A0g","A","depth only, Gaussian on chl_norm",curves$depth,family="gaussian_raw"),
  M("A0ln","A","depth only, lognormal (Gaussian on log ratio)",curves$depth,family="gaussian"),
  M("A0t","A","depth only, Student-t on log ratio (base model)",curves$depth),
  M("B1","B","+ Ocean curves",curves$ocean),
  M("B2","B","+ Region curves (fixed)",curves$region),
  M("B3","B","Region curves as random smooths",curves$region_random),
  M("B4","B","Ocean curves + Region random deviations",curves$ocean_region_random),
  M("C1","C","B2 + date offset",c(curves$region,re$date)),
  M("C2","C","B2 + cast offset",c(curves$region,re$cast)),
  M("C3","C","B2 + cast offset + depth slope",c(curves$region,re$cast,re$cast_slope)),
  M("C4","C","B2 + date offset + cast offset/slope",c(curves$region,re$date,re$cast,re$cast_slope)),
  M("C5","C","B2 + date offset/slope + cast offset/slope",c(curves$region,re$date,re$date_slope,re$cast,re$cast_slope)),
  M("C6","C","C5 + ENSO",c(curves$region,RE_ALL)),
  M("D1","D","C6 + log10 distance (shift + depth-varying)",c(curves$region,RE_ALL,covariate$D1)),
  M("D2","D","C6 + raw distance (shift + depth-varying)",c(curves$region,RE_ALL,covariate$D2)),
  M("D3","D","C6 + MLD (shift + depth-varying)",c(curves$region,RE_ALL,covariate$D3)),
  M("D4","D","C6 with depth measured from half the MLD",c(curves$region_half,RE_ALL)),
  M("D5","D","C6 + temperature (shift + depth-varying)",c(curves$region,RE_ALL,covariate$D5),needs_temp=TRUE),
  M("D6","D","C6 + temperature drop below surface (shift + depth-varying)",c(curves$region,RE_ALL,covariate$D6),needs_temp=TRUE))
# E1, P5 and U4 are built after the D models are scored (the D terms that helped).
brms_like<-c(curves$region_half_k7,"ldist",re$date,re$date_slope,re$enso)
p20<-function(id,what,terms)M(id,"P",what,terms,train="primary_p20_frozen")
u20<-function(id,what,terms)M(id,"U",what,terms,train="date_blocked_p20_repeat_20261022",split="date_blocked")
later<-list(
  p20("P1","B2 at 20%",curves$region),
  p20("P2","C6 at 20%",c(curves$region,RE_ALL)),
  p20("P3","brms combo20 analogue (half-MLD depth, distance, date slope, ENSO; no sigma-by-depth)",brms_like),
  p20("P4","P3 + cast offset/slope (brms cast20 analogue)",c(brms_like,re$cast,re$cast_slope)),
  u20("U1","B2, unseen dates",curves$region),
  u20("U2","C6, unseen dates",c(curves$region,RE_ALL)),
  u20("U3","P4, unseen dates",c(brms_like,re$cast,re$cast_slope)))

response_of<-function(m)if(m$family=="gaussian_raw")"chl_norm" else "log_ratio"
family_of<-function(m)switch(m$family,scat=scat(),gaussian=,gaussian_raw=gaussian())
formula_of<-function(m)paste(response_of(m),"~",paste(m$terms,collapse=" + "))

# ---------------------------------------------------------------- scoring
gh<-local({n<-7;J<-matrix(0,n,n);o<-sqrt(seq_len(n-1));J[cbind(1:(n-1),2:n)]<-o;J[cbind(2:n,1:(n-1))]<-o
  e<-eigen(J,symmetric=TRUE);list(x=e$values,w=e$vectors[1,]^2)})
# log of  integral prod_r f(y_r | mu_r + b0 + b1 z_r) N(b0; 0, s0^2) N(b1; 0, s1^2) db0 db1
# for a Student-t (nu finite) or Gaussian (nu = Inf) residual with scale sigma. Adaptive
# Gauss-Hermite: the 7 x 7 grid is centred and scaled on the conditional mode (IRLS).
cast_logdens<-function(y,mu,z,sigma,nu,s0,s1) {
  ld<-function(e)if(is.finite(nu))dt(e,nu,log=TRUE) else dnorm(e,log=TRUE)
  r<-y-mu;n<-length(y)
  if(s0<=0&&s1<=0)return(sum(ld(r/sigma))-n*log(sigma))
  s0<-max(s0,1e-6);s1<-max(s1,1e-6);b0<-b1<-0
  for(it in 1:8){e<-(r-b0-b1*z)/sigma;w<-if(is.finite(nu))(nu+1)/(nu+e^2)/sigma^2 else rep(1/sigma^2,n)
    a11<-sum(w)+1/s0^2;a12<-sum(w*z);a22<-sum(w*z^2)+1/s1^2;c1<-sum(w*r);c2<-sum(w*z*r);det<-a11*a22-a12^2
    b0<-(a22*c1-a12*c2)/det;b1<-(a11*c2-a12*c1)/det}
  l11<-sqrt(a22/det);l21<-(-a12/det)/l11;l22<-sqrt(max(a11/det-l21^2,1e-300))
  g<-expand.grid(i=seq_along(gh$x),j=seq_along(gh$x))
  lw<-vapply(seq_len(nrow(g)),function(k){xi<-gh$x[g$i[k]];xj<-gh$x[g$j[k]]
    c0<-b0+l11*xi;c1<-b1+l21*xi+l22*xj
    sum(ld((r-c0-c1*z)/sigma))-n*log(sigma)+dnorm(c0,0,s0,log=TRUE)+dnorm(c1,0,s1,log=TRUE)+
      log(gh$w[g$i[k]])+log(gh$w[g$j[k]])-dnorm(xi,log=TRUE)-dnorm(xj,log=TRUE)},numeric(1))
  m<-max(lw);m+log(sum(exp(lw-m)))+log(l11*l22)
}
re_terms<-function(fit) {   # random-effect smooths: grouping factor, slope or offset, variance
  out<-list()
  for(sm in fit$smooth)if(inherits(sm,"random.effect")) {
    grp<-intersect(sm$term,c("cast_f","date_f","enso_f"));slope<-setdiff(sm$term,grp)
    out[[sm$label]]<-list(label=sm$label,group=grp,slope=length(slope)>0,var=as.numeric(fit$sig2/fit$sp[sm$first.sp]))
  }
  out
}
scale_of<-function(fit,m)if(m$family=="scat"){th<-fit$family$getTheta(TRUE);list(nu=th[1],sigma=th[2])} else list(nu=Inf,sigma=sqrt(fit$sig2))
running_median<-function(x,k=5)if(length(x)<k)x else as.numeric(stats::runmed(x,k,endrule="median"))
score_set<-function(fit,m,train,hold,set_name) {
  rt<-re_terms(fit);sc<-scale_of(fit,m);log_scale<-response_of(m)=="log_ratio"
  y_all<-if(log_scale)hold$log_ratio else hold$chl_norm
  rows<-list();casts<-list();set.seed(20261202)
  for(ck in unique(hold$cast_g)) {
    i<-which(hold$cast_g==ck);nd<-hold[i,,drop=FALSE]
    # Which random effects are new for this cast (not estimable from training)?
    new<-Filter(function(t)is.na(nd[[t$group]][1]),rt)   # level absent from training (factorize() made it NA)
    for(t in new){v<-t$group;nd[[v]]<-factor(levels(train[[v]])[1],levels=levels(train[[v]]))}
    excl<-vapply(new,function(t)t$label,character(1))
    mu<-as.numeric(predict(fit,nd,exclude=if(length(excl))excl else NULL,type="link"))
    s0<-sqrt(sum(vapply(Filter(function(t)!t$slope,new),function(t)t$var,numeric(1))))
    s1<-sqrt(sum(vapply(Filter(function(t)t$slope,new),function(t)t$var,numeric(1))))
    y<-y_all[i];z<-nd$depth_s
    ll<-cast_logdens(y,mu,z,sc$sigma,sc$nu,s0,s1)-if(log_scale)sum(log(hold$ratio[i])) else 0
    point<-if(log_scale)exp(mu)-1 else mu
    K<-400;b<-rnorm(K,0,s0)+outer(rnorm(K,0,s1),z)
    noise<-sc$sigma*matrix(if(is.finite(sc$nu))rt(K*length(i),sc$nu) else rnorm(K*length(i)),K)
    sim<-sweep(b+noise,2,mu,"+");if(log_scale)sim<-exp(sim)-1
    q<-apply(sim,2,quantile,c(.05,.95));obs<-hold$chl_norm[i]
    sm<-running_median(obs)
    casts[[ck]]<-data.frame(cast_key=ck,Region=as.character(hold$Region[i[1]]),rows=length(i),
      new_effects=paste(vapply(new,function(t)t$label,character(1)),collapse=" "),elpd=ll,
      rmse=sqrt(mean((point-obs)^2)),dcm_obs=hold$depth[i][which.max(sm)],dcm_pred=hold$depth[i][which.max(point)],
      peak_obs=max(sm),peak_pred=max(point),cov90=mean(obs>=q[1,]&obs<=q[2,]))
    rows[[ck]]<-cbind(err=point-obs,inside=obs>=q[1,]&obs<=q[2,])
  }
  cs<-do.call(rbind,casts);rw<-do.call(rbind,rows)
  write.csv(cs,file.path(OUT_DIR,"casts",paste0(m$id,"_",set_name,".csv")),row.names=FALSE)
  data.frame(dataset=set_name,casts=nrow(cs),rows=nrow(rw),elpd_cast=sum(cs$elpd),
    rmse=sqrt(mean(rw[,"err"]^2)),mae=mean(abs(rw[,"err"])),cov90=mean(rw[,"inside"]),
    dcm_mae=mean(abs(cs$dcm_pred-cs$dcm_obs)),peak_mae=mean(abs(cs$peak_pred-cs$peak_obs)))
}

# ---------------------------------------------------------------- run
tt<-tryCatch(temperature_table(CTD_INPUT),error=function(e){say("Could not read temperature:",conditionMessage(e),"- temperature models skipped.");NULL})
have_temp<-!is.null(tt)
cache<-new.env()
get_set<-function(name){if(is.null(cache[[name]])){d<-features(read_set(name));d<-add_temperature(d,tt,name);cache[[name]]<-d};cache[[name]]}
holdouts<-function(split)if(split=="primary")c(validation="primary_validation",reserve="primary_reserve") else
  c(validation="date_blocked_validation",reserve="date_blocked_reserve")
results_file<-file.path(OUT_DIR,"results.csv")
done<-function(id)file.exists(results_file)&&id%in%read.csv(results_file,stringsAsFactors=FALSE)$id
write.table(do.call(rbind,lapply(c(ladder,later),function(m)data.frame(id=m$id,step=m$step,train=m$train,family=m$family,what=m$what,formula=formula_of(m)))),
  file.path(OUT_DIR,"models.tsv"),sep="\t",row.names=FALSE,quote=FALSE)

run_model<-function(m) {
  if(length(ONLY)&&nzchar(ONLY[1])&&!m$id%in%ONLY)return(invisible())
  if(done(m$id)){say("skip",m$id,"(already scored)");return(invisible())}
  if(m$needs_temp&&!have_temp){say("skip",m$id,"(no temperature)");return(invisible())}
  say("fit",m$id,"-",m$what);say("   ",formula_of(m))
  train<-get_set(m$train)
  if(m$needs_temp&&any(!is.finite(train$temp))){say("skip",m$id,"(missing temperature in training rows)");return(invisible())}
  train<-factorize(train,train)
  t0<-proc.time()[["elapsed"]]
  fit<-tryCatch(bam(as.formula(formula_of(m)),data=train,family=family_of(m),discrete=TRUE,method="fREML",nthreads=NTHREADS),
    error=function(e){say("FAILED",m$id,conditionMessage(e));NULL})
  if(is.null(fit))return(invisible())
  secs<-proc.time()[["elapsed"]]-t0
  say(sprintf("   fitted in %.1f min, edf %.0f",secs/60,sum(fit$edf)))
  if(m$id%in%SAVE_FITS)saveRDS(fit,file.path(OUT_DIR,"fits",paste0(m$id,".rds")))
  rt<-re_terms(fit);sc<-scale_of(fit,m)
  sds<-paste(vapply(rt,function(t)sprintf("%s=%.3f",t$label,sqrt(t$var)),character(1)),collapse=" ")
  out<-list()
  for(h in names(holdouts(m$split))) {
    hold<-get_set(holdouts(m$split)[[h]])
    if(m$needs_temp&&any(!is.finite(hold$temp))){say("   ",h,"has missing temperature; not scored");next}
    hold<-factorize(hold,train)
    s<-tryCatch(score_set(fit,m,train,hold,h),error=function(e){say("   scoring failed",h,conditionMessage(e));NULL})
    if(!is.null(s)){out[[h]]<-s;say(sprintf("   %-10s elpd_cast %9.0f  rmse %.3f  cov90 %.3f  dcm_mae %5.1f m",h,s$elpd_cast,s$rmse,s$cov90,s$dcm_mae))}
  }
  if(!length(out))return(invisible())
  res<-cbind(data.frame(id=m$id,step=m$step,what=m$what,train=m$train,family=m$family,rows_train=nrow(train),
    casts_train=length(unique(train$cast_g)),fit_min=round(secs/60,1),edf=round(sum(fit$edf),1),
    aic=round(AIC(fit)),dev_expl=round(1-fit$deviance/fit$null.deviance,4),
    nu=if(is.finite(sc$nu))round(sc$nu,2) else NA,sigma=round(sc$sigma,4),re_sd=sds),do.call(rbind,out),row.names=NULL)
  write.table(res,results_file,sep=",",row.names=FALSE,col.names=!file.exists(results_file),append=file.exists(results_file))
  rm(fit);gc(verbose=FALSE);invisible()
}

say("DCM basics ladder. Data:",DATA_DIR,"| threads:",NTHREADS)
inv<-get_set("primary_p75_frozen")
say("Model data columns:",paste(names(read_set("primary_p75_frozen")),collapse=", "))
say(sprintf("p75 training: %d rows, %d casts, %d dates, regions: %s",nrow(inv),length(unique(inv$cast_g)),length(unique(inv$date_g)),
  paste(names(table(inv$Region)),table(inv$Region),sep="=",collapse=" ")))
if(env("DRY","0")=="1") {   # data and model check only (run on the login node before submitting)
  for(n in c("primary_validation","primary_reserve","primary_p20_frozen","date_blocked_p20_repeat_20261022","date_blocked_validation"))
    invisible(get_set(n))
  say("Models:");for(m in c(ladder,later))cat(sprintf("  %-4s %-34s %s\n",m$id,m$train,formula_of(m)))
  say("DRY run OK");quit(save="no")
}
for(m in ladder)run_model(m)

# E: the D terms that improved validation elpd_cast over C6 (validation is used for this
# choice; the reserve casts are the independent check).
pick_terms<-function() {
  if(!file.exists(results_file))return(NULL)
  r<-read.csv(results_file,stringsAsFactors=FALSE);r<-r[r$dataset=="validation",]
  base<-r$elpd_cast[r$id=="C6"];if(!length(base))return(NULL)
  gain<-setNames(r$elpd_cast[match(c("D1","D2","D3","D4","D5","D6"),r$id)]-base,c("D1","D2","D3","D4","D5","D6"))
  say("Validation elpd_cast gain over C6:",paste(names(gain),round(gain),sep="=",collapse=" "))
  keep<-names(gain)[is.finite(gain)&gain>0]
  if(all(c("D1","D2")%in%keep))keep<-setdiff(keep,names(which.min(gain[c("D1","D2")])))   # one distance scale
  if(all(c("D5","D6")%in%keep))keep<-setdiff(keep,names(which.min(gain[c("D5","D6")])))   # one temperature form
  keep
}
keep<-pick_terms()
if(!is.null(keep)) {
  cv<-if("D4"%in%keep)curves$region_half else curves$region
  e_terms<-c(cv,RE_ALL,unlist(covariate[intersect(keep,names(covariate))]),use.names=FALSE)
  e_temp<-any(c("D5","D6")%in%keep)
  say("E1 uses:",if(length(keep))paste(keep,collapse=" ") else "(no D term helped; E1 = C6)")
  later<-c(list(M("E1","E","C6 + the D terms that helped on validation",e_terms,needs_temp=e_temp)),later,
    list(p20("P5","E1 at 20%",e_terms),u20("U4","E1, unseen dates",e_terms)))
  later[[length(later)-1]]$needs_temp<-e_temp;later[[length(later)]]$needs_temp<-e_temp
}
for(m in later)run_model(m)

if(file.exists(results_file)) {
  r<-read.csv(results_file,stringsAsFactors=FALSE)
  v<-r[r$dataset=="validation",c("id","step","fit_min","elpd_cast","rmse","cov90","dcm_mae","what")]
  rs<-r[r$dataset=="reserve",c("id","elpd_cast","rmse","cov90")];names(rs)[-1]<-paste0("res_",names(rs)[-1])
  tab<-merge(v,rs,by="id",all.x=TRUE,sort=FALSE);tab<-tab[order(match(tab$id,r$id)),]
  write.csv(tab,file.path(OUT_DIR,"summary.csv"),row.names=FALSE)
  say("Summary (validation, then reserve):")
  print(format(tab[c("id","fit_min","elpd_cast","rmse","cov90","dcm_mae","res_elpd_cast","res_rmse","res_cov90","what")],digits=4),row.names=FALSE)
}
say("done")
EOF_R
(cd "$run" && md5sum -c --quiet) <<'SUMS' || { echo "embedded basics_ladder.R corrupted (bad download/upload?); nothing submitted"; exit 1; }
82594f3c00cdd75c59d56c95fe7423d1  basics_ladder.R
SUMS
cat > "$run/run_ladder.slurm" <<EOF_SLURM
#!/bin/bash
#SBATCH --job-name=dcm-basics
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=96G
#SBATCH --time=2-00:00:00
#SBATCH --output=$run/ladder_%j.log
source $run/ibex_environment.sh
export DATA_DIR=$data CTD_INPUT=$ctd OUT_DIR=$run/results NTHREADS=16
Rscript --vanilla $run/basics_ladder.R
EOF_SLURM

echo; echo "=== data check (loads the data, matches temperature, lists the models; nothing is fitted)"
source "$run/ibex_environment.sh" >/dev/null 2>&1
if ! DRY=1 DATA_DIR="$data" CTD_INPUT="$ctd" OUT_DIR="$run/results" Rscript --vanilla "$run/basics_ladder.R"; then
  echo "DATA CHECK FAILED: nothing submitted. Paste this output to Claude."; exit 3
fi
echo "$run" > logs/latest_basics_run.txt
echo; echo "=== submitting"
sbatch "$run/run_ladder.slurm"
sleep 3; squeue -u "${USER:-$(whoami)}" -n dcm-basics -o "%.10i %.12j %.9T %.10M %.6C" || true
echo "=== END. Progress: bash 20_basics_status.sh"
