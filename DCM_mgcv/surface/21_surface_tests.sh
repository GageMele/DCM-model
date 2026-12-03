#!/bin/bash
# Surface / deep "false enhancement" tests (mgcv). One Slurm job (16 CPUs, 96 GB, up to 12 h; about 1 h expected)
# draws the observed probability-of-enhancement plot from the data, the same plot from 9 models,
# and tests three fixes: spread by depth, random effects switched off in the mixed layer, and an
# ordinal model of the enhancement bins. See the header of surface_tests.R.
# Reads the frozen shape150 split files; writes only to surface/<new run folder>. Touches no
# running job, including the basics ladder.
set -euo pipefail
root=/ibex/user/meleg/DCM_MODEL
cd "$root"
src=$(cat logs/latest_family20_experiment.txt)
data=$(readlink -f "$src/data")
for f in primary_p75_frozen primary_validation primary_reserve; do
  [ -f "$data/$f.rds" ] || { echo "missing $data/$f.rds; nothing created"; exit 1; }
done
run="$root/surface/run_$(date -u +%Y%m%dT%H%M%SZ)"
mkdir -p "$run/results"
echo; echo "data:     $data"; echo "run dir:  $run"
cp "$src/ibex_environment.sh" "$run/ibex_environment.sh"
cat > "$run/surface_tests.R" <<'EOF_R'
#!/usr/bin/env Rscript
# Surface and deep "false enhancement" tests (mgcv).
#
# Problem: probability-of-enhancement plots from the original Gaussian model show a 30-50%
# chance of chl > 1.5x surface at 10 m (still the mixed layer) and at the deepest depths,
# where enhancement is almost never observed. Cause: one residual spread for every depth,
# sized by the large variation around the DCM. This job draws the observed version of that
# plot from the data, the same plot from a set of models, and tests three fixes:
#   spread by depth   the residual spread is a smooth function of depth relative to the MLD
#                     (two-step: Gaussian mean model on log ratio, Gamma model of the squared
#                     residuals, refit with weights; iterated)
#   anchored effects  date / cast / ENSO random effects are switched off inside the mixed
#                     layer: effect = h * (b0 + b1 * depth_s), h = 0 in the mixed layer,
#                     rising to 1 at 30 m below it, so a new cast cannot move the surface
#   ordinal model     the enhancement bins themselves (<1.5x, 1.5-2x, 2-3x, ... >6x) modelled
#                     with an ordered-categorical GAMM (mgcv ocat)
#
# Models (all on the 75% training set, 1 m rows):
#   S0   original analogue: Gaussian on chl_norm, Region curves, log10 distance, date and ENSO
#        effects, predicted as in the original notebook (posterior_predict, re_formula = NA)
#   S1   Student-t on log ratio, one spread; Region curves + date and cast offset/slope + ENSO
#        (= ladder C6)
#   S1g  the same with Gaussian errors on log ratio (lognormal), one spread
#   S2   S1g + spread by depth
#   S3   S1 with anchored effects
#   S4   S1g + spread by depth + anchored effects
#   S5   S4 + MLD in the mean (s(mld) + ti(depth, mld))
#   S6   ordinal model, Region curves + date and cast offset/slope + ENSO
#   S7   ordinal model + MLD in the mean + anchored effects
#
# Probabilities are for a new cast on a new date (the population a regional plot describes):
# date and cast effects are integrated out (1-D Gauss-Hermite per depth), ENSO and covariates
# are those of each cast. S0 follows the notebook instead (all random effects left out, no
# extra variance). Plotted curves average over all primary casts (training + validation +
# reserve) in each region, next to the observed share of the same casts.
#
# Scores (training set = the in-sample check; validation and reserve = held-out casts):
#   brier15   Brier score of P(chl > 1.5x surface), lower is better
#   rps       ranked probability score over the six thresholds (1.5x, 2x, 3x, 4x, 5x, 6x)
#   logscore  mean log probability of the observed bin, higher is better
#   pred15_surface / obs15_surface   mean predicted vs observed P(> 1.5x) at 10-20 m
#   pred15_deep / obs15_deep         the same at 140-150 m
#   calib15   mean |predicted - observed| P(> 1.5x) over Region x 10 m depth bands
#   elpd_cast same profile log density as the ladder (validation dates seen; new cast effect
#             integrated out), continuous models only, comparable with the ladder's numbers
#
# Settings (environment variables): DATA_DIR, OUT_DIR (default surface_results), NTHREADS (16),
# ONLY (comma-separated ids), TRAIN (default primary_p75_frozen), DRY (1 = check data only).
suppressPackageStartupMessages(library(mgcv))
options(warn=1,width=220)
env<-function(n,d)Sys.getenv(n,d)
DATA_DIR<-env("DATA_DIR","data");OUT_DIR<-env("OUT_DIR","surface_results");NTHREADS<-as.integer(env("NTHREADS","16"))
ONLY<-strsplit(env("ONLY",""),",")[[1]];TRAIN<-env("TRAIN","primary_p75_frozen")
dir.create(file.path(OUT_DIR,"curves"),recursive=TRUE,showWarnings=FALSE)
dir.create(file.path(OUT_DIR,"plots"),showWarnings=FALSE)
say<-function(...)cat(format(Sys.time(),"%H:%M:%S"),...,"\n")
TH<-c(0.5,1,2,3,4,5)   # chl_norm thresholds: 1.5x, 2x, 3x, 4x, 5x, 6x the surface value
BIN<-c("1.5X to <2X","2X to <3X","3X to <4X","4X to <5X","5X to <6X","6X to >6X")

# ---------------------------------------------------------------- data
read_set<-function(name){p<-file.path(DATA_DIR,paste0(name,".rds"));if(!file.exists(p))stop("Missing data file: ",p)
  d<-readRDS(p);if(is.list(d)&&!is.data.frame(d)&&!is.null(d$model_data))d<-d$model_data;as.data.frame(d)}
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
CURVE<-c("Region","s(depth,by=Region,k=15,bs='cr')")
RE_STD<-c("s(date_f,bs='re')","s(date_f,depth_s,bs='re')","s(cast_f,bs='re')","s(cast_f,depth_s,bs='re')","s(enso_f,bs='re')")
RE_ANCH<-c("s(date_f,h,bs='re')","s(date_f,h_s,bs='re')","s(cast_f,h,bs='re')","s(cast_f,h_s,bs='re')","s(enso_f,h,bs='re')")
MLD<-c("s(mld,k=5,bs='cr')","ti(depth,mld,k=c(10,5),bs='cr')")
SPREAD<-"~ Region + s(dml,by=Region,k=8,bs='cr')"
M<-function(id,what,terms,family,predict_mode="new",spread=FALSE)list(id=id,what=what,terms=terms,family=family,mode=predict_mode,spread=spread)
models<-list(
  M("S0","original analogue: Gaussian on chl_norm, one spread, notebook-style prediction",
    c(CURVE,"ldist","s(date_f,bs='re')","s(enso_f,bs='re')"),"gaussian_raw",predict_mode="notebook"),
  M("S1","Student-t on log ratio, one spread (= ladder C6)",c(CURVE,RE_STD),"scat"),
  M("S1g","lognormal (Gaussian on log ratio), one spread",c(CURVE,RE_STD),"gaussian"),
  M("S2","lognormal + spread by depth relative to MLD",c(CURVE,RE_STD),"gaussian",spread=TRUE),
  M("S3","Student-t, effects anchored to zero in the mixed layer",c(CURVE,RE_ANCH),"scat"),
  M("S4","lognormal + spread by depth + anchored effects",c(CURVE,RE_ANCH),"gaussian",spread=TRUE),
  M("S5","S4 + MLD in the mean",c(CURVE,MLD,RE_ANCH),"gaussian",spread=TRUE),
  M("S6","ordinal model of the enhancement bins (C6 terms)",c(CURVE,RE_STD),"ocat"),
  M("S7","ordinal model + MLD in the mean + anchored effects",c(CURVE,MLD,RE_ANCH),"ocat"))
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
  elpd<-NA_real_
  if(m$family!="ocat"&&set_name!="training") {
    pl<-parts(F,m,hold,train,if(m$mode=="notebook")"notebook" else "ladder");log_scale<-m$family!="gaussian_raw"
    y<-if(log_scale)hold$log_ratio else hold$chl_norm
    elpd<-sum(vapply(split(seq_len(nrow(hold)),hold$cast_g),function(i)
      cast_logdens(y[i],pl$mu[i],lapply(pl$comp,function(c)list(z=c$z[i],var=c$var[i[1]])),pl$sigma[i],pl$nu)-
        if(log_scale)sum(log(hold$ratio[i])) else 0,numeric(1)))
  }
  list(score=data.frame(dataset=set_name,casts=length(unique(hold$cast_g)),rows=nrow(hold),
    brier15=mean((P[,1]-I[,1])^2),rps=mean(rowSums((P-I)^2))/length(TH),logscore=mean(log(pc[cbind(seq_len(nrow(hold)),hold$cat)])),
    pred15_surface=mean(P[s,1]),obs15_surface=mean(I[s,1]),pred15_deep=mean(P[dp,1]),obs15_deep=mean(I[dp,1]),calib15=cal,elpd_cast=elpd),
    P=P)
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
plot_compare<-function(all,th,file) {   # observed vs every model, one threshold
  if(!have_gg)return(invisible())
  library(ggplot2)
  t<-all[all$threshold==th,];t$model<-factor(t$model,levels=unique(c("observed",unique(t$model))))
  g<-ggplot(t,aes(x=depth,y=prob,colour=model))+gline(0.6,data=t[t$model!="observed",])+gline(1.6,data=t[t$model=="observed",])+
    facet_wrap(~Region,ncol=4)+coord_flip()+scale_x_reverse()+
    scale_colour_manual(values=c(observed="black",setNames(grDevices::hcl.colors(nlevels(t$model)-1,"Dark 3"),setdiff(levels(t$model),"observed"))))+
    ylim(0,1)+labs(x="Depth (m)",y=sprintf("P(chl > %gx surface)",1+th),colour=NULL,
      title=sprintf("Probability of chl > %gx the surface value: observed (black) vs models",1+th))+theme_minimal(base_size=11)
  ggsave(file.path(OUT_DIR,"plots",paste0(file,".pdf")),g,width=14,height=8.5)
  ggsave(file.path(OUT_DIR,"plots",paste0(file,".png")),g,width=14,height=8.5,dpi=110)
}

# ---------------------------------------------------------------- run
say("Surface tests. Data:",DATA_DIR,"| training:",TRAIN,"| threads:",NTHREADS)
sets<-c(training=TRAIN,validation="primary_validation",reserve="primary_reserve")
raw<-lapply(sets,function(s)features(read_set(s)))
for(n in names(raw))say(sprintf("%-10s %-22s rows %6d casts %4d dates %4d",n,sets[[n]],nrow(raw[[n]]),length(unique(raw[[n]]$cast_g)),length(unique(raw[[n]]$date_g))))
common<-Reduce(intersect,lapply(raw,names))   # the split files carry different extra columns
pool<-do.call(rbind,lapply(raw,function(d)d[,common,drop=FALSE]))   # all primary casts: the population the curves describe
obs<-curve_table(pool,outer(pool$chl_norm,TH,">")*1,"observed")
write.csv(obs,file.path(OUT_DIR,"curves","observed.csv"),row.names=FALSE)
s<-pool$depth<=20;dp<-pool$depth>=140
say(sprintf("Observed share of rows > 1.5x surface: 10-20 m %.3f, 140-150 m %.3f, all depths %.3f",mean(pool$chl_norm[s]>0.5),mean(pool$chl_norm[dp]>0.5),mean(pool$chl_norm>0.5)))
print(round(tapply(pool$chl_norm>0.5,list(pool$Region,cut(pool$depth,c(9,20,40,60,80,100,120,140,151))),mean),3))
plot_style(obs,"Observed share of casts at each enhancement level by depth","observed")
if(env("DRY","0")=="1"){say("Models:");for(m in models)cat(sprintf("  %-4s %-7s %s%s\n",m$id,m$family,formula_of(m),if(m$spread)paste("  | spread",SPREAD) else ""));say("DRY run OK");quit(save="no")}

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
plot_compare(all_curves,0.5,"compare_1.5x");plot_compare(all_curves,2,"compare_3x")
if(file.exists(results_file)) {
  r<-read.csv(results_file,stringsAsFactors=FALSE)
  say("Summary (validation = held-out casts; training = in-sample check):")
  for(ds in c("validation","reserve","training")) {
    x<-r[r$dataset==ds,c("id","brier15","rps","logscore","pred15_surface","obs15_surface","pred15_deep","obs15_deep","calib15","elpd_cast")]
    cat("--",ds,"\n");print(format(x,digits=4),row.names=FALSE)
  }
}
say("done")
EOF_R
(cd "$run" && md5sum -c --quiet) <<'SUMS' || { echo "embedded surface_tests.R corrupted (bad download/upload?); nothing submitted"; exit 1; }
bbfeb0dcbc8952379ea17d7662c25935  surface_tests.R
SUMS
cat > "$run/run_surface.slurm" <<EOF_SLURM
#!/bin/bash
#SBATCH --job-name=dcm-surface
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=96G
#SBATCH --time=12:00:00
#SBATCH --output=$run/surface_%j.log
source $run/ibex_environment.sh
export DATA_DIR=$data OUT_DIR=$run/results NTHREADS=16
Rscript --vanilla $run/surface_tests.R
EOF_SLURM

echo; echo "=== data check (loads the data, draws the OBSERVED plot, lists the models; nothing is fitted)"
source "$run/ibex_environment.sh" >/dev/null 2>&1
if ! DRY=1 DATA_DIR="$data" OUT_DIR="$run/results" Rscript --vanilla "$run/surface_tests.R"; then
  echo "DATA CHECK FAILED: nothing submitted. Paste this output to Claude."; exit 3
fi
echo "$run" > logs/latest_surface_run.txt
echo; echo "=== submitting"
sbatch "$run/run_surface.slurm"
sleep 3; squeue -u "${USER:-$(whoami)}" -n dcm-surface -o "%.10i %.12j %.9T %.10M %.6C" || true
echo; echo "Observed plots are already in $run/results/plots. To copy them to your PC, in PowerShell:"
echo "  scp -r meleg@ilogin.ibex.kaust.edu.sa:$run/results/plots \$HOME\\Downloads\\surface_plots"
echo "=== END. Progress: bash 22_surface_status.sh"
