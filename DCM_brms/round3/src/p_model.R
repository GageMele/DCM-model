
# ---------------------------------------------------------------- models
RS<-paste0("Rs",2:8,collapse=" + ")   # sum-to-zero Region coding (8 regions)
# Date and cast effects. EFFECTS=bumps (default): a smooth random depth profile per date and per cast,
# 6 Gaussian bumps (centres BUMP_C, width BUMP_W m) times a10 (anchored at the surface), one SD per
# bump (round 14). EFFECTS=slope: anchored offset a10 + slope a10_s (rounds 12-13). SDs separate for
# each level of EFF_BY (Region, default since round 14, or Ocean).
EFFECTS<-env("EFFECTS","bumps");EFF_BY<-env("EFF_BY","Region");BUMP_C<-c(30,55,80,105,130,155);BUMP_W<-20   # Region won round 14 (G4r)
EFF<-if(EFFECTS=="bumps")paste0("e",seq_along(BUMP_C)) else c("a10","a10_s")
if(!EFFECTS%in%c("bumps","slope")||!EFF_BY%in%c("Ocean","Region"))stop("EFFECTS must be bumps or slope, EFF_BY Ocean or Region")
RE_TXT<-sprintf("+ (0 + %s || gr(date_f, by = %s)) + (0 + %s || gr(cast_f, by = %s))",paste(EFF,collapse=" + "),EFF_BY,paste(EFF,collapse=" + "),EFF_BY)
# AR(1) date profiles (DATE_AR=1, default; mgcv round 19 model BH7). Red Sea Regions: independent date profiles, one
# term per Region (date factor dR<k>_f = the date in that Region, "other" elsewhere; covariates q<k>x<j> = bump j in
# that Region, 0 elsewhere), so each has its own SDs as in B. Pacific / Equatorial Regions: the date profiles are not
# in the brms formula; they are added in the Stan code (p_thread.R, add_date_ar) from the date table (date_ar_table).
DATE_AR<-env("DATE_AR","1")=="1";DATE_R<-as.numeric(env("DATE_R","7"))
RSR<-c("Central RS","North RS","South RS")
if(DATE_AR) {
  if(EFFECTS!="bumps"||EFF_BY!="Region")stop("DATE_AR=1 needs EFFECTS=bumps and EFF_BY=Region")
  RE_TXT<-paste(paste(sprintf("+ (0 + %s || dR%d_f)",vapply(seq_along(RSR),function(k)paste(sprintf("q%dx%d",k,seq_along(BUMP_C)),collapse=" + "),""),seq_along(RSR)),collapse=" "),
    sprintf("+ (0 + %s || gr(cast_f, by = %s))",paste(EFF,collapse=" + "),EFF_BY))
}
# Cruise random profile (CRUISE=1, default; round 17 model BC): each Region visit of a Pacific cruise gets its own
# 6-bump profile shift (covariates p1..p6 = the bumps on Pacific rows, 0 in the Red Sea, which has one cruise per Region).
CRUISE<-env("CRUISE","0")=="1";if(CRUISE&&DATE_AR)stop("use CRUISE=1 with DATE_AR=0");if(CRUISE&&EFFECTS!="bumps")stop("CRUISE=1 needs EFFECTS=bumps")
PCOL<-paste0("p",seq_along(BUMP_C));CRU_RE<-sprintf("(0 + %s || cruise_f)",paste(PCOL,collapse=" + "))
PACIFIC<-c("NWHI","Samoa","Mariana","Hawiian","Equatorial","Pacific")
IS_M<-as.integer(env("IS_M","200"))   # importance samples per cast and draw (Student-t held-out elpd)
MU<-paste(RS,"+ s(depth, by = Region, k = 15, bs = 'cr') + s(dT, by = Ocean, k = 8, bs = 'ps', m = c(2, 1)) + s(depth, by = dT_RS, k = 10, bs = 'cr') + s(depth, by = dT_P, k = 10, bs = 'cr')",
  "+ s(ldist, by = Ocean, k = 5, bs = 'ps', m = c(2, 1)) + s(depth, by = ld_RS, k = 8, bs = 'cr') + s(depth, by = ld_P, k = 8, bs = 'cr')",
  RE_TXT,if(CRUISE)paste("+",CRU_RE) else "")
SIG<-paste("sigma ~",RS,"+ s(depth, by = Region, k = 8, bs = 'cr')")
ARX<-" + ar(time = depth, gr = cast_f, p = 1)"
P_C<-c("normal(0, 5)|b","student_t(3, 0, 2.5)|Intercept","student_t(3, 0, 1)|sd","student_t(3, 0, 2.5)|sds",
  "normal(0, 2)|b|sigma","student_t(3, 0, 2.5)|Intercept|sigma","student_t(3, 0, 2.5)|sds|sigma")
MODELS<-list(
  C1=list(what="Student-t, sigma by Region x depth, AR(1) within cast",family="student",ar=TRUE),
  C2=list(what="Gaussian, sigma by Region x depth, AR(1) within cast",family="gaussian",ar=TRUE),
  C3=list(what="Student-t, sigma by Region x depth, no AR(1)",family="student",ar=FALSE))
make_formula<-function(m)brms::bf(as.formula(paste("log_ratio ~",MU,if(m$ar)ARX else "")),as.formula(SIG))
make_prior<-function(p)do.call(c,lapply(strsplit(p,"|",fixed=TRUE),function(z)brms::set_prior(z[1],class=z[2],dpar=if(length(z)>2)z[3] else "")))
family_of<-function(m)if(m$family=="student")brms::student() else stats::gaussian()
prep<-function(d,regs,oce) {
  d$Region<-factor(as.character(d$Region),levels=regs);d$Ocean<-factor(as.character(d$Ocean),levels=oce)
  for(k in seq_along(regs)[-1])d[[paste0("Rs",k)]]<-as.numeric(d$Region==regs[k])-as.numeric(d$Region==regs[1])
  rs<-as.character(d$Ocean)=="RedSea";d$dT_RS<-d$dT*rs;d$dT_P<-d$dT*!rs;d$ld_RS<-d$ldist*rs;d$ld_P<-d$ldist*!rs
  for(j in seq_along(BUMP_C))d[[paste0("e",j)]]<-d$a10*exp(-0.5*((d$depth-BUMP_C[j])/BUMP_W)^2)
  d$date_f<-factor(d$date_g);d$cast_f<-factor(d$cast_g);d$cruise_f<-factor(d$cruise_g)
  for(j in seq_along(BUMP_C))d[[PCOL[j]]]<-d[[paste0("e",j)]]*!rs
  d$day<-as.numeric(as.Date(as.character(d$date)))
  for(k in seq_along(RSR)){r<-as.character(d$Region)==RSR[k];d[[paste0("dR",k,"_f")]]<-factor(ifelse(r,d$date_g,"other"))
    for(j in seq_along(BUMP_C))d[[sprintf("q%dx%d",k,j)]]<-d[[paste0("e",j)]]*r}
  d<-d[order(d$cast_g,d$depth),,drop=FALSE];d$pos<-ave(d$depth,d$cast_g,FUN=seq_along)   # row number within the cast (AR order)
  d
}

# ---------------------------------------------------------------- posterior pieces
# Per draw: mean without random effects and without the AR term (eta), residual scale (sigma),
# df (nu), AR coefficient (phi), and V[draw, group, k] = variance (date + cast, both new) of a new
# cast's effect on column k of Z (the effect columns EFF); grp = EFF_BY group of each row.
clean<-function(x)gsub("[^A-Za-z0-9]","",x)
re_var<-function(dm,levs,coef){V<-matrix(0,nrow(dm),length(levs));cn<-colnames(dm)
  for(i in seq_along(levs))for(g in c("date_f","cast_f")){pre<-sprintf("sd_%s__%s",g,coef)
    nm<-cn[startsWith(cn,paste0(pre,":"))&clean(sub("^[^:]*:","",cn))==clean(paste0(EFF_BY,levs[i]))];if(!length(nm))nm<-intersect(pre,cn)
    if(!length(nm))stop(sprintf("no SD found for %s %s in %s",g,coef,levs[i]));V[,i]<-V[,i]+as.numeric(dm[,nm[1]])^2}
  V}
# DATE_AR: the Red Sea date SDs (sd_dR<k>_f__q<k>x<j>) are added for Red Sea Regions; the Pacific AR(1) date part
# comes from date_ar_parts.
re_var_ar<-function(dm,levs,j){V<-matrix(0,nrow(dm),length(levs));cn<-colnames(dm)
  for(i in seq_along(levs)){pre<-sprintf("sd_cast_f__%s",EFF[j])
    nm<-cn[startsWith(cn,paste0(pre,":"))&clean(sub("^[^:]*:","",cn))==clean(paste0(EFF_BY,levs[i]))];if(!length(nm))nm<-intersect(pre,cn)
    if(!length(nm))stop(sprintf("no cast SD found for %s in %s",EFF[j],levs[i]));V[,i]<-as.numeric(dm[,nm[1]])^2
    k<-match(levs[i],RSR);if(!is.na(k)){v<-sprintf("sd_dR%d_f__q%dx%d",k,k,j);if(!v%in%cn)stop("no SD found: ",v);V[,i]<-V[,i]+as.numeric(dm[,v])^2}}
  V}
# Pacific AR(1) date effects of the casts in nd. date = "cond": each cast's date effect given the training dates of
# its Region (an OU process is Markov, so only the nearest training date on each side matters): mean
# wL D[left] + wR D[right], variance sd^2 v (v = 0 for a training date). date = "new": mean 0, variance sd^2.
# Returns M[draw, cast, bump] (mean) and W[draw, cast, bump] (variance); Red Sea casts get 0.
date_ar_parts<-function(fit,nd,ids,date="cond") {
  tab<-fit$date_ar;if(is.null(tab))stop("fit has no AR(1) date table (fit$date_ar)")
  ci<-as.integer(factor(nd$cast_g));C<-max(ci);f<-match(seq_len(C),ci);reg<-as.character(nd$Region[f]);day<-nd$day[f]
  nb<-length(BUMP_C);S<-length(ids);M<-W<-array(0,c(S,C,nb))
  pc<-which(!reg%in%RSR);if(!length(pc))return(list(M=M,W=W))
  sd_<-posterior::as_draws_matrix(fit,variable="sda")[ids,,drop=FALSE];np<-max(tab$reg)
  sdv<-function(r,j)as.numeric(sd_[,sprintf("sda[%d,%d]",r,j)])
  D<-if(date=="cond")posterior::as_draws_matrix(fit,variable="Dar")[ids,,drop=FALSE] else NULL
  for(c in pc){x<-tab[tab$Region==reg[c],];if(!nrow(x))stop("no training dates for ",reg[c]);r<-x$reg[1]
    if(date=="cond"){l<-max(c(0,which(x$day<=day[c])));u<-min(c(nrow(x)+1,which(x$day>=day[c])))
      if(l>0&&x$day[l]==day[c]){wl<-1;wu<-0;v<-0;u<-0} else {
        ra<-if(l>0)exp(-(day[c]-x$day[l])/DATE_R) else 0;rb<-if(u<=nrow(x))exp(-(x$day[u]-day[c])/DATE_R) else 0
        dt<-1-ra^2*rb^2;wl<-ra*(1-rb^2)/dt;wu<-rb*(1-ra^2)/dt;v<-1-wl*ra-wu*rb}
      for(j in seq_len(nb)){m<-0
        if(l>0&&wl!=0)m<-m+wl*as.numeric(D[,sprintf("Dar[%d,%d]",x$idx[l],j)])
        if(u>0&&u<=nrow(x)&&wu!=0)m<-m+wu*as.numeric(D[,sprintf("Dar[%d,%d]",x$idx[u],j)])
        M[,c,j]<-m;W[,c,j]<-sdv(r,j)^2*max(v,0)}
    } else for(j in seq_len(nb))W[,c,j]<-sdv(r,j)^2}
  list(M=M,W=W)
}
# cruise = "known": the cast's cruise effect is in eta (held-out casts of cruises in the training data; a cruise
# absent from training gets a new effect drawn per draw); "new": a new cruise, its variance added to V (Pacific).
draw_parts<-function(fit,m,nd,ids,cruise="known",date="cond") {
  if(DATE_AR)return(draw_parts_ar(fit,m,nd,ids,date))
  vars<-posterior::variables(fit);levs<-levels(nd[[EFF_BY]])
  dm<-posterior::as_draws_matrix(fit,variable=grep("^(sd_(date|cast|cruise)_f__|nu$|ar\\[1\\]$)",vars,value=TRUE))[ids,,drop=FALSE]
  g<-function(v)if(v%in%colnames(dm))as.numeric(dm[,v]) else rep(0,length(ids))
  V<-array(0,c(length(ids),length(levs),length(EFF)));for(k in seq_along(EFF))V[,,k]<-re_var(dm,levs,EFF[k])
  if(CRUISE&&cruise=="new"){pg<-which(levs%in%PACIFIC);for(k in seq_along(EFF)){v<-g(sprintf("sd_cruise_f__%s",PCOL[k]))^2;for(i in pg)V[,i,k]<-V[,i,k]+v}}
  rf<-if(CRUISE&&cruise=="known")as.formula(paste("~",CRU_RE)) else NA
  list(eta=brms::posterior_linpred(fit,newdata=nd,re_formula=rf,allow_new_levels=TRUE,sample_new_levels="gaussian",dpar="mu",incl_autocor=FALSE,draw_ids=ids),
    sigma=brms::posterior_linpred(fit,newdata=nd,re_formula=NA,dpar="sigma",transform=TRUE,draw_ids=ids),
    nu=if(m$family=="student")g("nu") else rep(Inf,length(ids)),phi=if(m$ar)g("ar[1]") else rep(0,length(ids)),
    V=V,grp=as.integer(nd[[EFF_BY]]),Z=as.matrix(nd[,EFF,drop=FALSE]))
}
# DATE_AR version: V and grp per cast (V[draw, cast, k]), the Pacific date mean in eta.
draw_parts_ar<-function(fit,m,nd,ids,date) {
  vars<-posterior::variables(fit);levs<-levels(nd[[EFF_BY]])
  dm<-posterior::as_draws_matrix(fit,variable=grep("^(sd_(dR[0-9]+|cast)_f__|nu$|ar\\[1\\]$)",vars,value=TRUE))[ids,,drop=FALSE]
  g<-function(v)if(v%in%colnames(dm))as.numeric(dm[,v]) else rep(0,length(ids))
  ci<-as.integer(factor(nd$cast_g));C<-max(ci);cg<-as.integer(nd[[EFF_BY]])[match(seq_len(C),ci)]
  da<-date_ar_parts(fit,nd,ids,date);V<-da$W
  for(k in seq_along(EFF)){Vg<-re_var_ar(dm,levs,k);V[,,k]<-V[,,k]+Vg[,cg,drop=FALSE]}
  Z<-as.matrix(nd[,EFF,drop=FALSE]);pz<-as.matrix(nd[,PCOL,drop=FALSE])
  eta<-brms::posterior_linpred(fit,newdata=nd,re_formula=NA,dpar="mu",incl_autocor=FALSE,draw_ids=ids)
  for(k in seq_along(EFF))eta<-eta+matrix(da$M[,ci,k],nrow=length(ids))*rep(pz[,k],each=length(ids))
  list(eta=eta,sigma=brms::posterior_linpred(fit,newdata=nd,re_formula=NA,dpar="sigma",transform=TRUE,draw_ids=ids),
    nu=if(m$family=="student")g("nu") else rep(Inf,length(ids)),phi=if(m$ar)g("ar[1]") else rep(0,length(ids)),V=V,grp=ci,Z=Z)
}
# Simulated new profiles for the casts in nd (sorted by cast and depth, nd$pos = row in cast):
# for draw s, nrep replicates per cast; returns an (nrow(nd) x nrep) matrix of y.
sim_profiles<-function(p,s,nd,nrep) {
  n<-nrow(nd);ci<-as.integer(factor(nd$cast_g));C<-max(ci);cg<-p$grp[match(seq_len(C),ci)]   # group of each cast
  eps<-matrix(if(is.finite(p$nu[s]))rt(n*nrep,p$nu[s]) else rnorm(n*nrep),n)*p$sigma[s,]
  e<-eps
  if(p$phi[s]!=0)for(k in 2:max(nd$pos)){i<-which(nd$pos==k);e[i,]<-p$phi[s]*e[i-1,,drop=FALSE]+eps[i,,drop=FALSE]}
  y<-p$eta[s,]+e
  for(k in seq_along(EFF)){B<-matrix(rnorm(C*nrep),C)*sqrt(p$V[s,cg,k]);y<-y+B[ci,,drop=FALSE]*p$Z[,k]}
  y
}
# log p(profile) of one held-out cast for one draw, with its new effects b ~ N(0, diag(v)) integrated
# out; r = residuals from eta, Z = effect columns (both AR-transformed: x_t - phi x_(t-1), first row
# as is). Gaussian: exact (Woodbury). Student-t: Laplace mode and curvature, then importance sampling
# with a multivariate t(4) proposal (IS_M draws).
cast_logint<-function(r,Z,sigma,nu,v) {
  n<-length(r);lsig<-sum(log(sigma));keep<-v>1e-12&colSums(Z^2)>0
  ld0<-function(e)if(is.finite(nu))sum(dt(e,nu,log=TRUE)) else sum(dnorm(e,log=TRUE))
  if(!any(keep))return(ld0(r/sigma)-lsig)
  Z<-Z[,keep,drop=FALSE];v<-v[keep];K<-ncol(Z)
  if(!is.finite(nu)){w<-1/sigma^2;H<-crossprod(Z*w,Z)+diag(1/v,K);R<-chol(H);u<-backsolve(R,crossprod(Z*w,r),transpose=TRUE)
    return(-0.5*(n*log(2*pi)+2*lsig+sum(log(v))+2*sum(log(diag(R)))+sum(w*r^2)-sum(u^2)))}
  b<-rep(0,K)
  for(it in 1:12){e<-(r-Z%*%b)/sigma;w<-as.numeric((nu+1)/(nu+e^2))/sigma^2;H<-crossprod(Z*w,Z)+diag(1/v,K);b<-as.numeric(solve(H,crossprod(Z*w,r)))}
  e<-as.numeric((r-Z%*%b)/sigma);w<-(nu+1)*(nu-e^2)/(nu+e^2)^2/sigma^2   # observed information at the mode
  H2<-crossprod(Z*pmax(w,0),Z)+diag(1/v,K);R<-tryCatch(chol(H2),error=function(z)chol(H))
  df<-4;X<-matrix(rnorm(K*IS_M),K)/rep(sqrt(rchisq(IS_M,df)/df),each=K);Bs<-b+backsolve(R,X)
  E<-(r-Z%*%Bs)/sigma
  lp<-colSums(dt(E,nu,log=TRUE))-lsig+colSums(dnorm(Bs,0,sqrt(v),log=TRUE))
  lq<-lgamma((df+K)/2)-lgamma(df/2)-K/2*log(df*pi)+sum(log(diag(R)))-(df+K)/2*log1p(colSums(X^2)/df)
  lse(lp-lq)-log(IS_M)
}
ar_tf<-function(x,first,phi){if(phi==0)return(x);y<-x-phi*c(0,x[-length(x)]);y[first]<-x[first];y}

score_set<-function(fit,m,hold,ids,set) {
  hold<-hold[order(hold$cast_g,hold$depth),];n<-nrow(hold);first<-hold$pos==1
  cuts<-c(log1p(TH),log(c(10,20)))   # 1.5x .. 6x, 10x, 20x on the y scale
  below<-numeric(n);exc<-matrix(0,n,length(cuts));cs<-split(seq_len(n),hold$cast_g);ll<-matrix(NA_real_,length(cs),length(ids))
  for(ch in split(names(cs),ceiling(seq_along(cs)/40))) {   # 40 casts at a time (memory)
    i<-unlist(cs[ch]);sub<-hold[i,];p<-draw_parts(fit,m,sub,ids);sc<-split(seq_along(i),sub$cast_g)
    for(s in seq_along(ids)) {
      Y<-sim_profiles(p,s,sub,NREP)
      below[i]<-below[i]+rowSums(Y<sub$log_ratio);for(j in seq_along(cuts))exc[i,j]<-exc[i,j]+rowSums(Y>cuts[j])
      r<-sub$log_ratio-p$eta[s,]
      for(c in names(sc)){k<-sc[[c]];f<-sub$pos[k]==1
        Zk<-matrix(apply(p$Z[k,,drop=FALSE],2,ar_tf,first=f,phi=p$phi[s]),nrow=length(k))
        ll[match(c,names(cs)),s]<-cast_logint(ar_tf(r[k],f,p$phi[s]),Zk,p$sigma[s,k],p$nu[s],p$V[s,p$grp[k[1]],])}
    }
  }
  tot<-length(ids)*NREP;pit<-below/tot;P<-exc/tot
  jac<-tapply(log(hold$ratio),hold$cast_g,sum)[names(cs)]
  elpd<-apply(ll,1,function(x)lse(x)-log(length(x)))-jac
  I<-outer(hold$chl_norm,TH,">")*1;PB<-P[,1:6]
  band<-paste(hold$Region,floor(hold$depth/10));cal<-function(j)mean(abs(tapply(PB[,j],band,mean)-tapply(I[,j],band,mean)))
  sh<-hold$depth<=20;dp<-hold$depth>=140;in90<-pit>0.05&pit<0.95
  mid<-hold$depth>=30&hold$depth<=130;rg<-as.character(hold$Region)
  hi<-data.frame(Region=sort(unique(rg[mid])),pred10=as.numeric(tapply(P[mid,7],rg[mid],mean)),obs10=as.numeric(tapply(hold$ratio[mid]>10,rg[mid],mean)),
    pred20=as.numeric(tapply(P[mid,8],rg[mid],mean)),obs20=as.numeric(tapply(hold$ratio[mid]>20,rg[mid],mean)))
  score<-data.frame(model=MODEL,dataset=set,casts=length(cs),rows=n,elpd_cast=sum(elpd),cov50=mean(pit>0.25&pit<0.75),cov90=mean(in90),
    below5=mean(pit<=0.05),above95=mean(pit>=0.95),brier15=mean((PB[,1]-I[,1])^2),rps=mean(rowSums((PB-I)^2))/6,
    pred15_surface=mean(PB[sh,1]),obs15_surface=mean(I[sh,1]),pred15_deep=mean(PB[dp,1]),obs15_deep=mean(I[dp,1]),calib15=cal(1),calib3=cal(3),calib6=cal(6))
  casts<-data.frame(cast_g=names(cs),date_g=as.character(tapply(hold$date_g,hold$cast_g,function(x)x[1])[names(cs)]),
    Region=as.character(tapply(rg,hold$cast_g,function(x)x[1])[names(cs)]),rows=as.numeric(lengths(cs)),elpd=as.numeric(elpd),
    brier15=as.numeric(tapply((PB[,1]-I[,1])^2,hold$cast_g,sum)[names(cs)]),rps=as.numeric(tapply(rowSums((PB-I)^2)/6,hold$cast_g,sum)[names(cs)]))
  list(score=score,casts=casts,hi=hi,cov_depth=tapply(in90,cut(hold$depth,c(9,20,60,100,151)),mean),cov_ocean=tapply(in90,as.character(hold$Ocean),mean))
}

# Curves for the population of casts in pool, per draw: eta (typical cast), exceedance and quantiles
# of chl / surface for a new cast, by Region x depth.
curve_draws<-function(fit,m,pool,ids) {
  pool<-pool[order(pool$cast_g,pool$depth),];key<-paste(pool$Region,pool$depth,sep="\r");G<-sort(unique(key));gi<-match(key,G);cnt<-tabulate(gi,length(G))
  S<-length(ids);eta<-matrix(NA_real_,S,length(G));exc<-array(NA_real_,c(S,length(G),length(KGRID)));qnt<-array(NA_real_,c(S,length(G),length(QP)))
  lk<-log(KGRID);ord<-order(gi);gs<-split(seq_along(gi),gi)
  for(ch in split(seq_len(S),ceiling(seq_len(S)/50))) {   # 50 draws at a time (memory)
    p<-draw_parts(fit,m,pool,ids[ch],cruise="new",date="new")
    for(a in seq_along(ch)){s<-ch[a]
      eta[s,]<-as.numeric(rowsum(p$eta[a,],gi,reorder=TRUE))/cnt
      Y<-sim_profiles(p,a,pool,NREP)
      for(j in seq_along(lk))exc[s,,j]<-as.numeric(rowsum(rowSums(Y>lk[j]),gi,reorder=TRUE))/(cnt*NREP)
      qnt[s,,]<-t(vapply(gs,function(i)exp(quantile(Y[i,],QP,names=FALSE,type=7)),numeric(length(QP))))}
  }
  k<-do.call(rbind,strsplit(G,"\r"))
  list(grid=data.frame(Region=k[,1],depth=as.numeric(k[,2]),casts=cnt),KGRID=KGRID,QP=QP,eta=eta,exc=exc,qnt=qnt,draw_ids=ids)
}
summ<-function(x)c(mean=mean(x),q05=quantile(x,.05,names=FALSE),q95=quantile(x,.95,names=FALSE))
curve_csv<-function(cd,label) {
  g<-cd$grid
  ty<-cbind(g[,1:2],t(apply(exp(cd$eta),2,summ)));names(ty)[3:5]<-c("typical_ratio","typical_q05","typical_q95")
  ex<-do.call(rbind,lapply(seq_along(cd$KGRID),function(j)cbind(g[,1:2],threshold=cd$KGRID[j],t(apply(cd$exc[,,j],2,summ)))))
  qn<-do.call(rbind,lapply(seq_along(cd$QP),function(j)cbind(g[,1:2],quantile=cd$QP[j],t(apply(cd$qnt[,,j],2,summ)))))
  write.csv(ty,file.path(OUT_DIR,"curves",paste0(label,"_typical.csv")),row.names=FALSE)
  write.csv(ex,file.path(OUT_DIR,"curves",paste0(label,"_exceedance.csv")),row.names=FALSE)
  write.csv(qn,file.path(OUT_DIR,"curves",paste0(label,"_quantiles.csv")),row.names=FALSE)
  list(ty=ty,ex=ex,qn=qn)
}

