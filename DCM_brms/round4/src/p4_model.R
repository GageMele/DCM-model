# ---------------------------------------------------------------- models (round 4)
DATE_AR<-FALSE;CRUISE<-FALSE   # used by p_thread.R: plain threaded AR(1) code, no date AR, no cruise term
RS<-paste0("Rs",2:8,collapse=" + ")   # sum-to-zero Region coding (8 regions)
CURVE_T<-"s(depth, by = Region, k = 15, bs = 'cr')"
DT_T<-list(O="s(dT, by = Ocean, k = 8, bs = 'ps', m = c(2, 1)) + s(depth, by = dT_RS, k = 10, bs = 'cr') + s(depth, by = dT_P, k = 10, bs = 'cr')",
  R=paste("s(dT, by = Region, k = 8, bs = 'ps', m = c(2, 1)) +",paste(sprintf("s(depth, by = dTR%d, k = 10, bs = 'cr')",1:8),collapse=" + ")))
DI_T<-list(O="s(ldist, by = Ocean, k = 5, bs = 'ps', m = c(2, 1)) + s(depth, by = ld_RS, k = 8, bs = 'cr') + s(depth, by = ld_P, k = 8, bs = 'cr')",
  R=paste("s(ldist, by = Region, k = 5, bs = 'ps', m = c(2, 1)) +",paste(sprintf("s(depth, by = ldR%d, k = 8, bs = 'cr')",1:8),collapse=" + ")))
DATE_T<-list(R="(0 + a10 || gr(date_f, by = Region))",O="(0 + a10 || gr(date_f, by = Ocean))")
YR_T<-"(0 + a10 || ry_f)"
SIG<-paste("sigma ~",RS,"+ s(depth, by = Region, k = 8, bs = 'cr')")
ARX<-"ar(time = depth, gr = cast_f, p = 1)"
P_C<-c("normal(0, 5)|b","student_t(3, 0, 2.5)|Intercept","student_t(3, 0, 1)|sd","student_t(3, 0, 2.5)|sds",
  "normal(0, 2)|b|sigma","student_t(3, 0, 2.5)|Intercept|sigma","student_t(3, 0, 2.5)|sds|sigma")
MODELS<-list(
  "RR-R"=list(dT="R",dist="R",date="R",yr=FALSE,what="dT and distance by Region, date offset SD by Region"),
  "RR-YR"=list(dT="R",dist="R",date="R",yr=TRUE,what="RR-R + Region x year offset"),
  "RO-R"=list(dT="R",dist="O",date="R",yr=FALSE,what="dT by Region, distance by Ocean, date offset SD by Region"),
  "OO-R"=list(dT="O",dist="O",date="R",yr=FALSE,what="dT and distance by Ocean, date offset SD by Region"),
  "RR-O"=list(dT="R",dist="R",date="O",yr=FALSE,what="dT and distance by Region, date offset SD by Ocean"))
for(i in names(MODELS)){MODELS[[i]]$family<-FAMILY;MODELS[[i]]$ar<-TRUE}
make_formula<-function(m,ar=m$ar)brms::bf(as.formula(paste("log_ratio ~",RS,"+",CURVE_T,"+",DT_T[[m$dT]],"+",DI_T[[m$dist]],"+",DATE_T[[m$date]],
  if(m$yr)paste("+",YR_T) else "",if(ar)paste("+",ARX) else "")),as.formula(SIG))
make_prior<-function(p)do.call(c,lapply(strsplit(p,"|",fixed=TRUE),function(z)brms::set_prior(z[1],class=z[2],dpar=if(length(z)>2)z[3] else "")))
family_of<-function(m)if(m$family=="student")brms::student() else stats::gaussian()
prep<-function(d,regs,oce) {
  d$Region<-factor(as.character(d$Region),levels=regs);d$Ocean<-factor(as.character(d$Ocean),levels=oce)
  for(k in seq_along(regs)[-1])d[[paste0("Rs",k)]]<-as.numeric(d$Region==regs[k])-as.numeric(d$Region==regs[1])
  rs<-as.character(d$Ocean)=="RedSea";d$dT_RS<-d$dT*rs;d$dT_P<-d$dT*!rs;d$ld_RS<-d$ldist*rs;d$ld_P<-d$ldist*!rs
  for(k in seq_along(regs)){r<-as.character(d$Region)==regs[k];d[[paste0("dTR",k)]]<-d$dT*r;d[[paste0("ldR",k)]]<-d$ldist*r}
  d$year_g<-substr(as.character(d$date),1,4)
  d$date_f<-factor(d$date_g);d$cast_f<-factor(d$cast_g);d$ry_f<-factor(sprintf("R%d_%s",as.integer(d$Region),d$year_g))
  d<-d[order(d$cast_g,d$depth),,drop=FALSE];d$pos<-ave(d$depth,d$cast_g,FUN=seq_along)   # row number within the cast (AR order)
  d
}

# ---------------------------------------------------------------- posterior pieces
# Per draw: mean without the date effect and without the AR term (eta; for RR-YR with the cast's Region x year effect
# when yr = "known" and that level was fitted), residual SD (sigma), df (nu), AR coefficient (phi), and V[draw, cast, 1]
# = variance of a new date's offset (+ a new Region x year offset when yr = "new" or the level is unfitted), on the
# effect column Z = a10.
clean<-function(x)gsub("[^A-Za-z0-9]","",x)
phi_1m<-function(phi)if(BIN>1)sign(phi)*abs(phi)^(1/BIN) else phi   # AR(1) fitted between neighbouring bins -> per metre
# Bin each cast's rows into BIN m depth bins from 10 m ([10, 10 + BIN), ...); as mgcv round 22. gmean: log ratio =
# mean log ratio of the bin's rows, every other numeric column = its mean (dT, distance, ...), depth = mean depth;
# mid: the 1 m row nearest the bin centre (12, 17, ... m for 5 m bins; 15, 25, ... for 10 m). Derived columns are
# rebuilt by features() / prep().
bin_pool<-function(d,W,how) {
  if(W<=1)return(d)
  b<-floor((d$depth-10)/W);key<-paste(d$cast_g,b,sep="\r");g<-match(key,unique(key))
  if(how=="mid"){tgt<-10+b*W+floor(W/2);o<-order(g,abs(d$depth-tgt),d$depth);keep<-o[!duplicated(g[o])]
    out<-d[sort(keep),,drop=FALSE];return(out[order(out$cast_g,out$depth),,drop=FALSE])}
  if(how!="gmean")stop("BIN_HOW must be gmean or mid")
  first<-which(!duplicated(g));out<-d[first,,drop=FALSE]
  for(v in names(d)[vapply(d,is.numeric,logical(1))]){x<-d[[v]];ok<-is.finite(x);s<-rowsum(ifelse(ok,x,0),g,reorder=FALSE);n<-rowsum(as.numeric(ok),g,reorder=FALSE)
    out[[v]]<-ifelse(n[,1]>0,s[,1]/pmax(n[,1],1),NA_real_)}
  r<-pmax(as.numeric(d$chl_norm)+1,0.01);nr<-as.numeric(table(factor(g,levels=seq_along(first))))
  out$chl_norm<-exp(rowsum(log(r),g,reorder=FALSE)[,1]/nr)-1;out$bin_rows<-nr
  out<-features(out);out[order(out$cast_g,out$depth),,drop=FALSE]
}
sd_date<-function(dm,lev,by){cn<-colnames(dm);pre<-"sd_date_f__a10"
  nm<-cn[startsWith(cn,paste0(pre,":"))&clean(sub("^[^:]*:","",cn))==clean(paste0(by,lev))];if(!length(nm))nm<-intersect(pre,cn)
  if(!length(nm))stop("no date SD found for ",by," ",lev," (columns: ",paste(grep("^sd_",cn,value=TRUE),collapse=", "),")");as.numeric(dm[,nm[1]])}
draw_parts<-function(fit,m,nd,ids,yr="known") {
  vars<-posterior::variables(fit);S<-length(ids)
  dm<-posterior::as_draws_matrix(fit,variable=grep("^(sd_(date|ry)_f__|nu$|ar\\[1\\]$)",vars,value=TRUE))[ids,,drop=FALSE]
  g<-function(v)if(v%in%colnames(dm))as.numeric(dm[,v]) else rep(0,S)
  ci<-as.integer(factor(nd$cast_g));C<-max(ci);f<-match(seq_len(C),ci)
  by<-if(m$date=="R")"Region" else "Ocean";gl<-as.character(nd[[by]][f]);V<-array(0,c(S,C,1))
  for(l in unique(gl))V[,gl==l,1]<-sd_date(dm,l,by)^2
  # Population-level predictions from a copy of the fit whose formula lacks ar(), given newdata without the grouping
  # columns: brms rejects new cast / date levels in newdata even with re_formula = NA (identical eta on training rows).
  f0<-fit;f0$formula<-make_formula(m,ar=FALSE);nx<-nd[,setdiff(names(nd),c("cast_f","date_f","ry_f")),drop=FALSE]
  eta<-brms::posterior_linpred(f0,newdata=nx,re_formula=NA,dpar="mu",draw_ids=ids)
  if(m$yr) {
    known<-rep(FALSE,C)
    if(yr=="known") {
      re<-brms::ranef(fit,summary=FALSE)$ry_f;rl<-dimnames(re)[[2]];lev<-as.character(nd$ry_f);k<-lev%in%rl
      if(any(k)){R<-matrix(re[ids,,"a10"],nrow=S,dimnames=list(NULL,rl));eta[,k]<-eta[,k]+R[,lev[k],drop=FALSE]*rep(nd$a10[k],each=S)}
      known<-as.logical(tapply(k,ci,all))}
    vy<-g("sd_ry_f__a10")^2;for(c in which(!known))V[,c,1]<-V[,c,1]+vy
  }
  # brms's AR(1) (cov = FALSE): sigma is the innovation SD between neighbouring training rows. For bins, sigma is per bin
  # step; simulating per metre with phi_1m needs sigma_1m = sigma_bin x sqrt((1 - phi_1m^2) / (1 - phi_bin^2)) so the
  # residual variance matches the fitted bin-level process (fixed 16 Dec; before, binned fits simulated ~sqrt(BIN) x too wide).
  sg<-brms::posterior_linpred(f0,newdata=nx,re_formula=NA,dpar="sigma",transform=TRUE,draw_ids=ids)
  # AR_FORM=stat: ar is already the correlation per metre and sigma the SD of each row (no conversion).
  pb<-if(m$ar)g("ar[1]") else rep(0,S);st<-AR_FORM=="stat";p1<-if(st)pb else phi_1m(pb)
  if(m$ar&&BIN>1&&!st)sg<-sg*sqrt(pmax(1-p1^2,1e-12)/pmax(1-pb^2,1e-12))   # length-S factor recycles over rows (draws)
  list(eta=eta,sigma=sg,nu=if(m$family=="student")g("nu") else rep(Inf,S),phi=p1,stat=st,V=V,grp=ci,Z=matrix(nd$a10,ncol=1))
}
# Simulated new profiles for the casts in nd (sorted by cast and depth, nd$pos = row in cast):
# for draw s, nrep replicates per cast; returns an (nrow(nd) x nrep) matrix of y.
sim_profiles<-function(p,s,nd,nrep) {
  n<-nrow(nd);ci<-as.integer(factor(nd$cast_g));C<-max(ci);cg<-p$grp[match(seq_len(C),ci)]
  if(isTRUE(p$stat)) {   # stationary AR(1): standardised residuals z with corr phi^gap between neighbouring rows, e = sigma x z
    z<-matrix(rnorm(n*nrep),n)
    if(p$phi[s]!=0)for(k in 2:max(nd$pos)){i<-which(nd$pos==k);r<-p$phi[s]^(nd$depth[i]-nd$depth[i-1]);z[i,]<-r*z[i-1,,drop=FALSE]+sqrt(1-r^2)*z[i,,drop=FALSE]}
    e<-z*p$sigma[s,]
  } else {
  eps<-matrix(if(is.finite(p$nu[s]))rt(n*nrep,p$nu[s]) else rnorm(n*nrep),n)*p$sigma[s,]
  e<-eps
  if(p$phi[s]!=0)for(k in 2:max(nd$pos)){i<-which(nd$pos==k);e[i,]<-p$phi[s]*e[i-1,,drop=FALSE]+eps[i,,drop=FALSE]}
  }
  y<-p$eta[s,]+e
  for(k in seq_len(ncol(p$Z))){B<-matrix(rnorm(C*nrep),C)*sqrt(p$V[s,cg,k]);y<-y+B[ci,,drop=FALSE]*p$Z[,k]}
  y
}
# Curves for the casts in pool, per draw, grouped by Region x depth (x set when set names a column): eta (mean log
# ratio = typical cast), exceedance P(chl / surface > k) and (want_q) quantiles of chl / surface for a new cast.
curve_draws<-function(fit,m,pool,ids,yr="new",set=NULL,want_q=TRUE) {
  pool<-pool[order(pool$cast_g,pool$depth),];st<-if(is.null(set))rep("all",nrow(pool)) else as.character(pool[[set]])
  key<-paste(pool$Region,pool$depth,st,sep="\r");G<-sort(unique(key));gi<-match(key,G);cnt<-tabulate(gi,length(G))
  S<-length(ids);eta<-matrix(NA_real_,S,length(G));exc<-array(NA_real_,c(S,length(G),length(KGRID)))
  qnt<-if(want_q)array(NA_real_,c(S,length(G),length(QP))) else NULL;lk<-log(KGRID);gs<-split(seq_along(gi),gi)
  for(ch in split(seq_len(S),ceiling(seq_len(S)/50))) {   # 50 draws at a time (memory)
    p<-draw_parts(fit,m,pool,ids[ch],yr=yr)
    for(a in seq_along(ch)){s<-ch[a]
      eta[s,]<-as.numeric(rowsum(p$eta[a,],gi,reorder=TRUE))/cnt
      Y<-sim_profiles(p,a,pool,NREP)
      for(j in seq_along(lk))exc[s,,j]<-as.numeric(rowsum(rowSums(Y>lk[j]),gi,reorder=TRUE))/(cnt*NREP)
      if(want_q)qnt[s,,]<-t(vapply(gs,function(i)exp(quantile(Y[i,],QP,names=FALSE,type=7)),numeric(length(QP))))}
    rm(p);invisible(gc())
  }
  k<-do.call(rbind,strsplit(G,"\r"))
  list(grid=data.frame(Region=k[,1],depth=as.numeric(k[,2]),set=k[,3],casts=cnt,stringsAsFactors=FALSE),KGRID=KGRID,QP=QP,eta=eta,exc=exc,qnt=qnt,draw_ids=ids)
}
summ<-function(x)c(mean=mean(x),q05=quantile(x,.05,names=FALSE),q95=quantile(x,.95,names=FALSE))
curve_csv<-function(cd,label) {
  g<-cd$grid[,c("Region","depth")]
  ty<-cbind(g,t(apply(exp(cd$eta),2,summ)));names(ty)[3:5]<-c("typical_ratio","typical_q05","typical_q95")
  ex<-do.call(rbind,lapply(seq_along(cd$KGRID),function(j)cbind(g,threshold=cd$KGRID[j],t(apply(cd$exc[,,j],2,summ)))))
  qn<-if(!is.null(cd$qnt))do.call(rbind,lapply(seq_along(cd$QP),function(j)cbind(g,quantile=cd$QP[j],t(apply(cd$qnt[,,j],2,summ))))) else NULL
  write.csv(ty,file.path(OUT_DIR,"curves",paste0(label,"_typical.csv")),row.names=FALSE)
  write.csv(ex,file.path(OUT_DIR,"curves",paste0(label,"_exceedance.csv")),row.names=FALSE)
  if(!is.null(qn))write.csv(qn,file.path(OUT_DIR,"curves",paste0(label,"_quantiles.csv")),row.names=FALSE)
  list(ty=ty,ex=ex,qn=qn)
}
# Typical-cast DCM per Region and draw: peak ratio, its depth, FWHM (contiguous depth range around the peak where
# ratio - 1 >= half the peak's ratio - 1) and integrated excess (trapezoid integral of ratio - 1 over the depths).
peak_tab<-function(cd,label) {
  g<-cd$grid;out<-list()
  for(r in sort(unique(g$Region))){i<-which(g$Region==r);i<-i[order(g$depth[i])];d<-g$depth[i];R<-exp(cd$eta[,i,drop=FALSE]);n<-length(d)
    j<-apply(R,1,which.max);pk<-R[cbind(seq_len(nrow(R)),j)];half<-1+(pk-1)/2
    wd<-vapply(seq_len(nrow(R)),function(s){ok<-R[s,]>=half[s];a<-b<-j[s];while(a>1&&ok[a-1])a<-a-1;while(b<n&&ok[b+1])b<-b+1;d[b]-d[a]},0)
    ex<-if(n>1)as.numeric(((R[,-1,drop=FALSE]+R[,-n,drop=FALSE])/2-1)%*%diff(d)) else rep(0,nrow(R))
    s<-function(x,nm)setNames(summ(x),paste0(nm,c("","_q05","_q95")))
    out[[r]]<-data.frame(fit=FIT_ID,curve=label,Region=r,t(c(s(pk,"peak_ratio"),s(d[j],"peak_depth"),s(wd,"fwhm"),s(ex,"excess"))),check.names=FALSE)}
  do.call(rbind,out)
}
