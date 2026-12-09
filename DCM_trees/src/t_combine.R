
# ---------------------------------------------------------------- combine: B vs the tree tiers
if(MODE=="combine") {
  # read and stack all files of one kind (columns missing in a file are filled with NA, so a rerun task with a newer
  # script version still stacks)
  rd<-function(pat){f<-list.files(FD,pat,full.names=TRUE);if(!length(f))return(NULL);L<-lapply(f,read.csv,stringsAsFactors=FALSE)
    cn<-unique(unlist(lapply(L,names)));do.call(rbind,lapply(L,function(x){for(v in setdiff(cn,names(x)))x[[v]]<-NA;x[,cn]}))}
  sm<-rd("_summary\\.csv$");if(is.null(sm)){say("no finished fits yet");quit(save="no")}
  nexp<-(length(TIERS)+1)*length(SCHEMES)*K
  say(sprintf("%d of %d cross-validation fits finished (B + %d tiers x %d schemes x %d folds)",nrow(sm),nexp,length(TIERS),length(SCHEMES),K))
  sm<-sm[order(sm$scheme,sm$fold,match(sm$model,c("B",TIERS))),]
  print(data.frame(scheme=sm$scheme,fold=sm$fold,model=sm$model,max_depth=sm$max_depth,rounds=sm$rounds,q_rounds=sm$q_rounds,fit_min=sm$fit_min,
    rmse=round(sm$rmse,4),cov90_raw=round(sm$cov90_raw,3),cov90_cqr=round(sm$cov90_cqr,3)),row.names=FALSE)
  rows<-rd("_rows\\.csv\\.gz$");MOD<-intersect(c("B",TIERS),unique(rows$model))
  qn<-sprintf("q%02d",round(100*QA))
  # Pointwise metrics of a set of rows (one model). Pinball loss averaged over the 7 quantile levels: lower = better
  # (a proper scoring rule for quantiles; 2 x its mean over many levels approximates the CRPS).
  pin<-function(x){L<-sapply(seq_along(QA),function(j){u<-x$y-x[[qn[j]]];pmax(QA[j]*u,(QA[j]-1)*u)});mean(L)}
  cov<-function(x,lo,hi)mean(x$y>x[[lo]]&x$y<x[[hi]])
  met<-function(x){e<-x$y-x$mean;data.frame(rows=nrow(x),casts=length(unique(x$cast_g)),rmse=sqrt(mean(e^2)),mae=mean(abs(e)),bias=mean(-e),
    pinball=pin(x),cov50=cov(x,"c50lo","c50hi"),cov80=cov(x,"c80lo","c80hi"),cov90=cov(x,"c90lo","c90hi"),cov90_raw=cov(x,"q05","q95"),width90=mean(x$c90hi-x$c90lo))}
  rnd<-function(z){for(v in names(z))if(is.numeric(z[[v]]))z[[v]]<-round(z[[v]],if(v%in%c("rows","casts"))0 else 4);z}
  wide<-function(t,v){w<-tapply(t[[v]],list(t$Region,factor(t$model,levels=MOD)),function(z)z[1]);w<-round(w,if(v=="bias")3 else 4);noquote(format(w))}
  # Per-cast DCM: peak ratio, peak depth, FWHM, integrated excess of the observed profile vs the predicted mean
  # profile (log ratio), casts with 10-150 m covered (good_cast), both smoothed +-2 m (dcm_metrics of r17.R).
  cast_dcm<-function(x){x<-x[order(x$cast_g,x$depth),];do.call(rbind,lapply(split(seq_len(nrow(x)),x$cast_g),function(i){dep<-x$depth[i];if(!good_cast(dep))return(NULL)
    o<-dcm_metrics(x$y[i],dep);p<-dcm_metrics(x$mean[i],dep)
    data.frame(cast_g=x$cast_g[i[1]],cruise_g=x$cruise_g[i[1]],Region=x$Region[i[1]],Ocean=x$Ocean[i[1]],obs_peak=o$peak,pred_peak=p$peak,obs_depth=o$depth,pred_depth=p$depth,
      obs_excess=o$excess,pred_excess=p$excess,stringsAsFactors=FALSE)}))}
  all_tab<-list();all_cast<-list()
  for(sc in intersect(SCHEMES,unique(rows$scheme))) {
    x<-rows[rows$scheme==sc,];mods<-intersect(MOD,unique(x$model))
    # paired: only casts that every model has scored (folds still running are left out of all models alike)
    have<-tapply(x$model,x$cast_g,function(z)length(unique(z)));keep<-names(have)[have==length(mods)];x<-x[x$cast_g%in%keep,]
    say(sprintf("=================== %s folds (%s): %d casts scored by all of %s",sc,if(sc=="date")"other dates of the same cruise in training" else "whole cruise visits held out where a Region has >= 2",
      length(keep),paste(mods,collapse=", ")))
    say("Rows, all Regions: RMSE / MAE / bias of the log ratio (bias > 0 = predicted too high), pinball (lower = better), interval coverage (trees: CQR; cov90_raw = trees' quantiles before CQR) and mean 90% width:")
    t0<-do.call(rbind,lapply(mods,function(m)cbind(model=m,met(x[x$model==m,]))));print(rnd(t0),row.names=FALSE)
    tr<-do.call(rbind,lapply(split(x,list(x$Region,x$model),drop=TRUE),function(z)cbind(Region=z$Region[1],model=z$model[1],met(z))))
    tr$scheme<-sc;all_tab[[sc]]<-tr
    say("RMSE by Region:");print(wide(tr,"rmse"));say("Bias by Region (predicted - observed mean log ratio):");print(wide(tr,"bias"))
    say("Pinball loss by Region:");print(wide(tr,"pinball"));say("90% coverage by Region (target 0.90):");print(wide(tr,"cov90"))
    # Paired change in mean squared error, row-weighted, with a standard error from casts as the independent units
    # (rows within a cast are strongly correlated, so a row-level se would be far too small).
    pair<-function(a,b,z){w<-merge(z[z$model==a,c("cast_g","depth","y","mean","Ocean")],z[z$model==b,c("cast_g","depth","mean")],by=c("cast_g","depth"),suffixes=c("_a","_b"))
      s<-tapply((w$y-w$mean_a)^2-(w$y-w$mean_b)^2,w$cast_g,sum);N<-nrow(w);mb<-mean((w$y-w$mean_b)^2)
      c(dMSE=sum(s)/N,se=sd(s)*sqrt(length(s))/N,pct_rmse=100*(sqrt(mb+sum(s)/N)/sqrt(mb)-1))}
    cmp<-list();for(m in setdiff(mods,"B"))cmp[[length(cmp)+1]]<-c(m,"B");tt<-setdiff(mods,"B");if(length(tt)>1)for(j in 2:length(tt))cmp[[length(cmp)+1]]<-c(tt[j],tt[j-1])
    say("Paired comparisons (same rows): change in MSE of the log ratio (negative = first model better), se over casts, and % change in RMSE; all Regions / Pacific / Red Sea:")
    pc<-do.call(rbind,lapply(cmp,function(p){r<-lapply(list(all=x,Pacific=x[x$Ocean=="Pacific",],RedSea=x[x$Ocean=="RedSea",]),function(z)if(nrow(z))pair(p[1],p[2],z) else c(NA,NA,NA))
      data.frame(comparison=paste(p[1],"-",p[2]),all=sprintf("%+.4f (%.4f) %+.1f%%",r$all[1],r$all[2],r$all[3]),Pacific=sprintf("%+.4f (%.4f) %+.1f%%",r$Pacific[1],r$Pacific[2],r$Pacific[3]),
        RedSea=sprintf("%+.4f (%.4f) %+.1f%%",r$RedSea[1],r$RedSea[2],r$RedSea[3]),stringsAsFactors=FALSE)}));print(pc,row.names=FALSE)
    say("RMSE by Ocean and depth band:")
    bl<-c(0,10,20,40,60,80,100,120,151);x$band<-cut(x$depth,bl,labels=sprintf("%d-%d m",bl[-length(bl)]+1,bl[-1]))
    bt<-tapply(x$y-x$mean,list(factor(paste(x$Ocean,x$band),levels=as.vector(t(outer(sort(unique(x$Ocean)),levels(x$band),paste)))),factor(x$model,levels=mods)),function(e)sqrt(mean(e^2)))
    print(noquote(format(round(bt[rowSums(is.finite(bt))>0,,drop=FALSE],3))))
    # DCM of each held-out cast
    cd<-do.call(rbind,lapply(mods,function(m)cbind(model=m,cast_dcm(x[x$model==m,]))));cd$scheme<-sc;all_cast[[sc]]<-cd
    say("Per-cast DCM from the predicted mean profile vs the observed profile, by Region: RMSE of log(pred / obs peak), median pred/obs peak ratio, mean |depth error| (m), median |excess error| (m):")
    ct<-do.call(rbind,lapply(split(cd,list(cd$Region,cd$model),drop=TRUE),function(z)data.frame(Region=z$Region[1],model=z$model[1],casts=nrow(z),
      lpeak_rmse=sqrt(mean(log(z$pred_peak/z$obs_peak)^2)),peak_ratio=median(z$pred_peak/z$obs_peak),depth_mae=mean(abs(z$pred_depth-z$obs_depth)),
      excess_mae=median(abs(z$pred_excess-z$obs_excess)),stringsAsFactors=FALSE)))
    ct<-ct[order(ct$Region,match(ct$model,mods)),];print(rnd(ct),row.names=FALSE)
    say("Per cruise visit (Pacific; Red Sea Regions are one 2011 cruise each): observed median cast peak vs each model's median predicted peak:")
    pv<-cd[cd$Ocean=="Pacific",]
    if(nrow(pv)){cv<-do.call(rbind,lapply(split(pv,pv$cruise_g),function(z){o<-z[z$model==mods[1],];r<-data.frame(cruise=z$cruise_g[1],casts=nrow(o),obs=round(median(o$obs_peak),2))
      for(m in mods)r[[m]]<-round(median(z$pred_peak[z$model==m]),2);r}));print(cv[order(cv$cruise),],row.names=FALSE)}
  }
  tab<-do.call(rbind,all_tab);cst<-do.call(rbind,all_cast)
  wcsv(tab,file.path(OUT_DIR,"trees_metrics_by_region.csv"));wcsv(cst,file.path(OUT_DIR,"trees_cast_dcm.csv"))
  # SHAP on the held-out rows of every fold, mean over folds
  sh<-rd("_shap\\.csv$")
  if(!is.null(sh)){for(sc in unique(sh$scheme))for(t in intersect(TIERS,unique(sh$tier))){z<-sh[sh$scheme==sc&sh$tier==t,];oc<-intersect(c("all","Pacific","RedSea","has_Pacific","has_RedSea"),names(z))
    a<-aggregate(z[,oc],list(feature=z$feature),mean);a<-a[order(-a$all),];a$folds<-as.numeric(table(z$feature)[a$feature])
    say(sprintf("Mean |SHAP| on held-out rows, %s folds, tier %s (mean over %d folds; log-ratio units; has_ = share of rows with a value, a covariate absent in an Ocean acts there as an Ocean flag), top 12:",sc,t,max(a$folds)));print(head(rnd(a),12),row.names=FALSE)}}
  # full-data explanation fits
  for(t in TIERS){f<-file.path(OUT_DIR,sprintf("explain_%s_importance.csv",t));if(file.exists(f)){a<-read.csv(f,stringsAsFactors=FALSE)
    say(sprintf("Full-data fit, tier %s: mean |SHAP| (and xgboost gain share), top 12:",t));print(head(rnd(a[,setdiff(names(a),"tier")]),12),row.names=FALSE)}}
  # ---------------------------------------------------------------- plots
  if(have_gg) {
    library(ggplot2);pd<-file.path(OUT_DIR,"plots");dir.create(pd,showWarnings=FALSE)
    tab$model<-factor(tab$model,levels=MOD)
    g<-ggplot(tab,aes(x=rmse,y=Region,colour=model,shape=model))+geom_point(size=2.4)+facet_wrap(~scheme)+theme_minimal(base_size=11)+
      labs(x="RMSE of log(chl / surface), held-out rows",y=NULL,title="B vs boosted trees by covariate tier",
        subtitle="T0 = B's covariates; T1 + physics; T2 + time/place; T3 + surface chl; T4 + DO")
    ggsave(file.path(pd,"trees_rmse_by_region.png"),g,width=10,height=5.5,dpi=110,bg="white")
    cst$model<-factor(cst$model,levels=MOD)
    g<-ggplot(cst,aes(x=obs_peak,y=pred_peak,colour=Ocean))+geom_abline(slope=1,intercept=0,colour="grey50")+geom_point(size=0.6,alpha=0.6)+
      facet_grid(scheme~model)+scale_x_log10()+scale_y_log10()+theme_minimal(base_size=10)+
      labs(x="Observed cast peak (chl / surface)",y="Predicted peak (mean profile)",title="Per-cast DCM peak, held-out casts")
    ggsave(file.path(pd,"trees_peak_pred_vs_obs.png"),g,width=14,height=6,dpi=110,bg="white")
    for(t in TIERS){f<-file.path(OUT_DIR,sprintf("explain_%s_importance.csv",t));if(!file.exists(f))next
      a<-read.csv(f,stringsAsFactors=FALSE);oc<-intersect(c("all","Pacific","RedSea"),names(a))
      l<-do.call(rbind,lapply(oc,function(o)data.frame(feature=a$feature,set=o,v=a[[o]])));l$feature<-factor(l$feature,levels=rev(a$feature))
      g<-ggplot(l,aes(x=v,y=feature))+geom_col(fill="#4575b4")+facet_wrap(~set,nrow=1)+theme_minimal(base_size=11)+
        labs(x="mean |SHAP| (log-ratio units)",y=NULL,title=sprintf("Tier %s, fit on all casts: covariate importance",t))
      ggsave(file.path(pd,sprintf("explain_%s_importance.png",t)),g,width=11,height=1.2+0.28*nrow(a),dpi=110,bg="white")
      pf<-file.path(OUT_DIR,sprintf("explain_%s_points.csv.gz",t));if(!file.exists(pf))next
      p<-read.csv(pf,stringsAsFactors=FALSE);top<-head(setdiff(a$feature,c("Region","phase")),9)
      l<-do.call(rbind,lapply(top,function(v)if(paste0("x_",v)%in%names(p))data.frame(feature=v,x=p[[paste0("x_",v)]],shap=p[[paste0("s_",v)]],Ocean=p$Ocean,Region=p$Region)))
      l<-l[is.finite(l$x),];l$feature<-factor(l$feature,levels=top)   # a covariate absent in an Ocean has no x there
      g<-ggplot(l,aes(x=x,y=shap,colour=Ocean))+geom_hline(yintercept=0,colour="grey60")+geom_point(size=0.4,alpha=0.35)+facet_wrap(~feature,scales="free_x")+
        theme_minimal(base_size=10)+labs(x="covariate value",y="SHAP (contribution to the log ratio)",title=sprintf("Tier %s: SHAP dependence of the 9 most important covariates (after Region)",t))
      ggsave(file.path(pd,sprintf("explain_%s_dependence.png",t)),g,width=12,height=9,dpi=110,bg="white")}
  }
  say("Files: trees_metrics_by_region.csv, trees_cast_dcm.csv, explain_<tier>_*.csv, plots/trees_*.png, plots/explain_*.png in",OUT_DIR)
  say("COMBINE DONE")
}
