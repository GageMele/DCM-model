# ---------------------------------------------------------------- plots
OCEAN<-list(pacific=c("Samoa","Mariana","Equatorial","NWHI","Hawiian"),redsea=c("North RS","Central RS","South RS"))
have_gg<-requireNamespace("ggplot2",quietly=TRUE)
LW<-if(have_gg&&utils::packageVersion("ggplot2")>="3.4.0")"linewidth" else "size"
gline<-function(width,...){a<-list(...);a[[LW]]<-width;do.call(ggplot2::geom_line,a)}
gsave<-function(g,file,w=11.8,h=8.5)ggplot2::ggsave(file.path(OUT_DIR,"plots",paste0(file,".png")),g,width=w,height=h,dpi=110,bg="white")
obs_quant<-function(pool){key<-paste(pool$Region,pool$depth,sep="\r")
  q<-do.call(rbind,tapply(pool$ratio,key,function(x)quantile(x,QP,names=FALSE)));k<-do.call(rbind,strsplit(rownames(q),"\r"))
  data.frame(Region=k[,1],depth=as.numeric(k[,2]),q05=q[,1],q50=q[,3],q95=q[,5])}
plot_dist<-function(cs,ob,file,title) {   # predictive median and 50% / 90% bands, typical-cast curve with its 90% credible band
  if(!have_gg)return(invisible())
  library(ggplot2)
  qn<-reshape(cs$qn[,c("Region","depth","quantile","mean")],idvar=c("Region","depth"),timevar="quantile",direction="wide");names(qn)<-c("Region","depth","q05","q25","q50","q75","q95")
  for(o in names(OCEAN)){t<-qn[qn$Region%in%OCEAN[[o]],];ty<-cs$ty[cs$ty$Region%in%OCEAN[[o]],];b<-ob[ob$Region%in%OCEAN[[o]],];if(!nrow(t))next
    for(v in c("t","ty","b"))assign(v,within(get(v),Region<-factor(Region,levels=OCEAN[[o]])))
    g<-ggplot(t,aes(x=depth))+geom_hline(yintercept=c(1,1.5,3,6,10,20),colour="grey80",linetype=3)+
      geom_ribbon(aes(ymin=q05,ymax=q95),fill="#74add1",alpha=0.3)+geom_ribbon(aes(ymin=q25,ymax=q75),fill="#4575b4",alpha=0.4)+
      geom_ribbon(data=ty,aes(ymin=typical_q05,ymax=typical_q95),fill="#d73027",alpha=0.35)+gline(0.7,data=ty,aes(y=typical_ratio),colour="#a50026")+
      geom_point(data=b,aes(y=q50),size=0.45,colour="black")+geom_point(data=b,aes(y=q05),size=0.3,colour="grey45")+geom_point(data=b,aes(y=q95),size=0.3,colour="grey45")+
      facet_wrap(~Region,ncol=3)+coord_flip()+scale_x_reverse()+scale_y_log10(breaks=c(0.3,1,1.5,3,6,10,20,50,100))+
      labs(x="Depth (m)",y="Chl / surface chl (log scale)",title=title,
        subtitle="red = typical cast with 90% credible band; blue = 50% and 90% of new casts; points = observed median (black), 5% / 95% (grey)")+theme_minimal(base_size=11)
    gsave(g,paste0(file,"_",o))}
}
plot_exc<-function(ex,obs,file,title,ks=c(1.5,3,6,10)) {   # P(chl / surface > k) with 90% credible bands vs observed share
  if(!have_gg)return(invisible())
  library(ggplot2)
  for(o in names(OCEAN)){t<-ex[ex$Region%in%OCEAN[[o]]&ex$threshold%in%ks,];b<-obs[obs$Region%in%OCEAN[[o]]&obs$threshold%in%ks,];if(!nrow(t))next
    t$k<-factor(paste0("> ",t$threshold,"x"),levels=paste0("> ",ks,"x"));b$k<-factor(paste0("> ",b$threshold,"x"),levels=levels(t$k))
    g<-ggplot(t,aes(x=depth))+geom_ribbon(aes(ymin=q05,ymax=q95,fill=k),alpha=0.3)+gline(0.7,aes(y=mean,colour=k))+geom_point(data=b,aes(y=prob,colour=k),size=0.5)+
      facet_wrap(~factor(Region,levels=OCEAN[[o]]),ncol=3)+coord_flip()+scale_x_reverse()+ylim(0,1)+
      labs(x="Depth (m)",y="Probability (new cast, new date)",fill=NULL,colour=NULL,title=title,subtitle="line = posterior mean, band = 90% credible interval, points = observed share")+theme_minimal(base_size=11)
    gsave(g,paste0(file,"_",o))}
}

# ---------------------------------------------------------------- collate (no data needed)
# Reads this run's results and, with COMPARE_DIRS, other runs' results folders (e.g. the 1 m run when collating the
# binned run). Fit ids are unique across runs (binned fits end in _b5gm, _b10mid, ...).
DIRS<-unique(c(OUT_DIR,Filter(nzchar,strsplit(env("COMPARE_DIRS","")," +")[[1]])))
rbf<-function(l){l<-Filter(Negate(is.null),l);if(!length(l))return(NULL);cn<-unique(unlist(lapply(l,names)))
  do.call(rbind,lapply(l,function(x){for(c in setdiff(cn,names(x)))x[[c]]<-NA;x[cn]}))}
rd<-function(p)rbf(lapply(DIRS,function(D){f<-list.files(file.path(D,"diag"),pattern=p,full.names=TRUE);if(!length(f))return(NULL)
  x<-rbf(lapply(f,read.csv,stringsAsFactors=FALSE,check.names=FALSE));x$dir<-D;x}))
if(MODE=="collate") {
  sf<-file.path(OUT_DIR,"collate_summary.txt");zz<-file(sf,"w");sink(zz,split=TRUE)
  cat("brms round 4 collate,",format(Sys.time(),"%Y-%m-%d %H:%M UTC",tz="UTC"),"\nresults folders:",DIRS,"\n")
  dg<-rd("_diagnostics\\.csv$");if(is.null(dg)){cat("no finished fits yet\n");sink();close(zz);quit(save="no")}
  if(is.null(dg$bin))dg$bin<-NA;if(is.null(dg$bin_how))dg$bin_how<-NA
  dg$bin[is.na(dg$bin)]<-1;dg$bin_how[is.na(dg$bin_how)|dg$bin<=1]<-"none"
  dg$setting<-ifelse(dg$bin<=1,"1 m",paste0(dg$bin," m ",ifelse(dg$bin_how=="gmean","mean","mid")))
  if(is.null(dg$ar_form))dg$ar_form<-NA;dg$ar_form[is.na(dg$ar_form)]<-"brms";dg$setting<-paste0(dg$setting,ifelse(dg$ar_form=="stat",", stationary AR",""))
  SET<-c("1 m",sort(setdiff(unique(dg$setting),"1 m")));dg$setting<-factor(dg$setting,levels=SET);multi<-length(SET)>1
  dg$cpu_hours<-round(dg$hours*dg$chains*dg$threads,1)
  FDIR<-setNames(dg$dir,dg$fit)
  cur<-function(f,s){D<-FDIR[f];if(is.na(D))return(NULL);p<-file.path(D,"curves",paste0(f,s));if(!file.exists(p))return(NULL);read.csv(p,stringsAsFactors=FALSE)}
  lab<-function(d)ifelse(d$frac>=100,sprintf("100%% (%d)",d$iter-d$warmup),sprintf("%d%%",d$frac))
  dg$label<-lab(dg);dg<-dg[order(dg$model,dg$setting,-dg$frac,dg$seed,dg$iter),]
  KEY<-c("fit","model","setting","label","frac","seed","iter","warmup","hours","cpu_hours")
  cat("\n== diagnostics (iter/warmup per chain; treedepth_hits of all sampling draws; max R-hat < 1.01 and ESS > 400 are the usual targets)\n")
  print(dg[,setdiff(names(dg),c("dir","bin","bin_how","label"))],row.names=FALSE)
  gp<-rd("_gap\\.csv$");pk<-rd("_peaks\\.csv$");pr<-rd("_params\\.csv$")
  for(D in DIRS){fails<-list.files(file.path(D,"diag"),pattern="_FAILED\\.txt$");if(length(fails)){cat("\n== FAILED post steps in",D,":\n");for(f in fails)cat(f,":",readLines(file.path(D,"diag",f)),"\n")}}
  # reference fit of a model: 1 m, all casts, longest run (else the longest all-cast fit in any setting)
  ref_of<-function(mo){d<-dg[dg$model==mo&dg$frac>=100,];if(!nrow(d))return(NA_character_);d1<-d[d$setting=="1 m",];if(nrow(d1))d<-d1;d$fit[which.max(d$iter)]}   # brms-form AR only ("1 m")
  REF<-vapply(unique(dg$model),ref_of,"")
  out<-list();fm<-function(x)sprintf("%.4f [%.4f, %.4f]",x[,1],x[,2],x[,3]);f3<-function(v)c(mean=mean(v),min=min(v),max=max(v))
  if(!is.null(gp)) {
    gp<-merge(gp[,c("fit","scope","set","cells","gap")],dg[,KEY],by="fit")
    w<-reshape(gp[gp$scope=="all cells",c(KEY,"set","gap")],idvar=KEY,timevar="set",direction="wide");names(w)<-sub("^gap\\.","gap_",names(w))
    for(sc in c("Pacific 20-60 m","Pacific 100-150 m","Red Sea 30-130 m")){x<-gp[gp$scope==sc&gp$set=="all",c("fit","gap")];names(x)[2]<-paste0("all_",gsub("[^A-Za-z0-9]+","_",sc));w<-merge(w,x,by="fit",all.x=TRUE)}
    if(is.null(w$gap_held))w$gap_held<-NA
    w<-w[order(w$model,w$setting,w$label,w$seed),];num<-sapply(w,is.numeric);w2<-w;w2[num]<-lapply(w2[num],function(v)round(v,4))
    cat("\n== yardstick (mean |pred - obs| of P(> 1.5 ... 6x) over Region x 1 m depth cells, always scored on the 1 m data; lower is better).\n   gap_train = the casts the fit used, gap_held = the casts it did not see (subsets only; fewer casts per cell, so noisier observed shares), gap_all = all 1080 casts\n")
    print(w2[,setdiff(names(w2),c("fit","frac","iter","warmup","cpu_hours"))],row.names=FALSE);write.csv(w,file.path(OUT_DIR,"yardstick_all_fits.csv"),row.names=FALSE);out$yard<-w
    a<-aggregate(cbind(gap_train,gap_all)~model+setting+label,w,f3)
    cat("\n== yardstick by model, setting and data amount (mean [min, max] over the subsets)\n");print(data.frame(model=a$model,setting=a$setting,data=a$label,gap_train=fm(a$gap_train),gap_all=fm(a$gap_all)),row.names=FALSE)
    if(any(is.finite(w$gap_held))){h<-aggregate(gap_held~model+setting+label,w,f3);cat("   left-out casts:\n");print(data.frame(model=h$model,setting=h$setting,data=h$label,gap_held=fm(h$gap_held)),row.names=FALSE)}
  }
  # Stability: each fit's all-cast P(> 1.5 ... 6x) and typical curve against the model's reference fit.
  st<-list()
  for(mo in names(REF)){rf<-REF[[mo]];ri<-cur(rf,"_insample.csv");rt<-cur(rf,"_own_typical.csv");if(is.null(ri)||is.null(rt))next;ri<-ri[ri$set=="all",]
    for(f in dg$fit[dg$model==mo]){a<-cur(f,"_insample.csv");t0<-cur(f,"_own_typical.csv");if(is.null(a)||is.null(t0))next
      a<-a[a$set=="all",];j<-merge(a,ri,by=c("Region","depth","threshold"));tj<-merge(t0,rt,by=c("Region","depth"))
      st[[f]]<-data.frame(fit=f,reference=rf,dP_mean=mean(abs(j$pred.x-j$pred.y)),dP_max=max(abs(j$pred.x-j$pred.y)),
        dtyp_pct_mean=100*mean(abs(tj$typical_ratio.x/tj$typical_ratio.y-1)),dtyp_pct_max=100*max(abs(tj$typical_ratio.x/tj$typical_ratio.y-1)))}}
  if(length(st)){st<-merge(do.call(rbind,st),dg[,KEY],by="fit");st<-st[order(st$model,st$setting,-st$frac,st$seed,st$iter),]
    s2<-st;num<-sapply(s2,is.numeric);s2[num]<-lapply(s2[num],function(v)round(v,4))
    cat("\n== stability against the model's reference fit (1 m, all casts, longest run): dP = |P(> 1.5 ... 6x) - reference| over Region x depth cells (all 1080 casts);\n   dtyp = |typical-cast ratio / reference - 1| in % (own distance)\n")
    print(s2[,c("model","setting","label","seed","reference","dP_mean","dP_max","dtyp_pct_mean","dtyp_pct_max")],row.names=FALSE);write.csv(st,file.path(OUT_DIR,"stability_all_fits.csv"),row.names=FALSE);out$stab<-st}
  if(multi) {   # binning: speed and cost against the 1 m twin (same model, data amount, subset and run length)
    b<-dg[,KEY];if(!is.null(out$yard))b<-merge(b,out$yard[,c("fit","gap_all")],by="fit",all.x=TRUE);if(!is.null(out$stab))b<-merge(b,out$stab[,c("fit","dP_mean")],by="fit",all.x=TRUE)
    one<-b[b$setting=="1 m",c("model","frac","seed","iter","hours")];names(one)[5]<-"hours_1m";b<-merge(b,one,by=c("model","frac","seed","iter"),all.x=TRUE);b$speedup<-b$hours_1m/b$hours
    a<-do.call(rbind,lapply(split(b,list(b$model,b$setting,b$label),drop=TRUE),function(x)data.frame(model=x$model[1],setting=x$setting[1],data=x$label[1],fits=nrow(x),
      hours=round(mean(x$hours),2),cpu_hours=round(mean(x$cpu_hours),1),speedup_vs_1m=round(mean(x$speedup,na.rm=TRUE),1),gap_all=round(mean(x$gap_all,na.rm=TRUE),4),dP_vs_1m_ref=round(mean(x$dP_mean,na.rm=TRUE),4))))
    a<-a[order(a$model,a$data,a$setting),];cat("\n== binning: wall hours per fit, CPU hours (hours x chains x threads), speed-up against the paired 1 m fit, yardstick on all casts,\n   and mean |P - P(1 m reference)| (means over the subsets)\n");print(a,row.names=FALSE)
    write.csv(b,file.path(OUT_DIR,"binning_all_fits.csv"),row.names=FALSE);out$bin<-b}
  if(!is.null(pk)) {
    pk<-merge(pk[,setdiff(names(pk),"dir")],dg[,KEY],by="fit");write.csv(pk,file.path(OUT_DIR,"peaks_all_fits.csv"),row.names=FALSE)
    for(cv in unique(pk$curve)){x<-pk[pk$curve==cv,]
      r<-x[x$fit%in%REF,];if(nrow(r)){
        cat(sprintf("\n== typical-cast DCM (%s), reference fits: peak ratio [90%% interval] @ depth; FWHM m; integrated excess (ratio - 1) x m over 10-150 m\n",cv))
        r$cell<-sprintf("%.2f [%.2f,%.2f] @%.0f m; %.0f m; %.0f",r$peak_ratio,r$peak_ratio_q05,r$peak_ratio_q95,r$peak_depth,r$fwhm,r$excess)
        print(reshape(r[,c("Region","model","cell")],idvar="Region",timevar="model",direction="wide"),row.names=FALSE)}
      a<-aggregate(peak_ratio~model+setting+label+Region,x,function(v)if(length(v)==1)sprintf("%.2f",v) else sprintf("%.2f-%.2f",min(v),max(v)))
      a$row<-paste(a$model,a$setting,a$label);cat(sprintf("   (%s) posterior-mean peak ratio of every fit group (range over the subsets):\n",cv))
      print(reshape(a[,c("row","Region","peak_ratio")],idvar="row",timevar="Region",direction="wide"),row.names=FALSE)}
  }
  if(!is.null(pr)){pr<-merge(pr[,setdiff(names(pr),"dir")],dg[,KEY],by="fit")
    k<-pr[grepl("^(sd_(date|ry)_f__|ar\\[1\\]|nu$)",pr$variable),];k$v<-sub("^sd_date_f__a10:","date SD ",sub("^sd_ry_f__a10$","Region x year SD",k$variable))
    w<-reshape(k[,c("fit","model","setting","label","seed","v","mean")],idvar=c("fit","model","setting","label","seed"),timevar="v",direction="wide");names(w)<-sub("^mean\\.","",names(w))
    w<-w[order(w$model,w$setting,w$label,w$seed),];num<-sapply(w,is.numeric);w[num]<-lapply(w[num],function(v)round(v,3))
    cat("\n== random-effect SDs and AR(1) coefficient (posterior means; brms-form binned fits: ar[1] is between neighbouring bins, per metre = ar^(1/bin width); stationary-AR fits: ar[1] is per metre)\n");print(w[,setdiff(names(w),"fit")],row.names=FALSE);write.csv(pr,file.path(OUT_DIR,"params_all_fits.csv"),row.names=FALSE)}
  if(have_gg&&!is.null(out$yard)) {
    library(ggplot2);w<-out$yard;fg<-if(multi)facet_grid(setting~model) else facet_wrap(~model,nrow=1);hh<-if(multi)3.2*length(SET)+1 else 5
    gc_<-grep("^gap_(train|held|all)$",names(w),value=TRUE)
    l<-reshape(w[,c("fit","model","setting","frac","label",gc_)],direction="long",varying=gc_,v.names="gap",timevar="set",times=sub("^gap_","",gc_));l<-l[is.finite(l$gap),]
    g<-ggplot(l,aes(x=frac,y=gap,colour=set,shape=label))+geom_point(size=2,position=position_dodge(width=4))+fg+
      scale_x_continuous(breaks=c(25,50,75,100))+labs(x="% of casts used for the fit",y="mean |pred - obs| P(> 1.5 ... 6x)",colour="casts scored",shape="data (iterations)",
        title="In-sample yardstick by data amount (scored on the 1 m data)",subtitle="train = casts the fit used; held = casts it did not see; all = all 1080 casts")+theme_minimal(base_size=11)
    gsave(g,"yardstick_by_fraction",w=14,h=hh)
    if(!is.null(out$stab)){g<-ggplot(out$stab,aes(x=frac,y=dP_mean,shape=label))+geom_point(size=2)+fg+scale_x_continuous(breaks=c(25,50,75,100))+
        labs(x="% of casts used for the fit",y="mean |P - P(reference)|",title="Stability of P(> 1.5 ... 6x) against the 1 m all-cast reference fit",shape="data (iterations)")+theme_minimal(base_size=11)
      gsave(g,"stability_by_fraction",w=14,h=hh)}
    if(multi&&!is.null(out$bin)){b<-out$bin
      g<-ggplot(b,aes(x=frac,y=hours,colour=setting))+geom_point(size=2,position=position_dodge(width=5))+facet_wrap(~model,nrow=1)+scale_y_log10()+scale_x_continuous(breaks=c(25,50,75,100))+
        labs(x="% of casts used for the fit",y="wall hours per fit (log scale)",colour="rows fitted",title="Fit time by binning and data amount")+theme_minimal(base_size=11)
      gsave(g,"binning_hours",w=14,h=5)
      if(any(is.finite(b$dP_mean))){g<-ggplot(b[is.finite(b$dP_mean),],aes(x=cpu_hours,y=dP_mean,colour=setting,shape=label))+geom_point(size=2)+facet_wrap(~model,nrow=1)+scale_x_log10()+
        labs(x="CPU hours per fit (log scale)",y="mean |P - P(1 m reference)|",colour="rows fitted",shape="data (iterations)",title="What binning buys and costs: compute against change from the 1 m reference fit")+theme_minimal(base_size=11)
        gsave(g,"binning_tradeoff",w=14,h=5)}}
    ty<-list();for(f in dg$fit){x<-cur(f,"_own_typical.csv");if(!is.null(x)){x$fit<-f;ty[[f]]<-x}}
    if(length(ty)){ty<-merge(do.call(rbind,ty),dg[,KEY],by="fit")
      for(mo in unique(ty$model))for(o in names(OCEAN)){x<-ty[ty$model==mo&ty$setting=="1 m"&ty$Region%in%OCEAN[[o]],];if(!nrow(x))next;x$Region<-factor(x$Region,levels=OCEAN[[o]])
        g<-ggplot(x,aes(x=depth,y=typical_ratio,group=fit,colour=label))+gline(0.5)+facet_wrap(~Region,ncol=3)+coord_flip()+scale_x_reverse()+scale_y_log10()+
          labs(x="Depth (m)",y="Typical-cast chl / surface (log scale)",colour="data (iterations)",title=paste0(mo,": typical-cast curves of every 1 m fit (own distance)"),subtitle="one line per fit; subsets = random cast samples")+theme_minimal(base_size=11)
        gsave(g,paste0("typical_fits_",mo,"_",o))}
      if(multi)for(mo in unique(ty$model))for(o in names(OCEAN)){x<-ty[ty$model==mo&ty$frac>=100&ty$Region%in%OCEAN[[o]],];if(!nrow(x))next;x$Region<-factor(x$Region,levels=OCEAN[[o]])
        g<-ggplot(x,aes(x=depth,y=typical_ratio,group=fit,colour=setting,linetype=label))+gline(0.5)+facet_wrap(~Region,ncol=3)+coord_flip()+scale_x_reverse()+scale_y_log10()+
          labs(x="Depth (m)",y="Typical-cast chl / surface (log scale)",colour="rows fitted",linetype="iterations",title=paste0(mo,": typical-cast curves, all-cast fits, 1 m vs binned"))+theme_minimal(base_size=11)
        gsave(g,paste0("typical_bins_",mo,"_",o))}
      r<-ty[ty$fit%in%REF,]
      for(o in names(OCEAN)){x<-r[r$Region%in%OCEAN[[o]],];if(!nrow(x))next;x$Region<-factor(x$Region,levels=OCEAN[[o]])
        g<-ggplot(x,aes(x=depth,colour=model,fill=model))+geom_ribbon(aes(ymin=typical_q05,ymax=typical_q95),alpha=0.12,colour=NA)+gline(0.7,aes(y=typical_ratio))+facet_wrap(~Region,ncol=3)+coord_flip()+scale_x_reverse()+scale_y_log10()+
          labs(x="Depth (m)",y="Typical-cast chl / surface (log scale)",title="Typical-cast curves, reference fit of each model (own distance, 90% bands)")+theme_minimal(base_size=11)
        gsave(g,paste0("typical_models_",o))}}
    ins<-list();for(f in REF){x<-cur(f,"_insample.csv");if(!is.null(x)){x$model<-dg$model[dg$fit==f];ins[[f]]<-x[x$set=="all",]}}
    if(length(ins)){ins<-do.call(rbind,ins)
      for(k in c(1.5,3,6))for(o in names(OCEAN)){x<-ins[ins$threshold==k&ins$Region%in%OCEAN[[o]],];if(!nrow(x))next;x$Region<-factor(x$Region,levels=OCEAN[[o]]);b<-x[x$model==x$model[1],]
        g<-ggplot(x,aes(x=depth))+gline(0.6,aes(y=pred,colour=model))+geom_point(data=b,aes(y=obs),size=0.5)+facet_wrap(~Region,ncol=3)+coord_flip()+scale_x_reverse()+ylim(0,1)+
          labs(x="Depth (m)",y=sprintf("P(chl / surface > %gx)",k),title=sprintf("In-sample P(> %gx), reference fits (new cast, new date, own dT and distance), all casts",k),subtitle="points = observed share")+theme_minimal(base_size=11)
        gsave(g,sprintf("insample_P%g_%s",k,o))}}
    if(multi){bi<-list();for(f in dg$fit[dg$frac>=100]){x<-cur(f,"_insample.csv");if(!is.null(x)){x<-x[x$set=="all"&x$threshold==1.5,];x$fit<-f;bi[[f]]<-x}}
      if(length(bi)){bi<-merge(do.call(rbind,bi),dg[,KEY],by="fit")
        for(mo in unique(bi$model))for(o in names(OCEAN)){x<-bi[bi$model==mo&bi$Region%in%OCEAN[[o]],];if(!nrow(x))next;x$Region<-factor(x$Region,levels=OCEAN[[o]]);b<-x[x$fit==x$fit[1],]
          g<-ggplot(x,aes(x=depth))+gline(0.5,aes(y=pred,colour=setting,linetype=label,group=fit))+geom_point(data=b,aes(y=obs),size=0.5)+facet_wrap(~Region,ncol=3)+coord_flip()+scale_x_reverse()+ylim(0,1)+
            labs(x="Depth (m)",y="P(chl / surface > 1.5x)",colour="rows fitted",linetype="iterations",title=paste0(mo,": in-sample P(> 1.5x), all-cast fits, 1 m vs binned"),subtitle="points = observed share (1 m data)")+theme_minimal(base_size=11)
          gsave(g,sprintf("insample_bins_P1.5_%s_%s",mo,o))}}}
  }
  # Leave-one-cast-out PSIS-LOO (MODE=loo): only fits to the same casts and rows are comparable
  lo<-rd("_loo\\.csv$")
  if(!is.null(lo)) {
    lo<-merge(lo[,c("fit","casts","rows","draws","elpd_loo","se_elpd_loo","p_loo","looic","k_ok","k_bad","k_very_bad","minutes")],dg[,setdiff(KEY,c("hours","cpu_hours"))],by="fit")
    lo<-lo[order(lo$frac,lo$seed,-lo$elpd_loo),];write.csv(lo,file.path(OUT_DIR,"loo_all_fits.csv"),row.names=FALSE)
    cat("\n== leave-one-cast-out PSIS-LOO (1 m fits; unit = one cast, joint AR(1) density of its rows; higher elpd_loo is better;\n   only fits to the same casts are comparable; k_bad / k_very_bad = casts with Pareto k 0.7-1 / > 1, where PSIS is unreliable)\n")
    print(lo[,c("model","label","seed","casts","draws","elpd_loo","se_elpd_loo","p_loo","looic","k_ok","k_bad","k_very_bad")],row.names=FALSE)
    rg<-list()
    for(g in split(lo,paste(lo$frac,lo$seed))){L<-list();P<-list()
      for(f in g$fit){q<-file.path(FDIR[f],"loo",paste0(f,"_loo.rds"));w<-file.path(FDIR[f],"loo",paste0(f,"_loo_pointwise.csv"))
        if(file.exists(q)&&file.exists(w)){L[[f]]<-readRDS(q);P[[f]]<-read.csv(w,stringsAsFactors=FALSE)}}
      if(length(L)<2)next
      cat(sprintf("\n   loo_compare, %s (elpd_diff against the best fit; |elpd_diff| > ~2 x se_diff is a clear difference):\n",if(g$frac[1]>=100)"all casts" else sprintf("%d%% of casts, subset %d",g$frac[1],g$seed[1])))
      cmp<-loo::loo_compare(L);print(cmp[,c("elpd_diff","se_diff","elpd_loo","p_loo")],digits=4);best<-rownames(cmp)[1]
      r<-do.call(rbind,lapply(names(P),function(f){a<-aggregate(elpd_loo~Region,P[[f]],sum);b<-aggregate(elpd_loo~Region,P[[best]],sum)
        data.frame(group=if(g$frac[1]>=100)"all casts" else sprintf("%d%% s%d",g$frac[1],g$seed[1]),fit=f,Region=a$Region,elpd_diff=round(a$elpd_loo-b$elpd_loo[match(a$Region,b$Region)],1))}))
      cat("   elpd_diff against",best,"by Region (sum over the Region's casts):\n");print(reshape(r[,c("fit","Region","elpd_diff")],idvar="fit",timevar="Region",direction="wide"),row.names=FALSE)
      rg[[length(rg)+1]]<-r}
    if(length(rg))write.csv(do.call(rbind,rg),file.path(OUT_DIR,"loo_region_all_fits.csv"),row.names=FALSE)
  }
  sink();close(zz)
  zf<-file.path(OUT_DIR,"brms4_summary.zip");old<-setwd(OUT_DIR);on.exit(setwd(old))
  fl<-c(basename(sf),list.files(".",pattern="_all_fits\\.csv$"),file.path("plots",list.files("plots",pattern="\\.png$")))
  if(file.exists(basename(zf)))file.remove(basename(zf));utils::zip(basename(zf),fl,flags="-q9");setwd(old)
  cat("summary:",sf,"\nzip:",zf,"\n");quit(save="no")
}

# ---------------------------------------------------------------- data
suppressPackageStartupMessages({library(brms);library(posterior)})
if(!MODEL%in%names(MODELS))stop("unknown MODEL ",MODEL)
m<-MODELS[[MODEL]]
tt<-env_table(CTD_INPUT);if(is.null(tt))stop("needs the raw CTD csv: set CTD_INPUT")
all<-add_env(features(read_set(POOL)),tt,POOL);all<-all[is.finite(all$dT),,drop=FALSE]
regs<-sort(unique(as.character(all$Region)));oce<-sort(unique(as.character(all$Ocean)))
if(length(regs)!=8)stop("expected 8 Regions, found ",length(regs),": ",paste(regs,collapse=", "))
cr<-unique(all[,c("cast_g","Region")]);cr$year<-substr(as.character(all$date[match(cr$cast_g,all$cast_g)]),1,4)
if(MODE=="subsets") {   # random cast subsets, stratified by Region (the same files are used by every model)
  dir.create(SUB_DIR,recursive=TRUE,showWarnings=FALSE);fr<-as.integer(strsplit(env("FRACS","25 50 75")," +")[[1]]);se<-as.integer(strsplit(env("SEEDS","1 2 3")," +")[[1]])
  say(sprintf("pool %s: %d rows, %d casts, %d dates",POOL,nrow(all),nrow(cr),length(unique(all$date_g))))
  tab<-table(cr$Region);rows<-list(all=as.integer(tab))
  for(f in fr)for(s in se){set.seed(100000+1000*f+s)
    keep<-unlist(lapply(split(cr$cast_g,cr$Region),function(x)sample(x,max(2,round(f/100*length(x))))))
    writeLines(sort(keep),file.path(SUB_DIR,sprintf("f%d_s%d.txt",f,s)));rows[[sprintf("%d%% s%d",f,s)]]<-as.integer(table(factor(cr$Region[cr$cast_g%in%keep],levels=names(tab))))
    y<-table(factor(paste(cr$Region,cr$year)[cr$cast_g%in%keep],levels=sort(unique(paste(cr$Region,cr$year)))));if(any(y==0))say(sprintf("   note: %d%% s%d has no cast in %s (its Region x year offset is then new for those casts)",f,s,paste(names(y)[y==0],collapse=", ")))}
  cat("casts per Region in each subset:\n");print(data.frame(Region=names(tab),do.call(cbind,rows),check.names=FALSE),row.names=FALSE)
  cat("casts by Region x year (pool):\n");print(table(cr$Region,cr$year))
  dd<-tapply(all$dist,all$cast_g,function(x)x[1]);cat("casts within 2 km / 5 km of shore (pool):\n");print(rbind(within2=tapply(dd[cr$cast_g]<=2,cr$Region,sum),within5=tapply(dd[cr$cast_g]<=5,cr$Region,sum)))
  say("subsets written to",SUB_DIR);quit(save="no")
}
sub<-if(FRAC>=100)unique(all$cast_g) else {p<-file.path(SUB_DIR,sprintf("f%d_s%d.txt",FRAC,SEED));if(!file.exists(p))stop("missing subset file ",p);readLines(p)}
all$set<-ifelse(all$cast_g%in%sub,"train","held")
nsub<-as.integer(env("SUBSAMPLE_CASTS","0"))
if(nsub>0){keep<-unlist(tapply(as.character(all$cast_g),all$Region,function(x)head(unique(x),nsub)));all<-all[all$cast_g%in%keep,,drop=FALSE];say("SMOKE TEST: pool cut to",nsub,"casts per region")}
train<-prep(bin_pool(all[all$set=="train",,drop=FALSE],BIN,BIN_HOW),regs,oce);pool<-prep(all,regs,oce)
if(BIN>1)say(sprintf("training rows binned: %d m bins, %s (%s); scores and curves use every 1 m row of the pool",BIN,BIN_HOW,if(BIN_HOW=="mid")"the 1 m row at each bin centre" else "mean log ratio of each bin's rows"))
say(sprintf("brms round 4: %s (%s) | fit %s | %d%% of casts%s | family %s",MODEL,m$what,FIT_ID,FRAC,if(FRAC<100)sprintf(" (subset %d)",SEED) else "",m$family))
say(sprintf("training (%s): %d rows, %d casts, %d dates, %d Region x year levels; left out: %d casts",if(BIN>1)sprintf("%d m bins, %s",BIN,BIN_HOW) else "every 1 m row",nrow(train),nlevels(train$cast_f),nlevels(train$date_f),nlevels(train$ry_f),length(unique(pool$cast_g[pool$set=="held"]))))
say(sprintf("depth gaps inside casts: %d of %d steps are not 1 m",sum(diff(train$depth)!=1&train$pos[-1]>1),sum(train$pos>1)))
form<-make_formula(m);pri<-make_prior(P_C)
if(env("DRY","0")=="1") {
  for(id in names(MODELS)){mm<-MODELS[[id]];code<-brms::make_stancode(make_formula(mm),data=train,family=family_of(mm),prior=pri)
    tc<-thread_ar_code(brms::make_stancode(make_formula(mm,ar=FALSE),data=train,family=family_of(mm),prior=pri,threads=threading(2)),code)
    cd<-cast_data(train$cast_f);say(sprintf("Stan code OK: %-6s brms %4d lines, threaded AR(1) %4d lines (reduce_sum over %d casts) | %s",id,length(strsplit(code,"\n")[[1]]),length(strsplit(tc,"\n")[[1]]),cd$Ncast,mm$what))}
  print(form);print(pri)
  for(p in c("cmdstanr","ggplot2"))say(p,"installed:",requireNamespace(p,quietly=TRUE))
  if(requireNamespace("cmdstanr",quietly=TRUE)){if(nzchar(env("CMDSTAN","")))cmdstanr::set_cmdstan_path(env("CMDSTAN",""));say("CmdStan",as.character(cmdstanr::cmdstan_version()))}
  say("brms",as.character(utils::packageVersion("brms")));say("DRY run OK");quit(save="no")
}
meta<-data.frame(fit=FIT_ID,model=MODEL,frac=FRAC,seed=SEED,iter=as.integer(env("ITER","2000")),warmup=as.integer(env("WARMUP","1000")),bin=BIN,bin_how=if(BIN>1)BIN_HOW else "none",ar_form=AR_FORM,stringsAsFactors=FALSE)

# ---------------------------------------------------------------- fit
fit_file<-file.path(OUT_DIR,"fits",paste0(FIT_ID,".rds"))
# sampler diagnostics, key parameters (written after a fit and after a rescue)
write_fit_diag<-function(fit,secs,threads,chains,ctrl) {
  np<-nuts_params(fit);sm<-posterior::summarise_draws(posterior::as_draws_array(fit),"mean",~quantile(.x,c(.05,.95)),"rhat","ess_bulk","ess_tail")
  dg<-cbind(meta,threads=threads,chains=chains,hours=round(secs/3600,2),rows=nrow(train),casts=nlevels(train$cast_f),
    max_rhat=round(max(sm$rhat[!grepl("^(lp__|lprior|r_|z_|zs_|Intercept|err)",sm$variable)],na.rm=TRUE),4),
    min_ess_bulk=round(min(sm$ess_bulk[!grepl("^(lp__|lprior|r_|z_|zs_|Intercept|err)",sm$variable)],na.rm=TRUE)),min_ess_tail=round(min(sm$ess_tail[!grepl("^(lp__|lprior|r_|z_|zs_|Intercept|err)",sm$variable)],na.rm=TRUE)),
    divergences=sum(np$Value[np$Parameter=="divergent__"]),treedepth_hits=sum(np$Value[np$Parameter=="treedepth__"]>=ctrl$max_treedepth),
    mean_treedepth=round(mean(np$Value[np$Parameter=="treedepth__"]),2),mean_leapfrog=round(mean(np$Value[np$Parameter=="n_leapfrog__"])),mean_stepsize=signif(mean(np$Value[np$Parameter=="stepsize__"]),3))
  write.csv(dg,file.path(OUT_DIR,"diag",paste0(FIT_ID,"_diagnostics.csv")),row.names=FALSE);print(dg,row.names=FALSE)
  key<-sm[grepl("^(sd_|sds_|ar\\[1\\]$|nu$|b_Intercept$|b_sigma_Intercept$)",sm$variable),];names(key)[3:4]<-c("q05","q95")
  write.csv(cbind(fit=FIT_ID,as.data.frame(key)),file.path(OUT_DIR,"diag",paste0(FIT_ID,"_params.csv")),row.names=FALSE)
  print(as.data.frame(key[grepl("^(sd_|ar|nu)",key$variable),]),digits=3)
  rm(sm,np);invisible(gc())
}
# ---------------------------------------------------------------- leave-one-cast-out PSIS-LOO (MODE=loo)
# Rows inside a cast are AR(1)-correlated, so the unit left out is a whole cast: its log-likelihood is the joint
# density of all its rows = sum of brms's row-wise conditional AR(1) log-likelihoods (brms form; checked against a
# hand computation). The date offsets stay as fitted (other casts share each date). Writes diag/<fit>_loo.csv,
# loo/<fit>_loo.rds (loo object) and loo/<fit>_loo_pointwise.csv (elpd, p_loo and Pareto k per cast).
if(MODE=="loo") {
  if(BIN>1||AR_FORM=="stat")stop("MODE=loo is implemented for 1 m fits with brms's AR form only")
  fit<-readRDS(fit_file);t1<-proc.time()[["elapsed"]];dir.create(file.path(OUT_DIR,"loo"),showWarnings=FALSE)
  cast<-factor(fit$data$cast_f);nd<-ndraws(fit);nch<-nchains(fit);ch<-as.integer(env("LOO_CHUNK","100"))
  say(sprintf("LOO: %d casts, %d rows, %d draws (%d chains); unit left out = one cast (joint AR(1) density of its rows)",nlevels(cast),nrow(fit$data),nd,nch))
  llc<-matrix(NA_real_,nd,nlevels(cast),dimnames=list(NULL,levels(cast)))
  cores<-max(1L,as.integer(env("LOO_CORES",env("SLURM_CPUS_PER_TASK","1"))));chunks<-split(seq_len(nd),ceiling(seq_len(nd)/ch))
  one<-function(i){ll<-log_lik(fit,draw_ids=i);x<-t(rowsum(t(ll),cast,reorder=TRUE));rm(ll);invisible(gc());x}
  res<-if(cores>1)parallel::mclapply(chunks,one,mc.cores=cores,mc.preschedule=FALSE) else lapply(chunks,one)
  bad<-vapply(res,function(x)!is.matrix(x),TRUE);if(any(bad))stop("log_lik failed in ",sum(bad)," chunks: ",paste(unique(vapply(res[bad],function(x)paste(as.character(x),collapse=" "),"")),collapse=" | "))
  for(j in seq_along(chunks))llc[chunks[[j]],]<-res[[j]];rm(res);invisible(gc())
  if(any(!is.finite(llc)))stop("non-finite cast log-likelihoods")
  r_eff<-loo::relative_eff(exp(sweep(llc,2,apply(llc,2,max))),chain_id=rep(seq_len(nch),each=nd%/%nch))
  lo<-loo::loo(llc,r_eff=r_eff,cores=1);k<-lo$diagnostics$pareto_k;e<-lo$estimates
  reg<-tapply(as.character(fit$data$Region),cast,function(x)x[1])
  pw<-data.frame(fit=FIT_ID,cast=levels(cast),Region=as.character(reg[levels(cast)]),rows=as.integer(table(cast)),
    elpd_loo=lo$pointwise[,"elpd_loo"],p_loo=lo$pointwise[,"p_loo"],pareto_k=k)
  write.csv(pw,file.path(OUT_DIR,"loo",paste0(FIT_ID,"_loo_pointwise.csv")),row.names=FALSE)
  saveRDS(lo,file.path(OUT_DIR,"loo",paste0(FIT_ID,"_loo.rds")))
  sm<-cbind(meta,casts=nlevels(cast),rows=nrow(fit$data),draws=nd,elpd_loo=round(e["elpd_loo",1],1),se_elpd_loo=round(e["elpd_loo",2],1),
    p_loo=round(e["p_loo",1],1),looic=round(e["looic",1],1),k_ok=sum(k<=0.7),k_bad=sum(k>0.7&k<=1),k_very_bad=sum(k>1),minutes=round((proc.time()[["elapsed"]]-t1)/60,1))
  write.csv(sm,file.path(OUT_DIR,"diag",paste0(FIT_ID,"_loo.csv")),row.names=FALSE)
  print(lo);print(aggregate(cbind(elpd_loo,p_loo)~Region,pw,sum))
  say(sprintf("LOO done in %.1f min: elpd_loo %.1f (se %.1f), p_loo %.1f, Pareto k > 0.7 for %d of %d casts",sm$minutes,e["elpd_loo",1],e["elpd_loo",2],e["p_loo",1],sum(k>0.7),length(k)))
  quit(save="no")
}
if(MODE=="fit") {
  if(file.exists(fit_file))stop("fit exists: ",fit_file," (use MODE=post)")
  backend<-env("BACKEND","cmdstanr");threads<-as.integer(env("THREADS","4"));chains<-as.integer(env("CHAINS","4"))
  if(backend=="cmdstanr"&&nzchar(env("CMDSTAN","")))cmdstanr::set_cmdstan_path(env("CMDSTAN",""))
  capture.output(print(form),pri,file=file.path(OUT_DIR,"diag",paste0(FIT_ID,"_model.txt")))
  csvdir<-file.path(OUT_DIR,"fits",paste0(FIT_ID,"_csv"));dir.create(csvdir,showWarnings=FALSE)
  ctrl<-list(adapt_delta=as.numeric(env("ADAPT_DELTA","0.95")),max_treedepth=as.integer(env("TREEDEPTH","12")))
  say(sprintf("fit %s: %d chains x %d threads (threaded AR(1) code, %s form), %d warm-up + %d sampling iterations per chain",FIT_ID,chains,threads,if(AR_FORM=="stat")"stationary" else "brms",meta$warmup,meta$iter-meta$warmup))
  t0<-proc.time()[["elapsed"]]
  fit<-fit_threaded_ar(form,make_formula(m,ar=FALSE),train,family_of(m),pri,threads,chains,meta$iter,meta$warmup,ctrl,csvdir,backend=backend,seed=1234+SEED)
  secs<-proc.time()[["elapsed"]]-t0
  invisible(posterior::as_draws_array(fit));saveRDS(fit,fit_file)
  say(sprintf("fitted in %.2f h; saved %s",secs/3600,fit_file))
  write_fit_diag(fit,secs,threads,chains,ctrl)
} else if(MODE=="rescue") {
  # A fit stopped by the time limit after warm-up: CmdStan has already written each chain's post-warm-up draws to
  # fits/<fit>_csv/. Keep chains with at least RESCUE_MIN_DRAWS complete draws, cut them to the same length (the
  # last, possibly half-written line is always dropped), store copies in fits/<fit>_csv/rescued/ with num_samples
  # set to that length, read them like a finished fit, then run the post step as usual.
  if(file.exists(fit_file))stop("fit exists: ",fit_file," (use MODE=post)")
  threads<-as.integer(env("THREADS","4"));chains<-as.integer(env("CHAINS","4"))
  ctrl<-list(adapt_delta=as.numeric(env("ADAPT_DELTA","0.95")),max_treedepth=as.integer(env("TREEDEPTH","12")))
  csvdir<-file.path(OUT_DIR,"fits",paste0(FIT_ID,"_csv"));fs<-list.files(csvdir,pattern="\\.csv$",full.names=TRUE)
  if(!length(fs))stop("no CmdStan CSV files in ",csvdir)
  fs<-fs[order(file.mtime(fs),decreasing=TRUE)][seq_len(min(length(fs),chains))]   # the newest run's chain files
  parts<-lapply(fs,function(f){l<-readLines(f,warn=FALSE);h<-which(!startsWith(l,"#"));if(length(h)<2)return(list(l=l,dl=integer(0)))
    nc<-length(strsplit(l[h[1]],",",fixed=TRUE)[[1]]);dl<-h[-1];dl<-dl[lengths(strsplit(l[dl],",",fixed=TRUE))==nc];list(l=l,dl=head(dl,-1))})
  n<-vapply(parts,function(p)length(p$dl),0L);kmin<-as.integer(env("RESCUE_MIN_DRAWS","50"));ok<-n>=kmin
  say(sprintf("rescue %s: complete post-warm-up draws per chain file: %s",FIT_ID,paste(n,collapse=", ")))
  if(!any(ok))stop(sprintf("no chain has %d post-warm-up draws yet (warm-up not finished?)",kmin))
  k<-min(n[ok]);rd0<-file.path(csvdir,"rescued");dir.create(rd0,showWarnings=FALSE);rf<-file.path(rd0,basename(fs[ok]))
  for(j in seq_along(rf)){p<-parts[ok][[j]];l<-p$l[seq_len(p$dl[k])];h<-grepl("^#\\s*num_samples = ",l);l[h]<-sub("= [0-9]+","= ",l[h]);l[h]<-paste0(l[h],k);writeLines(l,rf[j])}
  say(sprintf("rescue: %d of %d chains kept, %d draws each (planned %d); copies in %s",sum(ok),length(fs),k,meta$iter-meta$warmup,rd0))
  meta$iter<-meta$warmup+k
  sv<-tryCatch(cmdstanr::read_cmdstan_csv(rf,variables="",sampler_diagnostics="")$metadata$stan_variables,error=function(e)NULL)
  fit<-csv_to_brmsfit(rf,form,train,family_of(m),pri,stan_vars=if(is.null(sv))NULL else setdiff(sv,"zda"))
  sf<-file.path(csvdir,"threaded_ar.stan");secs<-if(file.exists(sf))as.numeric(difftime(max(file.mtime(fs)),file.mtime(sf),units="secs")) else NA_real_
  invisible(posterior::as_draws_array(fit));saveRDS(fit,fit_file)
  say(sprintf("rescued fit saved %s (sampling ran %.1f h)",fit_file,secs/3600))
  write_fit_diag(fit,secs,threads,sum(ok),ctrl)
} else fit<-readRDS(fit_file)

# ---------------------------------------------------------------- post: yardstick and typical curves
r<-tryCatch({
  t1<-proc.time()[["elapsed"]]
  nc<-as.integer(env("CURVE_DRAWS","400"));set.seed(7);cids<-sort(sample(ndraws(fit),min(nc,ndraws(fit))))
  say("post:",nrow(pool),"rows,",length(unique(pool$cast_g)),"casts,",length(cids),"draws x",NREP,"simulated profiles per cast")
  # 1. yardstick: each cast at its own dT and distance, new cast on a new date, Region x year effect kept (RR-YR)
  cy<-curve_draws(fit,m,pool,cids,yr="known",set="set",want_q=FALSE);g<-cy$grid;S<-length(cids)
  ka<-paste(g$Region,g$depth,sep="\r");GA<-sort(unique(ka));ga<-match(ka,GA);wa<-as.numeric(rowsum(g$casts,ga,reorder=TRUE))
  obs_of<-function(d,k){a<-tapply(d$ratio>k,paste(d$Region,d$depth,sep="\r"),mean);a}
  ins<-list()
  for(j in seq_along(K6)){k<-KGRID[K6[j]];A<-cy$exc[,,K6[j]]
    for(s in unique(g$set)){i<-which(g$set==s);o<-obs_of(pool[pool$set==s,],k)
      ins[[length(ins)+1]]<-data.frame(Region=g$Region[i],depth=g$depth[i],set=s,threshold=k,casts=g$casts[i],pred=colMeans(A[,i,drop=FALSE]),
        q05=apply(A[,i,drop=FALSE],2,quantile,.05),q95=apply(A[,i,drop=FALSE],2,quantile,.95),obs=as.numeric(o[paste(g$Region[i],g$depth[i],sep="\r")]))}
    if(length(unique(g$set))>1){Aw<-t(rowsum(t(A*rep(g$casts,each=S)),ga,reorder=TRUE))/rep(wa,each=S);kk<-do.call(rbind,strsplit(GA,"\r"));o<-obs_of(pool,k)
      ins[[length(ins)+1]]<-data.frame(Region=kk[,1],depth=as.numeric(kk[,2]),set="all",threshold=k,casts=wa,pred=colMeans(Aw),q05=apply(Aw,2,quantile,.05),q95=apply(Aw,2,quantile,.95),obs=as.numeric(o[GA]))}}
  ins<-do.call(rbind,ins);if(!any(ins$set=="all")){x<-ins[ins$set=="train",];x$set<-"all";ins<-rbind(ins,x)}
  write.csv(ins,file.path(OUT_DIR,"curves",paste0(FIT_ID,"_insample.csv")),row.names=FALSE)
  pac<-!ins$Region%in%OCEAN$redsea
  scopes<-list("all cells"=rep(TRUE,nrow(ins)),"Pacific 20-60 m"=pac&ins$depth>=20&ins$depth<=60,"Pacific 100-150 m"=pac&ins$depth>=100,"Red Sea 30-130 m"=!pac&ins$depth>=30&ins$depth<=130)
  for(r0 in regs)scopes[[r0]]<-ins$Region==r0
  gp<-do.call(rbind,lapply(names(scopes),function(sc)do.call(rbind,lapply(unique(ins$set),function(s){i<-scopes[[sc]]&ins$set==s&is.finite(ins$obs)
    data.frame(scope=sc,set=s,cells=sum(i)/length(K6),gap=mean(abs(ins$pred[i]-ins$obs[i])))}))))
  gp<-cbind(meta,gp);write.csv(gp,file.path(OUT_DIR,"diag",paste0(FIT_ID,"_gap.csv")),row.names=FALSE)
  say("yardstick (mean |pred - obs| P(> 1.5 ... 6x)):",paste(sprintf("%s %.4f",gp$set[gp$scope=="all cells"],gp$gap[gp$scope=="all cells"]),collapse=", "))
  rm(cy);invisible(gc())
  # 2. typical curves: new date (and new year for RR-YR), all casts, at own distance and at NEAR km
  save_d<-env("SAVE_DRAWS","0")=="1";dr<-list();pks<-list()
  ob<-obs_quant(pool);oe<-ins[ins$set=="all",c("Region","depth","threshold")];oe$prob<-ins$obs[ins$set=="all"]
  for(km in c(NA,NEAR)) {
    lab<-if(is.na(km))"own" else sprintf("near%gkm",km);pn<-pool;if(!is.na(km)){pn$ldist<-log10(km);pn$dist<-km;pn<-prep(pn,regs,oce)}
    cd<-curve_draws(fit,m,pn,cids,yr="new",want_q=TRUE);cs<-curve_csv(cd,paste0(FIT_ID,"_",lab));pks[[lab]]<-peak_tab(cd,lab)
    if(save_d)dr[[lab]]<-cd
    if(FRAC>=100&&as.integer(env("PLOTS","1"))==1){ttl<-if(is.na(km))"casts at their own distance" else sprintf("every cast at %g km from shore",km)
      plot_dist(cs,ob,paste0(FIT_ID,"_distribution_",lab),paste0(FIT_ID,": chl / surface by depth, new date, ",ttl))
      plot_exc(cs$ex,oe,paste0(FIT_ID,"_exceedance_",lab),paste0(FIT_ID,": P(chl / surface > k), new date, ",ttl))}
    say(sprintf("typical (%s): %s",lab,paste(sprintf("%s %.2fx@%.0f",pks[[lab]]$Region,pks[[lab]]$peak_ratio,pks[[lab]]$peak_depth),collapse=", ")))
  }
  pk<-do.call(rbind,pks);write.csv(pk,file.path(OUT_DIR,"diag",paste0(FIT_ID,"_peaks.csv")),row.names=FALSE)
  if(save_d)saveRDS(c(dr,list(model=MODEL,fit=FIT_ID,what=m$what,near_km=NEAR)),file.path(OUT_DIR,"curves",paste0(FIT_ID,"_draws.rds")))
  say(sprintf("post done in %.1f min",(proc.time()[["elapsed"]]-t1)/60))
  TRUE},error=function(e){say("POST FAILED:",conditionMessage(e));writeLines(conditionMessage(e),file.path(OUT_DIR,"diag",paste0(FIT_ID,"_FAILED.txt")));FALSE})
if(isTRUE(r)){ff<-file.path(OUT_DIR,"diag",paste0(FIT_ID,"_FAILED.txt"));if(file.exists(ff))file.remove(ff)}
say(if(isTRUE(r))"done" else "fit saved but the post step failed: fix the script and rerun with MODE=post")
