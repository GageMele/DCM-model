
# ---------------------------------------------------------------- plots
OCEAN<-list(pacific=c("Samoa","Mariana","Equatorial","NWHI","Hawiian"),redsea=c("North RS","Central RS","South RS"))
have_gg<-requireNamespace("ggplot2",quietly=TRUE)
LW<-if(have_gg&&utils::packageVersion("ggplot2")>="3.4.0")"linewidth" else "size"
gline<-function(width,...){a<-list(...);a[[LW]]<-width;do.call(ggplot2::geom_line,a)}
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
    ggsave(file.path(OUT_DIR,"plots",paste0(file,"_",o,".png")),g,width=11.8,height=8.5,dpi=110,bg="white")}
}
plot_exc<-function(cs,obs,file,title,ks=c(1.5,3,6,10)) {   # P(chl / surface > k) with 90% credible bands
  if(!have_gg)return(invisible())
  library(ggplot2)
  for(o in names(OCEAN)){t<-cs$ex[cs$ex$Region%in%OCEAN[[o]]&cs$ex$threshold%in%ks,];b<-obs[obs$Region%in%OCEAN[[o]]&obs$threshold%in%ks,];if(!nrow(t))next
    t$k<-factor(paste0("> ",t$threshold,"x"),levels=paste0("> ",ks,"x"));b$k<-factor(paste0("> ",b$threshold,"x"),levels=levels(t$k))
    g<-ggplot(t,aes(x=depth))+geom_ribbon(aes(ymin=q05,ymax=q95,fill=k),alpha=0.3)+gline(0.7,aes(y=mean,colour=k))+geom_point(data=b,aes(y=prob,colour=k),size=0.5)+
      facet_wrap(~factor(Region,levels=OCEAN[[o]]),ncol=3)+coord_flip()+scale_x_reverse()+ylim(0,1)+
      labs(x="Depth (m)",y="Probability (new cast)",fill=NULL,colour=NULL,title=title,subtitle="line = posterior mean, band = 90% credible interval, points = observed share")+theme_minimal(base_size=11)
    ggsave(file.path(OUT_DIR,"plots",paste0(file,"_",o,".png")),g,width=11.8,height=8.5,dpi=110,bg="white")}
}

# ---------------------------------------------------------------- compare (no data needed)
if(MODE=="compare") {
  dg<-list.files(file.path(OUT_DIR,"diag"),pattern="_diagnostics\\.csv$",full.names=TRUE)
  if(length(dg)){cat("-- diagnostics\n");print(do.call(rbind,lapply(dg,read.csv)),row.names=FALSE)}
  f<-list.files(file.path(OUT_DIR,"diag"),pattern="_scores\\.csv$",full.names=TRUE)
  if(length(f)){sc<-do.call(rbind,lapply(f,read.csv,stringsAsFactors=FALSE));num<-sapply(sc,is.numeric);sc[num]<-lapply(sc[num],function(v)round(v,4))
    cat("-- held-out scores (elpd_cast higher is better; cov50/cov90 should be 0.50/0.90; brier15/rps lower is better)\n");print(sc,row.names=FALSE)
    ids<-unique(sc$model);out<-list()
    for(set in c("validation","reserve"))for(a in ids)for(b in ids)if(a<b)for(mt in c("elpd","brier15","rps")){
      fa<-file.path(OUT_DIR,"casts",paste0(a,"_",set,".csv"));fb<-file.path(OUT_DIR,"casts",paste0(b,"_",set,".csv"));if(!file.exists(fa)||!file.exists(fb))next
      j<-merge(read.csv(fa),read.csv(fb),by=c("cast_g","date_g"));d<-j[[paste0(mt,".x")]]-j[[paste0(mt,".y")]];ds<-tapply(d,j$date_g,sum)
      out[[length(out)+1]]<-data.frame(set=set,metric=mt,model=a,reference=b,difference=round(sum(d),1),se=round(sqrt(length(ds))*sd(ds),1))}
    if(length(out)){cat("-- paired differences (model - reference; * = |difference| > 2 se)\n");o<-do.call(rbind,out);o$clear<-ifelse(abs(o$difference)>2*o$se,"*","");print(o,row.names=FALSE)}}
  for(fn in list.files(file.path(OUT_DIR,"diag"),pattern="_extra\\.txt$",full.names=TRUE)){cat("--",basename(fn),"\n");cat(readLines(fn),sep="\n")}
  for(fn in list.files(file.path(OUT_DIR,"diag"),pattern="_near\\.txt$",full.names=TRUE)){cat("--",basename(fn),"\n");cat(readLines(fn),sep="\n")}
  for(ps in list.files(file.path(OUT_DIR,"diag"),pattern="_priorsense\\.csv$",full.names=TRUE)){cat("-- priorsense",basename(ps),": flagged\n");p<-read.csv(ps);print(p[p$diagnosis!="-",,drop=FALSE],row.names=FALSE)}
  quit(save="no")
}

# ---------------------------------------------------------------- data
suppressPackageStartupMessages({library(brms);library(posterior)})
if(!MODEL%in%names(MODELS))stop("unknown MODEL ",MODEL)
m<-MODELS[[MODEL]]
sets<-c(training=TRAIN,if(!FINAL)c(validation="primary_validation",reserve="primary_reserve"))
say("brms round 3 (continuous, AR(1) date profiles outside the Red Sea):",MODEL,"-",m$what,"| backend",env("BACKEND","cmdstanr"),if(FINAL)"| FINAL fit on all casts" else "")
tt<-env_table(CTD_INPUT);if(is.null(tt))stop("needs the raw CTD csv: set CTD_INPUT")
raw<-lapply(sets,function(n){d<-add_env(features(read_set(n)),tt,n);d[is.finite(d$dT),,drop=FALSE]})
regs<-sort(unique(as.character(raw$training$Region)));oce<-sort(unique(as.character(raw$training$Ocean)))
train<-prep(raw$training,regs,oce)
if(THIN>1){train<-prep(train[round(train$depth)%%THIN==0,,drop=FALSE],regs,oce);say("TEST ONLY: training thinned to every",THIN,"m")}
holds<-lapply(raw[names(raw)!="training"],function(d)prep(d[as.character(d$Region)%in%regs,,drop=FALSE],regs,oce))
nsub<-as.integer(env("SUBSAMPLE_CASTS","0"))
if(nsub>0){keep<-unlist(tapply(as.character(train$cast_g),train$Region,function(x)head(unique(x),nsub)));train<-prep(train[train$cast_g%in%keep,,drop=FALSE],regs,oce)
  holds<-lapply(holds,function(d){k<-unlist(tapply(as.character(d$cast_g),d$Region,function(x)head(unique(x),2)));prep(d[d$cast_g%in%k,,drop=FALSE],regs,oce)})
  say("SMOKE TEST: training cut to",nsub,"casts per region")}
say(sprintf("training (every 1 m row): %d rows, %d casts, %d dates; held out: %s",nrow(train),nlevels(train$cast_f),nlevels(train$date_f),
  if(length(holds))paste(sprintf("%s %d rows / %d casts",names(holds),sapply(holds,nrow),sapply(holds,function(d)length(unique(d$cast_g)))),collapse=", ") else "none (FINAL)"))
say(sprintf("depth gaps inside casts: %d of %d steps are not 1 m",sum(diff(train$depth)!=1&train$pos[-1]>1),sum(train$pos>1)))
mid<-train$depth>=30&train$depth<=130
say("training chl / surface at 30-130 m by Region (median, 99%, max):",paste(sprintf("%s %.2f/%.1f/%.1f",regs,tapply(train$ratio[mid],train$Region[mid],median),
  tapply(train$ratio[mid],train$Region[mid],quantile,.99),tapply(train$ratio[mid],train$Region[mid],max)),collapse=", "))
form<-make_formula(m);pri<-make_prior(P_C)
if(env("DRY","0")=="1") {
  for(id in names(MODELS)){code<-brms::make_stancode(make_formula(MODELS[[id]]),data=train,family=family_of(MODELS[[id]]),prior=pri)
    say(sprintf("Stan code OK: %-3s %4d lines | %s",id,length(strsplit(code,"\n")[[1]]),MODELS[[id]]$what))
    if(MODELS[[id]]$ar){tc<-thread_ar_code(brms::make_stancode(make_formula(modifyList(MODELS[[id]],list(ar=FALSE))),data=train,family=family_of(MODELS[[id]]),prior=pri,threads=threading(2)),code)
      cd<-cast_data(train$cast_f);say(sprintf("   threaded AR(1) code OK: %d lines, reduce_sum over %d casts",length(strsplit(tc,"\n")[[1]]),cd$Ncast))}}
  print(form);print(pri)
  for(p in c("cmdstanr","priorsense","ggplot2"))say(p,"installed:",requireNamespace(p,quietly=TRUE))
  if(requireNamespace("cmdstanr",quietly=TRUE)){if(nzchar(env("CMDSTAN","")))cmdstanr::set_cmdstan_path(env("CMDSTAN",""));say("CmdStan",as.character(cmdstanr::cmdstan_version()))}
  say("brms",as.character(utils::packageVersion("brms")));say("DRY run OK");quit(save="no")
}

# ---------------------------------------------------------------- fit
fit_file<-file.path(OUT_DIR,"fits",paste0(MODEL,".rds"))
if(MODE=="fit") {
  if(file.exists(fit_file))stop("fit exists: ",fit_file," (use MODE=score or MODE=curves)")
  backend<-env("BACKEND","cmdstanr");threads<-as.integer(env("THREADS","4"));chains<-as.integer(env("CHAINS","4"))
  if(backend=="cmdstanr"&&nzchar(env("CMDSTAN","")))cmdstanr::set_cmdstan_path(env("CMDSTAN",""))
  capture.output(print(form),pri,file=file.path(OUT_DIR,"diag",paste0(MODEL,"_model.txt")))
  t0<-proc.time()[["elapsed"]]
  args<-list(formula=form,data=train,family=family_of(m),prior=pri,backend=backend,chains=chains,cores=chains,
    iter=as.integer(env("ITER","2000")),warmup=as.integer(env("WARMUP","1000")),init=0,seed=1234,refresh=20,
    control=list(adapt_delta=as.numeric(env("ADAPT_DELTA","0.95")),max_treedepth=as.integer(env("TREEDEPTH","12"))))
  TAG<-env("TAG","");csvdir<-file.path(OUT_DIR,"fits",paste0(MODEL,TAG,"_csv"));dir.create(csvdir,showWarnings=FALSE)
  # AR(1) models cannot use brms's own threading: THREADS > 0 uses the threaded AR(1) code (p_thread.R),
  # THREADS = 0 plain brms with one core per chain.
  thr_ar<-m$ar&&threads>0
  if(DATE_AR&&!thr_ar)stop("DATE_AR=1 needs an AR(1) model (C1 or C2) and THREADS > 0 (the date profiles live in the threaded code)")
  say(sprintf("fit %s: %d chains, %s",MODEL,chains,if(thr_ar)sprintf("threaded AR(1) code, %d threads per chain",threads) else if(threads>0)sprintf("brms threading, %d threads per chain",threads) else "plain brms, one core per chain"))
  if(thr_ar) {
    fit<-fit_threaded_ar(form,make_formula(modifyList(m,list(ar=FALSE))),train,family_of(m),pri,threads,chains,args$iter,args$warmup,args$control,csvdir,backend=backend);rm(args)
  } else {
    if(backend=="cmdstanr"){if(threads>0)args$threads<-threading(threads);args$output_dir<-csvdir}
    fit<-do.call(brm,args);rm(args)
  }
  secs<-proc.time()[["elapsed"]]-t0
  if(env("BENCH","0")=="1") {   # speed test: seconds per 1000 gradient evaluations (leapfrog steps), then stop
    # Read straight from the CmdStan CSV files (same for both setups): elapsed warm-up / sampling time per chain,
    # and the leapfrog steps of the saved (post-warm-up) draws, so time and steps come from the same phase.
    cf<-list.files(csvdir,"\\.csv$",full.names=TRUE)
    tm<-t(sapply(cf,function(f){l<-readLines(f);h<-l[startsWith(l,"#")]
      g<-function(w)as.numeric(sub("^#\\s*(Elapsed Time:)?\\s*([0-9.eE+-]+) seconds.*$","\\2",grep(paste0("seconds \\(",w,"\\)"),h,value=TRUE)[1]))
      d<-utils::read.csv(text=l[!startsWith(l,"#")]);c(warm=g("Warm-up"),samp=g("Sampling"),lf=sum(d$n_leapfrog__),depth=mean(d$treedepth__))}))
    b<-data.frame(model=MODEL,setup=if(thr_ar)"threaded AR(1)" else "plain brms",threads_per_chain=max(threads,1),chains=chains,cpus=suppressWarnings(as.integer(env("SLURM_CPUS_PER_TASK","NA"))),
      node=Sys.info()[["nodename"]],cpu=tryCatch(sub("^.*:\\s*","",grep("^model name",readLines("/proc/cpuinfo"),value=TRUE)[1]),error=function(e)NA),rows=nrow(train),casts=nlevels(train$cast_f),iter=as.integer(env("ITER","2000")),warmup=as.integer(env("WARMUP","1000")),csv_files=nrow(tm),
      wall_min=round(secs/60,1),warmup_min_mean=round(mean(tm[,"warm"])/60,1),sampling_min_mean=round(mean(tm[,"samp"])/60,1),
      leapfrog_per_chain=round(mean(tm[,"lf"])),mean_treedepth=round(mean(tm[,"depth"]),2),sec_per_1000_leapfrog=round(1000*sum(tm[,"samp"])/sum(tm[,"lf"]),2))
    write.csv(b,file.path(OUT_DIR,"diag",paste0(MODEL,"_bench",TAG,".csv")),row.names=FALSE);say("BENCH");print(b,row.names=FALSE);quit(save="no")
  }
  invisible(posterior::as_draws_array(fit));saveRDS(fit,fit_file)
  say(sprintf("fitted in %.1f h; saved %s",secs/3600,fit_file))
  np<-nuts_params(fit);sm<-posterior::summarise_draws(posterior::as_draws_array(fit),"rhat","ess_bulk","ess_tail")
  sm<-sm[!grepl("^(lp__|lprior|r_|z_|zs_|Intercept|err)",sm$variable),]
  dg<-data.frame(model=MODEL,what=m$what,hours=round(secs/3600,2),rows=nrow(train),max_rhat=round(max(sm$rhat,na.rm=TRUE),4),
    min_ess_bulk=round(min(sm$ess_bulk,na.rm=TRUE)),min_ess_tail=round(min(sm$ess_tail,na.rm=TRUE)),
    divergences=sum(np$Value[np$Parameter=="divergent__"]),treedepth_hits=sum(np$Value[np$Parameter=="treedepth__"]>=as.integer(env("TREEDEPTH","12"))))
  write.csv(dg,file.path(OUT_DIR,"diag",paste0(MODEL,"_diagnostics.csv")),row.names=FALSE);print(dg,row.names=FALSE)
  key<-c(intersect(c("ar[1]","nu","b_Intercept","b_sigma_Intercept"),sm$variable),grep("^(sd_(date|cast|cruise|dR[0-9]+)_f__|sda\\[)",sm$variable,value=TRUE))
  print(as.data.frame(posterior::summarise_draws(posterior::as_draws_array(fit,variable=key))),digits=3)
  write.csv(as.data.frame(sm[order(-sm$rhat),][1:min(30,nrow(sm)),]),file.path(OUT_DIR,"diag",paste0(MODEL,"_worst_rhat.csv")),row.names=FALSE)
  rm(sm,np);invisible(gc())
} else fit<-readRDS(fit_file)

# ---------------------------------------------------------------- score, curves, priorsense
r<-tryCatch({
  if(MODE=="priorsense"){if(!requireNamespace("priorsense",quietly=TRUE))stop("priorsense is not installed")
    v<-grep("^(b_|sd_|sds_|ar|nu)",posterior::variables(fit),value=TRUE)
    ps<-as.data.frame(priorsense::powerscale_sensitivity(fit,variable=v));write.csv(ps,file.path(OUT_DIR,"diag",paste0(MODEL,"_priorsense.csv")),row.names=FALSE)
    print(ps[ps$diagnosis!="-",],row.names=FALSE);quit(save="no")}
  if(MODE!="curves"&&!FINAL) {
    S<-as.integer(env("SCORE_DRAWS","400"));set.seed(99);ids<-sort(sample(ndraws(fit),min(S,ndraws(fit))))
    res<-list();ex<-character(0)
    for(n in names(holds)){say("scoring",n,nrow(holds[[n]]),"rows");sc<-score_set(fit,m,holds[[n]],ids,n)
      write.csv(sc$casts,file.path(OUT_DIR,"casts",paste0(MODEL,"_",n,".csv")),row.names=FALSE);res[[n]]<-sc$score;print(sc$score,row.names=FALSE)
      ex<-c(ex,sprintf("%s %s: cov90 by depth %s | by Ocean %s",MODEL,n,paste(sprintf("%s %.3f",names(sc$cov_depth),sc$cov_depth),collapse=", "),paste(sprintf("%s %.3f",names(sc$cov_ocean),sc$cov_ocean),collapse=", ")),
        sprintf("%s %s: 30-130 m P(> 10x) and P(> 20x) predicted/observed: %s",MODEL,n,paste(sprintf("%s %.3f/%.3f, %.3f/%.3f",sc$hi$Region,sc$hi$pred10,sc$hi$obs10,sc$hi$pred20,sc$hi$obs20),collapse=" | ")))}
    write.csv(do.call(rbind,res),file.path(OUT_DIR,"diag",paste0(MODEL,"_scores.csv")),row.names=FALSE)
    writeLines(ex,file.path(OUT_DIR,"diag",paste0(MODEL,"_extra.txt")));cat(ex,sep="\n")
  }
  # Curves over all primary casts (training + held-out casts; FINAL: training = all casts), every 1 m row.
  parts<-c(list(train),holds);common<-Reduce(intersect,lapply(parts,names))
  pool<-prep(do.call(rbind,lapply(parts,function(d){d<-d[,common,drop=FALSE];d$date_f<-as.character(d$date_f);d$cast_f<-as.character(d$cast_f);d})),regs,oce)
  nc<-as.integer(env("CURVE_DRAWS","400"));set.seed(7);cids<-sort(sample(ndraws(fit),min(nc,ndraws(fit))))
  say("curves:",nrow(pool),"rows,",length(unique(pool$cast_g)),"casts,",length(cids),"draws x",NREP,"simulated profiles per cast")
  ob<-obs_quant(pool);oe<-do.call(rbind,lapply(KGRID,function(k){key<-paste(pool$Region,pool$depth,sep="\r");a<-tapply(pool$ratio>k,key,mean);kk<-do.call(rbind,strsplit(names(a),"\r"))
    data.frame(Region=kk[,1],depth=as.numeric(kk[,2]),threshold=k,prob=as.numeric(a))}))
  write.csv(oe,file.path(OUT_DIR,"curves","observed_exceedance.csv"),row.names=FALSE);write.csv(ob,file.path(OUT_DIR,"curves","observed_quantiles.csv"),row.names=FALSE)
  cd<-curve_draws(fit,m,pool,cids);cs<-curve_csv(cd,MODEL)
  plot_dist(cs,ob,paste0(MODEL,"_distribution"),paste0(MODEL,": chl / surface by depth, casts at their own distance"));plot_exc(cs,oe,paste0(MODEL,"_exceedance"),paste0(MODEL,": P(chl / surface > k), casts at their own distance"))
  pn<-pool;pn$ldist<-log10(NEAR_KM);pn$dist<-NEAR_KM;pn<-prep(pn,regs,oce)
  cn<-curve_draws(fit,m,pn,cids);csn<-curve_csv(cn,paste0(MODEL,"_near",NEAR_KM,"km"))
  plot_dist(csn,ob,paste0(MODEL,"_distribution_near",NEAR_KM,"km"),sprintf("%s: every cast moved to %g km from shore",MODEL,NEAR_KM))
  plot_exc(csn,oe,paste0(MODEL,"_exceedance_near",NEAR_KM,"km"),sprintf("%s: P(chl / surface > k), every cast at %g km from shore",MODEL,NEAR_KM))
  saveRDS(list(own=cd,near=cn,near_km=NEAR_KM,model=MODEL,what=m$what),file.path(OUT_DIR,"curves",paste0(MODEL,"_draws.rds")))
  # Near-reef minus own distance: ratio of the typical-cast curves, and change in P(> 1.5x), by Region x band.
  band<-cut(cd$grid$depth,BANDS);grp<-paste(cd$grid$Region,band,sep="\r");G<-sort(unique(grp))
  fac<-sapply(G,function(g){i<-grp==g;exp(rowMeans(cn$eta[,i,drop=FALSE]-cd$eta[,i,drop=FALSE]))})
  dp<-sapply(G,function(g){i<-grp==g;rowMeans(cn$exc[,i,3,drop=FALSE]-cd$exc[,i,3,drop=FALSE])})
  tab<-function(x,fmt){z<-do.call(rbind,strsplit(G,"\r"));v<-sprintf(fmt,colMeans(x),apply(x,2,quantile,.05),apply(x,2,quantile,.95))
    w<-tapply(v,list(z[,1],factor(z[,2],levels=levels(band))),function(s)s[1]);w[is.na(w)]<-"";noquote(w)}
  out<-c(sprintf("%s: typical-cast chl / surface at %g km divided by at own distance (mean [90%% interval])",MODEL,NEAR_KM),capture.output(print(tab(fac,"%.2f [%.2f,%.2f]"))),
    sprintf("%s: P(chl / surface > 1.5) at %g km minus at own distance (new cast)",MODEL,NEAR_KM),capture.output(print(tab(dp,"%+.3f [%+.3f,%+.3f]"))))
  writeLines(out,file.path(OUT_DIR,"diag",paste0(MODEL,"_near.txt")));cat(out,sep="\n")
  TRUE},error=function(e){say("SCORING/CURVES FAILED:",conditionMessage(e));writeLines(conditionMessage(e),file.path(OUT_DIR,"diag",paste0(MODEL,"_FAILED.txt")));FALSE})
say(if(isTRUE(r))"done" else "fit saved but scoring or curves failed: fix the script and rerun with MODE=score")
