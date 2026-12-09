
# =====================================================================================================================
# ---------------------------------------------------------------- drop-one / add-one covariate test (77_trees_ablation.sh)
# Everything above is trees.R of 73_trees.sh unchanged (its MODE blocks do nothing for MODE ablate / ablate_combine).
#
# Why: importance scores (gain, SHAP) share credit among correlated covariates (dT, MLD, stratification, temperature
# are all one water column; Strobl et al. 2008, BMC Bioinformatics 9:307), so they cannot show that a covariate ADDS
# skill. The test here measures skill directly, on the same folds as rounds 17 and 73:
#   drop-one  start from ALL candidate drivers (FULL = tier T3: B's covariates + physics + time/place + surface chl;
#             DO is left out as a co-response) and remove one covariate group at a time. A large loss = the group
#             holds signal that no other covariate carries.
#   add-one   start from B's covariates (T0) and add one group at a time. A gain = the group adds signal beyond
#             Region, depth, dT and distance (e.g. "MLD adds nothing once dT is in", round 15, tested model-free).
# Mean models only (squared error, max_depth from the inner hold-out as in 73), no quantile models or SHAP, so each
# task takes minutes. Scores: paired change in MSE / RMSE of the log ratio over the same held-out rows, se over casts,
# all / Pacific / Red Sea, by scheme (date folds, cruise folds), and per Region.
# =====================================================================================================================
AB_GROUPS<-list(
  distance=c("ldist"),
  dT=c("dT"),
  temperature=c("temp_surface","temp"),
  MLD=c("mld","depth_mld"),
  stratification=c("strat_T","z_thermo","depth_thermo","strat_max","dT150"),
  salinity_N2=c("sal_surface","dS","N2","z_pyc","depth_pyc","N2_max"),       # Pacific casts only
  ENSO=c("enso_num","phase"),
  season_year=c("year","doy_sin","doy_cos"),
  location=c("lat","lon"),
  surface_chl=c("lchl_surface"))
AB_FULL<-tier_feats("T3")
# Variants: "FULL", "T0", "FULL - <group>" for every group, "T0 + <group>" for every group not already in T0.
ab_variants<-function(){v<-list(FULL=AB_FULL,T0=tier_feats("T0"))
  for(g in names(AB_GROUPS))v[[paste0("FULL-",g)]]<-setdiff(AB_FULL,AB_GROUPS[[g]])
  for(g in names(AB_GROUPS))if(!all(AB_GROUPS[[g]]%in%tier_feats("T0")))v[[paste0("T0+",g)]]<-c(tier_feats("T0"),AB_GROUPS[[g]])
  v}
AB<-ab_variants()

if(MODE=="ablate") {
  suppressMessages(library(xgboost))
  P<-pool_of();pool<-P$d;REGS<-sort(unique(as.character(pool$Region)))
  ex<-raw_extras(CTD_INPUT);pool<-add_tree_features(pool,ex);LV<-list(Region=REGS,phase=sort(unique(as.character(pool$phase))))
  task<-as.integer(env("SLURM_ARRAY_TASK_ID",env("AB_TASK","0")));nv<-length(AB)
  vi<-task%/%(length(SCHEMES)*K)+1;sc<-SCHEMES[(task%/%K)%%length(SCHEMES)+1];fold<-task%%K+1
  if(vi>nv)stop("task ",task," is beyond the last variant (",nv," variants x ",length(SCHEMES)," schemes x ",K," folds)")
  vn<-names(AB)[vi];feats<-AB[[vi]];tag<-sprintf("ab%02d_%s_f%d",vi,sc,fold)
  fo<-make_folds(pool,K,SEED[[sc]],sc);ho<-fo$fold[fo$unit]==fold;train<-pool[!ho,];hold<-pool[ho,]
  say(sprintf("task %d = variant %s (%d covariates), %s folds, fold %d: training %d casts, held out %d casts",task,vn,length(feats),sc,fold,
    length(unique(train$cast_g)),length(unique(hold$cast_g))))
  # mean model exactly as fit_tier() of 73: inner hold-out (inner fold 1 of make_folds, same seed) for max_depth and
  # rounds, then refit on all training rows with 1.1 x the best rounds
  fi<-make_folds(train,K,SEED[[sc]]+100*fold,sc);iv<-fi$fold[fi$unit]==1
  X<-design(train,feats,LV);y<-train$log_ratio;dA<-dmat(X[!iv,,drop=FALSE],y[!iv],NTHREADS);dV<-dmat(X[iv,,drop=FALSE],y[iv],NTHREADS)
  t0<-proc.time()[["elapsed"]]
  grid<-do.call(rbind,lapply(XGB_DEPTHS,function(md){b<-xgb_train(xgb_params(md,NTHREADS,extra=list(eval_metric="rmse")),dA,XGB_MAXROUNDS,dV);bb<-xgb_best(b)
    data.frame(max_depth=md,rounds=bb$iter,val_rmse=bb$score)}))
  g<-grid[which.min(grid$val_rmse),];nr<-max(10L,as.integer(ceiling(1.1*g$rounds)))
  fit<-xgb_train(xgb_params(g$max_depth,NTHREADS),dmat(X,y,NTHREADS),nr);secs<-proc.time()[["elapsed"]]-t0
  mu<-predict(fit,dmat(design(hold,feats,LV),nth=NTHREADS))
  wgz(data.frame(variant=vn,scheme=sc,fold=fold,cast_g=hold$cast_g,Region=as.character(hold$Region),Ocean=as.character(hold$Ocean),depth=hold$depth,
    y=hold$log_ratio,mean=mu,stringsAsFactors=FALSE),file.path(FD,paste0(tag,"_rows.csv.gz")))
  sm<-data.frame(variant=vn,scheme=sc,fold=fold,covariates=length(feats),max_depth=g$max_depth,rounds=nr,fit_min=round(secs/60,1),rmse=sqrt(mean((hold$log_ratio-mu)^2)))
  wcsv(sm,file.path(FD,paste0(tag,"_summary.csv")));print(sm,row.names=FALSE);say("ABLATE DONE",tag);quit(save="no")
}

if(MODE=="ablate_combine") {
  rd<-function(pat){f<-list.files(FD,pat,full.names=TRUE);if(!length(f))return(NULL);do.call(rbind,lapply(f,read.csv,stringsAsFactors=FALSE))}
  sm<-rd("^ab.*_summary\\.csv$");if(is.null(sm)){say("no finished fits yet");quit(save="no")}
  say(sprintf("%d of %d fits finished (%d variants x %d schemes x %d folds)",nrow(sm),length(AB)*length(SCHEMES)*K,length(AB),length(SCHEMES),K))
  say("Variants:");for(v in names(AB))say(sprintf("  %-22s %2d covariates",v,length(AB[[v]])))
  rows<-rd("^ab.*_rows\\.csv\\.gz$")
  # Paired change in MSE of variant a vs reference b on the same held-out rows; se from casts as independent units.
  pair<-function(a,b,z){w<-merge(z[z$variant==a,c("cast_g","depth","y","mean")],z[z$variant==b,c("cast_g","depth","mean")],by=c("cast_g","depth"),suffixes=c("_a","_b"))
    if(!nrow(w))return(c(NA,NA,NA,NA));s<-tapply((w$y-w$mean_a)^2-(w$y-w$mean_b)^2,w$cast_g,sum);N<-nrow(w);mb<-mean((w$y-w$mean_b)^2)
    c(dMSE=sum(s)/N,se=sd(s)*sqrt(length(s))/N,pct=100*(sqrt(mb+sum(s)/N)/sqrt(mb)-1),z=(sum(s)/N)/(sd(s)*sqrt(length(s))/N))}
  fmt<-function(r)if(!is.finite(r[1]))"NA" else sprintf("%+.1f%% (%+.4f, z %+.1f)",r[3],r[1],r[4])
  out<-list()
  for(sc in intersect(SCHEMES,unique(rows$scheme))) {
    x<-rows[rows$scheme==sc,];have<-tapply(x$variant,x$cast_g,function(z)length(unique(z)));keep<-names(have)[have==max(have)];x<-x[x$cast_g%in%keep,]
    say(sprintf("=================== %s folds: %d casts scored by all %d finished variants",sc,length(keep),max(have)))
    say("RMSE of the log ratio by variant (all / Pacific / Red Sea):")
    r0<-do.call(rbind,lapply(intersect(names(AB),unique(x$variant)),function(v){z<-x[x$variant==v,];e<-z$y-z$mean
      data.frame(variant=v,all=sqrt(mean(e^2)),Pacific=sqrt(mean(e[z$Ocean=="Pacific"]^2)),RedSea=sqrt(mean(e[z$Ocean=="RedSea"]^2)))}));print(transform(r0,all=round(all,4),Pacific=round(Pacific,4),RedSea=round(RedSea,4)),row.names=FALSE)
    for(kind in c("drop","add")) {
      ref<-if(kind=="drop")"FULL" else "T0";vs<-grep(if(kind=="drop")"^FULL-" else "^T0\\+",intersect(names(AB),unique(x$variant)),value=TRUE)
      if(!length(vs)||!ref%in%x$variant)next
      say(if(kind=="drop")"DROP-ONE from FULL: % change in RMSE when the group is removed (> 0 = the group holds signal no other covariate carries), dMSE, z = dMSE / se over casts:"
          else "ADD-ONE to T0 (B's covariates): % change in RMSE when the group is added (< 0 = the group adds signal beyond Region, depth, dT, distance):")
      t<-do.call(rbind,lapply(vs,function(v){p<-lapply(list(all=x,Pacific=x[x$Ocean=="Pacific",],RedSea=x[x$Ocean=="RedSea",]),function(z)pair(v,ref,z))
        data.frame(variant=v,all=fmt(p$all),Pacific=fmt(p$Pacific),RedSea=fmt(p$RedSea),pct_all=p$all[3],z_all=p$all[4],stringsAsFactors=FALSE)}))
      t<-t[order(if(kind=="drop")-t$pct_all else t$pct_all),];print(t[,c("variant","all","Pacific","RedSea")],row.names=FALSE)
      out[[paste(sc,kind)]]<-cbind(scheme=sc,kind=kind,reference=ref,t)
      say(sprintf("%% change in RMSE by Region (%s):",if(kind=="drop")"drop-one, vs FULL" else "add-one, vs T0"))
      rg<-sort(unique(x$Region));m<-sapply(vs,function(v)sapply(rg,function(r)pair(v,ref,x[x$Region==r,])[3]));m<-matrix(m,nrow=length(rg),dimnames=list(rg,vs))
      print(noquote(format(round(m,1))))
    }
  }
  if(length(out))wcsv(do.call(rbind,out),file.path(OUT_DIR,"ablation_results.csv"))
  say("ABLATE COMBINE DONE")
}
