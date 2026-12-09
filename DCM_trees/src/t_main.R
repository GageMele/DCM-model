# =====================================================================================================================
# ---------------------------------------------------------------- tree benchmark: settings
# (everything above this line is copied verbatim from r17.R; everything below is new)
# =====================================================================================================================
MODE<-env("MODE","audit")
TIERS<-strsplit(env("TIERS","T0,T1,T2,T3,T4"),",")[[1]]
SCHEMES<-c("date","cruise")
QA<-c(0.05,0.10,0.25,0.50,0.75,0.90,0.95)               # quantile levels of the interval models
LEV<-list(c50=c(0.25,0.75),c80=c(0.10,0.90),c90=c(0.05,0.95))   # central intervals built from them
XGB_ETA<-as.numeric(env("XGB_ETA","0.05"))
XGB_DEPTHS<-as.integer(strsplit(env("XGB_DEPTHS","4,6,8"),",")[[1]])
XGB_MAXROUNDS<-as.integer(env("XGB_MAXROUNDS","4000"))
SHAP_ROWS<-as.integer(env("SHAP_ROWS","40000"))
FD<-file.path(OUT_DIR,"folds");dir.create(FD,recursive=TRUE,showWarnings=FALSE)
say(sprintf("Tree benchmark: MODE %s | pool %s | %d folds | tiers %s | data %s",MODE,CV_POOL,K,paste(TIERS,collapse=","),DATA_DIR))

# Covariate tiers, cumulative. Names are columns made by add_tree_features() below; "Region" and "phase" are
# expanded to 0/1 columns (one per level), whose SHAP values are summed back into one group.
TIER_ADD<-list(
  T0=c("Region","depth","dT","ldist"),                                                  # = the covariates of B
  T1=c("temp_surface","temp","mld","depth_mld","strat_T","z_thermo","depth_thermo","strat_max","dT150",
       "sal_surface","dS","N2","z_pyc","depth_pyc","N2_max"),                           # physics of the cast
  T2=c("year","doy_sin","doy_cos","enso_num","phase","lat","lon"),                      # time and place
  T3=c("lchl_surface"),                                                                 # surface chl (satellite-observable)
  T4=c("do","do_surface","dDO"))                                                        # dissolved oxygen (co-response)
tier_feats<-function(t){i<-match(t,names(TIER_ADD));if(is.na(i))stop("unknown tier ",t);unlist(TIER_ADD[seq_len(i)])}

# ---------------------------------------------------------------- extra covariates from the raw CTD file
# Read once more (env_table above keeps only temperature, salinity, density and PAR). Rows are matched to the model
# rows by the same cast_key @ depth key as env_table / add_env, so no row can be matched to the wrong cast.
raw_extras<-function(path) {
  raw<-read.csv(path,stringsAsFactors=FALSE,check.names=FALSE)
  pick<-function(a){h<-intersect(a,names(raw));if(!length(h))stop("Raw CTD lacks ",paste(a,collapse="/"));raw[[h[1]]]}
  co<-function(a){x<-rep(NA_real_,nrow(raw));for(h in intersect(a,names(raw))){v<-suppressWarnings(as.numeric(raw[[h]]));i<-is.na(x)&is.finite(v);x[i]<-v[i]};x}
  # cast_key exactly as env_table builds it (r17.R): LocationCode, Region, DeepCTDID, Ocean, date, separated by \034
  region<-trimws(as.character(pick(c("Region.x","Region"))));region[region=="Hawaiian"&!is.na(region)]<-"Hawiian"
  loc<-trimws(as.character(raw$LocationCode));loc[is.na(loc)|!nzchar(loc)|tolower(loc)=="not specified"]<-"<missing:LocationCode>"
  ocean<-ifelse(region%in%c("North RS","Central RS","South RS","KAUST"),"RedSea",
    ifelse(region%in%c("NWHI","Samoa","Mariana","Hawiian","Equatorial"),"Pacific","Other"))
  date<-as.character(as.Date(substr(as.character(pick(c("UTCDate.x","date_raw","date"))),1,10)))
  key<-paste(loc,region,as.character(pick(c("DeepCTDID","cast_id"))),ocean,date,sep="\034")
  depth<-suppressWarnings(as.numeric(pick(c("Depth_m","depth"))))
  # Dissolved oxygen in mL/L; mg/L converted with 1 mL O2 = 1.429 mg (O2 density at STP). %-saturation is not mixed in.
  do<-co("DO_mL_per_L");mg<-co("DO_mg_per_L");i<-!is.finite(do)&is.finite(mg);do[i]<-mg[i]/1.429
  do[!(do>0&do<15)]<-NA
  chl<-co("Chl");chl[!(chl>0)]<-NA            # the chl column of the model data (Gage, 9 Dec: Chl, not Upoly_fluorometer)
  lat<-co(c("lat","Latitude"));lon<-co(c("lon","Longitude"))
  ok<-is.finite(depth);rowkey<-paste(key[ok],sprintf("%.3f",depth[ok]),sep="@")
  f<-is.finite(do[ok]);s<-ok&depth>=5&depth<=15
  med<-function(x,g){i<-is.finite(x);if(!any(i))return(setNames(numeric(0),character(0)));tapply(x[i],g[i],median)}
  list(do=if(any(f))tapply(do[ok][f],rowkey[f],mean) else setNames(numeric(0),character(0)),
    do_surface=med(ifelse(s,do,NA),key),chl_surface=med(ifelse(s,chl,NA),key),
    lat=med(lat,key),lon=med(lon,key),
    cover=sprintf("raw rows %d | DO on %.1f%% of rows (columns: %s) | Chl on %.1f%% | lat/lon on %.1f%%",nrow(raw),100*mean(is.finite(do)),
      paste(intersect(c("DO_mL_per_L","DO_mg_per_L"),names(raw)),collapse="+"),100*mean(is.finite(chl)),100*mean(is.finite(lat)&is.finite(lon))))
}

# Running mean over +-w m within one cast (z sorted), ignoring missing values; NA where the window holds none.
run_mean<-function(z,x,w=5){W<-outer(z,z,function(a,b)abs(a-b)<=w+1e-9)*1;g<-is.finite(x);x0<-ifelse(g,x,0)
  n<-as.numeric(W%*%g);out<-as.numeric(W%*%x0)/n;out[n==0]<-NA;out}
# Centred derivative d x / d z (one-sided at the ends).
grad_z<-function(z,x){n<-length(x);if(n<3)return(rep(NA_real_,n));g<-numeric(n)
  g[2:(n-1)]<-(x[3:n]-x[1:(n-2)])/(z[3:n]-z[1:(n-2)]);g[1]<-(x[2]-x[1])/(z[2]-z[1]);g[n]<-(x[n]-x[n-1])/(z[n]-z[n-1]);g}

# All tree covariates. d = the prepared pool (prep_pool of r17.R: has temp, temp_surface, sal, sal_surface, sig0,
# dT, dS, mld, ldist, enso, phase, date, Region, Ocean, cast_key, cast_g). ex = raw_extras().
add_tree_features<-function(d,ex) {
  d<-d[order(d$cast_g,d$depth),,drop=FALSE];ck<-as.character(d$cast_key)
  k<-paste(ck,sprintf("%.3f",as.numeric(d$depth)),sep="@")
  # DO at the row, gaps inside a cast filled by linear interpolation over depth (as add_env does for temperature)
  x<-as.numeric(ex$do[k]);for(c in unique(ck[!is.finite(x)])){i<-which(ck==c);g<-is.finite(x[i])
    if(sum(g)>=2&&any(!g))x[i[!g]]<-approx(d$depth[i][g],x[i][g],d$depth[i][!g],rule=2)$y}
  d$do<-x;d$do_surface<-as.numeric(ex$do_surface[ck]);d$dDO<-d$do-d$do_surface
  d$lchl_surface<-log10(as.numeric(ex$chl_surface[ck]));d$lat<-as.numeric(ex$lat[ck]);d$lon<-as.numeric(ex$lon[ck])
  # Time: decimal year and day of year on the circle (so 31 Dec and 1 Jan are neighbours)
  dt<-as.Date(as.character(d$date));doy<-as.numeric(format(dt,"%j"))
  d$year<-as.numeric(format(dt,"%Y"))+(doy-1)/365.25;d$doy_sin<-sin(2*pi*doy/365.25);d$doy_cos<-cos(2*pi*doy/365.25)
  # ENSO: the numeric index when the data carry one (prep_pool reads it as numeric when > 90% parse and > 6 values),
  # always the phase (El Nino / La Nina / Neutral / missing) as 0/1 columns
  e<-suppressWarnings(as.numeric(as.character(d$enso)));d$enso_num<-if(mean(is.finite(e))>0.9&&length(unique(e))>6)e else NA_real_
  d$depth_mld<-d$depth-d$mld
  # Profile descriptors of each cast, from its own 1 m profile smoothed +-5 m:
  #   strat_T   thermal stratification -dT/dz (deg C per m, > 0 where it cools with depth), at the row
  #   z_thermo  thermocline depth = depth of the largest strat_T within 10-150 m; depth_thermo = depth - z_thermo
  #   strat_max that largest value; dT150 = dT at the deepest metre <= 150 m (total stratification of the layer)
  #   N2        buoyancy frequency squared g / rho0 * d sigma0 / dz (s^-2), only where density exists (Pacific casts);
  #             z_pyc, depth_pyc, N2_max as for temperature
  d$strat_T<-d$N2<-NA_real_;cast_cols<-c("z_thermo","strat_max","dT150","z_pyc","N2_max");for(v in cast_cols)d[[v]]<-NA_real_
  for(i in split(seq_len(nrow(d)),d$cast_g)){z<-d$depth[i]
    sT<--grad_z(z,run_mean(z,d$temp[i]));d$strat_T[i]<-sT
    w<-z>=10&z<=150&is.finite(sT);if(any(w)){j<-which(w)[which.max(sT[w])];d$z_thermo[i]<-z[j];d$strat_max[i]<-sT[j]}
    l<-which(z<=150&is.finite(d$dT[i]));if(length(l))d$dT150[i]<-d$dT[i][l[which.max(z[l])]]
    if(mean(is.finite(d$sig0[i]))>=0.5){N2<-9.81/1025*grad_z(z,run_mean(z,d$sig0[i]));d$N2[i]<-N2
      w<-z>=10&z<=150&is.finite(N2);if(any(w)){j<-which(w)[which.max(N2[w])];d$z_pyc[i]<-z[j];d$N2_max[i]<-N2[j]}}}
  d$depth_thermo<-d$depth-d$z_thermo;d$depth_pyc<-d$depth-d$z_pyc
  d
}
# Coverage of each covariate (share of rows with a value), by Ocean.
feature_cover<-function(d,feats){f<-setdiff(feats,c("Region","phase"))
  t(sapply(f,function(v)tapply(is.finite(d[[v]]),as.character(d$Ocean),mean)))}

# Numeric design matrix for xgboost. Factor-like covariates become 0/1 columns with levels fixed from the whole
# pool (so train and held-out matrices have the same columns). NA stays NA: xgboost learns a default branch for it.
design<-function(d,feats,lv) {
  cols<-list()
  for(v in feats) {
    if(v%in%names(lv)){for(l in lv[[v]])cols[[paste0(v,"=",l)]]<-as.numeric(as.character(d[[v]])==l)}
    else cols[[v]]<-as.numeric(d[[v]])
  }
  X<-do.call(cbind,cols);colnames(X)<-names(cols);X
}
group_of<-function(cn)sub("=.*$","",cn)   # "Region=NWHI" -> "Region"

# ---------------------------------------------------------------- xgboost helpers (work with xgboost 1.7 and 3.x)
xgb_train<-function(params,dtr,nrounds,dval=NULL,es=100) {
  a<-list(params=params,data=dtr,nrounds=nrounds,verbose=0)
  if(!is.null(dval)){wl<-if("evals"%in%names(formals(xgboost::xgb.train)))"evals" else "watchlist";a[[wl]]<-list(val=dval);a$early_stopping_rounds<-es}
  do.call(xgboost::xgb.train,a)
}
# Best round from the evaluation log (1-based), read directly so the 0/1-based best_iteration attribute of the
# different xgboost versions does not matter.
xgb_best<-function(b){el<-attributes(b)$evaluation_log;if(is.null(el))el<-b$evaluation_log;el<-as.data.frame(el)
  v<-el[[ncol(el)]];list(iter=as.integer(el$iter[which.min(v)]),score=min(v))}
dmat<-function(X,y=NULL,nth)if(is.null(y))xgboost::xgb.DMatrix(X,missing=NA,nthread=nth) else xgboost::xgb.DMatrix(X,label=y,missing=NA,nthread=nth)
# Shared tree settings. min_child_weight 50: the 1 m rows of a cast are strongly autocorrelated (AR(1) rho ~0.9), so
# a leaf needs about a third of a cast before it counts as evidence; subsample / colsample add randomness against
# overfitting single casts.
xgb_params<-function(md,nth,obj="reg:squarederror",extra=list())c(list(objective=obj,eta=XGB_ETA,max_depth=md,min_child_weight=50,
  subsample=0.7,colsample_bytree=0.8,lambda=1,tree_method="hist",nthread=nth),extra)

# Fit one tier on a training set.
#   inner split: whole units (dates, or cruise visits in the cruise scheme) of the training fold held out with
#   make_folds (inner fold 1 of 5) -> early stopping, choice of max_depth, conformal calibration
#   mean model: squared error; max_depth chosen on the inner hold-out, then refitted on all training rows with
#   1.1 x the best number of rounds (more data supports a few more rounds)
#   quantile model: one multi-quantile booster (reg:quantileerror, all levels QA at once) on the inner-training rows,
#   early-stopped on the inner hold-out; it is NOT refitted, so the inner hold-out stays a clean calibration set
#   CQR: for each central interval [q_lo, q_hi] the score E = max(q_lo - y, y - q_hi) on the calibration rows of each
#   Ocean; the interval is widened (or narrowed) by the ceiling((n+1)(1-a))/n empirical quantile of E
fit_tier<-function(tr,feats,lv,sc,seed,nth) {
  fi<-make_folds(tr,K,seed,sc);iv<-fi$fold[fi$unit]==1
  X<-design(tr,feats,lv);y<-tr$log_ratio
  dA<-dmat(X[!iv,,drop=FALSE],y[!iv],nth);dV<-dmat(X[iv,,drop=FALSE],y[iv],nth)
  grid<-do.call(rbind,lapply(XGB_DEPTHS,function(md){t0<-proc.time()[["elapsed"]]
    b<-xgb_train(xgb_params(md,nth,extra=list(eval_metric="rmse")),dA,XGB_MAXROUNDS,dV);bb<-xgb_best(b)
    data.frame(max_depth=md,rounds=bb$iter,val_rmse=bb$score,sec=round(proc.time()[["elapsed"]]-t0))}))
  say("   inner hold-out (",sum(iv)," rows,",length(unique(tr$cast_g[iv])),"casts): ",paste(sprintf("depth %d: %d rounds, rmse %.4f (%ds)",grid$max_depth,grid$rounds,grid$val_rmse,grid$sec),collapse=" | "))
  g<-grid[which.min(grid$val_rmse),];nr<-max(10L,as.integer(ceiling(1.1*g$rounds)))
  mean_fit<-xgb_train(xgb_params(g$max_depth,nth),dmat(X,y,nth),nr)
  qf<-xgb_train(xgb_params(g$max_depth,nth,"reg:quantileerror",list(quantile_alpha=QA,eval_metric="quantile")),dA,XGB_MAXROUNDS,dV)
  qb<-xgb_best(qf);say(sprintf("   quantile model: %d rounds, inner hold-out pinball %.4f",qb$iter,qb$score))
  qf<-xgb_train(xgb_params(g$max_depth,nth,"reg:quantileerror",list(quantile_alpha=QA)),dA,max(10L,qb$iter))   # exactly the best number of rounds
  qv<-qpred(qf,X[iv,,drop=FALSE],nth);oc<-as.character(tr$Ocean[iv]);yv<-y[iv]
  cqr<-lapply(LEV,function(l){a<-1-(l[2]-l[1]);E<-pmax(qv[,match(l[1],QA)]-yv,yv-qv[,match(l[2],QA)])
    sapply(split(E,oc),function(e){n<-length(e);as.numeric(quantile(e,min(1,ceiling((n+1)*(1-a))/n),type=1))})})
  say("   CQR corrections (log scale; > 0 widens):",paste(vapply(names(cqr),function(n)paste0(n," ",paste(sprintf("%s %+.3f",names(cqr[[n]]),cqr[[n]]),collapse=" ")),""),collapse=" | "))
  list(mean=mean_fit,q=qf,cqr=cqr,grid=grid,best=g,rounds=nr,qrounds=qb$iter,cols=colnames(X))
}
qpred<-function(qf,X,nth){q<-predict(qf,dmat(X,nth=nth));q<-matrix(q,nrow=nrow(X));t(apply(q,1,sort))}   # sorted: no crossing quantiles
# Row predictions of a fitted tier on new rows: mean, raw quantiles, CQR intervals (per Ocean correction).
predict_tier<-function(T,d,feats,lv,nth) {
  X<-design(d,feats,lv);mu<-predict(T$mean,dmat(X,nth=nth));q<-qpred(T$q,X,nth);oc<-as.character(d$Ocean)
  out<-data.frame(mean=mu);for(j in seq_along(QA))out[[sprintf("q%02d",round(100*QA[j]))]]<-q[,j]
  for(n in names(LEV)){l<-LEV[[n]];cor<-as.numeric(T$cqr[[n]][oc]);cor[!is.finite(cor)]<-0
    out[[paste0(n,"lo")]]<-q[,match(l[1],QA)]-cor;out[[paste0(n,"hi")]]<-q[,match(l[2],QA)]+cor}
  out
}
# Mean |SHAP| per covariate group (one-hot columns summed first), overall and by Ocean; and the SHAP matrix by group.
shap_groups<-function(model,X,nth){S<-predict(model,dmat(X,nth=nth),predcontrib=TRUE);S<-S[,seq_len(ncol(X)),drop=FALSE]   # drop the intercept column
  gr<-group_of(colnames(X));G<-sapply(unique(gr),function(g)rowSums(S[,gr==g,drop=FALSE]));if(!is.matrix(G))G<-matrix(G,nrow=nrow(X),dimnames=list(NULL,unique(gr)));G}
# has_<Ocean> = share of those rows where the covariate has a value. A covariate that is missing in one Ocean (salinity,
# N2 and the pycnocline are absent from the Red Sea casts) can still carry SHAP there: its "missing" branch then
# works as an Ocean flag, which says nothing about salinity itself. Read those SHAP values with has_<Ocean> in view.
shap_table<-function(G,oc,d){
  out<-data.frame(feature=colnames(G),all=colMeans(abs(G)),stringsAsFactors=FALSE)
  for(o in sort(unique(oc)))out[[o]]<-colMeans(abs(G[oc==o,,drop=FALSE]))
  for(o in sort(unique(oc)))out[[paste0("has_",o)]]<-vapply(out$feature,function(f)if(f%in%c("Region","phase"))1 else mean(is.finite(as.numeric(d[[f]][oc==o]))),0)
  out[order(-out$all),]
}
row_out<-function(model,sc,fold,d,pr)data.frame(model=model,scheme=sc,fold=fold,cast_g=d$cast_g,cruise_g=d$cruise_g,Region=as.character(d$Region),
  Ocean=as.character(d$Ocean),depth=d$depth,y=d$log_ratio,pr,stringsAsFactors=FALSE)
wcsv<-function(x,f)write.csv(x,f,row.names=FALSE)
wgz<-function(x,f){z<-gzfile(f,"w");write.csv(x,z,row.names=FALSE);close(z)}

# ---------------------------------------------------------------- the pool (identical to round 17) + tree covariates
need_pool<-MODE%in%c("audit","tree","b")
if(need_pool) {
  P<-pool_of();pool<-P$d;REGS<-sort(unique(as.character(pool$Region)))
  ex<-raw_extras(CTD_INPUT);say("Extras:",ex$cover)
  pool<-add_tree_features(pool,ex)
  # levels of the 0/1 covariates, fixed over the whole pool
  LV<-list(Region=REGS,phase=sort(unique(as.character(pool$phase))))
  say(sprintf("Pool: %d rows, %d casts, %d dates, %d cruise visits",nrow(pool),length(unique(pool$cast_g)),length(unique(pool$date_g)),length(unique(pool$cruise_g))))
}

# ---------------------------------------------------------------- audit (no fitting)
if(MODE=="audit") {
  ok<-requireNamespace("xgboost",quietly=TRUE)
  say("xgboost installed:",ok,if(ok)paste("version",as.character(utils::packageVersion("xgboost"))) else "")
  say("Share of rows with a value, by Ocean, for every tree covariate (0 = absent; trees treat NA as its own branch):")
  print(round(feature_cover(pool,tier_feats(TIERS[length(TIERS)])),3))
  say("ENSO:",if(all(is.na(pool$enso_num)))"no numeric index in the data; phase only" else "numeric index used",
    "| phases:",paste(sprintf("%s %d dates",names(table(pool$phase[!duplicated(pool$date_g)])),table(pool$phase[!duplicated(pool$date_g)])),collapse=", "))
  cl<-pool[!duplicated(pool$cast_g),]
  say(sprintf("Cast-level profile covariates (median [10%%-90%%]) by Ocean: z_thermo %s | strat_max %s | dT150 %s | z_pyc %s | lchl_surface %s",
    paste(tapply(cl$z_thermo,as.character(cl$Ocean),f3,d=0),collapse=" / "),paste(tapply(cl$strat_max,as.character(cl$Ocean),f3,d=3),collapse=" / "),
    paste(tapply(cl$dT150,as.character(cl$Ocean),f3,d=1),collapse=" / "),paste(tapply(cl$z_pyc,as.character(cl$Ocean),f3,d=0),collapse=" / "),
    paste(tapply(cl$lchl_surface,as.character(cl$Ocean),f3,d=2),collapse=" / ")))
  for(sc in SCHEMES){fo<-make_folds(pool,K,SEED[[sc]],sc);u<-fo$unit[!duplicated(pool$cast_g)];t<-table(cl$Region,factor(fo$fold[u],levels=1:K))
    say(sprintf("Fold check, %s scheme (must equal the round 17 audit): held-out casts by Region in folds 1-%d: %s",sc,K,paste(sprintf("%s %s",rownames(t),apply(t,1,paste,collapse="/")),collapse=" | ")))}
  for(t in TIERS)say(sprintf("Tier %s: %d covariates -> %d matrix columns: %s",t,length(tier_feats(t)),ncol(design(pool[1:2,],tier_feats(t),LV)),paste(tier_feats(t),collapse=", ")))
  if(!ok){say("AUDIT FAILED: xgboost is not installed");quit(save="no",status=3)}
  say("AUDIT OK");quit(save="no")
}

# ---------------------------------------------------------------- one tree task
if(MODE=="tree") {
  suppressMessages(library(xgboost))
  task<-as.integer(env("SLURM_ARRAY_TASK_ID",env("TREE_TASK","0")));nf<-length(TIERS)*length(SCHEMES)*K
  if(task<nf) {   # a cross-validation fit: tier, scheme, fold
    tier<-TIERS[task%/%(length(SCHEMES)*K)+1];sc<-SCHEMES[(task%/%K)%%length(SCHEMES)+1];fold<-task%%K+1
    tag<-sprintf("%s_%s_f%d",tier,sc,fold);feats<-tier_feats(tier)
    fo<-make_folds(pool,K,SEED[[sc]],sc);ho<-fo$fold[fo$unit]==fold;train<-pool[!ho,];hold<-pool[ho,]
    say(sprintf("task %d = tier %s, %s folds, fold %d: training %d casts, held out %d casts / %d dates / %d cruise visits (%d not in training)",task,tier,sc,fold,
      length(unique(train$cast_g)),length(unique(hold$cast_g)),length(unique(hold$date_g)),length(unique(hold$cruise_g)),length(setdiff(unique(hold$cruise_g),train$cruise_g))))
    t0<-proc.time()[["elapsed"]];T<-fit_tier(train,feats,LV,sc,SEED[[sc]]+100*fold,NTHREADS);secs<-proc.time()[["elapsed"]]-t0
    pr<-predict_tier(T,hold,feats,LV,NTHREADS)
    wgz(row_out(tier,sc,fold,hold,pr),file.path(FD,paste0(tag,"_rows.csv.gz")))
    X<-design(hold,feats,LV);G<-shap_groups(T$mean,X,NTHREADS)
    wcsv(cbind(tier=tier,scheme=sc,fold=fold,shap_table(G,as.character(hold$Ocean),hold)),file.path(FD,paste0(tag,"_shap.csv")))
    e<-hold$log_ratio-pr$mean
    sm<-data.frame(model=tier,scheme=sc,fold=fold,features=length(feats),columns=length(T$cols),max_depth=T$best$max_depth,rounds=T$rounds,q_rounds=T$qrounds,
      fit_min=round(secs/60,1),rmse=sqrt(mean(e^2)),cov90_raw=mean(hold$log_ratio>pr$q05&hold$log_ratio<pr$q95),cov90_cqr=mean(hold$log_ratio>pr$c90lo&hold$log_ratio<pr$c90hi))
    wcsv(sm,file.path(FD,paste0(tag,"_summary.csv")));print(sm,row.names=FALSE);say("TREE DONE",tag);quit(save="no")
  }
  # an explanation fit: one tier on all casts (inner split for depth / rounds on the date scheme, seed 3001)
  tier<-TIERS[task-nf+1];if(is.na(tier))stop("task ",task," is beyond the last explanation fit")
  feats<-tier_feats(tier);say(sprintf("task %d = explanation fit of tier %s on all %d casts",task,tier,length(unique(pool$cast_g))))
  T<-fit_tier(pool,feats,LV,"date",3001,NTHREADS)
  set.seed(7);i<-sort(sample(nrow(pool),min(SHAP_ROWS,nrow(pool))));d<-pool[i,];X<-design(d,feats,LV);G<-shap_groups(T$mean,X,NTHREADS)
  imp<-tryCatch({x<-as.data.frame(xgboost::xgb.importance(model=T$mean));x$group<-group_of(x$Feature);aggregate(Gain~group,x,sum)},error=function(e)NULL)
  st<-shap_table(G,as.character(d$Ocean),d);if(!is.null(imp))st$gain<-imp$Gain[match(st$feature,imp$group)]
  wcsv(cbind(tier=tier,st),file.path(OUT_DIR,sprintf("explain_%s_importance.csv",tier)))
  # SHAP dependence (the partial-dependence view): the SHAP value of a covariate against its value. Table = mean SHAP in
  # deciles of the covariate, by Ocean, for every covariate of the tier; sample of points for the plots.
  dep<-do.call(rbind,lapply(setdiff(colnames(G),c("Region","phase")),function(v){x<-as.numeric(d[[v]]);do.call(rbind,lapply(sort(unique(as.character(d$Ocean))),function(o){
    k<-as.character(d$Ocean)==o&is.finite(x);if(sum(k)<50)return(NULL);br<-unique(quantile(x[k],seq(0,1,0.1)));if(length(br)<3)return(NULL)
    b<-cut(x[k],br,include.lowest=TRUE);data.frame(tier=tier,feature=v,Ocean=o,bin=levels(b),x_mid=as.numeric(tapply(x[k],b,median)),shap=as.numeric(tapply(G[k,v],b,mean)),
      n=as.numeric(table(b)),stringsAsFactors=FALSE)}))}))
  wcsv(dep,file.path(OUT_DIR,sprintf("explain_%s_dependence.csv",tier)))
  set.seed(8);j<-sample(nrow(d),min(8000,nrow(d)))
  pts<-cbind(data.frame(Region=as.character(d$Region[j]),Ocean=as.character(d$Ocean[j]),depth=d$depth[j]),
    setNames(as.data.frame(lapply(setdiff(colnames(G),c("Region","phase")),function(v)as.numeric(d[[v]][j]))),paste0("x_",setdiff(colnames(G),c("Region","phase")))),
    setNames(as.data.frame(G[j,,drop=FALSE]),paste0("s_",colnames(G))))
  wgz(cbind(tier=tier,pts),file.path(OUT_DIR,sprintf("explain_%s_points.csv.gz",tier)))
  # Region x depth SHAP of depth + Region together: the tier's own "typical curve" component, for a look at shape
  wcsv(cbind(tier=tier,T$grid,chosen=T$grid$max_depth==T$best$max_depth,mean_rounds=T$rounds,q_rounds=T$qrounds),file.path(OUT_DIR,sprintf("explain_%s_tuning.csv",tier)))
  say("Mean |SHAP| (log-ratio units) by covariate, all rows and by Ocean:");print(st[,setdiff(names(st),"tier")],row.names=FALSE,digits=3)
  say("EXPLAIN DONE",tier);quit(save="no")
}

# ---------------------------------------------------------------- one B refit (r17.R code), row predictions
if(MODE=="b") {
  task<-as.integer(env("SLURM_ARRAY_TASK_ID",env("B_TASK","0")));sc<-SCHEMES[task%/%K+1];fold<-task%%K+1;tag<-sprintf("B_%s_f%d",sc,fold)
  m<-Filter(function(x)x$id=="B",models)[[1]]
  fo<-make_folds(pool,K,SEED[[sc]],sc);ho<-fo$fold[fo$unit]==fold;train<-pool[!ho,];hold<-pool[ho,]
  say(sprintf("task %d = model B, %s folds, fold %d: training %d casts, held out %d casts",task,sc,fold,length(unique(train$cast_g)),length(unique(hold$cast_g))))
  train<-factorize(train,train);hold<-factorize(hold,train)
  t0<-proc.time()[["elapsed"]];F<-fit_model(m,train);secs<-proc.time()[["elapsed"]]-t0;say(sprintf("fitted B in %.1f min, rho %.3f",secs/60,F$rho))
  # held-out rows as new casts (date and cast effects new, integrated out): Gaussian predictive on the log scale
  p<-parts(F,m,hold,train,"new");s<-sqrt(revar(p)+p$sigma^2)
  pr<-data.frame(mean=p$mu);for(j in seq_along(QA))pr[[sprintf("q%02d",round(100*QA[j]))]]<-p$mu+s*qnorm(QA[j])
  for(n in names(LEV)){l<-LEV[[n]];pr[[paste0(n,"lo")]]<-p$mu+s*qnorm(l[1]);pr[[paste0(n,"hi")]]<-p$mu+s*qnorm(l[2])}
  wgz(row_out("B",sc,fold,hold,pr),file.path(FD,paste0(tag,"_rows.csv.gz")))
  e<-hold$log_ratio-p$mu
  sm<-data.frame(model="B",scheme=sc,fold=fold,features=4,columns=NA,max_depth=NA,rounds=NA,q_rounds=NA,fit_min=round(secs/60,1),rmse=sqrt(mean(e^2)),
    cov90_raw=mean(hold$log_ratio>pr$c90lo&hold$log_ratio<pr$c90hi),cov90_cqr=NA)
  wcsv(sm,file.path(FD,paste0(tag,"_summary.csv")));print(sm,row.names=FALSE);say("B DONE",tag);quit(save="no")
}
