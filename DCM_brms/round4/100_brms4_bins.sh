#!/bin/bash
# brms round 4, binned copy (15 Dec 2026). Gage: is the speed-up from binning / averaging the depth rows worth it?
# Exactly the 1 m campaign of 98_brms4.sh (5 models x 100% at 500+500 / 1000+1000 / 2000+2000, and 75 / 50 / 25% of
# the casts x 3 subsets at 1000+1000; the SAME cast subsets, copied from the 1 m run), fitted to each cast's 5 m and
# 10 m depth bins: log(chl / surface) of a bin = mean of its 1 m rows' log ratios (geometric-mean ratio), dT and
# distance averaged, depth = mean depth (BIN_HOW=gmean). Plus, as a check of the averaging, the bin-centre 1 m row
# (thinning, BIN_HOW=mid; mgcv round 22 found averaged bins make the surface too narrow, centre rows did not) for the
# 100% fits at 1000+1000. Same chains, threads, memory and time limit as the 1 m fits, so wall time compares directly.
# Every score and curve is still computed on the 1 m data (AR(1) converted to one metre). The collate job compares
# with the 1 m run (speed-up, CPU hours, yardstick, change from the 1 m reference fit). 130 fits by default.
# Options: WIDTHS="5 10", MID=1 (bin-centre fits; 0 = none), MODELS, ITERS, FRACS, SEEDS, SUB_ITER (as 98_brms4.sh),
# ONE_M_RUN=<1 m run folder> (default: logs/latest_brms4_run.txt), DRY_ONLY=1.
set -euo pipefail
root=/ibex/user/meleg/DCM_MODEL
cd "$root"
src=$(cat logs/latest_brms1_run.txt)
[ -f "$src/settings.sh" ] && [ -f "$src/ibex_environment.sh" ] || { echo "brms round-1 run folder not found ($src)"; exit 1; }
one=${ONE_M_RUN:-$(cat logs/latest_brms4_run.txt 2>/dev/null || true)}
[ -n "$one" ] && [ -d "$one/subsets" ] || { echo "1 m brms4 run not found (logs/latest_brms4_run.txt; set ONE_M_RUN)"; exit 1; }
models=${MODELS:-"RR-R RR-YR RO-R OO-R RR-O"}; iters=${ITERS:-"500 1000 2000"}; fracs=${FRACS:-"75 50 25"}; seeds=${SEEDS:-"1 2 3"}; subit=${SUB_ITER:-1000}
widths=${WIDTHS:-"5 10"}; mid=${MID:-1}
run=$root/brms4/bins_$(date -u +%Y%m%dT%H%M%SZ); mkdir -p "$run/logs"
cp -r "$one/subsets" "$run/subsets"; cp "$src/ibex_environment.sh" "$run/"
{ grep -v "^export BACKEND" "$src/settings.sh"; echo "export OUT_DIR=$run/results SUB_DIR=$run/subsets COMPARE_DIRS=$one/results POOL=primary_p100_all BACKEND=cmdstanr CHAINS=4 ADAPT_DELTA=0.95 TREEDEPTH=12 CURVE_DRAWS=400 NREP=5 NEAR_KM='2 5' FAMILY=${FAMILY:-gaussian}"; } > "$run/settings.sh"
echo "run dir:  $run"; echo "1 m run:  $one (subsets copied; compared in collate)"; echo "models:   $models"; echo "bin widths: $widths m (mean log ratio per bin)$([ "$mid" = 1 ] && echo "; bin-centre rows for the 100% fits at 1000 + 1000" || true)"
cat > "$run/brms4.R" <<'EOF_R'
#!/usr/bin/env Rscript
# brms round 4 (15 Dec 2026): Bayesian fits of the simple mgcv winners (rounds 23-25), on ALL 1 m rows, with a
# data-amount and iteration test.
# Response y = log(chl / surface chl) (surface = median chl at 5-15 m). Gaussian residuals (as in mgcv; FAMILY=student
# possible), residual SD (sigma) by Region x depth, AR(1) residuals between neighbouring metres of a cast.
# Mean: sum-coded Region + Region depth curves (k 15) + dT term + distance term + one random date offset anchored at
# 10 m (a10 = 0 at 10 m, 1 from 30 m), no cast effects, no bumps. Models (mgcv names):
#   RR-R   dT x depth and distance x depth by Region, date SD by Region          (Gage's base, round 23-25)
#   RR-YR  RR-R + Region x year anchored offset (round 25 winner in-sample)
#   RO-R   dT by Region, distance by Ocean, date SD by Region                     (round 23 best held out)
#   OO-R   dT and distance by Ocean, date SD by Region                            (round 23 best simple in-sample)
#   RR-O   RR-R with the date SD by Ocean
# Campaign (98_brms4.sh): every model on 100% of the 1080 usable casts (primary_p100_all) at three run lengths
# (warm-up = sampling = 500, 1000, 2000 per chain), and on 75%, 50% and 25% of the casts (3 different random subsets
# each, stratified by Region, the same subsets for every model) at 1000 + 1000.
# Each fit then computes, from CURVE_DRAWS posterior draws:
#   yardstick  Gage's in-sample score: P(chl / surface > 1.5, 2, 3, 4, 5, 6x) for a new cast on a new date at each
#              cast's own dT and distance (Region x year effect kept, as mgcv), averaged by Region x 1 m depth, minus the
#              observed share; mean |difference| over cells and thresholds, for the training casts, the left-out
#              casts (subsets only) and all 1080 casts
#   typical    typical-cast curve (exp of the mean log ratio, a new date and, for RR-YR, a new year), P(> k) and
#              quantiles for a new cast, at own distance and with every cast at 2 km and 5 km; peak ratio, peak depth,
#              FWHM and integrated excess (10-150 m) per Region with 90% intervals
# MODE=subsets writes the cast subsets; DRY=1 checks data and Stan code; MODE=fit fits then runs post;
# MODE=post reruns post on a saved fit; MODE=collate compares all finished fits (tables, plots, zip).
# MODE=loo: leave-one-cast-out PSIS-LOO of a saved 1 m fit; MODE=rescue: builds the fit from the post-warm-up draws
# CmdStan wrote before a fit hit the time limit, then runs post (RESCUE_MIN_DRAWS per chain, default 50).
# Settings: MODEL, FIT_ID, FRAC (100), SEED, SUB_DIR, POOL (primary_p100_all), FAMILY (gaussian), CHAINS (4),
# THREADS (per chain; threaded AR(1) code), ITER (total per chain), WARMUP, ADAPT_DELTA (0.95), TREEDEPTH (12),
# CURVE_DRAWS (400), NREP (5), NEAR_KM ("2 5"), SAVE_DRAWS (1 = save curve draws), SUBSAMPLE_CASTS (tests only).
# Depth binning (100_brms4_bins.sh, Gage 15 Dec: is the speed-up worth it?): BIN (1 = every 1 m row; 5 or 10 = fit each
# cast's bins of BIN m from 10 m) and BIN_HOW (gmean = mean of log(chl / surface) over the bin's rows, i.e. the geometric
# mean ratio, other columns averaged, depth = mean depth; mid = the single 1 m row at the bin centre). Only the training
# rows are binned: every score and curve is still computed for every 1 m row, with the AR(1) coefficient converted to
# one metre (phi_1m = phi_bin^(1 / BIN)). COMPARE_DIRS (collate): results folders of other runs to compare with.
# AR_FORM (16 Dec): brms (default, brms's ar(): sigma = innovation SD) or stat (mgcv's stationary AR(1): sigma = SD of each
# row, correlation ar^|depth gap| with ar per metre; speed test 105_brms4_arstat.sh after the binned fits hit max tree depth).
options(warn=1,width=220)
env<-function(n,d)Sys.getenv(n,d)
DATA_DIR<-env("DATA_DIR","data");OUT_DIR<-env("OUT_DIR","brms4_results");CTD_INPUT<-env("CTD_INPUT","data/raw/CTD_NOAA_WHOI_KAUST.csv")
MODEL<-env("MODEL","RR-R");MODE<-env("MODE","fit");POOL<-env("POOL","primary_p100_all");FAMILY<-env("FAMILY","gaussian")
FIT_ID<-env("FIT_ID",MODEL);FRAC<-as.integer(env("FRAC","100"));SEED<-as.integer(env("SEED","0"));SUB_DIR<-env("SUB_DIR",file.path(OUT_DIR,"..","subsets"))
NREP<-as.integer(env("NREP","5"));NEAR<-as.numeric(strsplit(env("NEAR_KM","2 5")," +")[[1]])
for(d in c("fits","curves","plots","diag"))dir.create(file.path(OUT_DIR,d),recursive=TRUE,showWarnings=FALSE)
say<-function(...){cat(format(Sys.time(),"%Y-%m-%d %H:%M:%S"),...,"\n");flush.console()}
TH<-c(0.5,1,2,3,4,5)   # chl_norm thresholds = chl / surface 1.5, 2, 3, 4, 5, 6x (the yardstick thresholds)
KGRID<-c(1.1,1.25,1.5,2,2.5,3,4,5,6,8,10,15,20,30,50)   # chl / surface thresholds for the exceedance curves
K6<-match(c(1.5,2,3,4,5,6),KGRID)
QP<-c(0.05,0.25,0.5,0.75,0.95)
THIN<-1L
BIN<-as.integer(env("BIN","1"));BIN_HOW<-env("BIN_HOW","gmean")
AR_FORM<-env("AR_FORM","brms")   # brms = brms's ar() (sigma = innovation SD); stat = stationary AR(1) as mgcv (105_brms4_arstat.sh)
if(!AR_FORM%in%c("brms","stat"))stop("AR_FORM must be brms or stat")
lse<-function(x){m<-max(x);if(!is.finite(m))return(m);m+log(sum(exp(x-m)))}
# ---------------------------------------------------------------- data
read_set<-function(name){p<-file.path(DATA_DIR,paste0(name,".rds"));if(!file.exists(p))stop("Missing data file: ",p)
  d<-readRDS(p);if(is.list(d)&&!is.data.frame(d)&&!is.null(d$model_data))d<-d$model_data;as.data.frame(d)}
# Temperature, salinity, density and PAR from the raw CTD file, matched to model rows by
# cast_key and depth. cast_key is rebuilt exactly as DCM_Ibex_workflow/01_prepare_data.R does.
VARS<-c("temp","sal","sig0","par")
env_table<-function(path) {
  if(!file.exists(path)){say("No raw CTD file at",path);return(NULL)}
  raw<-read.csv(path,stringsAsFactors=FALSE,check.names=FALSE)
  say("Raw CTD columns:",paste(names(raw),collapse=", "))
  pick<-function(a){h<-intersect(a,names(raw));if(!length(h))stop("Raw CTD lacks ",paste(a,collapse="/"));raw[[h[1]]]}
  co<-function(a){x<-rep(NA_real_,nrow(raw));for(h in intersect(a,names(raw))){v<-suppressWarnings(as.numeric(raw[[h]]));i<-is.na(x)&is.finite(v);x[i]<-v[i]};x}
  region<-trimws(as.character(pick(c("Region.x","Region"))));region[region=="Hawaiian"&!is.na(region)]<-"Hawiian"
  loc<-trimws(as.character(raw$LocationCode));loc[is.na(loc)|!nzchar(loc)|tolower(loc)=="not specified"]<-"<missing:LocationCode>"
  ocean<-ifelse(region%in%c("North RS","Central RS","South RS","KAUST"),"RedSea",
    ifelse(region%in%c("NWHI","Samoa","Mariana","Hawiian","Equatorial"),"Pacific","Other"))
  date<-as.character(as.Date(substr(as.character(pick(c("UTCDate.x","date_raw","date"))),1,10)))
  key<-paste(loc,region,as.character(pick(c("DeepCTDID","cast_id"))),ocean,date,sep="\034")
  depth<-suppressWarnings(as.numeric(pick(c("Depth_m","depth"))));temp<-suppressWarnings(as.numeric(pick(c("Temp_DegC","temperature"))))
  sal<-co(c("Saln_PSU","salinity"));par<-co("par")
  sal[!(sal>2&sal<45)]<-NA;par[!(par>=0)]<-NA
  # Density anomaly sigma0 (kg/m3 - 1000). TEOS-10 from T, S, pressure and position when gsw is
  # installed; otherwise (or where that fails) the sigma-theta / sigma-t column already in the file.
  sig0<-rep(NA_real_,nrow(raw));how<-"none"
  if(requireNamespace("gsw",quietly=TRUE)) {
    lat<-co(c("lat","Latitude"));lon<-co(c("lon","Longitude"))
    lat<-ave(lat,key,FUN=function(x)if(all(is.na(x)))x else replace(x,is.na(x),median(x,na.rm=TRUE)))
    lon<-ave(lon,key,FUN=function(x)if(all(is.na(x)))x else replace(x,is.na(x),median(x,na.rm=TRUE)))
    p<-co(c("Pressure_db","pressure"));i<-!is.finite(p)&is.finite(lat);p[i]<-gsw::gsw_p_from_z(-depth[i],lat[i])
    ok<-is.finite(sal)&is.finite(temp)&is.finite(p)&is.finite(lat)&is.finite(lon)
    if(any(ok)){SA<-gsw::gsw_SA_from_SP(sal[ok],p[ok],lon[ok],lat[ok]);CT<-gsw::gsw_CT_from_t(SA,temp[ok],p[ok]);sig0[ok]<-gsw::gsw_sigma0(SA,CT)}
    how<-sprintf("TEOS-10 (gsw) on %.1f%% of rows",100*mean(is.finite(sig0)))
  } else say("R package gsw is not installed: density taken from the sigma-theta / sigma-t columns of the raw file")
  fb<-co(c("sigma_theta","sigmaTheta","Density_Sigmat"));fb[fb>500&is.finite(fb)]<-fb[fb>500&is.finite(fb)]-1000
  i<-!is.finite(sig0)&is.finite(fb);sig0[i]<-fb[i]
  say(sprintf("Density: %s, file columns on %.1f%% more; missing on %.1f%% of rows",how,100*mean(i),100*mean(!is.finite(sig0))))
  ok<-is.finite(depth)
  rowkey<-paste(key[ok],sprintf("%.3f",depth[ok]),sep="@")
  vals<-list(temp=temp,sal=sal,sig0=sig0,par=par)
  out<-list()
  for(v in VARS) {
    x<-vals[[v]][ok];f<-is.finite(x)
    s<-f&depth[ok]>=5&depth[ok]<=15
    out[[v]]<-tapply(x[f],rowkey[f],mean);out[[paste0(v,"_surface")]]<-tapply(x[s],key[ok][s],median)
  }
  out
}
add_env<-function(d,tt,name) {
  if(is.null(tt)){for(v in VARS)d[[v]]<-NA_real_;d$dT<-NA_real_;return(d)}
  k<-paste(as.character(d$cast_key),sprintf("%.3f",as.numeric(d$depth)),sep="@");ck<-as.character(d$cast_key)
  cov<-c()
  for(v in VARS) {
    x<-as.numeric(tt[[v]][k]);miss<-!is.finite(x)
    for(c in unique(ck[miss])){i<-which(ck==c);g<-is.finite(x[i])   # fill gaps by interpolation over depth within the cast
      if(sum(g)>=2&&any(!g))x[i[!g]]<-approx(d$depth[i][g],x[i][g],d$depth[i][!g],rule=2)$y}
    sf<-as.numeric(tt[[paste0(v,"_surface")]][ck])
    nos<-!is.finite(sf);if(any(nos))sf[nos]<-ave(x,ck,FUN=function(z){y<-z[is.finite(z)];if(length(y))rep(y[1],length(z)) else z})[nos]   # no 5-15 m data: shallowest value
    d[[v]]<-x;d[[paste0(v,"_surface")]]<-sf
    cov[v]<-sprintf("%s %.1f%% rows / %.1f%% casts",v,100*mean(is.finite(x)),100*mean(tapply(is.finite(x),ck,all)))
  }
  d$dT<-d$temp_surface-d$temp            # temperature drop below the surface value
  d$dS<-d$sal-d$sal_surface               # salinity change from the surface
  d$dRho<-d$sig0-d$sig0_surface           # density increase below the surface
  d$lpar<-log(pmax(d$par,1e-3*d$par_surface)/d$par_surface)   # light as a log fraction of surface PAR
  d$lpar[!is.finite(d$par_surface)|d$par_surface<=0]<-NA
  say(sprintf("Matched %-32s rows %6d: %s",name,nrow(d),paste(cov,collapse=" | ")))
  d
}
# Cruise of each cast (round 17): DeepCTDID prefix of two letters + 4 digits (HA1305028 -> HA1305), else runs
# of dates within an Ocean at most 10 days apart. cruise_g = one Region visit of one cruise.
cruise_of<-function(d) {
  id<-vapply(strsplit(as.character(d$cast_key),"\034",fixed=TRUE),function(z)if(length(z)>=3)z[3] else "",character(1))
  out<-ifelse(grepl("^[A-Za-z]{2}[0-9]{4}",id),toupper(substr(id,1,6)),NA_character_)
  dt<-as.Date(as.character(d$date));i<-is.na(out)
  for(o in unique(as.character(d$Ocean[i]))){j<-which(i&as.character(d$Ocean)==o);u<-sort(unique(dt[j]));run<-cumsum(c(1,diff(as.numeric(u))>10))
    st<-tapply(u,run,min);out[j]<-paste0("dates_from_",format(as.Date(st[as.character(run[match(dt[j],u)])],origin="1970-01-01"),"%Y-%m-%d"))}
  out
}
features<-function(d) {
  d$chl_norm<-as.numeric(d$chl_norm);d$depth<-as.numeric(d$depth)
  d$ratio<-pmax(d$chl_norm+1,0.01);d$log_ratio<-log(d$ratio);d$log10_ratio<-log10(d$ratio)
  d$cat<-1L+as.integer(rowSums(outer(d$chl_norm,TH,">")))
  d$Region<-as.character(d$Region);d$Ocean<-as.character(d$Ocean);d$enso<-as.character(d$enso)
  d$date_g<-paste(d$Ocean,d$Region,as.character(d$date),sep=":");d$cast_g<-as.character(d$cast_key)
  d$cruise_g<-paste(d$Ocean,d$Region,cruise_of(d),sep=":")
  d$depth_s<-(d$depth-80)/50
  d$mld<-as.numeric(d$MLD_temp_MIX);d$ldist<-as.numeric(d$log10_distance);d$dist<-10^d$ldist
  d$dml<-pmin(pmax(d$depth-d$mld,-100),140)           # depth relative to the MLD (spread model)
  d$h<-pmin(pmax(d$depth-d$mld,0)/30,1)               # 0 in the mixed layer, 1 from 30 m below it
  d$h_s<-d$h*d$depth_s
  d$depth_half<-d$depth-0.5*d$mld
  d$a10<-pmin(pmax(d$depth-10,0)/20,1)                # 0 at the 10 m reference, 1 from 30 m
  d$a10_s<-d$a10*d$depth_s
  d$a10c_s<-d$a10*(pmin(d$depth,100)-80)/50          # anchored slope that stops growing below 100 m
  d$a50<-pmin(pmax(d$depth-10,0)/40,1)                # 0 at 10 m, 1 from 50 m
  d$depth_q25<-d$depth-0.25*d$mld;d$depth_q75<-d$depth-0.75*d$mld;d$depth_full<-d$depth-d$mld
  d$lmld<-log(pmax(d$mld,1))
  d$depth_rel<-log(d$depth/pmax(d$mld,5))           # depth on a ratio scale relative to the MLD
  d<-d[is.finite(d$chl_norm)&is.finite(d$depth)&is.finite(d$mld)&is.finite(d$ldist),,drop=FALSE]
  d[order(d$cast_g,d$depth),,drop=FALSE]
}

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
# ---------------------------------------------------------------- threaded AR(1)
# AR_FORM=stat (16 Dec, after the first binned fits ran at max tree depth with ar ~ 1 between 5 m bins): mgcv's stationary
# AR(1) instead of brms's form. sigma is then the SD of each row (not the innovation SD), and the residual of a row given the
# row above (gap g m) is normal with mean sigma_n * r * z_(n-1) and SD sigma_n * sqrt(1 - r^2), r = ar^g, z = residual / sigma:
# the exact likelihood of Cov(e_i, e_j) = sigma_i sigma_j ar^|depth_i - depth_j| within a cast. ar lies in (0, 1) per metre.
# brms will not split a chain across threads (reduce_sum) for a model with ar() on a Gaussian or
# Student-t family ("Threading is not supported for this ARMA model", brms 2.23). The AR(1) here is
# brms's default form (cov = FALSE): each row's mean gets ar[1] x the residual of the metre above in the
# same cast. That only needs whole casts inside one slice, so: take brms's threaded code for the model
# WITHOUT ar(), make reduce_sum slice over casts instead of rows, and add the AR term inside each slice.
# The ar declaration and any prior on it are copied from brms's own code for the AR model, so the log
# density is identical (checked to 1e-6 on a test model). The draws go into an empty brmsfit of the AR
# model, so everything downstream (draw names, posterior_epred, scoring) is unchanged.
# AR(1) date profiles (DATE_AR=1): data, parameters (standard normal zda, SDs sda per Pacific Region x bump, prior as
# brms's sd prior), the OU recursion Dar (non-centred), and the row term Eb_a[row] * Dar[date of row]' added to mu
# inside each slice before the AR(1) residual term.
date_ar_table<-function(d){p<-!(as.character(d$Region)%in%RSR)
  x<-unique(data.frame(Region=as.character(d$Region[p]),date_g=as.character(d$date_g[p]),day=d$day[p],stringsAsFactors=FALSE))
  x<-x[order(x$Region,x$day),];rownames(x)<-NULL;x$idx<-seq_len(nrow(x));x$reg<-as.integer(factor(x$Region))
  same<-c(FALSE,x$Region[-1]==x$Region[-nrow(x)]);gap<-c(0,diff(x$day))
  if(any(same&gap<=0))stop("AR(1) dates: two dates of one Region on the same day");x$phi<-ifelse(same,exp(-gap/DATE_R),0);x}
date_ar_data<-function(d,tab){i<-match(as.character(d$date_g),tab$date_g);i[is.na(i)]<-0L
  if(any(i==0&!(as.character(d$Region)%in%RSR)))stop("AR(1) dates: Pacific rows without a date in the table")
  list(Nda=nrow(tab),Npa=max(tab$reg),NBa=length(BUMP_C),dreg_a=tab$reg,dphi_a=tab$phi,didx_a=as.integer(i),Eb_a=as.matrix(d[,PCOL,drop=FALSE]))}
thread_ar_code<-function(code,code_ar) {
  sub1<-function(pat,rep,x){if(!grepl(pat,x,fixed=TRUE)){l<-strsplit(x,"\n")[[1]];cat("Stan code block lines:\n",paste(grep("\\{$|lprior|target \\+=",l,value=TRUE)[1:60],collapse="\n"),"\n")
    stop("threaded AR: pattern not found: ",pat)};sub(pat,rep,x,fixed=TRUE)}
  la<-strsplit(code_ar,"\n")[[1]];decl<-grep("\\[Kar\\] ar;",la,value=TRUE);if(length(decl)!=1)stop("threaded AR: ar declaration not found")
  decl<-sub("[Kar]","[1]",decl,fixed=TRUE);if(AR_FORM=="stat")decl<-"  vector<lower=0, upper=1>[1] ar;  // AR(1) correlation between rows 1 m apart (stationary form)";arpr<-grep("lprior \\+= .*\\(ar \\|",la,value=TRUE)
  # Stan's old "int[] x" argument syntax (brms < 2.21) is rejected by CmdStan >= 2.33; write the new
  # "array[] int x" form throughout so the code compiles with either brms version.
  code<-gsub("(^|[(, ])int\\[\\] ","\\1array[] int ",code)
  code<-gsub("\n(\\s+)int ([A-Za-z_][A-Za-z0-9_]*)\\[([^]]+)\\]( =|;)","\n\\1array[\\3] int \\2\\4",code)
  DA<-if(DATE_AR)"matrix Dar, data array[] int didx_a, data matrix Eb_a, " else ""
  code<-sub1("real partial_log_lik_lpmf(array[] int seq, int start, int end, data vector Y,",
    paste0("real partial_log_lik_lpmf(array[] int seq, int cstart, int cend, vector ar, ",DA,if(AR_FORM=="stat")"data vector dgap, " else "","data array[] int cast_start, data array[] int cast_end, data array[] int cast_first, data vector Y,"),code)
  code<-sub1("    real ptarget = 0;\n    int N = end - start + 1;","    real ptarget = 0;\n    int start = cast_start[cstart];\n    int end = cast_end[cend];\n    int N = end - start + 1;",code)
  m<-regexpr("\n    ptarget \\+= [a-z_]+_lpdf\\(Y\\[start:end\\]",code);if(m<0)stop("threaded AR: likelihood line not found")
  dat<-if(DATE_AR)"\n    for (n in 1:N) {\n      int nn = n + start - 1;\n      if (didx_a[nn] > 0) mu[n] += Eb_a[nn] * Dar[didx_a[nn]]';\n    }" else ""
  arb<-if(AR_FORM=="stat")paste0("\n    {\n      // stationary AR(1) (AR_FORM=stat, as mgcv): sigma = SD of each row, corr(row, row above) = ar^(depth gap in m)",
      "\n      vector[N] zr = (Y[start:end] - mu) ./ sigma;\n      for (n in 2:N) {\n        int nn = n + start - 1;\n        if (cast_first[nn] == 0) {",
      "\n          real r = pow(ar[1], dgap[nn]);\n          mu[n] += sigma[n] * r * zr[n - 1];\n          sigma[n] *= sqrt(1 - square(r));\n        }\n      }\n    }") else
    "\n    {\n      vector[N] err = Y[start:end] - mu;\n      for (n in 2:N) {\n        if (cast_first[n + start - 1] == 0) mu[n] += ar[1] * err[n - 1];\n      }\n    }"
  code<-paste0(substr(code,1,m-1),dat,arb,substring(code,m))
  code<-sub1("  int<lower=1> N;  // total number of observations\n","  int<lower=1> N;  // total number of observations\n  int<lower=1> Ncast;  // casts (rows sorted by cast, then depth)\n  array[Ncast] int cast_start;\n  array[Ncast] int cast_end;\n  array[N] int cast_first;  // 1 on the first row of each cast\n",code)
  if(AR_FORM=="stat")code<-sub1("  array[N] int cast_first;  // 1 on the first row of each cast\n","  array[N] int cast_first;  // 1 on the first row of each cast\n  vector<lower=0>[N] dgap;  // depth step (m) to the row above in the cast (1 on first rows, unused)\n",code)
  if(DATE_AR) {
    code<-sub1("  array[N] int cast_first;  // 1 on the first row of each cast\n",paste0("  array[N] int cast_first;  // 1 on the first row of each cast\n",
      "  int<lower=1> Nda;  // Pacific dates (AR(1) date profiles)\n  int<lower=1> Npa;  // Pacific Regions\n  int<lower=1> NBa;  // bumps\n",
      "  array[Nda] int<lower=1> dreg_a;\n  vector<lower=0, upper=1>[Nda] dphi_a;  // exp(-gap / R) to the previous date of the Region, 0 at its first date\n",
      "  array[N] int<lower=0> didx_a;  // date of each row (0 = Red Sea)\n  matrix[N, NBa] Eb_a;  // bumps on Pacific rows\n"),code)
    code<-sub1("\nparameters {\n","\nparameters {\n  matrix[Nda, NBa] zda;\n  matrix<lower=0>[Npa, NBa] sda;\n",code)
    # Placed so it does not depend on how a brms version words its own lines: Dar is declared first in transformed
    # parameters and computed at the end of that block; its priors go at the end of the model block.
    code<-sub1("\ntransformed parameters {\n","\ntransformed parameters {\n  matrix[Nda, NBa] Dar;  // AR(1) date profiles\n",code)
    code<-sub1("\n}\nmodel {\n",paste0("\n  for (j in 1:NBa) {\n    real x = 0;\n    for (d in 1:Nda) {\n      x = dphi_a[d] * x + sqrt(1 - square(dphi_a[d])) * zda[d, j];\n      Dar[d, j] = sda[dreg_a[d], j] * x;\n    }\n  }\n}\nmodel {\n"),code)
    code<-sub1("\n}\ngenerated quantities {\n",paste0("\n  target += student_t_lpdf(to_vector(sda) | 3, 0, 1) - Npa * NBa * student_t_lccdf(0 | 3, 0, 1);\n  target += std_normal_lpdf(to_vector(zda));\n}\ngenerated quantities {\n"),code)
  }
  code<-sub1("transformed data {\n","transformed data {\n  array[Ncast] int seq_cast = sequence(1, Ncast);\n",code)
  code<-sub1("\nparameters {\n",paste0("\nparameters {\n",decl,"\n"),code)
  lp<-"  real lprior = 0;  // prior contributions to the log posterior\n"
  if(length(arpr))code<-sub1(lp,paste0(lp,paste(arpr,collapse="\n"),"\n"),code)
  sub1("target += reduce_sum(partial_log_lik_lpmf, seq, grainsize, Y,",paste0("target += reduce_sum(partial_log_lik_lpmf, seq_cast, grainsize, ar, ",if(DATE_AR)"Dar, didx_a, Eb_a, " else "",if(AR_FORM=="stat")"dgap, " else "","cast_start, cast_end, cast_first, Y,"),code)
}
cast_data<-function(g){g<-as.character(g);n<-length(g);first<-c(TRUE,g[-1]!=g[-n]);if(any(duplicated(g[first])))stop("threaded AR: rows must be sorted by cast")
  s<-which(first);list(Ncast=length(s),cast_start=s,cast_end=c(s[-1]-1L,n),cast_first=as.integer(first))}
# depth step to the row above in the same cast (AR_FORM=stat), 1 on first rows (not used there)
gap_data<-function(g,depth){first<-cast_data(g)$cast_first==1;dg<-c(1,diff(depth));dg[first]<-1
  if(any(dg<=0))stop("stationary AR: depth must increase within each cast");list(dgap=as.numeric(dg))}
# Read CmdStan CSV files into a brmsfit of form (with ar()), keeping the same Stan variables brms keeps
# (brms:::exclude_pars drops the z_ helpers, centred intercepts, etc.). brms's reader is the one brms uses after
# every cmdstanr fit. Fallback: rstan's reader, on copies whose true/false header values are rewritten as 1/0
# (CmdStan >= 2.33 writes words there, which rstan 2.32 cannot parse).
csv_to_brmsfit<-function(files,form,data,family,prior,stan_vars=NULL) {
  fit<-brms::brm(form,data=data,family=family,prior=prior,empty=TRUE)
  keep<-if(is.null(stan_vars))NULL else tryCatch(setdiff(stan_vars,brms:::exclude_pars(fit)),error=function(e)stan_vars[!grepl("^(z_|zs_)",stan_vars)])
  sf<-tryCatch(brms:::read_csv_as_stanfit(files,variables=keep),error=function(e){
    say("brms CSV reader failed (",conditionMessage(e),"); using rstan::read_stan_csv")
    fx<-file.path(tempdir(),paste0("rs_",basename(files)))
    for(i in seq_along(files)){l<-readLines(files[i]);h<-startsWith(l,"#");l[h]<-sub("= true( \\(Default\\))?$","= 1\\1",sub("= false( \\(Default\\))?$","= 0\\1",l[h]));writeLines(l,fx[i])}
    rstan::read_stan_csv(fx)})
  fit$fit<-sf;brms::rename_pars(fit)
}
# Fit the AR model with threads; returns a brmsfit of form (with ar()) holding the draws.
fit_threaded_ar<-function(form,form_no,data,family,prior,threads,chains,iter,warmup,control,out_dir,backend="cmdstanr",seed=1234) {
  thr<-brms::threading(threads)
  code<-thread_ar_code(brms::make_stancode(form_no,data=data,family=family,prior=prior,threads=thr),brms::make_stancode(form,data=data,family=family,prior=prior))
  writeLines(code,file.path(out_dir,"threaded_ar.stan"))
  sd<-c(unclass(brms::make_standata(form_no,data=data,family=family,prior=prior,threads=thr)),cast_data(data$cast_f))
  if(AR_FORM=="stat"){sd<-c(sd,gap_data(data$cast_f,data$depth));say(sprintf("stationary AR(1): depth steps inside casts median %g m, range %g-%g m",median(sd$dgap[sd$cast_first==0]),min(sd$dgap[sd$cast_first==0]),max(sd$dgap[sd$cast_first==0])))}
  tab<-NULL;if(DATE_AR){tab<-date_ar_table(data);sd<-c(sd,date_ar_data(data,tab));say(sprintf("AR(1) date profiles: %d Pacific dates in %d Regions, range %g days",nrow(tab),max(tab$reg),DATE_R))}
  # brms sets grainsize in rows (N / (2 x threads)); here reduce_sum slices casts, so count casts instead
  sd$grainsize<-max(1L,as.integer(ceiling(sd$Ncast/(2*threads))))
  if(backend=="cmdstanr") {
    mod<-cmdstanr::cmdstan_model(cmdstanr::write_stan_file(code,dir=out_dir),cpp_options=list(stan_threads=TRUE))
    fc<-mod$sample(data=sd,chains=chains,parallel_chains=chains,threads_per_chain=threads,iter_warmup=warmup,iter_sampling=iter-warmup,
      adapt_delta=control$adapt_delta,max_treedepth=control$max_treedepth,init=0,seed=seed,refresh=20,output_dir=out_dir)
    fit<-csv_to_brmsfit(fc$output_files(),form,data,family,prior,stan_vars=setdiff(fc$metadata()$stan_variables,"zda"));fit$date_ar<-tab;fit
  } else {
    fit<-brms::brm(form,data=data,family=family,prior=prior,empty=TRUE)
    fit$fit<-rstan::stan(model_code=code,data=sd,chains=chains,cores=chains,iter=iter,warmup=warmup,init=0,seed=seed,refresh=0,control=control)
    fit<-brms::rename_pars(fit);fit$date_ar<-tab;fit
  }
}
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
EOF_R
(cd "$run" && md5sum -c --quiet) <<SUMS || { echo "embedded brms4.R corrupted (bad download/upload?); nothing submitted"; exit 1; }
6416efc2449364c2a4dcc2c5bf88fdf4  brms4.R
SUMS
# task table: group, fit id, model, % of casts, subset seed, total iterations per chain, warm-up, bin width, bin method
: > "$run/tasks.tsv"
for w in $widths; do
  for m in $models; do for it in $iters; do printf "w%sf100\t%s_f100_it%d_b%sgm\t%s\t100\t0\t%d\t%d\t%s\tgmean\n" "$w" "$m" "$it" "$w" "$m" $((2*it)) "$it" "$w"; done; done >> "$run/tasks.tsv"
  if [ "$mid" = 1 ]; then for m in $models; do printf "w%sf100\t%s_f100_it1000_b%smid\t%s\t100\t0\t2000\t1000\t%s\tmid\n" "$w" "$m" "$w" "$m" "$w"; done >> "$run/tasks.tsv"; fi
  for f in $fracs; do for m in $models; do for s in $seeds; do printf "w%sf%d\t%s_f%d_s%d_b%sgm\t%s\t%d\t%d\t%d\t%d\t%s\tgmean\n" "$w" "$f" "$m" "$f" "$s" "$w" "$m" "$f" "$s" $((2*subit)) "$subit" "$w"; done; done; done >> "$run/tasks.tsv"
done
declare -A THR=( [100]=8 [75]=6 [50]=4 [25]=2 ) MEM=( [100]=64 [75]=48 [50]=32 [25]=24 )
groups=""
for w in $widths; do for f in 100 $fracs; do
  gname=w${w}f$f; grep -P "^$gname\t" "$run/tasks.tsv" > "$run/tasks_$gname.tsv" || true; n=$(wc -l < "$run/tasks_$gname.tsv"); [ "$n" -gt 0 ] || continue
  t=${THR[$f]:-4}; mem=${MEM[$f]:-48}; sd=$([ "$f" = 100 ] && echo 1 || echo 0); groups="$groups $gname"
cat > "$run/fit_$gname.slurm" <<EOF_SLURM
#!/bin/bash
#SBATCH --job-name=dcm-b4b-$gname
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=$((4*t))
#SBATCH --mem=${mem}G
#SBATCH --time=14-00:00:00
#SBATCH --array=1-$n
#SBATCH --output=$run/logs/${gname}_%a.log
source $run/ibex_environment.sh
source $run/settings.sh
IFS=\$'\t' read -r grp fit model frac seed iter warmup bin how < <(sed -n "\${SLURM_ARRAY_TASK_ID}p" $run/tasks_$gname.tsv)
ln -sf ${gname}_\${SLURM_ARRAY_TASK_ID}.log $run/logs/\$fit.log
export MODEL=\$model FIT_ID=\$fit FRAC=\$frac SEED=\$seed ITER=\$iter WARMUP=\$warmup BIN=\$bin BIN_HOW=\$how THREADS=$t SAVE_DRAWS=$sd MODE=\${MODE:-fit}
date -u; hostname; echo "fit \$fit: \$model, \$frac% of casts (subset \$seed), \$bin m bins (\$how), \$warmup + \$((iter-warmup)) iterations, $t threads x 4 chains"
Rscript --vanilla $run/brms4.R
date -u
EOF_SLURM
done; done
cat > "$run/collate.slurm" <<EOF_SLURM
#!/bin/bash
#SBATCH --job-name=dcm-b4b-collate
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH --output=$run/logs/collate_%j.log
source $run/ibex_environment.sh
source $run/settings.sh
MODE=collate Rscript --vanilla $run/brms4.R
EOF_SLURM
echo "fits: $(wc -l < "$run/tasks.tsv")"
first=$(head -1 "$run/tasks.tsv" | cut -f8)
echo; echo "=== check on a compute node (srun; loads the data, bins it, writes the Stan code; nothing is fitted)"
if ! srun --partition=batch --job-name=dcm-b4b-check --nodes=1 --ntasks=1 --cpus-per-task=2 --mem=32G --time=01:00:00 \
  bash -c "source $run/ibex_environment.sh >/dev/null 2>&1; source $run/settings.sh; DRY=1 BIN=$first BIN_HOW=gmean Rscript --vanilla $run/brms4.R"; then
  echo "CHECK FAILED: nothing submitted. Paste this output to Claude."; exit 3; fi
echo "$run" > logs/latest_brms4_bins_run.txt
[ "${DRY_ONLY:-0}" = 1 ] && { echo "DRY_ONLY=1: nothing submitted"; exit 0; }
echo; echo "=== submitting"
ids=""
for g in $groups; do j=$(sbatch --parsable "$run/fit_$g.slurm"); echo "dcm-b4b-$g  array $j ($(wc -l < "$run/tasks_$g.tsv") fits)"; ids="$ids:$j"; done
c=$(sbatch --parsable --dependency=afterany$ids "$run/collate.slurm"); echo "dcm-b4b-collate $c (waits for all binned fits; compares with the 1 m run)"
sleep 3; squeue -u "${USER:-$(whoami)}" -o "%.18i %.20j %.9T %.10M %.6C %R" | grep -E "JOBID|dcm-b4b" | head -20 || true
echo "=== END. Progress: bash 101_brms4_bins_status.sh   (re-collate now: COLLATE=1 bash 101_brms4_bins_status.sh)"
