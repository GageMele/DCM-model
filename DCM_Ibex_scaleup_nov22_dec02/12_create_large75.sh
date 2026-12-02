#!/bin/bash
# large75: the top models on a large share of the casts, all on raw 1 m rows, plus new
# formulas on 20%. 31 cases (case_sources.tsv lists each one and where it comes from):
#   1-10  new formulas, lognormal, 20%, seen AND unseen dates (date slope, date curve,
#         sigma below the MLD, slope + sigma, peak profile with tighter priors)
#  11-17  the 7 finished shape150 75% Gaussian fits, rescored with elpd (no refit)
#  18-24  slow models: 4 at 75%, Gaussian GI at 50%, both pooled-MLD models at 40%
#         (40 CPUs, 1000 warmup + 1000 draws per chain so they fit in the time limit)
#  25-31  faster top models at 75% (32 CPUs, 1000 + 2000 as at 20%)
# 75/50/40% are scored on the usual 108 validation + 108 reserve casts (seen dates).
# Creates and launches a NEW experiment; reuses shape150's frozen data (symlinked, read-only)
# and the bins1m fit/check code. Does not touch any other campaign.
# Fit time limit: 14 days by default (capped at the partition MaxTime); FIT_TIME=... overrides.
set -euo pipefail
root=/ibex/user/meleg/DCM_MODEL
cd "$root"
shape=$(cat logs/latest_shape150_experiment.txt)
src=$(cat logs/latest_bins1m_experiment.txt)

stamp=$(date -u +%Y%m%dT%H%M%SZ)
exp="$root/experiments/large75_${stamp}_$$"
echo; echo "shape150 data:  $shape/data"
echo "code from:      $src"
echo "new experiment: $exp"
for d in primary_p20_frozen date_blocked_p20_repeat_20261022 primary_p40_frozen primary_p50_frozen primary_p75_frozen; do
  for f in "$d.rds" "${d}_training_audit.rds"; do
    [ -f "$shape/data/$f" ] || { echo "missing $shape/data/$f; nothing created"; exit 1; }
  done
done
for f in primary_validation.rds primary_reserve.rds date_blocked_validation.rds date_blocked_reserve.rds; do
  [ -f "$shape/data/$f" ] || { echo "missing $shape/data/$f; nothing created"; exit 1; }
done
for c in 073 079 080 082 083 085 138; do
  [ -f "$shape/runs/case_$c/FIT_COMPLETE.txt" ] && [ -f "$shape/runs/case_$c/fit.rds" ] || \
    { echo "shape150 case_$c has no finished fit to rescore; nothing created"; exit 1; }
done
mkdir -p "$exp/logs" "$exp/scheduler" "$exp/runs"
for f in common.R data.R 02_fit_case.R 03_check_case.R 04_collect_results.R scoring.R preflight.R \
         onset_metrics.R profile_helpers.R scheduler.py worker.slurm ibex_environment.sh scaling.rds region_levels.rds; do
  cp "$src/$f" "$exp/$f"
done
ln -s "$shape/data" "$exp/data"
echo "$shape" > "$exp/reuse_source.txt"
cat > "$exp/models.R" <<'EOF_LARGE75'
# large75 equations: everything from round3/bins1m (next150 lognormal family, Gaussian
# versions, depth-bin "histogram" models) plus the original shape150 Gaussian equations
# (shape150_spec below, copied unchanged from shape150 models.R), so the top models of
# every campaign can be refitted on 40-75% of the casts, all on raw 1 m rows.
# New in large75 (calibration tests at 20%; all backward-compatible labels):
#   groups = date_slope : (1 + depth_hm | Ocean:Region:date)      date offset AND depth slope
#   groups = date_ns3   : (1 + dns1 + dns2 + dns3 || Ocean:Region:date)  date-specific depth curve
#   variance = region_depth_mld : sigma ~ 0 + Region + s(depth - MLD, by = Ocean, k = 5)
#   prior = peak_tight  : peak profile with zm ~ N(0.6, 0.15), lwid ~ N(-1.4, 0.3)
# Nothing is fitted when sourced.
run_directory <- function(experiment,case)file.path(experiment,"runs",sprintf("case_%03d",case$case_id))
data_file <- function(experiment,case)file.path(experiment,"data",paste0(case$dataset_id,".rds"))
thread_specification <- function(case)brms::threading(as.integer(case$threads))
group_key <- function(d)paste(d$Ocean,d$Region,d$date,sep="\034")

# Ratio of chlorophyll to the cast's own 5-15 m surface median (chl_norm + 1).
# The <0.2% of rows with Chl <= 0 are floored at 1% of surface for the lognormal
# likelihood only; scores are always computed against the unmodified chl_norm.
ratio_floor <- 0.01

apply_features <- function(d,scaling,region_levels) {
  d$Region<-factor(as.character(d$Region),levels=region_levels)
  d$Ocean<-factor(as.character(d$Ocean));d$date<-as.character(d$date);d$enso<-as.character(d$enso)
  d$mld_z<-(d$MLD_temp_MIX-scaling$mld_mean)/scaling$mld_sd
  d$distance_z<-(d$log10_distance-scaling$distance_mean)/scaling$distance_sd
  d$mld_distance_z<-d$mld_z*d$distance_z
  d$depth_mld<-d$depth-d$MLD_temp_MIX
  d$depth_mld_half<-d$depth-.5*d$MLD_temp_MIX
  for(i in seq_along(region_levels)) {
    yes<-as.character(d$Region)==region_levels[i]
    d[[paste0("region_only_",i)]]<-ordered(ifelse(yes,"on","off"),levels=c("off","on"))
    d[[paste0("region_mld_",i)]]<-as.numeric(yes)*d$mld_z
  }
  d<-augment(d)
  if(anyNA(d$Region)||any(!is.finite(d$mld_z)))stop("Invalid transformed predictors")
  d
}

# Columns added on top of the frozen shape150 data files (which already carry
# the shape150 features); applied to training, holdout and plotting data alike.
augment <- function(d) {
  d$depth_hm<-(d$depth-.5*d$MLD_temp_MIX)/100
  B<-date_curve_basis(d$depth);d$dns1<-B[,1];d$dns2<-B[,2];d$dns3<-B[,3]
  d$depth_bin<-factor(bin_labels[bin_index(d$depth)],levels=bin_labels)
  d$depth_m<-factor(m_labels[m_index(d$depth)],levels=m_labels)
  if("chl_norm" %in% names(d)) {
    d$ratio<-pmax(d$chl_norm+1,ratio_floor)
    d$enh_class<-as.integer(cut(d$chl_norm,enh_breaks,right=FALSE))
  }
  d
}

# Date-specific depth curve (groups = date_ns3): natural cubic spline in depth with 3 df,
# fixed knots (boundary 10 and 150 m, interior 55 and 100 m) so every data set gets the
# same basis. Each date gets its own uncorrelated weights on the intercept and the 3 columns.
date_curve_basis <- function(depth)
  unclass(splines::ns(depth,knots=c(55,100),Boundary.knots=c(10,150)))[,1:3,drop=FALSE]

# Depth bins for the histogram models: 28 fixed 5 m bins from 10 m (10-15 ... 145-150 m,
# 150 m joins the last bin), labelled by their top depth.
bin_index <- function(depth)as.integer(pmin(pmax(floor((depth-10)/5),0),27))+1L
bin_labels <- sprintf("z%03d",seq(10,145,5))
# 1 m bins: every measured depth 10..150 m is its own bin (141 bins).
m_index <- function(depth)as.integer(pmin(pmax(round(depth),10),150))-9L
m_labels <- sprintf("m%03d",10:150)
# Enhancement classes relative to the 5-15 m surface median (chl_norm):
# 1 <+10%, 2 +10-50%, 3 +50-100%, 4 +100-200%, 5 >=+200% (>= 3x surface).
enh_breaks <- c(-Inf,.1,.5,1,2,Inf)
enh_labels <- c("<+10%","+10-50%","+50-100%","+100-200%",">=+200%")
# DCM depth classes (one per cast): 14 fixed 10 m bins, 10-20 ... 140-150 m (dcm10m),
# or 141 1 m bins (dcm1m).
dcm_index <- function(depth)as.integer(pmin(pmax(floor((depth-10)/10),0),13))+1L
dcm_labels <- sprintf("%d-%d m",seq(10,140,10),seq(20,150,10))
dcm_width <- function(case)if(identical(case$cast,"dcm1m"))1 else 10
dcm_classes <- function(case)if(dcm_width(case)==1)sprintf("%d m",10:150) else dcm_labels

# One row per cast: the bin with the highest enhancement is the DCM (5 m bin medians
# for dcm10m; the raw 1 m rows for dcm1m).
dcm_cast_data <- function(b,width=10) {
  b<-b[order(b$cast_key,-b$chl_norm,b$depth),,drop=FALSE];top<-b[!duplicated(b$cast_key),,drop=FALSE]
  top$dcm_depth<-top$depth;top$dcm_enhancement<-top$chl_norm
  top$dcm_class<-if(width==1)m_index(top$depth) else dcm_index(top$depth)
  rownames(top)<-NULL;top
}

# Data actually fitted for a case: raw rows, 5 m bin medians, or one DCM row per cast.
prepare_data <- function(d,case)switch(case$cast,none=,raw1m=d,bin5m=bin_depth(d,5),
  dcm10m=dcm_cast_data(bin_depth(d,5)),dcm1m=dcm_cast_data(d,1),
  stop("Unknown cast treatment: ",case$cast))
ordinal_case <- function(case)case$equation %in% c("bin_class","dcm_depth")
# The depth-bin factor a bin model uses: 1 m (depth_m) or 5 m (depth_bin).
bin_var <- function(case)if(case$cast %in% c("raw1m","dcm1m"))"depth_m" else "depth_bin"
bin_terms <- function(case)sprintf(c("(1+mld_z||%s)","(1+mld_z||Region:%s)"),bin_var(case))
# Population predictions drop date/ENSO effects only. In the bin models the depth-bin
# terms are group-level effects too, and they are the model's depth structure, so they stay.
# (The bin_means sigma uses fixed depth-bin effects because re_formula would drop them.)
population_re <- function(case)switch(case$equation,
  bin_means=,bin_class=as.formula(paste("~",paste(bin_terms(case),collapse="+"))),
  dcm_depth=~(0+mld_z|Region),NA)

# One-pair 5 m binning test (cast == "bin5m"): each cast's chl_norm is reduced to
# its median within 5 m depth bins, placed at the bin centre. Only the fitted data
# are binned; every holdout is still scored on the raw unbinned rows.
bin_depth <- function(d,width) {
  if(!width)return(d)
  derived<-c("depth","chl_norm","depth_mld","depth_mld_half","depth_hm","ratio","depth_bin","depth_m","enh_class","dns1","dns2","dns3",grep("^warp_",names(d),value=TRUE))
  varying<-vapply(setdiff(names(d),derived),function(v)
    any(tapply(as.character(d[[v]]),d$cast_key,function(x)length(unique(x))>1)),logical(1))
  # Other depth-varying columns are not used by the binned equation, so they are dropped.
  if(any(varying)){message("Binning drops depth-varying columns: ",paste(names(varying)[varying],collapse=", "))
    d<-d[setdiff(names(d),names(varying)[varying])]}
  lo<-floor(min(d$depth));top<-ceiling((max(d$depth)-lo)/width)-1
  b<-pmin(floor((d$depth-lo)/width),top);key<-paste(d$cast_key,b,sep="\034")
  first<-!duplicated(key);out<-d[first,,drop=FALSE]
  out$depth<-lo+width*(b[first]+.5)
  out$chl_norm<-as.numeric(tapply(d$chl_norm,key,median)[key[first]])
  out$rows_in_bin<-as.integer(table(key)[key[first]])
  out$depth_mld<-out$depth-out$MLD_temp_MIX;out$depth_mld_half<-out$depth-.5*out$MLD_temp_MIX
  for(v in grep("^warp_half_",names(out),value=TRUE)) {
    lambda<-as.numeric(sub("^warp_half_(pos|neg)","",v))/100*ifelse(grepl("_neg",v),-1,1)
    out[[v]]<-out$depth_mld_half*exp(lambda*out$mld_z)
  }
  out<-augment(out);rownames(out)<-NULL
  out[order(out$cast_key,out$depth),,drop=FALSE]
}

groups_terms <- function(case)switch(case$groups,
  date_only="(1|Ocean:Region:date)",
  date_enso=c("(1|Ocean:Region:date)","(1|Ocean:Region:enso)"),
  # The date effect gets a depth slope (correlated with its offset), so new dates can
  # differ more at depth than near the surface.
  date_slope=c("(1+depth_hm|Ocean:Region:date)","(1|Ocean:Region:enso)"),
  # The date effect is a whole depth curve: dates can differ in peak size and depth.
  date_ns3=c("(1+dns1+dns2+dns3||Ocean:Region:date)","(1|Ocean:Region:enso)"),
  stop("Unknown groups: ",case$groups))

sigma_formula <- function(case)switch(case$variance,
  region=sigma~0+Region,
  region_depth=sigma~0+Region+s(depth,by=Ocean,bs='cr',k=5),
  # Spread tied to depth below the mixed layer (tight in the mixed layer, wider below).
  region_depth_mld=sigma~0+Region+s(depth_mld,by=Ocean,bs='cr',k=5),
  region_bin=as.formula(paste("sigma~0+Region+",bin_var(case))),
  stop("Unknown variance: ",case$variance))
smooth_sigma <- function(case)case$variance %in% c("region_depth","region_depth_mld")

campaign_spec <- function(case,region_levels) {
  kd<-as.integer(case$k_depth)
  family<-if(case$family=="lognormal")brms::lognormal() else gaussian()
  response<-if(case$family=="lognormal")"ratio" else "chl_norm"
  u<-"depth_mld_half"
  regional<-function(v,k=kd,m=2)sprintf("s(%s,by=Region,bs='cr',k=%d%s)",v,k,if(m==1)",m=1" else "")
  pooled_mld<-vapply(seq_along(region_levels),function(i)
    sprintf("s(%s,by=region_mld_%d,bs='cr',k=5,m=1)",u,i),character(1))
  if(case$equation %in% shape150_equations) return(shape150_spec(case,region_levels))
  if(case$equation=="peak_nl") return(peak_spec(case,family))
  if(case$equation %in% c("bin_means","bin_class","dcm_depth")) return(bin_spec(case))
  terms<-switch(case$equation,
    # Anchor equations re-expressed (Gaussian anchors live in shape150).
    half=c("distance_z",regional(u)),
    # Pedersen et al. 2019 'GI': shared Ocean-level curve + penalised regional deviations.
    half_GI=c("distance_z",sprintf("s(%s,by=Ocean,bs='cr',k=%d)",u,kd),regional(u,k=kd,m=1)),
    # Shared depth-varying MLD slope + regional deviations shrunk by m=1 penalty.
    half_mld_pooled=c("distance_z",regional(u),sprintf("s(%s,by=mld_z,bs='cr',k=%d)",u,kd),pooled_mld),
    # Island-mass effect: distance-from-shore effect allowed to vary with depth, by Ocean.
    half_dist_vary=c(regional(u),sprintf("s(%s,by=distance_z,bs='cr',k=5)",u)),
    stop("Unknown equation: ",case$equation))
  f<-as.formula(paste(response,"~",paste(c("1","Region",terms,groups_terms(case)),collapse=" + ")),
    env=asNamespace("brms"))
  form<-brms::bf(f,sigma_formula(case),family=family)
  scale_prior<-"student_t(3,0,1.5)"
  intercept<-if(case$family=="lognormal")"student_t(3,0,1)" else "student_t(3,0.73,5.448)"
  priors<-c(brms::set_prior(intercept,class="Intercept"),
    brms::set_prior(if(case$prior=="b_tight")"normal(0,1)" else "normal(0,2)",class="b"),
    brms::set_prior(scale_prior,class="sd"),brms::set_prior(scale_prior,class="sds"),
    brms::set_prior("normal(0,1)",class="b",dpar="sigma"))
  if(smooth_sigma(case))priors<-c(priors,brms::set_prior("normal(0,0.5)",class="sds",dpar="sigma"))
  list(formula=form,priors=priors)
}

# Parametric Gaussian-peak-on-background profile (Lewis et al. 1983; Platt et al.
# 1988; Uitz et al. 2006; Mignot et al. 2011), on the log-ratio scale:
#   median ratio(z) = exp(lbg + slope*z) + exp(lamp) * exp(-0.5*((z - zm)/exp(lwid))^2)
# with z = (depth - 0.5*MLD)/100. MLD enters peak depth (shift), amplitude (erosion)
# and width separately, so 'MLD moves the DCM' and 'MLD weakens it' are distinguishable.
# The Gaussian version models chl_norm = ratio - 1 directly on its own scale.
peak_spec <- function(case,family) {
  profile<-if(case$family=="lognormal")
    ratio~log(exp(lbg+slope*depth_hm)+exp(lamp)*exp(-0.5*((depth_hm-zm)/exp(lwid))^2)) else
    chl_norm~exp(lbg+slope*depth_hm)+exp(lamp)*exp(-0.5*((depth_hm-zm)/exp(lwid))^2)-1
  form<-brms::bf(profile,
    brms::lf(lbg~0+Region),brms::lf(slope~0+Region),
    brms::lf(lamp~0+Region+mld_z+distance_z+(1|g|Ocean:Region:date)),
    brms::lf(zm~0+Region+mld_z+(1|g|Ocean:Region:date)),
    brms::lf(lwid~0+Region+mld_z),
    sigma_formula(case),nl=TRUE,family=family)
  priors<-c(brms::set_prior("normal(0,0.5)",nlpar="lbg"),
    brms::set_prior("normal(-1,1)",nlpar="slope"),
    brms::set_prior("normal(0,1)",nlpar="lamp"),
    # peak_tight: tighter peak-depth and width priors, for the unseen-date fit that did not converge.
    brms::set_prior(if(case$prior=="peak_tight")"normal(0.6,0.15)" else "normal(0.6,0.3)",nlpar="zm"),
    brms::set_prior(if(case$prior=="peak_tight")"normal(-1.4,0.3)" else "normal(-1.4,0.5)",nlpar="lwid"),
    brms::set_prior("normal(0,0.5)",class="sd",nlpar="lamp"),
    brms::set_prior("normal(0,0.3)",class="sd",nlpar="zm"),
    brms::set_prior("normal(0,1)",class="b",dpar="sigma"))
  if(smooth_sigma(case))priors<-c(priors,brms::set_prior("normal(0,0.5)",class="sds",dpar="sigma"))
  list(formula=form,priors=priors)
}

# Depth-bin ("histogram") models: depth is a set of 28 separate 5 m bins rather than
# a smooth curve, so adjacent bins are not forced to be similar; bins and region x bin
# cells are partially pooled. MLD gets its own effect in every bin (and region x bin),
# the bin analogue of s(depth, by = MLD). Same distance, date and ENSO terms as the GAMMs.
#  bin_means: mean enhancement of each bin (a bar chart, not a curve); Gaussian, or
#             lognormal on ratio = chl_norm + 1.
#  bin_class: ordinal probability that each bin reaches each enhancement class.
#  dcm_depth: ordinal distribution of which 10 m bin holds each cast's DCM.
bin_spec <- function(case) {
  bins<-bin_terms(case)
  rhs<-switch(case$equation,
    bin_means=c("1","Region","distance_z","mld_z",bins),
    bin_class=c("1","Region","distance_z","mld_z",bins),
    dcm_depth=c("1","Region","distance_z","mld_z","(0+mld_z|Region)"))
  lhs<-switch(case$equation,bin_means=if(case$family=="lognormal")"ratio" else "chl_norm",
    bin_class=sprintf("enh_class|thres(%d)",length(enh_labels)-1),
    dcm_depth=sprintf("dcm_class|thres(%d)",length(dcm_classes(case))-1))
  f<-as.formula(paste(lhs,"~",paste(c(rhs,groups_terms(case)),collapse=" + ")),env=asNamespace("brms"))
  scale_prior<-"student_t(3,0,1.5)"
  if(case$equation=="bin_means") {
    lognormal<-case$family=="lognormal"
    form<-brms::bf(f,sigma_formula(case),family=if(lognormal)brms::lognormal() else gaussian())
    priors<-c(brms::set_prior(if(lognormal)"student_t(3,0,1)" else "student_t(3,0.73,5.448)",class="Intercept"),
      brms::set_prior("normal(0,2)",class="b"),brms::set_prior(scale_prior,class="sd"),
      brms::set_prior("normal(0,1)",class="b",dpar="sigma"))
  } else {
    form<-brms::bf(f,family=brms::cumulative("logit"))
    priors<-c(brms::set_prior("student_t(3,0,2.5)",class="Intercept"),
      brms::set_prior("normal(0,2)",class="b"),brms::set_prior(scale_prior,class="sd"))
  }
  list(formula=form,priors=priors)
}

# The shape150 Gaussian equations, exactly as in shape150 models.R (same terms, sigma ~ 0 + Region,
# same priors including the scales_halfnormal sensitivity prior). On 5 m bins the depth columns
# are recomputed at the bin centre by bin_depth(); region_only_*/region_mld_* are per cast.
shape150_equations <- c("original_z","interaction_z","mld_halfshift","mld_shift","mld_vary_shared",
  "mld_vary_region","tensor_region","tensor_shift_region","tensor_halfshift_region")
shape150_spec <- function(case,region_levels) {
  if(case$family!="gaussian")stop("shape150 equations are Gaussian only")
  kd<-as.integer(case$k_depth);km<-as.integer(case$k_mld)
  kval<-function(i)if(case$k_profile=="rs15_other7")
    if(region_levels[i] %in% c("Central RS","South RS"))15L else 7L else kd
  regional<-function(variable) {
    if(case$k_profile=="uniform")return(sprintf("s(%s,by=Region,bs='cr',k=%d)",variable,kd))
    vapply(seq_along(region_levels),function(i)
      sprintf("s(%s,by=region_only_%d,bs='cr',k=%d)",variable,i,kval(i)),character(1))
  }
  regional_mld<-function(variable) vapply(seq_along(region_levels),function(i)
    sprintf("s(%s,by=region_mld_%d,bs='cr',k=%d)",variable,i,kval(i)),character(1))
  tensor<-function(variable)sprintf("t2(%s,mld_z,by=Region,bs=c('cr','cr'),k=c(%d,%d))",variable,kd,km)
  terms<-switch(case$equation,
    original_z=c("distance_z",regional("depth")),
    interaction_z=c(regional("depth"),"s(depth,by=mld_z,bs='cr',k=5)",
      "s(depth,by=distance_z,bs='cr',k=5)","s(depth,by=mld_distance_z,bs='cr',k=5)"),
    mld_halfshift=c("distance_z",regional("depth_mld_half")),
    mld_shift=c("distance_z",regional("depth_mld")),
    mld_vary_shared=c("distance_z",regional("depth"),sprintf("s(depth,by=mld_z,bs='cr',k=%d)",kd)),
    mld_vary_region=c("distance_z",regional("depth"),regional_mld("depth")),
    tensor_region=c("distance_z",tensor("depth")),
    tensor_shift_region=c("distance_z",tensor("depth_mld")),
    tensor_halfshift_region=c("distance_z",tensor("depth_mld_half")),
    stop("Unknown equation: ",case$equation))
  f<-as.formula(paste("chl_norm ~",paste(c("1","Region",terms,
    "(1|Ocean:Region:date)","(1|Ocean:Region:enso)"),collapse=" + ")),env=asNamespace("brms"))
  form<-brms::bf(f,sigma~0+Region,family=gaussian())
  scale_prior<-if(case$prior=="scales_halfnormal")"normal(0,1.5)" else "student_t(3,0,1.5)"
  priors<-c(brms::set_prior("student_t(3,0.73,5.448)",class="Intercept"),
    brms::set_prior(if(case$prior=="b_tight")"normal(0,1)" else "normal(0,2)",class="b"),
    brms::set_prior(scale_prior,class="sd"),brms::set_prior(scale_prior,class="sds"),
    brms::set_prior("normal(0,1)",class="b",dpar="sigma"))
  list(formula=form,priors=priors)
}
EOF_LARGE75
cat > "$exp/cases.tsv" <<'EOF_LARGE75'
case_id	label	block	equation	subset	fraction	split	dataset_id	selection	selection_seed	prior	mode	variance	family	cast	autocor	depth_max	k_depth	k_mld	k_distance	k_profile	chains	cores	threads	cpus	memory_gb	iter	warmup	samples	adapt_delta	treedepth	seed	refresh	evaluation_role	fit_days	priority	equation_reference_case	settings_reference_case	groups	source_run
1	L001_ln_half_dateslope_p20	calib_date_slope	half	p20	0.2	primary	primary_p20_frozen	frozen	0	custom_z	posterior	region	lognormal	none	none	150	7	4	5	uniform	4	4	4	16	96	3000	1000	2000	0.95	14	1234	100	heldout	14	1	1	1	date_slope	NA
2	L002_ln_half_datecurve_p20	calib_date_curve	half	p20	0.2	primary	primary_p20_frozen	frozen	0	custom_z	posterior	region	lognormal	none	none	150	7	4	5	uniform	4	4	4	16	96	3000	1000	2000	0.95	14	1234	100	heldout	14	1	2	2	date_ns3	NA
3	L003_ln_half_sigmamld_p20	calib_sigma_mld	half	p20	0.2	primary	primary_p20_frozen	frozen	0	custom_z	posterior	region_depth_mld	lognormal	none	none	150	7	4	5	uniform	4	4	4	16	96	3000	1000	2000	0.95	14	1234	100	heldout	14	1	3	3	date_enso	NA
4	L004_ln_half_dateslope_sigmamld_p20	calib_slope_sigma	half	p20	0.2	primary	primary_p20_frozen	frozen	0	custom_z	posterior	region_depth_mld	lognormal	none	none	150	7	4	5	uniform	4	4	4	16	96	3000	1000	2000	0.95	14	1234	100	heldout	14	1	4	4	date_slope	NA
5	L005_ln_peak_tight_p20	calib_peak_tight	peak_nl	p20	0.2	primary	primary_p20_frozen	frozen	0	peak_tight	posterior	region	lognormal	none	none	150	7	4	5	uniform	4	4	4	16	96	3000	1000	2000	0.99	14	1234	100	heldout	14	1	5	5	date_only	NA
6	L006_ln_half_dateslope_db20	calib_date_slope	half	p20	0.2	date_blocked	date_blocked_p20_repeat_20261022	repeat	20261022	custom_z	posterior	region	lognormal	none	none	150	7	4	5	uniform	4	4	4	16	96	3000	1000	2000	0.95	14	1234	100	heldout	14	1	6	6	date_slope	NA
7	L007_ln_half_datecurve_db20	calib_date_curve	half	p20	0.2	date_blocked	date_blocked_p20_repeat_20261022	repeat	20261022	custom_z	posterior	region	lognormal	none	none	150	7	4	5	uniform	4	4	4	16	96	3000	1000	2000	0.95	14	1234	100	heldout	14	1	7	7	date_ns3	NA
8	L008_ln_half_sigmamld_db20	calib_sigma_mld	half	p20	0.2	date_blocked	date_blocked_p20_repeat_20261022	repeat	20261022	custom_z	posterior	region_depth_mld	lognormal	none	none	150	7	4	5	uniform	4	4	4	16	96	3000	1000	2000	0.95	14	1234	100	heldout	14	1	8	8	date_enso	NA
9	L009_ln_half_dateslope_sigmamld_db20	calib_slope_sigma	half	p20	0.2	date_blocked	date_blocked_p20_repeat_20261022	repeat	20261022	custom_z	posterior	region_depth_mld	lognormal	none	none	150	7	4	5	uniform	4	4	4	16	96	3000	1000	2000	0.95	14	1234	100	heldout	14	1	9	9	date_slope	NA
10	L010_ln_peak_tight_db20	calib_peak_tight	peak_nl	p20	0.2	date_blocked	date_blocked_p20_repeat_20261022	repeat	20261022	peak_tight	posterior	region	lognormal	none	none	150	7	4	5	uniform	4	4	4	16	96	3000	1000	2000	0.99	14	1234	100	heldout	14	1	10	10	date_only	NA
11	L011_g_nomld_k7_rescore_p75	rescore_s150_p75	original_z	p75	0.75	primary	primary_p75_frozen	frozen	0	custom_z	reuse	region	gaussian	none	none	150	7	4	5	uniform	4	1	8	1	8	3000	1000	2000	0.97	14	1234	100	heldout	14	0	11	11	date_enso	case_073
12	L012_g_half_k7_rescore_p75	rescore_s150_p75	mld_halfshift	p75	0.75	primary	primary_p75_frozen	frozen	0	custom_z	reuse	region	gaussian	none	none	150	7	4	5	uniform	4	1	8	1	8	3000	1000	2000	0.97	14	1234	100	heldout	14	0	12	12	date_enso	case_079
13	L013_g_half_k11_rescore_p75	rescore_s150_p75	mld_halfshift	p75	0.75	primary	primary_p75_frozen	frozen	0	custom_z	reuse	region	gaussian	none	none	150	11	4	5	uniform	4	1	8	1	8	3000	1000	2000	0.97	14	1234	100	heldout	14	0	13	13	date_enso	case_080
14	L014_g_shift_k7_rescore_p75	rescore_s150_p75	mld_shift	p75	0.75	primary	primary_p75_frozen	frozen	0	custom_z	reuse	region	gaussian	none	none	150	7	4	5	uniform	4	1	8	1	8	3000	1000	2000	0.97	14	1234	100	heldout	14	0	14	14	date_enso	case_082
15	L015_g_shift_k11_rescore_p75	rescore_s150_p75	mld_shift	p75	0.75	primary	primary_p75_frozen	frozen	0	custom_z	reuse	region	gaussian	none	none	150	11	4	5	uniform	4	1	8	1	8	3000	1000	2000	0.97	14	1234	100	heldout	14	0	15	15	date_enso	case_083
16	L016_g_mldshared_k7_rescore_p75	rescore_s150_p75	mld_vary_shared	p75	0.75	primary	primary_p75_frozen	frozen	0	custom_z	reuse	region	gaussian	none	none	150	7	4	5	uniform	4	1	8	1	8	3000	1000	2000	0.97	14	1234	100	heldout	14	0	16	16	date_enso	case_085
17	L017_g_half_rs15_rescore_p75	rescore_s150_p75	mld_halfshift	p75	0.75	primary	primary_p75_frozen	frozen	0	custom_z	reuse	region	gaussian	none	none	150	7	4	5	rs15_other7	4	1	8	1	8	3000	1000	2000	0.97	14	1234	100	heldout	14	0	17	17	date_enso	case_138
18	L018_g_tensor_half_halfnormal_p75	top_p75	tensor_halfshift_region	p75	0.75	primary	primary_p75_frozen	frozen	0	scales_halfnormal	posterior	region	gaussian	none	none	150	7	4	5	uniform	4	4	10	40	192	2000	1000	1000	0.97	14	1234	100	heldout	14	2	18	18	date_enso	NA
19	L019_ln_half_GI_sigdepth_p75	top_p75	half_GI	p75	0.75	primary	primary_p75_frozen	frozen	0	custom_z	posterior	region_depth	lognormal	none	none	150	7	4	5	uniform	4	4	10	40	192	2000	1000	1000	0.95	14	1234	100	heldout	14	2	19	19	date_enso	NA
20	L020_g_mldvary_region_k7_p75	top_p75	mld_vary_region	p75	0.75	primary	primary_p75_frozen	frozen	0	custom_z	posterior	region	gaussian	none	none	150	7	4	5	uniform	4	4	10	40	192	2000	1000	1000	0.97	14	1234	100	heldout	14	2	20	20	date_enso	NA
21	L021_g_mldvary_region_rs15_p75	top_p75	mld_vary_region	p75	0.75	primary	primary_p75_frozen	frozen	0	custom_z	posterior	region	gaussian	none	none	150	7	4	5	rs15_other7	4	4	10	40	192	2000	1000	1000	0.97	14	1234	100	heldout	14	2	21	21	date_enso	NA
22	L022_g_half_GI_sigdepth_p50	top_p50	half_GI	p50	0.5	primary	primary_p50_frozen	frozen	0	custom_z	posterior	region_depth	gaussian	none	none	150	7	4	5	uniform	4	4	10	40	160	2000	1000	1000	0.95	14	1234	100	heldout	14	2	22	22	date_enso	NA
23	L023_ln_half_mldpooled_sigdepth_p40	top_p40	half_mld_pooled	p40	0.4	primary	primary_p40_frozen	frozen	0	custom_z	posterior	region_depth	lognormal	none	none	150	7	4	5	uniform	4	4	10	40	160	2000	1000	1000	0.95	14	1234	100	heldout	14	2	23	23	date_enso	NA
24	L024_g_half_mldpooled_sigdepth_p40	top_p40	half_mld_pooled	p40	0.4	primary	primary_p40_frozen	frozen	0	custom_z	posterior	region_depth	gaussian	none	none	150	7	4	5	uniform	4	4	10	40	160	2000	1000	1000	0.95	14	1234	100	heldout	14	2	24	24	date_enso	NA
25	L025_ln_half_p75	top_p75	half	p75	0.75	primary	primary_p75_frozen	frozen	0	custom_z	posterior	region	lognormal	none	none	150	7	4	5	uniform	4	4	8	32	192	3000	1000	2000	0.95	14	1234	100	heldout	14	3	25	25	date_enso	NA
26	L026_ln_half_sigdepth_p75	top_p75	half	p75	0.75	primary	primary_p75_frozen	frozen	0	custom_z	posterior	region_depth	lognormal	none	none	150	7	4	5	uniform	4	4	8	32	192	3000	1000	2000	0.95	14	1234	100	heldout	14	3	26	26	date_enso	NA
27	L027_ln_half_distvary_sigdepth_p75	top_p75	half_dist_vary	p75	0.75	primary	primary_p75_frozen	frozen	0	custom_z	posterior	region_depth	lognormal	none	none	150	7	4	5	uniform	4	4	8	32	192	3000	1000	2000	0.95	14	1234	100	heldout	14	3	27	27	date_enso	NA
28	L028_ln_peak_p75	top_p75	peak_nl	p75	0.75	primary	primary_p75_frozen	frozen	0	custom_z	posterior	region	lognormal	none	none	150	7	4	5	uniform	4	4	8	32	192	3000	1000	2000	0.95	14	1234	100	heldout	14	3	28	28	date_only	NA
29	L029_ln_binmeans1m_p75	top_p75	bin_means	p75	0.75	primary	primary_p75_frozen	frozen	0	custom_z	posterior	region_bin	lognormal	raw1m	none	150	7	4	5	uniform	4	4	8	32	192	3000	1000	2000	0.95	14	1234	100	heldout	14	3	29	29	date_enso	NA
30	L030_g_half_sigdepth_p75	top_p75	half	p75	0.75	primary	primary_p75_frozen	frozen	0	custom_z	posterior	region_depth	gaussian	none	none	150	7	4	5	uniform	4	4	8	32	192	3000	1000	2000	0.95	14	1234	100	heldout	14	3	30	30	date_enso	NA
31	L031_g_half_distvary_sigdepth_p75	top_p75	half_dist_vary	p75	0.75	primary	primary_p75_frozen	frozen	0	custom_z	posterior	region_depth	gaussian	none	none	150	7	4	5	uniform	4	4	8	32	192	3000	1000	2000	0.95	14	1234	100	heldout	14	3	31	31	date_enso	NA
EOF_LARGE75
cat > "$exp/case_sources.tsv" <<'EOF_LARGE75'
case_id	label	source_case	mode	equation	family	variance	groups	prior	dataset_id	cast	cpus	memory_gb	iter	warmup	adapt_delta	priority
1	L001_ln_half_dateslope_p20	n150_1	posterior	half	lognormal	region	date_slope	custom_z	primary_p20_frozen	none	16	96	3000	1000	0.95	1
2	L002_ln_half_datecurve_p20	n150_1	posterior	half	lognormal	region	date_ns3	custom_z	primary_p20_frozen	none	16	96	3000	1000	0.95	1
3	L003_ln_half_sigmamld_p20	n150_1	posterior	half	lognormal	region_depth_mld	date_enso	custom_z	primary_p20_frozen	none	16	96	3000	1000	0.95	1
4	L004_ln_half_dateslope_sigmamld_p20	n150_1	posterior	half	lognormal	region_depth_mld	date_slope	custom_z	primary_p20_frozen	none	16	96	3000	1000	0.95	1
5	L005_ln_peak_tight_p20	n150_13	posterior	peak_nl	lognormal	region	date_only	peak_tight	primary_p20_frozen	none	16	96	3000	1000	0.99	1
6	L006_ln_half_dateslope_db20	n150_2	posterior	half	lognormal	region	date_slope	custom_z	date_blocked_p20_repeat_20261022	none	16	96	3000	1000	0.95	1
7	L007_ln_half_datecurve_db20	n150_2	posterior	half	lognormal	region	date_ns3	custom_z	date_blocked_p20_repeat_20261022	none	16	96	3000	1000	0.95	1
8	L008_ln_half_sigmamld_db20	n150_2	posterior	half	lognormal	region_depth_mld	date_enso	custom_z	date_blocked_p20_repeat_20261022	none	16	96	3000	1000	0.95	1
9	L009_ln_half_dateslope_sigmamld_db20	n150_2	posterior	half	lognormal	region_depth_mld	date_slope	custom_z	date_blocked_p20_repeat_20261022	none	16	96	3000	1000	0.95	1
10	L010_ln_peak_tight_db20	n150_14	posterior	peak_nl	lognormal	region	date_only	peak_tight	date_blocked_p20_repeat_20261022	none	16	96	3000	1000	0.99	1
11	L011_g_nomld_k7_rescore_p75	s150_73	reuse	original_z	gaussian	region	date_enso	custom_z	primary_p75_frozen	none	1	8	3000	1000	0.97	0
12	L012_g_half_k7_rescore_p75	s150_79	reuse	mld_halfshift	gaussian	region	date_enso	custom_z	primary_p75_frozen	none	1	8	3000	1000	0.97	0
13	L013_g_half_k11_rescore_p75	s150_80	reuse	mld_halfshift	gaussian	region	date_enso	custom_z	primary_p75_frozen	none	1	8	3000	1000	0.97	0
14	L014_g_shift_k7_rescore_p75	s150_82	reuse	mld_shift	gaussian	region	date_enso	custom_z	primary_p75_frozen	none	1	8	3000	1000	0.97	0
15	L015_g_shift_k11_rescore_p75	s150_83	reuse	mld_shift	gaussian	region	date_enso	custom_z	primary_p75_frozen	none	1	8	3000	1000	0.97	0
16	L016_g_mldshared_k7_rescore_p75	s150_85	reuse	mld_vary_shared	gaussian	region	date_enso	custom_z	primary_p75_frozen	none	1	8	3000	1000	0.97	0
17	L017_g_half_rs15_rescore_p75	s150_138	reuse	mld_halfshift	gaussian	region	date_enso	custom_z	primary_p75_frozen	none	1	8	3000	1000	0.97	0
18	L018_g_tensor_half_halfnormal_p75	s150_252	posterior	tensor_halfshift_region	gaussian	region	date_enso	scales_halfnormal	primary_p75_frozen	none	40	192	2000	1000	0.97	2
19	L019_ln_half_GI_sigdepth_p75	n150_7	posterior	half_GI	lognormal	region_depth	date_enso	custom_z	primary_p75_frozen	none	40	192	2000	1000	0.95	2
20	L020_g_mldvary_region_k7_p75	s150_34	posterior	mld_vary_region	gaussian	region	date_enso	custom_z	primary_p75_frozen	none	40	192	2000	1000	0.97	2
21	L021_g_mldvary_region_rs15_p75	s150_129	posterior	mld_vary_region	gaussian	region	date_enso	custom_z	primary_p75_frozen	none	40	192	2000	1000	0.97	2
22	L022_g_half_GI_sigdepth_p50	r3_9	posterior	half_GI	gaussian	region_depth	date_enso	custom_z	primary_p50_frozen	none	40	160	2000	1000	0.95	2
23	L023_ln_half_mldpooled_sigdepth_p40	n150_9	posterior	half_mld_pooled	lognormal	region_depth	date_enso	custom_z	primary_p40_frozen	none	40	160	2000	1000	0.95	2
24	L024_g_half_mldpooled_sigdepth_p40	r3_11	posterior	half_mld_pooled	gaussian	region_depth	date_enso	custom_z	primary_p40_frozen	none	40	160	2000	1000	0.95	2
25	L025_ln_half_p75	n150_1	posterior	half	lognormal	region	date_enso	custom_z	primary_p75_frozen	none	32	192	3000	1000	0.95	3
26	L026_ln_half_sigdepth_p75	n150_3	posterior	half	lognormal	region_depth	date_enso	custom_z	primary_p75_frozen	none	32	192	3000	1000	0.95	3
27	L027_ln_half_distvary_sigdepth_p75	n150_11	posterior	half_dist_vary	lognormal	region_depth	date_enso	custom_z	primary_p75_frozen	none	32	192	3000	1000	0.95	3
28	L028_ln_peak_p75	n150_13	posterior	peak_nl	lognormal	region	date_only	custom_z	primary_p75_frozen	none	32	192	3000	1000	0.95	3
29	L029_ln_binmeans1m_p75	bins1m_7	posterior	bin_means	lognormal	region_bin	date_enso	custom_z	primary_p75_frozen	raw1m	32	192	3000	1000	0.95	3
30	L030_g_half_sigdepth_p75	r3_7	posterior	half	gaussian	region_depth	date_enso	custom_z	primary_p75_frozen	none	32	192	3000	1000	0.95	3
31	L031_g_half_distvary_sigdepth_p75	r3_13	posterior	half_dist_vary	gaussian	region_depth	date_enso	custom_z	primary_p75_frozen	none	32	192	3000	1000	0.95	3
EOF_LARGE75
(cd "$exp" && md5sum -c --quiet) <<'SUMS' || { echo "embedded files corrupted (bad download/upload?); nothing submitted"; exit 1; }
94816bf75ff92f7f7f702ec13b347774  models.R
94d1f1f3a44087523f0fa252272f7590  cases.tsv
d0f2323a01c0452bcc80982c11cd4899  case_sources.tsv
SUMS

# Two scheduler fixes for this campaign only (the copied file; other campaigns are untouched):
#  1) retry a failed read-only Slurm query (sacct/squeue) for ~30 min instead of dying, which is
#     what stopped shape150's controllers on 26 Oct and 11 Nov (slurmdbd connection timeouts);
#  2) check jobs for 40-75% fits get 128 GB instead of 64 GB.
python3 - "$exp/scheduler.py" <<'PY'
import sys
p = sys.argv[1]; s = open(p).read()
old1 = """def read_command(args,run=runner):
    code,out,err=run(args)
    if code:raise RuntimeError('Read-only Slurm query failed: '+' '.join(args[:2])+' '+err.strip())
    return out
"""
new1 = """def read_command(args,run=runner):
    # large75: retry transient Slurm/slurmdbd outages (~30 min) before giving up.
    for attempt in range(7):
        code,out,err=run(args)
        if not code:return out
        if attempt<6:time.sleep(min(600,30*2**attempt))
    raise RuntimeError('Read-only Slurm query failed: '+' '.join(args[:2])+' '+err.strip())
"""
old2 = "    elif stage=='check':cpu,mem,wall=4,64,meta['check_time']\n"
new2 = "    elif stage=='check':cpu,mem,wall=4,(128 if case and float(case['fraction'])>0.3 else 64),meta['check_time']\n"
assert s.count(old1) == 1 and s.count(old2) == 1, "scheduler.py differs from the expected version; nothing submitted"
assert "import re, shutil, subprocess, sys, time\n" in s, "scheduler.py does not import time; nothing submitted"
open(p, "w").write(s.replace(old1, new1).replace(old2, new2))
print("scheduler.py patched (Slurm query retries; 128 GB checks for 40-75% fits)")
PY

echo '{"max_active": 40, "max_cpus": 720}' > "$exp/dispatch_limits.json"
python3 - "$exp" "$shape" <<'PY'
import json, os, sys, hashlib, datetime, csv, subprocess
from pathlib import Path
exp, shape = Path(sys.argv[1]), Path(sys.argv[2])
sys.path.insert(0, str(exp)); import scheduler as s
meta = json.loads((shape / "campaign.json").read_text())
meta["fit_time"] = s.partition_time(meta["partition"], os.environ.get("FIT_TIME", "14-00:00:00"))
meta["check_time"] = s.partition_time(meta["partition"], "3-00:00:00")
# The slow fits ask for 40 CPUs (a whole 40-core node). If no node that matches the fit
# constraint has 40 CPUs (or sinfo cannot be read), they drop to the largest size that fits (else 32).
want = [w for w in (meta.get("constraint") or "").replace("&", " ").split() if w]
try:
    out = subprocess.run(["sinfo", "-p", meta["partition"], "-h", "-N", "-O", "cpus:10,features:300"],
                         capture_output=True, text=True, timeout=120).stdout
except Exception:
    out = ""
sizes = [int(p[0]) for p in (l.split() for l in out.splitlines())
         if len(p) >= 2 and p[0].isdigit() and all(w in p[1].split(",") for w in want)]
biggest = max(sizes) if sizes else 32
print("largest %s node: %s" % (meta.get("constraint") or "batch", "%d CPUs (%d nodes listed)" % (biggest, len(sizes)) if sizes else "unknown; using 32 CPUs"))
rows = list(csv.DictReader(open(exp / "cases.tsv"), delimiter="\t")); cols = list(rows[0].keys()); changed = []
for r in rows:
    if r["mode"] != "reuse" and int(r["cpus"]) > biggest:
        r["threads"] = str(biggest // int(r["chains"]))
        r["cpus"] = str(int(r["chains"]) * int(r["threads"])); changed.append(r["case_id"])
if changed:
    with open(exp / "cases.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(rows)
    print("cases %s reduced to %d CPUs" % (" ".join(changed), int(rows[0]["chains"]) * (biggest // int(rows[0]["chains"]))))
digest = hashlib.sha256(b"".join((exp / f).read_bytes() for f in ["models.R", "02_fit_case.R", "scoring.R", "cases.tsv"])).hexdigest()
meta.update(created_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
            token=hashlib.sha256(str(exp).encode()).hexdigest()[:10], package_sha256="large75-" + digest)
(exp / "campaign.json").write_text(json.dumps(meta, indent=2) + "\n")
print("token", meta["token"], "| partition", meta["partition"], "| constraint", meta.get("constraint"),
      "| fit time limit", meta["fit_time"], "| check time limit", meta["check_time"])
PY

echo; echo "=== preflight (builds Stan code for every case; no sampling; ~10-20 min)"
source "$exp/ibex_environment.sh"
if ! Rscript --vanilla "$exp/preflight.R" "$exp"; then
  echo "PREFLIGHT FAILED: nothing submitted. Paste this output to Claude."; exit 3
fi
date -u +%FT%TZ > "$exp/PREPARATION_COMPLETE.txt"
echo "$exp" > logs/latest_large75_experiment.txt

echo; echo "=== submitting controller"
python3 - "$exp" <<'PY'
import sys
sys.path.insert(0, sys.argv[1])
import scheduler as s
ledger = s.Ledger(sys.argv[1])
print("controller job", ledger.ensure("controller_001", s.job_args(ledger, "controller")))
PY
sleep 5
tok=$(python3 -c "import json;print(json.load(open('$exp/campaign.json'))['token'])")
squeue -u "${USER:-$(whoami)}" -o "%.10i %.45j %.9T %.10M %.6C" | grep -E "JOBID|$tok" || true
echo "=== END. Within a few minutes the controller submits the 7 rescoring jobs and the 24 fits"
echo "    (up to 40 jobs / 720 CPUs at once; edit $exp/dispatch_limits.json to lower that)."
