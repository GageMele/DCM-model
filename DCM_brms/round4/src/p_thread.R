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
