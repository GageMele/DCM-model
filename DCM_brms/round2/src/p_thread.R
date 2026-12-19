# ---------------------------------------------------------------- threaded AR(1)
# brms will not split a chain across threads (reduce_sum) for a model with ar() on a Gaussian or
# Student-t family ("Threading is not supported for this ARMA model", brms 2.23). The AR(1) here is
# brms's default form (cov = FALSE): each row's mean gets ar[1] x the residual of the metre above in the
# same cast. That only needs whole casts inside one slice, so: take brms's threaded code for the model
# WITHOUT ar(), make reduce_sum slice over casts instead of rows, and add the AR term inside each slice.
# The ar declaration and any prior on it are copied from brms's own code for the AR model, so the log
# density is identical (checked to 1e-6 on a test model). The draws go into an empty brmsfit of the AR
# model, so everything downstream (draw names, posterior_epred, scoring) is unchanged.
thread_ar_code<-function(code,code_ar) {
  sub1<-function(pat,rep,x){if(!grepl(pat,x,fixed=TRUE))stop("threaded AR: pattern not found: ",pat);sub(pat,rep,x,fixed=TRUE)}
  la<-strsplit(code_ar,"\n")[[1]];decl<-grep("\\[Kar\\] ar;",la,value=TRUE);if(length(decl)!=1)stop("threaded AR: ar declaration not found")
  decl<-sub("[Kar]","[1]",decl,fixed=TRUE);arpr<-grep("lprior \\+= .*\\(ar \\|",la,value=TRUE)
  # Stan's old "int[] x" argument syntax (brms < 2.21) is rejected by CmdStan >= 2.33; write the new
  # "array[] int x" form throughout so the code compiles with either brms version.
  code<-gsub("(^|[(, ])int\\[\\] ","\\1array[] int ",code)
  code<-gsub("\n(\\s+)int ([A-Za-z_][A-Za-z0-9_]*)\\[([^]]+)\\]( =|;)","\n\\1array[\\3] int \\2\\4",code)
  code<-sub1("real partial_log_lik_lpmf(array[] int seq, int start, int end, data vector Y,",
    "real partial_log_lik_lpmf(array[] int seq, int cstart, int cend, vector ar, data array[] int cast_start, data array[] int cast_end, data array[] int cast_first, data vector Y,",code)
  code<-sub1("    real ptarget = 0;\n    int N = end - start + 1;","    real ptarget = 0;\n    int start = cast_start[cstart];\n    int end = cast_end[cend];\n    int N = end - start + 1;",code)
  m<-regexpr("\n    ptarget \\+= [a-z_]+_lpdf\\(Y\\[start:end\\]",code);if(m<0)stop("threaded AR: likelihood line not found")
  code<-paste0(substr(code,1,m-1),"\n    {\n      vector[N] err = Y[start:end] - mu;\n      for (n in 2:N) {\n        if (cast_first[n + start - 1] == 0) mu[n] += ar[1] * err[n - 1];\n      }\n    }",substring(code,m))
  code<-sub1("  int<lower=1> N;  // total number of observations\n","  int<lower=1> N;  // total number of observations\n  int<lower=1> Ncast;  // casts (rows sorted by cast, then depth)\n  array[Ncast] int cast_start;\n  array[Ncast] int cast_end;\n  array[N] int cast_first;  // 1 on the first row of each cast\n",code)
  code<-sub1("transformed data {\n","transformed data {\n  array[Ncast] int seq_cast = sequence(1, Ncast);\n",code)
  code<-sub1("\nparameters {\n",paste0("\nparameters {\n",decl,"\n"),code)
  lp<-"  real lprior = 0;  // prior contributions to the log posterior\n"
  if(length(arpr))code<-sub1(lp,paste0(lp,paste(arpr,collapse="\n"),"\n"),code)
  sub1("target += reduce_sum(partial_log_lik_lpmf, seq, grainsize, Y,","target += reduce_sum(partial_log_lik_lpmf, seq_cast, grainsize, ar, cast_start, cast_end, cast_first, Y,",code)
}
cast_data<-function(g){g<-as.character(g);n<-length(g);first<-c(TRUE,g[-1]!=g[-n]);if(any(duplicated(g[first])))stop("threaded AR: rows must be sorted by cast")
  s<-which(first);list(Ncast=length(s),cast_start=s,cast_end=c(s[-1]-1L,n),cast_first=as.integer(first))}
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
  # brms sets grainsize in rows (N / (2 x threads)); here reduce_sum slices casts, so count casts instead
  sd$grainsize<-max(1L,as.integer(ceiling(sd$Ncast/(2*threads))))
  if(backend=="cmdstanr") {
    mod<-cmdstanr::cmdstan_model(cmdstanr::write_stan_file(code,dir=out_dir),cpp_options=list(stan_threads=TRUE))
    fc<-mod$sample(data=sd,chains=chains,parallel_chains=chains,threads_per_chain=threads,iter_warmup=warmup,iter_sampling=iter-warmup,
      adapt_delta=control$adapt_delta,max_treedepth=control$max_treedepth,init=0,seed=seed,refresh=20,output_dir=out_dir)
    csv_to_brmsfit(fc$output_files(),form,data,family,prior,stan_vars=fc$metadata()$stan_variables)
  } else {
    fit<-brms::brm(form,data=data,family=family,prior=prior,empty=TRUE)
    fit$fit<-rstan::stan(model_code=code,data=sd,chains=chains,cores=chains,iter=iter,warmup=warmup,init=0,seed=seed,refresh=0,control=control)
    brms::rename_pars(fit)
  }
}
