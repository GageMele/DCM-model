
# ---- cast20 additions -------------------------------------------------------------------
# Each cast gets its own random offset and depth slope (uncorrelated), so rows of one
# profile are no longer treated as independent pieces of information about the date curve.
has_cast_effect <- function(case)identical(case$groups,"date_slope_cast")
cast_base_re <- function(case)~(1+depth_hm|Ocean:Region:date)+(1|Ocean:Region:enso)
# Nodes and weights of n-point Gauss-Hermite quadrature for a standard normal (Golub-Welsch).
gauss_hermite_normal <- function(n){J<-matrix(0,n,n);o<-sqrt(seq_len(n-1));J[cbind(1:(n-1),2:n)]<-o;J[cbind(2:n,1:(n-1))]<-o
  e<-eigen(J,symmetric=TRUE);list(x=e$values,w=e$vectors[1,]^2)}
# Held-out joint log predictive density of a group of new casts, per posterior draw, with each
# cast's offset and depth slope integrated out by adaptive Gauss-Hermite quadrature: for every
# draw the 7 x 7 grid is centred and scaled on that cast's conditional mode (a few IRLS steps
# for the Student-t likelihood). One Monte Carlo draw of the cast effect per posterior draw (the
# usual sample_new_levels route) badly underestimates the joint density of ~140 correlated rows.
# Returns a vector over draws: sum over the group's casts of log p(cast rows | draw), on the
# chl_norm scale (Student-t on log(ratio) plus the -log(ratio) Jacobian).
cast_marginal_joint <- function(fit,case,g,ids,mode,n_nodes=7L) {
  stopifnot(case$family=="student_log")
  re<-if(mode=="conditional")cast_base_re(case) else NA
  common<-list(object=fit,newdata=g,draw_ids=ids,re_formula=re,allow_new_levels=TRUE,sample_new_levels="gaussian")
  mu<-do.call(brms::posterior_linpred,c(common,list(dpar="mu")))
  sig<-do.call(brms::posterior_linpred,c(common,list(dpar="sigma",transform=TRUE)))
  dr<-posterior::as_draws_matrix(fit)
  nu<-as.numeric(dr[ids,"nu"]);s0<-as.numeric(dr[ids,"sd_cast_key__Intercept"]);s1<-as.numeric(dr[ids,"sd_cast_key__depth_hm"])
  gh<-gauss_hermite_normal(n_nodes);key<-as.character(g$cast_key)
  total<-numeric(length(ids))
  for(k in unique(key)) {
    r<-which(key==k);z<-matrix(g$depth_hm[r],length(ids),length(r),byrow=TRUE)
    res<-matrix(g$log_ratio[r],length(ids),length(r),byrow=TRUE)-mu[,r,drop=FALSE];s<-sig[,r,drop=FALSE]
    b0<-b1<-numeric(length(ids))
    for(it in 1:6) {   # IRLS for the conditional mode of (b0, b1) under the Student-t likelihood
      e<-(res-b0-b1*z)/s;w<-(nu+1)/(nu+e^2)/s^2
      a11<-rowSums(w)+1/s0^2;a12<-rowSums(w*z);a22<-rowSums(w*z^2)+1/s1^2
      c1<-rowSums(w*res);c2<-rowSums(w*z*res);det<-a11*a22-a12^2
      b0<-(a22*c1-a12*c2)/det;b1<-(a11*c2-a12*c1)/det
    }
    # Curvature at the mode (expected-information form) -> Cholesky factor of its inverse.
    v11<-a22/det;v12<- -a12/det;v22<-a11/det
    l11<-sqrt(v11);l21<-v12/l11;l22<-sqrt(pmax(v22-l21^2,1e-300))
    lw<-matrix(NA_real_,length(ids),n_nodes^2);col<-0
    for(i in seq_len(n_nodes))for(j in seq_len(n_nodes)) {
      c0<-b0+l11*gh$x[i];c1_<-b1+l21*gh$x[i]+l22*gh$x[j];col<-col+1
      e<-(res-c0-c1_*z)/s
      lw[,col]<-rowSums(dt(e,df=nu,log=TRUE)-log(s))+dnorm(c0,0,s0,log=TRUE)+dnorm(c1_,0,s1,log=TRUE)+
        log(gh$w[i])+log(gh$w[j])-dnorm(gh$x[i],log=TRUE)-dnorm(gh$x[j],log=TRUE)
    }
    mx<-apply(lw,1,max)
    total<-total+mx+log(rowSums(exp(lw-mx)))+log(l11*l22)-sum(log(g$ratio[r]))
  }
  total
}
