# GBPSA
R implementation of Granular-Ball Parametric Survival Analysis (GB-PSA) for survival modeling, simulation studies, and real-data benchmarking.
# STANDALONE GB-PSA SIMULATION: exact algorithm and simulation design preserved.
library(survival)
library(ggplot2)
library(openxlsx)
has_rsf <- requireNamespace('randomForestSRC',quietly=TRUE)

OPT <- list(
  seed=20261213L, reps=10L, sample_sizes=c(200L,300L,500L),
  censor_levels=c(.10,.25,.40,.55,.70), noise=5L, train_fraction=.70,
  family_criterion='BIC', # 'AIC', 'AICc', or 'BIC'
  max_depth=3L, min_n=22L, min_events=8L, max_screen_features=2L,
  split_features=2L, nstart=3L, geo_weight=0.00,
  reuse_child_fits=TRUE, reuse_depth_tree=TRUE,
  mixture_min_evidence=9, geometry_bic_weight=0.80,
  hybrid_ibs_tolerance=0.012, ball_complexity_penalty=3,
  validation_fraction=.25, validation_preference='IBS',
  ntree=200L, runtime_reps=3L, run_runtime=TRUE,
  run_real_data=FALSE, real_reps=10L, real_max_n=1200L,
  score_censor_floor=.05, score_min_pairs=1L,
  print_all_rows=FALSE, show_plots=TRUE, plot_every_scenario=TRUE,
  stop_on_gbpsa_failure=TRUE,
  workbook='GBPSA_Simulation_10reps_5censor.xlsx'
)
# Only two scenarios: separated K=3 and homogeneous K=1.
SCENARIOS <- data.frame(
  scenario=c('Easy_K3','Homogeneous'),
  K=c(3L,1L),
  separation=c('easy','hard'),
  stringsAsFactors=FALSE
)
# New simulation design has a new seed map; comparisons must be paired within this run.
ORIGINAL_CASE_OFFSET <- c(Easy_K3=0L,Homogeneous=0L)
FAMILY <- c('exponential','weibull','lognormal','loglogistic')

# -------------------- reusable data structures and statistics ----------------
bind_rows <- function(x) {
  x <- Filter(function(z) is.data.frame(z)&&nrow(z)>0,x)
  if(!length(x)) return(data.frame())
  common <- unique(unlist(lapply(x,names)))
  x <- lapply(x,function(a) {for(v in setdiff(common,names(a))) a[[v]] <- NA; a[,common,drop=FALSE]})
  rownames(x[[1]]) <- NULL
  out <- do.call(rbind,x); rownames(out)<-NULL;out
}
ari <- function(x,y) {
  if(length(x)!=length(y)||length(x)<2||anyNA(x)||anyNA(y)) return(NA_real_)
  tab<-table(x,y); n<-sum(tab)
  c2<-function(v) sum(v*(v-1)/2)
  a<-c2(tab); b<-c2(rowSums(tab)); c<-c2(colSums(tab)); e<-b*c/choose(n,2)
  den<-(b+c)/2-e
  if(abs(den)<1e-12) return(if(length(unique(x))==1&&length(unique(y))==1) 1 else 0)
  (a-e)/den
}
# Relabeling-invariant classification accuracy for clustering; one-to-one
# matching between predicted groups and true simulated groups. Unlike purity,
# this penalizes under-splitting, and it never uses truth during fitting.
cluster_accuracy <- function(pred, truth) {
  if(length(pred)!=length(truth) || !length(pred) || anyNA(pred) || anyNA(truth))
    return(NA_real_)
  z <- table(factor(pred),factor(truth)); k <- max(dim(z))
  if(k > 15L) stop('Too many clusters for exact label assignment')
  w <- matrix(0,nrow=k,ncol=k)
  w[seq_len(nrow(z)),seq_len(ncol(z))] <- as.matrix(z)
  # Dynamic-programming maximum-weight one-to-one assignment.
  scores <- rep(-Inf,2^k); scores[1L] <- 0
  for(i in seq_len(k)) {
    newer <- rep(-Inf,2^k)
    possible <- which(is.finite(scores)) - 1L
    for(mask in possible) for(j in seq_len(k)) {
      bit <- bitwShiftL(1L,j-1L)
      if(bitwAnd(mask,bit)==0L) {
        nxt <- bitwOr(mask,bit)+1L
        newer[nxt] <- max(newer[nxt],scores[mask+1L]+w[i,j])
      }
    }
    scores <- newer
  }
  as.numeric(scores[2^k])/length(truth)
}
rate <- function(z) if(!length(z)||all(is.na(z))) NA_real_ else mean(z,na.rm=TRUE)
clean_mean <- function(z) if(all(is.na(z))) NA_real_ else mean(z,na.rm=TRUE)
clean_sd <- function(z) if(sum(is.finite(z))<2) NA_real_ else sd(z,na.rm=TRUE)

simulate <- function(n,K,separation,censor,noise,seed) {
  set.seed(seed)
  radius<-switch(separation,easy=3.5,hard=.90,very_hard=.55)
  theta<-2*pi*(seq_len(K)-1)/K
  centres<-cbind(radius*cos(theta),radius*sin(theta))
  grp<-sample.int(K,n,replace=TRUE)
  X<-centres[grp,,drop=FALSE]+matrix(rnorm(2*n),n,2)
  colnames(X)<-c('x1','x2')
  # Simulate event outcomes BEFORE noise variables so changing the number of
  # irrelevant predictors under the same seed leaves the core outcome fixed.
  # Four candidate families appear when K=4. These are NOT fitting labels.
  fam<-rep(c('weibull','lognormal','exponential','loglogistic'),length.out=K)
  surv_time<-numeric(n)
  for(k in seq_len(K)) {
    id<-which(grp==k); mu<-as.numeric(X[id,1:2,drop=FALSE]%*%c(.22,-.18))
    if(fam[k]=='weibull') surv_time[id]<-9*exp(mu)*(-log(runif(length(id))))^(1/2.2)
    if(fam[k]=='lognormal') surv_time[id]<-exp(2.1+mu+.55*rnorm(length(id)))
    if(fam[k]=='exponential') surv_time[id]<-rexp(length(id),rate=.09*exp(-mu))
    if(fam[k]=='loglogistic') surv_time[id]<-exp(2.1+mu+.60*qlogis(runif(length(id))))
  }
  f<-function(lam) mean(-expm1(-lam*surv_time))-censor
  lam<-uniroot(f,c(1e-12,1000))$root
  C<-rexp(n,lam)
  if(noise>0) {
    Z<-matrix(rnorm(n*noise),n,noise)
    colnames(Z)<-paste0('noise',seq_len(noise))
    X<-cbind(X,Z)
  }
  d<-data.frame(X,time=pmin(surv_time,C),event=as.integer(surv_time<=C),
                true_group=grp,true_family=fam[grp],true_time=surv_time,check.names=FALSE)
  list(data=d,covs=colnames(X),actual_censor=mean(d$event==0),group_family=fam)
}

scaler_fit <- function(d,cols) {
  mu<-vapply(d[cols],mean,numeric(1)); sdv<-vapply(d[cols],sd,numeric(1))
  sdv[!is.finite(sdv)|sdv<1e-9]<-1;list(mu=mu,sd=sdv)
}
scaler_apply <- function(d,sc) {
  X<-as.matrix(d[,names(sc$mu),drop=FALSE]);
  sweep(sweep(X,2,sc$mu,'-'),2,sc$sd,'/')
}

# Gaussian-mixture evidence is computed on observed covariates only. It does
# NOT use latent simulation labels, even in the easy-separation scenario.
# A one-Gaussian-vs-two-Gaussian BIC comparison is deliberately conservative:
# an ordinary unimodal Gaussian should not be split simply because K-means
# always reduces within-cluster sum of squares.
mixture_evidence <- function(x, starts=3L, maxit=65L) {
  x <- as.numeric(x); n <- length(x)
  if(n < 25L || sd(x) < 1e-9) return(list(evidence=-Inf, cut=NA_real_))
  sx <- sd(x); floor_sd <- max(0.23*sx,1e-5)
  ll1 <- sum(dnorm(x,mean(x),sx,log=TRUE))
  best_ll <- -Inf; best <- NULL
  probs <- list(c(.25,.75),c(.15,.85),c(.35,.65))
  for(j in seq_len(min(starts,length(probs)))) {
    mu <- as.numeric(quantile(x,probs[[j]],names=FALSE))
    sig <- rep(max(sx*.75,floor_sd),2); pi1 <- .5
    for(iter in seq_len(maxit)) {
      aa <- log(pi1)+dnorm(x,mu[1],sig[1],log=TRUE)
      bb <- log1p(-pi1)+dnorm(x,mu[2],sig[2],log=TRUE)
      mm <- pmax(aa,bb)
      den <- mm+log(exp(aa-mm)+exp(bb-mm))
      z <- exp(aa-den); z[!is.finite(z)] <- .5
      pnew <- mean(z)
      if(pnew < .12 || pnew > .88) break
      w1 <- sum(z); w2 <- n-w1
      mu <- c(sum(z*x)/w1,sum((1-z)*x)/w2)
      sig <- c(sqrt(sum(z*(x-mu[1])^2)/w1),
               sqrt(sum((1-z)*(x-mu[2])^2)/w2))
      sig <- pmax(sig,floor_sd); pi1 <- pnew
    }
    aa <- log(pi1)+dnorm(x,mu[1],sig[1],log=TRUE)
    bb <- log1p(-pi1)+dnorm(x,mu[2],sig[2],log=TRUE)
    mm <- pmax(aa,bb); ll2 <- sum(mm+log(exp(aa-mm)+exp(bb-mm)))
    if(is.finite(ll2) && ll2 > best_ll &&
       abs(diff(mu)) > .55*sx && pi1 > .12 && pi1 < .88) {
      best_ll <- ll2; best <- sort(mu)
    }
  }
  if(is.null(best)) return(list(evidence=-Inf,cut=NA_real_))
  # Two-component normal mixture has five parameters; one Gaussian has two.
  evidence <- 2*(best_ll-ll1)-3*log(n)
  list(evidence=as.numeric(evidence),cut=mean(best))
}

# Retain variables with genuine geometry evidence; otherwise use survival
# association. Selection is performed afresh on each fitting fold.
select_covariates <- function(d,covs,max_features=2L) {
  geo <- vapply(covs,function(v) mixture_evidence(d[[v]])$evidence,numeric(1))
  association <- vapply(covs,function(v) {
    fit <- tryCatch(suppressWarnings(coxph(reformulate(v,response='Surv(time,event)'),
                                           data=d)),error=function(e) NULL)
    if(is.null(fit))return(0)
    z <- tryCatch(summary(fit)$coefficients,error=function(e) NULL)
    if(is.null(z)||!length(z))return(0)
    pv <- as.numeric(z[1,ncol(z)])
    if(is.finite(pv)) pmin(-log10(pmax(pv,1e-12)),8) else 0
  },numeric(1))
  rank_score <- pmax(0,geo)/10 + association/8
  names(sort(rank_score,decreasing=TRUE))[seq_len(min(max_features,length(covs)))]
}

# All four distributions share the survreg AFT regression interface.
# Exact censored likelihood, constant parameter accounting across comparisons.
aft_fit_all <- function(d,covs,criterion='BIC') {
  covs<-covs[vapply(d[covs],function(z) sd(z)>1e-9,logical(1))]
  rhs<-if(length(covs)) reformulate(covs,response='Surv(time,event)') else Surv(time,event)~1
  fits<-lapply(FAMILY,function(f) tryCatch(
    suppressWarnings(survreg(rhs,data=d,dist=f)),error=function(e) NULL))
  names(fits)<-FAMILY
  tab<-bind_rows(lapply(FAMILY,function(f) {
    fit<-fits[[f]]
    if(is.null(fit)) return(data.frame(family=f,status='failed',loglik=NA_real_,parameters=NA_real_,
                                       AIC=NA_real_,AICc=NA_real_,BIC=NA_real_))
    LL<-as.numeric(logLik(fit));p<-attr(logLik(fit),'df');N<-nrow(d)
    AIC<- -2*LL+2*p; AICc<-if(N>p+1) AIC+2*p*(p+1)/(N-p-1) else Inf
    data.frame(family=f,status='ok',loglik=LL,parameters=p,
               AIC=AIC,AICc=AICc,BIC=-2*LL+p*log(N))
  }))
  values<-tab[[criterion]];values[!is.finite(values)]<-Inf
  if(all(is.infinite(values))) return(NULL)
  win<-which.min(values)
  tab$selected<-seq_len(nrow(tab))==win
  tab$delta<-values-min(values)
  tab$weight<-ifelse(is.finite(tab$delta),exp(-pmin(tab$delta,140)/2),0)
  tab$weight<-tab$weight/sum(tab$weight)
  list(fit=fits[[tab$family[win]]],family=tab$family[win],ll=tab$loglik[win],
       p=tab$parameters[win],tab=tab,covs=covs)
}

# Closed-form AFT survival probabilities. This avoids costly row-by-row
# flexsurv summary calls; all methods evaluated on the identical time grid.
aft_predict <- function(m,newdata,times) {
  fit<-m$fit;mu<-as.numeric(predict(fit,newdata=newdata,type='lp'))
  sc<-if(m$family=='exponential') 1 else fit$scale
  lt<-log(pmax(times,1e-12))
  zz<-outer(mu,lt,function(a,b) (b-a)/sc)
  S<-switch(m$family,
            exponential=exp(-exp(pmin(zz,700))),
            weibull=exp(-exp(pmin(zz,700))),
            lognormal=pnorm(zz,lower.tail=FALSE),
            loglogistic=plogis(zz,lower.tail=FALSE))
  S<-matrix(pmax(0,pmin(1,as.numeric(S))),nrow=length(mu))
  S
}

# Split rules are saved and followed identically at fitting and prediction.
apply_rule <- function(X,rule) {
  if(rule$type=='median') return(ifelse(X[,rule$variable] <= rule$threshold,1L,2L))
  if(rule$type=='projection') {
    zz <- as.numeric(X[,rule$features,drop=FALSE] %*% rule$weights)
    return(ifelse(zz<=rule$threshold,1L,2L))
  }
  X2<-X[,rule$features,drop=FALSE]
  d1<-rowSums(sweep(X2,2,rule$centers[1,],'-')^2)
  d2<-rowSums(sweep(X2,2,rule$centers[2,],'-')^2)
  ifelse(d1<=d2,1L,2L)
}

fit_gb <- function(d,covs,depth=3L,seed=1L,opt=OPT) {
  set.seed(seed)
  sc <- scaler_fit(d,covs); X <- scaler_apply(d,sc)
  base_covs <- select_covariates(d,covs,opt$max_screen_features)
  diagnostic <- list(); node_seq <- 0L
  build <- function(ix,lev,cached_parent=NULL) {
    node_seq <<- node_seq+1L; id <- node_seq
    dc <- d[ix,,drop=FALSE]
    parent <- if(isTRUE(opt$reuse_child_fits) && !is.null(cached_parent))
      cached_parent else aft_fit_all(dc,base_covs,opt$family_criterion)
    if(is.null(parent))stop('No AFT candidate converged in ball ',id)
    node <- list(id=id,idx=ix,n=length(ix),events=sum(dc$event),depth=lev,
                 model=parent,terminal=TRUE,rule=NULL,left=NULL,right=NULL,
                 gain=NA_real_,geometry_evidence=0)
    if(lev>=depth || length(ix)<2L*opt$min_n ||
       sum(dc$event)<2L*opt$min_events) return(node)
    proposed <- list()
    # First priority: genuine one-vs-two Gaussian mixture evidence.
    # This can recognize three separated groups via recursive 2-way splits.
    # Check every observed covariate, not only those with a marginal Cox effect.
    for(v in covs) {
      ev <- mixture_evidence(X[ix,v])
      if(is.finite(ev$evidence) && ev$evidence>=opt$mixture_min_evidence) {
        proposed[[paste0('mixture_',v)]] <- list(
          rule=list(type='median',variable=v,threshold=ev$cut),
          evidence=ev$evidence,kind='mixture')
      }
    }
    # Outcome-guided splits are retained as an ablation/alternative route.
    vars <- base_covs[seq_len(min(opt$split_features,length(base_covs)))]
    XX <- X[ix,vars,drop=FALSE]
    for(v in vars) {
      proposed[[paste0('median_',v)]] <- list(
        rule=list(type='median',variable=v,threshold=median(XX[,v])),
        evidence=0,kind='survival')
    }
    if(nrow(unique(as.data.frame(XX)))>1L) for(j in seq_len(opt$nstart)) {
      km <- tryCatch(kmeans(XX,centers=2,nstart=1),error=function(e) NULL)
      if(!is.null(km)) proposed[[paste0('kmeans_',j)]] <- list(
        rule=list(type='kmeans',features=vars,centers=km$centers),
        evidence=0,kind='survival')
    }
    best <- NULL; best_score <- 0; considered <- 0L
    for(nm in names(proposed)) {
      prop <- proposed[[nm]]; cl <- apply_rule(X[ix,,drop=FALSE],prop$rule)
      a <- ix[cl==1L]; b <- ix[cl==2L]
      if(min(length(a),length(b))<opt$min_n ||
         min(sum(d$event[a]),sum(d$event[b]))<opt$min_events) next
      L <- tryCatch(aft_fit_all(d[a,,drop=FALSE],base_covs,opt$family_criterion),
                    error=function(e) NULL)
      R <- tryCatch(aft_fit_all(d[b,,drop=FALSE],base_covs,opt$family_criterion),
                    error=function(e) NULL)
      if(is.null(L)||is.null(R))next
      considered <- considered+1L
      surv_gain <- 2*(L$ll+R$ll-parent$ll) -
        (L$p+R$p-parent$p)*log(nrow(d))
      # This combined score is a HEURISTIC, not a formal survival likelihood.
      # Geometry BIC evidence is a separate term, and its weight is documented.
      joint <- surv_gain + opt$geometry_bic_weight*prop$evidence
      diagnostic[[length(diagnostic)+1L]] <<- data.frame(
        node=id,depth=lev,proposal=nm,kind=prop$kind,n=length(ix),
        geometry_evidence=prop$evidence,survival_gain=surv_gain,
        joint_gain=joint,accepted=FALSE)
      if(is.finite(joint) && joint>best_score) {
        best_score <- joint
        best <- list(a=a,b=b,rule=prop$rule,name=nm,
                     evidence=prop$evidence,kind=prop$kind,
                     survival_gain=surv_gain,L=L,R=R)
      }
    }
    if(is.null(best))return(node)
    if(length(diagnostic)) {
      j <- which(vapply(diagnostic,function(z) z$node[1]==id &&
                          identical(z$proposal[1],best$name),logical(1)))
      if(length(j))diagnostic[[tail(j,1)]]$accepted <<- TRUE
    }
    node$terminal <- FALSE; node$rule <- best$rule
    node$rule$name <- best$name; node$gain <- best_score
    node$geometry_evidence <- max(0,best$evidence)
    node$left <- build(best$a,lev+1L,if(isTRUE(opt$reuse_child_fits)) best$L else NULL)
    node$right <- build(best$b,lev+1L,if(isTRUE(opt$reuse_child_fits)) best$R else NULL)
    node
  }
  tree <- build(seq_len(nrow(d)),0L)
  leaves <- list()
  label <- function(z) {
    if(z$terminal) {
      z$leaf_id <- length(leaves)+1L
      leaves[[length(leaves)+1L]] <<- z
    } else {
      z$left <- label(z$left);z$right <- label(z$right)
    }
    z
  }
  tree <- label(tree)
  geometry_total <- function(z) {
    if(z$terminal) return(0)
    z$geometry_evidence + geometry_total(z$left) + geometry_total(z$right)
  }
  list(tree=tree,leaves=leaves,sc=sc,covs=covs,
       selected_covs=base_covs,balls=length(leaves),
       geometry_evidence=geometry_total(tree),
       split_candidates=bind_rows(diagnostic))
}

route <- function(gb,d) {
  X<-scaler_apply(d,gb$sc)
  follow<-function(node,x) {
    if(node$terminal)return(node$leaf_id)
    cl<-apply_rule(matrix(x,nrow=1,dimnames=list(NULL,names(x))),node$rule)
    if(cl==1) follow(node$left,x) else follow(node$right,x)
  }
  vapply(seq_len(nrow(X)),function(i) follow(gb$tree,X[i,]),integer(1))
}
gb_predict <- function(gb,d,times) {
  ids<-route(gb,d);S<-matrix(NA_real_,nrow(d),length(times))
  for(j in unique(ids)) {
    ii<-which(ids==j)
    S[ii,]<-aft_predict(gb$leaves[[j]]$model,d[ii,,drop=FALSE],times)
  }
  S
}

surv_step <- function(fit,t,left=FALSE) {
  if(!length(fit$time))return(rep(1,length(t)))
  idx<-findInterval(t,fit$time,left.open=left)
  c(1,fit$surv)[idx+1L]
}
# Robust IPCW evaluation on a predeclared, common train-derived time grid.
score <- function(train,test,S,times,return_diagnostics=FALSE) {
  diag <- list(n_fallback=0L, evaluation_points=length(times),
               informative_pairs=NA_real_, issue='')
  if(is.null(S)||!is.matrix(S)||nrow(S)!=nrow(test)||ncol(S)!=length(times)) {
    stop('Prediction matrix has invalid dimensions; cannot evaluate metrics.')
  }
  if(!length(times)||length(times)<3L || any(!is.finite(times)) || any(diff(times)<=0))
    stop('IBS requires at least three increasing finite evaluation times.')
  bad <- !is.finite(S)
  if(any(bad)) {
    km_event <- survfit(Surv(time,event)~1,data=train)
    baseline <- surv_step(km_event,times)
    if(any(!is.finite(baseline))) stop('KM fallback prediction unavailable.')
    tmp <- matrix(rep(baseline,each=nrow(test)),nrow=nrow(test))
    S[bad] <- tmp[bad]
    diag$n_fallback <- sum(bad)
    diag$issue <- sprintf('Replaced %d nonfinite predicted survival cells using training KM',sum(bad))
    warning(diag$issue,call.=FALSE)
  }
  # IMPORTANT: preserve the matrix dimensions of survival predictions.
  # pmax(0, pmin(1, S)) may drop dim(S) because the first arguments
  # are scalar. That makes ncol(S) NULL and causes -ncol(S) to fail.
  S[] <- pmax(0, pmin(1, as.numeric(S)))
  stopifnot(is.matrix(S), nrow(S) == nrow(test), ncol(S) == length(times))
  dt <- diff(times)
  rmst <- as.numeric((S[,-ncol(S),drop=FALSE] + S[,-1,drop=FALSE]) %*% dt / 2)
  if(length(rmst)!=nrow(test) || any(!is.finite(rmst)))
    stop('Non-finite integrated survival predictions in C-index calculation.')
  risk <- -as.numeric(rmst)
  ci <- tryCatch(as.numeric(concordance(Surv(time,event)~risk,
                                        data=transform(test,risk=risk),reverse=TRUE)$concordance),
                 error=function(e) NA_real_)
  # Some survival versions return NA if no comparable pairs: true C-index is
  # mathematically undefined then. Never report a fabricated 0.5.
  if(!is.finite(ci)) {
    if(length(unique(risk))==1 && sum(test$event)>0L &&
       any(outer(test$time,test$time, '<') & outer(test$event==1L,rep(TRUE,nrow(test)),'&'))) {
      ci <- .5  # all tied predictions and comparable event pairs -> 0.5 by definition
    } else stop('C-index undefined: no informative comparable observed-event pairs or invalid risk.')
  }
  kmc <- survfit(Surv(time,1-event)~1,data=train)
  # IPCW: use G(t) for patients still at risk and G(T_i-) for observed deaths.
  # A positive predeclared floor keeps late censor weights stable; the same
  # floor and time grid apply to all comparators in this dataset/split.
  floor_G <- OPT$score_censor_floor
  G_eval <- pmax(floor_G, surv_step(kmc,times))
  G_event <- pmax(floor_G,surv_step(kmc,test$time,left=TRUE))
  brier <- vapply(seq_along(times),function(j) {
    alive <- test$time>times[j]
    dead <- test$time<=times[j] & test$event==1L
    weights <- numeric(nrow(test))
    weights[alive] <- 1/G_eval[j]
    weights[dead] <- 1/G_event[dead]
    mean(weights*(as.numeric(alive)-S[,j])^2)
  },numeric(1))
  ibs <- sum(dt*(head(brier,-1L)+tail(brier,-1L))/2)/sum(dt)
  if(!is.finite(ibs)) stop('IBS numerical failure after censor stabilization.')
  ans <- c(cindex=ci,ibs=ibs)
  if(isTRUE(return_diagnostics)) return(list(score=ans,diagnostics=diag))
  ans
}

cox_predict <- function(fit,d,times) {
  obj<-survfit(fit,newdata=d)
  mat<-if(is.matrix(obj$surv)) obj$surv else matrix(obj$surv,ncol=1)
  out<-matrix(1,nrow(d),length(times));idx<-findInterval(times,obj$time)
  for(j in seq_along(times)) if(idx[j]>0) out[,j]<-mat[idx[j],]
  out
}
rsf_predict <- function(fit,d,times) {
  z<-predict(fit,newdata=d);tm<-z$time.interest
  out<-matrix(1,nrow(d),length(times));id<-findInterval(times,tm)
  for(j in seq_along(times))if(id[j]>0)out[,j]<-z$survival[,id[j]]
  out
}

# Family recovery = subject-weighted exact family matching. ARI = clusters.
recovery <- function(gb,train,test) {
  a<-route(gb,train);b<-route(gb,test)
  fa<-vapply(a,function(i) gb$leaves[[i]]$model$family,character(1))
  fb<-vapply(b,function(i) gb$leaves[[i]]$model$family,character(1))
  purity<-function(cl,truth) {
    tab<-table(cl,truth)
    sum(apply(tab,1L,max))/sum(tab)
  }
  c(ari_train=ari(a,train$true_group),ari_test=ari(b,test$true_group),
    accuracy_train=cluster_accuracy(a,train$true_group),
    accuracy_test=cluster_accuracy(b,test$true_group),
    family_train=mean(fa==train$true_family),family_test=mean(fb==test$true_family),
    group_purity_train=purity(a,train$true_group),
    group_purity_test=purity(b,test$true_group),
    family_purity_test=purity(b,test$true_family),
    count_correct=as.numeric(gb$balls==length(unique(train$true_group))))
}

# Truncate a full fitted tree to any shallower depth WITHOUT refitting the
# same AFT models. The parent model at each internal node was already fitted.
# Prefix-equivalence holds because fit_gb() resets the SAME seed for each depth.
prune_gb <- function(gb,cut_depth) {
  out <- gb
  leaves <- list()
  cut <- function(node) {
    if(node$terminal || node$depth>=cut_depth) {
      node$terminal <- TRUE
      node$rule <- NULL
      node$left <- NULL
      node$right <- NULL
      node$leaf_id <- length(leaves)+1L
      leaves[[length(leaves)+1L]] <<- node
      return(node)
    }
    node$left <- cut(node$left)
    node$right <- cut(node$right)
    node
  }
  out$tree <- cut(gb$tree)
  out$leaves <- leaves
  out$balls <- length(leaves)
  geototal <- function(node) if(node$terminal) 0 else
    node$geometry_evidence+geototal(node$left)+geototal(node$right)
  out$geometry_evidence <- geototal(out$tree)
  # Diagnostics refer to node ids from the complete tree; filter retained
  # internal nodes to avoid reporting pruned splits as final splits.
  nodes <- integer()
  visit <- function(node) {
    if(node$terminal) return(invisible(NULL))
    nodes <<- c(nodes,node$id)
    visit(node$left);visit(node$right)
    invisible(NULL)
  }
  visit(out$tree)
  if(nrow(out$split_candidates))
    out$split_candidates <- out$split_candidates[
      out$split_candidates$node %in% nodes,,drop=FALSE]
  out
}

# Validation uses the original, previously successful GB-PSA scoring rule.
# This separation is deliberate: changing report-time IBS weighting must never
# change which granular-ball depth is selected or cause all depth trials to fail.
score_validation <- function(train,test,S,times) {
  if(is.null(S) || !is.matrix(S) || any(!is.finite(S)))
    stop('Validation survival prediction has non-finite values or invalid shape.')
  if(nrow(S) != nrow(test) || ncol(S) != length(times) || length(times)<3L)
    stop('Validation survival-prediction matrix has incorrect dimensions.')
  dt <- diff(times)
  rmst <- as.numeric(S[,-ncol(S),drop=FALSE] %*% dt +
                       S[,-1L,drop=FALSE] %*% dt)/2
  risk <- -as.numeric(rmst)
  ci <- tryCatch(as.numeric(survival::concordance(
    survival::Surv(time,event) ~ risk,
    data=transform(test,risk=risk),reverse=TRUE)$concordance),
    error=function(e) NA_real_)
  kmc <- survival::survfit(survival::Surv(time,1-event)~1,data=train)
  brier <- vapply(seq_along(times), function(j) {
    t <- times[j]
    gt <- surv_step(kmc,t)
    if(!is.finite(gt) || gt < .05) return(NA_real_)
    alive <- test$time>t
    dead <- test$time<=t & test$event==1
    wt <- numeric(nrow(test))
    wt[alive] <- 1/gt
    if(any(dead)) wt[dead] <- 1/pmax(.05,surv_step(kmc,test$time[dead],left=TRUE))
    mean(wt*(as.numeric(alive)-S[,j])^2)
  },numeric(1))
  ibs <- if(any(!is.finite(brier))) NA_real_ else
    sum(dt*(head(brier,-1L)+tail(brier,-1L))/2)/sum(dt)
  c(cindex=ci,ibs=ibs)
}

# Train-only holdout depth selection. No true group/family labels are used.
fit_validated_gb <- function(train,covs,seed,opt=OPT) {
  set.seed(seed+17L)
  id <- sample.int(nrow(train));ni <- max(55L,floor(nrow(train)*(1-opt$validation_fraction)))
  fitdata <- train[id[seq_len(ni)],,drop=FALSE]
  valdata <- train[id[-seq_len(ni)],,drop=FALSE]
  tvec <- sort(unique(as.numeric(quantile(fitdata$time[fitdata$event==1],
                                          probs=seq(.10,.65,length.out=12)))))
  trials <- list()
  full_inner <- NULL
  if(isTRUE(opt$reuse_depth_tree)) {
    full_inner <- tryCatch(
      fit_gb(fitdata,covs,depth=opt$max_depth,seed=seed+11L,opt=opt),
      error=function(e) {warning('Full inner tree failed; using original depth-specific fits: ',
                                 conditionMessage(e));NULL})
  }
  for(depth in 0:opt$max_depth) {
    z <- tryCatch({
      model <- if(!is.null(full_inner)) prune_gb(full_inner,depth) else
        fit_gb(fitdata,covs,depth=depth,seed=seed+11L,opt=opt)
      Sval <- gb_predict(model,valdata,tvec)
      if(any(!is.finite(Sval))) {
        # A failed local AFT prediction is not valid validation evidence.
        # Reject this depth rather than silently replacing predictions.
        stop('Nonfinite local AFT survival predictions at validation depth ',depth,
             '; depth excluded from selection.')
      }
      sc <- score_validation(fitdata,valdata,Sval,tvec)
      data.frame(depth=depth,balls=model$balls,geometry_evidence=model$geometry_evidence,
                 validation_cindex=unname(sc['cindex']),
                 validation_ibs=unname(sc['ibs']),error='')
    },error=function(e) {
      # Errors previously collapsed into a generic 'GB-PSA failed' message.
      # Capture the immediate R call for every depth, and print it at once.
      call_text <- if(is.null(conditionCall(e))) '<no call>' else
        paste(deparse(conditionCall(e)),collapse=' ')
      msg <- paste0('depth=',depth,': ',conditionMessage(e),
                    ' [call: ',call_text,']')
      cat('  VALIDATION DEPTH ERROR: ',msg,'\n',sep='')
      data.frame(depth=depth,balls=NA_integer_,geometry_evidence=NA_real_,
                 validation_cindex=NA_real_,validation_ibs=NA_real_,error=msg)
    })
    trials[[length(trials)+1L]] <- z
  }
  tab <- bind_rows(trials)
  ok <- which(is.finite(tab$validation_ibs))
  if(!length(ok)) {
    cat('\n  VALIDATION TABLE (all depths):\n')
    print(tab,row.names=FALSE)
    if(all(nzchar(tab$error))) {
      stop('All validation depths raised errors. The first detailed cause is: ',
           tab$error[1L],call.=FALSE)
    }
    stop('All validation IBS values are undefined although at least one depth fitted. ',
         'Examine censoring support and event counts; do not replace them with invented scores.',
         call.=FALSE)
  }
  # Predictive approach: minimize heldout IBS; lowest depth breaks ties.
  pred_depth <- tab$depth[ok[which.min(tab$validation_ibs[ok])]]
  # Hybrid approach: among candidates within a predeclared validation IBS
  # tolerance, prefer genuine multimodality after penalizing extra balls.
  admissible <- ok[tab$validation_ibs[ok] <= min(tab$validation_ibs[ok]) +
                     opt$hybrid_ibs_tolerance]
  evidence_score <- tab$geometry_evidence[admissible] -
    opt$ball_complexity_penalty*(tab$balls[admissible]-1L)
  evidence_score[!is.finite(evidence_score)] <- -Inf
  best <- admissible[which.max(evidence_score)]
  if(length(best)==0L || !is.finite(evidence_score[which.max(evidence_score)]))
    best <- ok[which.min(tab$validation_ibs[ok])]
  hybrid_depth <- tab$depth[best]
  # Both are refitted on the entire outer training sample; no test leakage.
  # Fit only the deepest selected model; its shallower prefix is reusable.
  # This avoids a second outer-training tree construction when depths differ.
  outer_full <- NULL
  if(isTRUE(opt$reuse_depth_tree)) {
    outer_full <- tryCatch(
      fit_gb(train,covs,depth=max(pred_depth,hybrid_depth),seed=seed+111L,opt=opt),
      error=function(e) {warning('Outer reuse failed; original refit fallback: ',
                                 conditionMessage(e));NULL})
  }
  if(!is.null(outer_full)) {
    predictive <- prune_gb(outer_full,pred_depth)
    hybrid <- if(hybrid_depth==pred_depth) predictive else prune_gb(outer_full,hybrid_depth)
  } else {
    predictive <- fit_gb(train,covs,depth=pred_depth,seed=seed+111L,opt=opt)
    hybrid <- if(hybrid_depth==pred_depth) predictive else
      fit_gb(train,covs,depth=hybrid_depth,seed=seed+111L,opt=opt)
  }
  tab$predictive_selected <- tab$depth==pred_depth
  tab$hybrid_selected <- tab$depth==hybrid_depth
  list(predictive=predictive,hybrid=hybrid,validation=tab,
       predictive_depth=pred_depth,hybrid_depth=hybrid_depth)
}

# -------------------------------- simulation -------------------------------
run_case <- function(spec,n,censor,rep,seed,noise=OPT$noise,depth=OPT$max_depth,
                     ntree=OPT$ntree,opt=OPT,diagnostic=FALSE) {
  tstart<-proc.time()[3]
  sim<-simulate(n,spec$K,spec$separation,censor,noise,seed)
  d<-sim$data;covs<-sim$covs
  set.seed(seed+1L);ix<-sample.int(n,floor(n*opt$train_fraction))
  train<-d[ix,,drop=FALSE];test<-d[-ix,,drop=FALSE]
  times<-sort(unique(as.numeric(quantile(train$time[train$event==1],
                                         seq(.10,.65,length.out=14)))))
  if(length(times)<3)stop('Too few distinct evaluation times')
  here<-list();append_result<-function(method,score,seconds,balls=NA_real_,rec=NULL,error='',fallback_cells=0L) {
    if(is.null(rec))rec<-c(ari_train=NA,ari_test=NA,
                           accuracy_train=NA,accuracy_test=NA,family_train=NA,
                           family_test=NA,group_purity_train=NA,group_purity_test=NA,
                           family_purity_test=NA,count_correct=NA)
    here[[length(here)+1L]]<<-data.frame(
      scenario=spec$scenario,n=n,K=spec$K,separation=spec$separation,
      censor_target=censor,censor_actual=sim$actual_censor,noise=noise,rep=rep,seed=seed,
      method=method,cindex=unname(score['cindex']),ibs=unname(score['ibs']),
      balls=balls,ari_train=rec['ari_train'],ari_test=rec['ari_test'],
      accuracy_train=rec['accuracy_train'],accuracy_test=rec['accuracy_test'],
      family_train=rec['family_train'],family_test=rec['family_test'],
      group_purity_train=rec['group_purity_train'],
      group_purity_test=rec['group_purity_test'],
      family_purity_test=rec['family_purity_test'],
      count_correct=rec['count_correct'],elapsed=seconds,
      fallback_cells=fallback_cells,error=error)
  }
  run_method<-function(method,expr) {
    t0<-proc.time()[3]
    tryCatch({
      ans<-expr();append_result(method,ans$score,proc.time()[3]-t0,
                                balls=ans$balls,rec=ans$rec)
    },error=function(e) append_result(method,c(cindex=NA_real_,ibs=NA_real_),
                                      proc.time()[3]-t0,error=conditionMessage(e)))
  }
  gb_model<-NULL;vtable<-data.frame();familytab<-data.frame()
  balltab<-data.frame();split_table<-data.frame()
  opt2<-opt;opt2$max_depth<-depth
  t0<-proc.time()[3]
  tryCatch({
    got <- fit_validated_gb(train,covs,seed,opt2)
    gb_model <- got$hybrid
    for(v in c('hybrid','predictive')) {
      model <- got[[v]]
      eval <- score(train,test,gb_predict(model,test,times),times,return_diagnostics=TRUE)
      scores <- eval$score
      nm <- if(v=='hybrid') 'GB-PSA hybrid' else 'GB-PSA predictive'
      append_result(nm,scores,proc.time()[3]-t0,
                    balls=model$balls,rec=recovery(model,train,test),
                    fallback_cells=eval$diagnostics$n_fallback)
    }
    vtable <- transform(got$validation,scenario=spec$scenario,n=n,censor=censor,
                        rep=rep,seed=seed)
    # Record actual selected families AND every candidate IC for BOTH methods.
    # Family selection uses fitted data only; generating labels are not consulted.
    familytab <- bind_rows(lapply(c('hybrid','predictive'), function(v) {
      model <- got[[v]]
      bind_rows(lapply(seq_along(model$leaves),function(j) {
        b <- model$leaves[[j]]
        transform(b$model$tab, method=paste0('GB-PSA ',v),ball=j,
                  scenario=spec$scenario,n=n,K=spec$K,censor=censor,
                  rep=rep,seed=seed,ball_n=b$n,ball_events=b$events)
      }))
    }))
    balltab <- bind_rows(lapply(c('hybrid','predictive'),function(v) {
      model <- got[[v]]
      bind_rows(lapply(seq_along(model$leaves),function(j) {
        b<-model$leaves[[j]]
        data.frame(scenario=spec$scenario,n=n,censor=censor,rep=rep,seed=seed,
                   method=paste0('GB-PSA ',v),ball=j,size=b$n,
                   events=b$events,family=b$model$family,depth=b$depth,
                   selected_covariates=paste(b$model$covs,collapse=','))
      }))
    }))
    if(nrow(gb_model$split_candidates)) split_table <-
      transform(gb_model$split_candidates,scenario=spec$scenario,
                n=n,censor=censor,rep=rep,seed=seed)
  },error=function(e) {
    msg <- conditionMessage(e)
    cat('\n  GB-PSA FIT ERROR: ',msg,'\n',sep='')
    cat('  scenario=',spec$scenario,' | n=',n,' | censor=',censor,
        ' | rep=',rep,' | seed=',seed,'\n',sep='')
    if(!is.null(conditionCall(e))) cat('  FAILING CALL: ',
                                       paste(deparse(conditionCall(e)),collapse=' '),'\n',sep='')
    if(isTRUE(opt$stop_on_gbpsa_failure)) {
      stop(paste0('GB-PSA stopped: ',msg,' | scenario=',spec$scenario,
                  ' | n=',n,' | censor=',censor,' | rep=',rep), call.=FALSE)
    }
    for(nm in c('GB-PSA hybrid','GB-PSA predictive'))
      append_result(nm,c(cindex=NA_real_,ibs=NA_real_),proc.time()[3]-t0,
                    error=msg)
  })
  # Four global AFT competitors and a global family-selector.
  for(f in FAMILY) {
    run_method(paste('Global',f,'AFT'),function() {
      # Fit JUST the requested family, not the global BIC-selected one.
      fx<-survreg(reformulate(covs,response='Surv(time,event)'),data=train,dist=f)
      pr<-aft_predict(list(fit=fx,family=f),test,times)
      list(score=score(train,test,pr,times),balls=1L,rec=NULL)
    })
  }
  run_method('Global BIC-AFT',function() {
    m<-aft_fit_all(train,covs,'BIC');list(score=score(train,test,aft_predict(m,test,times),times),balls=1,rec=NULL)
  })
  run_method('Cox PH',function() {
    cx<-coxph(reformulate(covs,response='Surv(time,event)'),data=train)
    list(score=score(train,test,cox_predict(cx,test,times),times),balls=NA,rec=NULL)
  })
  run_method('Kaplan-Meier',function() {
    km<-survfit(Surv(time,event)~1,data=train)
    ss<-surv_step(km,times);pred<-matrix(rep(ss,each=nrow(test)),nrow(test))
    list(score=score(train,test,pred,times),balls=NA,rec=NULL)
  })
  if(has_rsf) run_method('Random survival forest',function() {
    rf<-randomForestSRC::rfsrc(reformulate(covs,response='Surv(time,event)'),
                               data=train,ntree=ntree,importance=FALSE,forest=TRUE,nodesize=15)
    list(score=score(train,test,rsf_predict(rf,test,times),times),balls=NA,rec=NULL)
  })
  list(results=bind_rows(here),validation=vtable,families=familytab,balls=balltab,splits=split_table,
       example=if(diagnostic)list(gb=gb_model,train=train,test=test,times=times,sim=sim)else NULL,
       elapsed=proc.time()[3]-tstart)
}

# ---------------------- main and runtime experiments -------------------------
main_raw<-list();tune_all<-list();fam_all<-list();ball_all<-list();split_all<-list();examples<-list()
num_cases<-nrow(SCENARIOS)*length(OPT$sample_sizes)*length(OPT$censor_levels)*OPT$reps
counter<-0L
cat('\nGB-PSA faster preserved-baseline experiment:',num_cases,'datasets; forest available:',has_rsf,'\n')
for(s in seq_len(nrow(SCENARIOS))) for(n in OPT$sample_sizes)
  for(cc in OPT$censor_levels) for(rep in seq_len(OPT$reps)) {
    counter<-counter+1L;spec<-SCENARIOS[s,,drop=FALSE]
    seed_index <- counter
    seed<-as.integer(OPT$seed+seed_index*11L)
    cat(sprintf('Case %d/%d | %s | n=%d | censor=%.2f | rep=%d\n',
                counter,num_cases,spec$scenario,n,cc,rep))
    is_example<-rep==1L&&n==500L&&abs(cc-.40)<1e-9
    got<-tryCatch(run_case(spec,n,cc,rep,seed,diagnostic=is_example),
                  error=function(e) {
                    cat('  FATAL:',conditionMessage(e),'\n')
                    if(isTRUE(OPT$stop_on_gbpsa_failure)) stop(e)
                    NULL
                  })
    if(is.null(got))next
    main_raw[[length(main_raw)+1L]]<-got$results
    tune_all[[length(tune_all)+1L]]<-got$validation
    fam_all[[length(fam_all)+1L]]<-got$families
    ball_all[[length(ball_all)+1L]]<-got$balls
    split_all[[length(split_all)+1L]]<-got$splits
    line<-subset(got$results,method=='GB-PSA hybrid')
    if(nrow(line)) cat(sprintf('  GB balls=%s, ARI_test=%s, family_test=%s, C=%s, IBS=%s, elapsed=%.2fs\n',
                               line$balls,round(line$ari_test,3),round(line$family_test,3),
                               round(line$cindex,3),round(line$ibs,4),got$elapsed))
    if(nrow(line) && (!is.finite(line$cindex[1]) || !is.finite(line$ibs[1]))) {
      cat('  METRIC ERROR: GB-PSA C-index or IBS missing; stopping for diagnosis.\n')
      if(nzchar(line$error[1])) cat('  Cause:',line$error[1],'\n')
      if(isTRUE(OPT$stop_on_gbpsa_failure))
        stop('Missing GB-PSA C-index or IBS: inspect score diagnostics and data.',call.=FALSE)
    }
    if(is_example&&!is.null(got$example)) {
      examples[[spec$scenario]]<-got$example
      cat('  Per-ball selected models:\n');print(got$balls,row.names=FALSE)
      cat('  Candidate information criteria:\n');print(got$families,row.names=FALSE)
    }
    if(OPT$print_all_rows)print(got$results,row.names=FALSE)
  }
RAW<-bind_rows(main_raw);TUNING<-bind_rows(tune_all)
FAMILIES_TABLE<-bind_rows(fam_all);BALL_MODELS<-bind_rows(ball_all)
SPLITS<-bind_rows(split_all)
if(!nrow(RAW))stop('No simulation cases completed')

summary_group<-function(d,group_cols) {
  key<-interaction(d[,group_cols,drop=FALSE],drop=TRUE,lex.order=TRUE)
  bind_rows(lapply(split(d,key),function(z) {
    out<-z[1,group_cols,drop=FALSE]
    for(v in c('cindex','ibs','balls','ari_train','ari_test',
               'accuracy_train','accuracy_test','family_train',
               'family_test','group_purity_train','group_purity_test',
               'family_purity_test','count_correct','elapsed','fallback_cells')) {
      out[[paste0(v,'_mean')]]<-clean_mean(z[[v]])
      out[[paste0(v,'_sd')]]<-clean_sd(z[[v]])
      out[[paste0(v,'_n')]]<-sum(is.finite(z[[v]]))
    }
    out$n_rep<-nrow(z);out
  }))
}
SUMMARY<-summary_group(RAW,c('scenario','n','censor_target','method'))
RECOVERY<-subset(SUMMARY,method%in%c('GB-PSA hybrid','GB-PSA predictive'))
# Detailed selected-family output for each retained ball is in BALL_MODELS.
# Frequency is the number of fitted terminal balls, not number of datasets.
SELECTED_FAMILIES <- if(nrow(BALL_MODELS)) {
  z<-as.data.frame(table(BALL_MODELS$scenario,BALL_MODELS$method,
                         BALL_MODELS$family),stringsAsFactors=FALSE)
  names(z)<-c('scenario','method','family','n_selected_balls')
  z<-subset(z,n_selected_balls>0)
  z$percentage<-100*z$n_selected_balls/
    ave(z$n_selected_balls,interaction(z$scenario,z$method),FUN=sum)
  z
} else data.frame()
ACC_ARI <- subset(SUMMARY,method%in%c('GB-PSA hybrid','GB-PSA predictive'),
                  select=c('scenario','n','censor_target','method','n_rep',
                           'accuracy_test_mean','accuracy_test_sd','accuracy_test_n',
                           'ari_test_mean','ari_test_sd','ari_test_n','balls_mean'))
ACC_ARI_OVERALL <- if(nrow(RAW)) {
  z<-subset(RAW,method%in%c('GB-PSA hybrid','GB-PSA predictive'))
  summary_group(z,c('scenario','method'))
} else data.frame()
ACC_ARI_FORMATTED <- if(nrow(ACC_ARI)) {
  z<-ACC_ARI[,c('scenario','n','censor_target','method')]
  z$Accuracy<-sprintf('%.4f (%.4f)',ACC_ARI$accuracy_test_mean,
                      ACC_ARI$accuracy_test_sd)
  z$ARI<-sprintf('%.4f (%.4f)',ACC_ARI$ari_test_mean,ACC_ARI$ari_test_sd)
  z
} else data.frame()
FAILURES<-subset(RAW,nzchar(error))
# Method- and scenario-specific diagnostics, all from finished simulations.
GB_AUDIT <- subset(RAW,method %in% c('GB-PSA hybrid','GB-PSA predictive'))
GB_AUDIT$correct_balls <- as.integer(GB_AUDIT$balls == ifelse(GB_AUDIT$scenario=='Homogeneous',1L,3L))
AUDIT <- summary_group(GB_AUDIT,c('scenario','n','censor_target','method'))
# Note: success/failure rates are descriptive; do not infer improvement without
# comparing identical seeds on the original algorithm.
AUDIT$correct_ball_rate <- vapply(seq_len(nrow(AUDIT)),function(i) {
  z <- subset(GB_AUDIT,scenario==AUDIT$scenario[i] & n==AUDIT$n[i] &
                censor_target==AUDIT$censor_target[i] & method==AUDIT$method[i])
  if(!nrow(z)) NA_real_ else mean(z$correct_balls,na.rm=TRUE)
},numeric(1))
AUDIT$missing_cindex <- vapply(seq_len(nrow(AUDIT)),function(i) {
  z <- subset(GB_AUDIT,scenario==AUDIT$scenario[i] & n==AUDIT$n[i] &
                censor_target==AUDIT$censor_target[i] & method==AUDIT$method[i])
  sum(!is.finite(z$cindex))
},integer(1))
AUDIT$missing_ibs <- vapply(seq_len(nrow(AUDIT)),function(i) {
  z <- subset(GB_AUDIT,scenario==AUDIT$scenario[i] & n==AUDIT$n[i] &
                censor_target==AUDIT$censor_target[i] & method==AUDIT$method[i])
  sum(!is.finite(z$ibs))
},integer(1))
# Paired comparisons use only the exact same seed and test data.
GB<-subset(RAW,method=='GB-PSA hybrid')
PAIRED<-bind_rows(lapply(setdiff(unique(RAW$method),'GB-PSA hybrid'),function(method) {
  zz<-RAW[RAW$method==method,,drop=FALSE]
  x<-merge(GB,zz,by=c('scenario','n','censor_target','rep','seed'),suffixes=c('_gb','_other'))
  if(!nrow(x))return(data.frame())
  data.frame(scenario=x$scenario,n=x$n,censor=x$censor_target,rep=x$rep,seed=x$seed,
             competitor=method,delta_cindex=x$cindex_gb-x$cindex_other,
             delta_ibs=x$ibs_gb-x$ibs_other)
}))

RUNTIME<-data.frame()
if(OPT$run_runtime) {
  # One factor at a time; same seed identifies matched simulated draws.
  design<-bind_rows(list(
    data.frame(factor='Sample size',value=c(200,300,500,1000)),
    data.frame(factor='Noise variables',value=c(0,5,10,20)),
    data.frame(factor='Maximum depth',value=c(0,1,2,3)),
    data.frame(factor='Forest trees',value=c(100,200,400))))
  rtab<-list();total<-nrow(design)*OPT$runtime_reps;cur<-0L
  cat('\nStarting runtime sensitivity analysis:',total,'configurations/repetitions\n')
  for(i in seq_len(nrow(design))) for(r in seq_len(OPT$runtime_reps)) {
    cur<-cur+1L;fac<-design$factor[i];val<-design$value[i]
    nn<-if(fac=='Sample size')val else 500L
    noise<-if(fac=='Noise variables')val else 5L
    dep<-if(fac=='Maximum depth')val else OPT$max_depth
    nt<-if(fac=='Forest trees')val else OPT$ntree
    spec<-data.frame(scenario='Runtime_Easy_K3',K=3L,separation='easy')
    seed<-as.integer(OPT$seed+100000L+r*101L)
    cat(sprintf('Runtime %d/%d | %s=%d | rep=%d\n',cur,total,fac,val,r))
    z<-tryCatch(run_case(spec,nn,.30,r,seed,noise=noise,depth=dep,ntree=nt),
                error=function(e) NULL)
    if(is.null(z))next
    x<-subset(z$results,method%in%c('GB-PSA hybrid','GB-PSA predictive','Random survival forest'))
    if(nrow(x)) {x$factor<-fac;x$value<-val;rtab[[length(rtab)+1L]]<-x}
  }
  RUNTIME<-bind_rows(rtab)
}
RUNTIME_SUMMARY<-if(nrow(RUNTIME))summary_group(RUNTIME,c('factor','value','method')) else data.frame()

cat('\n================ SUMMARY: mean C-index and IBS ================\n')
print(SUMMARY[,c('scenario','n','censor_target','method','cindex_mean','ibs_mean',
                 'cindex_n','ibs_n')],row.names=FALSE,max=100000)
cat('\n================ ACCURACY AND ARI (TEST DATA) ================\n')
print(ACC_ARI[,c('scenario','n','censor_target','method',
                 'accuracy_test_mean','accuracy_test_sd',
                 'ari_test_mean','ari_test_sd','balls_mean')],
      row.names=FALSE,max=100000,digits=5)
cat('\n================ PER-BALL SELECTED FAMILY COUNTS ================\n')
if(nrow(SELECTED_FAMILIES)) print(SELECTED_FAMILIES,row.names=FALSE,max=100000,digits=5)
cat('\n================ GB-PSA RECOVERY ================\n')
print(RECOVERY[,c('scenario','n','censor_target','method','ari_test_mean',
                  'family_test_mean','group_purity_test_mean',
                  'balls_mean','count_correct_mean')],
      row.names=FALSE,max=100000)
if(nrow(RUNTIME_SUMMARY)) {
  cat('\n================ RUNTIME SENSITIVITY ================\n')
  print(RUNTIME_SUMMARY[,c('factor','value','method','elapsed_mean',
                           'cindex_mean','ibs_mean')],row.names=FALSE,max=100000)
}
cat('\n================ EASY/HOMOGENEOUS AUDIT ================\n')
print(AUDIT[,c('scenario','n','censor_target','method','ari_test_mean',
               'balls_mean','correct_ball_rate','family_test_mean','missing_cindex','missing_ibs',
               'fallback_cells_mean')],
      row.names=FALSE,max=100000,digits=5)
cat('\nFAILED METHOD FITS:',nrow(FAILURES),'\n')
if(nrow(FAILURES))print(FAILURES[,c('scenario','n','seed','method','error')],row.names=FALSE)

# Excel is saved first; plotting errors must never discard completed results.

# Exactly one Excel workbook, in the current working directory.
wb<-openxlsx::createWorkbook()
sheets<-list(Settings=data.frame(setting=names(OPT),
                                 value=vapply(OPT,function(x) paste(x,collapse=', '),character(1))),
             Scenarios=SCENARIOS,Raw=RAW,Summary=SUMMARY,Recovery=RECOVERY,
             Audit=AUDIT,Accuracy_ARI=ACC_ARI,Accuracy_ARI_Overall=ACC_ARI_OVERALL,
             Accuracy_ARI_Formatted=ACC_ARI_FORMATTED,
             Selected_Families=SELECTED_FAMILIES,
             Paired=PAIRED,Ball_Models=BALL_MODELS,Family_IC=FAMILIES_TABLE,
             Split_Candidates=SPLITS,
             Tuning=TUNING,Failures=FAILURES,Runtime=RUNTIME,
             Runtime_Summary=RUNTIME_SUMMARY,
             Session=data.frame(info=capture.output(sessionInfo())))
for(nm in names(sheets)) {
  openxlsx::addWorksheet(wb,nm)
  if(nrow(sheets[[nm]])) openxlsx::writeData(wb,nm,sheets[[nm]],withFilter=TRUE)
  openxlsx::freezePane(wb,nm,firstRow=TRUE)
}
openxlsx::saveWorkbook(wb,OPT$workbook,overwrite=TRUE)
cat('\nExcel workbook written to:',normalizePath(OPT$workbook),'\n')

# -------------------------------- plotting ---------------------------------

# =================== AUTOMATIC FIGURE EXPORT ===================
# Each graph is shown in the Plots pane (optional) AND stored as PNG/PDF.
# Numbered descriptive filenames ensure no figure overwrites another.
# This block runs only AFTER the numerical Excel workbook has been exported.
OPT$save_plots <- TRUE
OPT$plot_width <- 12
OPT$plot_height <- 7.5
OPT$plot_dpi <- 300L
PLOT_DIR <- file.path(dirname(normalizePath(OPT$workbook, mustWork=FALSE)),
                      paste0(tools::file_path_sans_ext(basename(OPT$workbook)), '_Plots'))
if(isTRUE(OPT$save_plots) && !dir.exists(PLOT_DIR))
  dir.create(PLOT_DIR, recursive=TRUE, showWarnings=FALSE)
PLOT_NUMBER <- 0L
PLOT_MANIFEST <- character()
print_plot <- function(p) {
  if(is.null(p)) return(invisible(NULL))
  if(!inherits(p, 'ggplot')) stop('Plot export expected a ggplot object')
  if(isTRUE(OPT$save_plots)) {
    PLOT_NUMBER <<- PLOT_NUMBER + 1L
    lab <- p$labels$title
    if(is.null(lab) || !length(lab) || is.na(lab) || !nzchar(lab)) lab <- 'figure'
    slug <- tolower(gsub('[^A-Za-z0-9]+', '_', as.character(lab)[1]))
    slug <- gsub('^_+|_+$', '', slug)
    slug <- substr(slug, 1L, 70L)
    if(!nzchar(slug)) slug <- 'figure'
    stem <- sprintf('%02d_%s', PLOT_NUMBER, slug)
    png_path <- file.path(PLOT_DIR, paste0(stem, '.png'))
    pdf_path <- file.path(PLOT_DIR, paste0(stem, '.pdf'))
    ggplot2::ggsave(png_path, plot=p, width=OPT$plot_width,
                    height=OPT$plot_height, units='in', dpi=OPT$plot_dpi,
                    bg='white', limitsize=FALSE)
    ggplot2::ggsave(pdf_path, plot=p, width=OPT$plot_width,
                    height=OPT$plot_height, units='in', bg='white', limitsize=FALSE)
    PLOT_MANIFEST <<- c(PLOT_MANIFEST,
                       paste(stem, as.character(lab)[1], png_path, pdf_path, sep=' | '))
    cat('  Saved figure ', PLOT_NUMBER, ': ', png_path, '\n', sep='')
  }
  if(isTRUE(OPT$show_plots)) print(p)
  invisible(p)
}
# ================================================================

plot_examples<-function(e,scenario) {
  if(is.null(e)||is.null(e$gb)) return(invisible(NULL))
  gb<-e$gb;train<-e$train;test<-e$test
  xy<-data.frame(x1=train$x1,x2=train$x2,
                 group=factor(train$true_group),ball=factor(route(gb,train)))
  print_plot(ggplot(xy,aes(x1,x2,color=group))+geom_point(alpha=.65)+coord_equal()+
               theme_minimal()+labs(title=paste(scenario,': true training groups'),color='Group'))
  print_plot(ggplot(xy,aes(x1,x2,color=ball))+geom_point(alpha=.65)+coord_equal()+
               theme_minimal()+labs(title=paste(scenario,': recovered training balls'),color='Ball'))
  tt<-data.frame(x1=test$x1,x2=test$x2,truth=factor(test$true_group),
                 ball=factor(route(gb,test)))
  print_plot(ggplot(tt,aes(x1,x2,color=ball))+geom_point(alpha=.65)+coord_equal()+
               theme_minimal()+labs(title=paste(scenario,': test assignment'),color='Ball'))
  ct<-as.data.frame(table(Truth=train$true_group,Ball=route(gb,train)))
  print_plot(ggplot(ct,aes(Ball,Truth,fill=Freq))+geom_tile()+geom_text(aes(label=Freq))+
               theme_minimal()+labs(title=paste(scenario,': true group vs fitted ball')))
  pred_family<-vapply(route(gb,test),function(j) gb$leaves[[j]]$model$family,character(1))
  ft<-as.data.frame(table(True_family=test$true_family,Selected_family=pred_family))
  print_plot(ggplot(ft,aes(Selected_family,True_family,fill=Freq))+
               geom_tile()+geom_text(aes(label=Freq))+theme_minimal()+
               labs(title=paste(scenario,': test-family recovery confusion matrix'),x='Selected family',y='True family'))
  sizes<-data.frame(ball=factor(seq_along(gb$leaves)),
                    n=vapply(gb$leaves,function(z) z$n,numeric(1)),
                    events=vapply(gb$leaves,function(z) z$events,numeric(1)))
  print_plot(ggplot(sizes,aes(ball,n))+geom_col()+geom_text(aes(label=paste0('Events: ',events)),vjust=-.2)+
               theme_minimal()+labs(title=paste(scenario,': observations and events in each ball'),
                                    x='Ball',y='Training observations'))
  tgrid<-seq(0,max(e$times),length.out=75)
  vv<-bind_rows(lapply(seq_along(gb$leaves),function(j) {
    m<-gb$leaves[[j]]$model
    id<-gb$leaves[[j]]$idx[1]
    d<-train[id,,drop=FALSE]
    for(nm in m$covs) d[[nm]]<-mean(train[gb$leaves[[j]]$idx,nm])
    data.frame(t=tgrid,S=as.numeric(aft_predict(m,d,tgrid)),
               ball=paste0('Ball ',j,' ',m$family))
  }))
  print_plot(ggplot(vv,aes(t,S,color=ball))+geom_line(linewidth=1)+theme_minimal()+
               labs(title=paste(scenario,': selected per-ball survival models'),
                    x='Time',y='Survival',color='Ball'))
}
plot_all_summary<-function(raw,fam,balls,rt) {
  good<-subset(raw,is.finite(cindex))
  if(!nrow(good))return(invisible(NULL))
  print_plot(ggplot(good,aes(method,cindex,fill=method))+geom_boxplot(outlier.alpha=.25)+
               coord_flip()+theme_minimal()+theme(legend.position='none')+
               labs(title='C-index across all simulation replicates',x=NULL))
  goodibs<-subset(raw,is.finite(ibs))
  print_plot(ggplot(goodibs,aes(method,ibs,fill=method))+geom_boxplot(outlier.alpha=.25)+
               coord_flip()+theme_minimal()+theme(legend.position='none')+
               labs(title='Integrated Brier score: smaller is better',x=NULL))
  g<-subset(raw,method %in% c('GB-PSA hybrid','GB-PSA predictive') & is.finite(ari_test))
  if(nrow(g)) {
    print_plot(ggplot(g,aes(factor(n),ari_test,fill=method))+geom_boxplot()+
                 facet_wrap(~scenario)+theme_minimal()+theme(legend.position='none')+
                 labs(title='Test ARI by sample size and scenario',x='Sample size',y='Test ARI'))
    print_plot(ggplot(g,aes(factor(n),family_test,fill=method))+geom_boxplot()+
                 facet_wrap(~scenario)+theme_minimal()+theme(legend.position='none')+
                 labs(title='Test family recovery by sample size',x='Sample size',y='Correct family fraction'))
    print_plot(ggplot(g,aes(factor(censor_target),balls,fill=method))+
                 geom_boxplot()+facet_wrap(~scenario)+theme_minimal()+theme(legend.position='none')+
                 labs(title='Number of selected balls vs censoring',x='Target censoring'))
    print_plot(ggplot(g,aes(ari_test,family_test,color=factor(n)))+geom_point(alpha=.65)+
                 facet_wrap(~scenario)+theme_minimal()+
                 labs(title='Relationship between partition and family recovery',color='Sample size'))
    print_plot(ggplot(g,aes(ari_test,cindex,color=factor(n)))+geom_point()+
                 facet_wrap(~scenario)+theme_minimal()+
                 labs(title='Test ARI against predictive concordance',color='Sample size'))
  }
  if(nrow(fam)) {
    f<-subset(fam,status=='ok')
    print_plot(ggplot(f,aes(family,delta,fill=selected))+geom_boxplot()+
                 facet_wrap(~scenario)+coord_cartesian(ylim=c(0,60))+theme_minimal()+
                 labs(title='Per-ball model selection: information criterion differences',y='Delta IC'))
    chosen<-subset(fam,selected==TRUE)
    print_plot(ggplot(chosen,aes(family,fill=family))+geom_bar()+facet_wrap(~scenario)+
                 theme_minimal()+theme(legend.position='none')+
                 labs(title='Frequencies of per-ball selected survival families',y='Selected balls'))
  }
  if(exists('SPLITS',inherits=TRUE) && nrow(SPLITS)) {
    ev <- subset(SPLITS,kind=='mixture' & is.finite(geometry_evidence))
    if(nrow(ev)) print_plot(ggplot(ev,aes(scenario,geometry_evidence,fill=accepted))+
                              geom_boxplot(outlier.alpha=.3)+theme_minimal()+
                              labs(title='Evidence for splitting: two-Gaussian versus one-Gaussian BIC',
                                   x='Scenario',y='BIC improvement'))
  }
  if(exists('TUNING',inherits=TRUE) && nrow(TUNING)) {
    w <- subset(TUNING,is.finite(validation_ibs))
    if(nrow(w)) print_plot(ggplot(w,aes(depth,validation_ibs,group=interaction(scenario,n,seed),
                                        color=hybrid_selected))+
                             geom_point(alpha=.35)+facet_wrap(~scenario)+theme_minimal()+
                             labs(title='Training-only validation IBS across tree depths',x='Depth',
                                  y='Validation IBS'))
  }
  print_plot(ggplot(raw,aes(method,elapsed,fill=method))+geom_boxplot()+coord_flip()+
               theme_minimal()+theme(legend.position='none')+
               labs(title='Elapsed time per method',x=NULL,y='Seconds'))
  if(nrow(rt)) {
    print_plot(ggplot(rt,aes(value,elapsed,color=method,group=method))+geom_point()+
                 geom_line()+facet_wrap(~factor,scales='free_x')+theme_minimal()+
                 labs(title='Runtime sensitivity across controlled settings',x='Factor value',y='Seconds'))
    print_plot(ggplot(rt,aes(elapsed,cindex,color=method))+geom_point()+
                 facet_wrap(~factor)+theme_minimal()+
                 labs(title='Runtime versus predictive concordance'))
  }
}

# Plotting is DEFINED here but is CALLED ONLY AFTER the simulations/Excel save.
plot_acc_ari <- function(raw, selected_families) {
  d<-subset(raw,method %in% c('GB-PSA hybrid','GB-PSA predictive') &
              is.finite(accuracy_test) & is.finite(ari_test))
  if(nrow(d)) {
    dd<-rbind(data.frame(d[,c('scenario','n','censor_target','method')],
                         Metric='(a) Accuracy',Score=d$accuracy_test),
              data.frame(d[,c('scenario','n','censor_target','method')],
                         Metric='(b) ARI',Score=d$ari_test))
    dd$Metric<-factor(dd$Metric,levels=c('(a) Accuracy','(b) ARI'))
    means<-aggregate(Score~scenario+n+method+Metric,dd,mean)
    p<-ggplot(means,aes(n,Score,color=method,group=method))+
      geom_line(linewidth=.8)+geom_point(size=2)+
      facet_grid(Metric~scenario,scales='free_y')+
      scale_x_continuous(breaks=sort(unique(means$n)))+
      theme_minimal()+theme(plot.title=element_text(hjust=.5,face='bold'))+
      labs(title='GB-PSA variants: test Accuracy and ARI',
           x='Sample size',y='Mean test score',color='Method')
    print_plot(p)
    p2<-ggplot(dd,aes(method,Score,fill=method))+
      geom_boxplot(outlier.alpha=.25)+coord_flip()+
      facet_grid(Metric~scenario,scales='free_y')+
      theme_minimal()+theme(plot.title=element_text(hjust=.5,face='bold'),
                            legend.position='none')+
      labs(title='Distribution of test Accuracy and ARI across replications',
           x=NULL,y='Score')
    print_plot(p2)
    p3<-ggplot(dd,aes(factor(censor_target),Score,color=method,group=method))+
      stat_summary(fun=mean,geom='line')+
      stat_summary(fun=mean,geom='point',size=2)+
      facet_grid(Metric~scenario,scales='free_y')+
      theme_minimal()+theme(plot.title=element_text(hjust=.5,face='bold'))+
      labs(title='Accuracy and ARI across censoring proportions',
           x='Target censoring proportion',y='Mean test score',color='Method')
    print_plot(p3)
  }
  if(nrow(selected_families)) {
    p<-ggplot(selected_families,aes(family,n_selected_balls,fill=family))+
      geom_col()+facet_grid(method~scenario,scales='free_y')+
      theme_minimal()+theme(plot.title=element_text(hjust=.5,face='bold'),
                            legend.position='none',axis.text.x=element_text(angle=25,hjust=1))+
      labs(title='Selected survival families in each terminal ball',
           x='Selected family',y='Number of selected balls')
    print_plot(p)
  }
}

if((OPT$show_plots || OPT$save_plots) && OPT$plot_every_scenario && length(examples)) {
  for(nm in names(examples)) tryCatch(plot_examples(examples[[nm]],nm),
                                      error=function(e) warning('Example plot: ',conditionMessage(e)))
}
if(OPT$show_plots || OPT$save_plots) tryCatch(plot_acc_ari(RAW,SELECTED_FAMILIES),
                            error=function(e) warning('Acc/ARI plotting issue: ',conditionMessage(e)))
if(OPT$show_plots || OPT$save_plots) tryCatch(plot_all_summary(RAW,FAMILIES_TABLE,BALL_MODELS,RUNTIME),
                            error=function(e) warning('Plotting issue: ',conditionMessage(e)))


cat('Simulation-only results complete; Excel:', normalizePath(OPT$workbook), '\n')



# ==================== ORIGINAL GB-PSA FRAMEWORK FIGURES ====================

FIG <- list(dir=if(exists("PLOT_DIR")) PLOT_DIR else getwd(), width=12, height=4.65, dpi=300,
            show=OPT$show_plots, save=OPT$save_plots, seed=20261215L)
# Edit palette, captions, annotations and dimensions here.
COL <- c('#416C9B','#CB795F','#4E9B84')

save_and_show <- function(draw, name, width=FIG$width, height=FIG$height) {
  if(isTRUE(FIG$show)) draw()
  if(isTRUE(FIG$save)) {
    if(!dir.exists(FIG$dir))dir.create(FIG$dir,recursive=TRUE)
    grDevices::png(file.path(FIG$dir,paste0(name,'.png')),
                   width=width,height=height,units='in',res=FIG$dpi,bg='white')
    draw(); grDevices::dev.off()
    grDevices::pdf(file.path(FIG$dir,paste0(name,'.pdf')),
                   width=width,height=height,useDingbats=FALSE)
    draw(); grDevices::dev.off()
    cat('Saved:',name,'to',normalizePath(FIG$dir),'\n')
  }
}

# Simulation illustration, with fixed seed and synthetic covariates.
# TRUE labels are used only to color points in this drawing; not in GB fitting.
make_example <- function() {
  set.seed(FIG$seed)
  n<-90L
  centers<-matrix(c(-3.3,-0.7, 0.1,2.7, 3.4,-0.8),ncol=2,byrow=TRUE)
  x<-do.call(rbind,lapply(seq_len(3),function(j)
    cbind(rnorm(n,centers[j,1],.67),rnorm(n,centers[j,2],.67))))
  list(x=x,group=rep(1:3,each=n))
}

sim_granulation <- function() {
  z<-make_example(); x<-z$x; group<-z$group
  old<-par(no.readonly=TRUE);on.exit(par(old))
  par(mfrow=c(1,3),mar=c(3.0,3.1,2.9,.8),oma=c(0,0,1.5,0),
      family='sans',las=1,xaxs='i',yaxs='i')
  limx<-c(-6.2,6.2); limy<-c(-6.2,6.2)
  point_panel<-function(title) {
    plot(NA,xlim=limx,ylim=limy,asp=1,xlab='Covariate 1',ylab='Covariate 2',
         main=title,cex.main=.96,cex.axis=.78,cex.lab=.84)
    grid(col='#E9EDF1',lty=3)
    points(x,pch=16,cex=.43,col=adjustcolor(COL[group],alpha.f=.68))
  }
  ring<-function(id,label,col,expand=1.18) {
    xy<-x[id,,drop=FALSE]; center<-colMeans(xy)
    radius<-max(sqrt(rowSums(sweep(xy,2,center,'-')^2)))*expand
    symbols(center[1],center[2],circles=radius,inches=FALSE,
            fg=col,bg=NA,lwd=2.2,add=TRUE)
    points(center[1],center[2],pch=4,cex=1.25,lwd=2,col=col)
    text(center[1],center[2]+.32,label,cex=.83,col=col,font=2)
  }
  point_panel('(a) Coarse initial representation')
  # A visual boundary surrounding all points, not the radius used in the code.
  ring(seq_len(nrow(x)),'Root ball','#505A66',1.03)
  point_panel('(b) Recursive binary refinement')
  ring(which(group==1),'B1',COL[1],1.06)
  ring(which(group!=1),'B2','#7B71AC',1.02)
  point_panel('(c) Local terminal granular balls')
  for(j in 1:3) ring(which(group==j),paste0('B',j),COL[j],1.04)
  mtext('Illustrative coarse-to-fine granulation (not an empirical fit)',
        outer=TRUE,side=3,line=.2,cex=.97,font=2)
}


save_and_show(sim_granulation,'GBPSA_Simulation_Coarse_to_Fine',width=12,height=4.65)

if(isTRUE(OPT$save_plots)) {
  PLOT_MANIFEST <- c(PLOT_MANIFEST, paste('GBPSA_Simulation_Coarse_to_Fine', file.path(PLOT_DIR,'GBPSA_Simulation_Coarse_to_Fine.png'), file.path(PLOT_DIR,'GBPSA_Simulation_Coarse_to_Fine.pdf'), sep=' | '))
  PLOT_NUMBER <- PLOT_NUMBER + 2L
}

if(isTRUE(OPT$save_plots)) {
  writeLines(c('Figure | Title | PNG | PDF', PLOT_MANIFEST), file.path(PLOT_DIR,'Figure_Index.txt'))
  cat('Total exported figures:',PLOT_NUMBER,' | Folder:',normalizePath(PLOT_DIR),'\n')
}
