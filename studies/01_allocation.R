# Study 1. Efficiency recovery under paired Bernoulli allocations.
# One source and target sample, one fold vector and one vector of uniforms
# are shared across the seven allocation ratios within a replication.
make_replica <- function(config) {
  p <- allocation_parameters()
  n <- config$n
  dgp <- config$dgp
  seed <- config$seed
  if (!is.numeric(n) || length(n) != 1L || !n %in% p$n_grid ||
      !is.character(dgp) || length(dgp) != 1L || !dgp %in% p$dgp ||
      !identical(seed, 20260908L))
    stop("Invalid sample size, outcome model or seed for Study 1.", call. = FALSE)
  population <- allocation_population()
  function(id) {
    if (!is.numeric(id) || length(id) != 1L || !is.finite(id) ||
        id != floor(id) || id < 1L || id > 5000L)
      stop("A single replication ID from 1 through 5000 is required.", call. = FALSE)
    x <- allocation_replication(dgp, as.integer(n), as.integer(id), seed, population)
    if (!validate_replica(x, config, id)) stop("Incomplete allocation record for ID ", id)
    x
  }
}

allocation_parameters <- function() {
  methods <- c("MAIC","TMAIC_oracle","TMAIC_RF","Chen_oracle","2SMAIC_oracle","2SMAIC_naive")
  Sigma <- matrix(c(1,.25,0,0,0, .25,1,0,0,0, 0,0,1,.30,.09,
                    0,0,.30,1,.30, 0,0,.09,.30,1), 5L, 5L,
                  dimnames=list(paste0("L",1:5),paste0("L",1:5)))
  list(d=.40, Sigma=Sigma, mu=c(`0`=.20,`1`=.50,`2`=0)*sqrt(1.97),
       prognostic=.90, modifier=.40, error_correlation=.50,
       dgp=c("lin","int"), n_grid=c(200L,1600L),methods=list(lin=methods,int=c(methods,"Chen_naive")),
       allocation=c(`4:1`=4/5,`3:1`=3/4,`2:1`=2/3,`1:1`=1/2,
                    `1:2`=1/3,`1:3`=1/4,`1:4`=1/5))
}

# The target shift changes the means but leaves the covariance of h unchanged.
allocation_population <- function() {
  p <- allocation_parameters()
  truth <- c(nu1=unname(p$mu["1"]),nu2=unname(p$mu["2"]),
             delta12=unname(p$mu["1"]-p$mu["2"]))
  list(truth=truth,Sigma_h=p$Sigma[c("L1","L2"),c("L1","L2")])
}

# The intercept is added by each public weight-fitting API, never in these bases.
allocation_scores <- function(L, dgp) {
  p <- allocation_parameters()
  if (!is.matrix(L) || !is.numeric(L) || any(!is.finite(L)) ||
      !identical(colnames(L),paste0("L",1:5)) || !dgp%in%p$dgp || length(dgp)!=1L)
    stop("Supply finite L1,...,L5 and one supported outcome structure.")
  xi_plus <- (L[,"L1"]+L[,"L2"])/sqrt(5/2)
  xi_delta_d <- (L[,"L1"]-L[,"L2"]-2*p$d)/sqrt(3/2)
  Z <- (.60*L[,"L3"]+.40*L[,"L4"])/sqrt(.664)
  rho <- .174/sqrt(.664)
  L5_perp <- (L[,"L5"]-rho*Z)/sqrt(1-rho^2)
  if (dgp=="lin") {
    phi <- sqrt(.20)*xi_plus+sqrt(.40)*Z+sqrt(.40)*L5_perp
    psi <- xi_delta_d
    G_C <- cbind(shared_residual=Z+L5_perp)
    residual <- p$prognostic*sqrt(.40)*(Z+L5_perp)
    u <- cbind(`1`=residual,`2`=residual)
  } else {
    phi <- sqrt(.20)*xi_plus+sqrt(.40)*Z+sqrt(.40)*xi_plus*L5_perp
    psi <- sqrt(.60)*xi_delta_d+sqrt(.40)*xi_delta_d*Z
    G_C <- cbind(prognostic_residual=Z+xi_plus*L5_perp,interaction=xi_delta_d*Z)
    common <- p$prognostic*sqrt(.40)*G_C[,1L]
    difference <- p$modifier*sqrt(.40)*G_C[,2L]
    u <- cbind(`1`=common+difference,`2`=common-difference)
  }
  m <- cbind(`0`=p$mu["0"]+p$prognostic*phi-p$modifier*psi,
             `1`=p$mu["1"]+p$prognostic*phi+p$modifier*psi,
             `2`=p$mu["2"]+p$prognostic*phi-p$modifier*psi)
  r <- exp(-4*p$d^2/3+(4*p$d/3)*(L[,"L1"]-L[,"L2"]))
  f <- sweep(m[,c("1","2"),drop=FALSE],2L,p$mu[c("1","2")],"-")*r
  colnames(f) <- c("f1","f2")
  rownames(m) <- rownames(u) <- rownames(G_C) <- rownames(f) <- rownames(L)
  list(xi_plus=xi_plus,xi_delta_d=xi_delta_d,Z=Z,L5_perp=L5_perp,
       phi=phi,psi=psi,m=m,r=r,u=u,chen_oracle=G_C,propensity_oracle=f)
}

# A single ordered role map separates structures even at the same n/ID.
# Changing labels alone would not separate streams in sim_rng_states().
generate_allocation_pair <- function(dgp, n, replication_id, seed=20260908L) {
  p <- allocation_parameters()
  if (length(dgp)!=1L || !dgp%in%p$dgp || any(!vapply(list(n,replication_id,seed),
      function(x)is.numeric(x)&&length(x)==1L&&is.finite(x)&&x>=1&&
        x==floor(x)&&x<=.Machine$integer.max,logical(1L))))
    stop("DGP must be lin/int and n, ID and seed positive representable integers.")
  old_kind <- RNGkind()
  old_seed <- if(exists(".Random.seed",.GlobalEnv,inherits=FALSE))get(".Random.seed",.GlobalEnv)else NULL
  on.exit({do.call(RNGkind,as.list(old_kind));if(is.null(old_seed)) {
    if(exists(".Random.seed",.GlobalEnv,inherits=FALSE))rm(".Random.seed",envir=.GlobalEnv)
  } else assign(".Random.seed",old_seed,envir=.GlobalEnv)},add=TRUE)
  roles <- c("source","target","errors","folds","uniforms","rf")
  all_roles <- unlist(lapply(p$dgp,function(k)paste(k,roles,sep="_")),use.names=FALSE)
  all_states <- sim_rng_states(as.integer(n),as.integer(replication_id),as.integer(seed),all_roles)
  states <- setNames(all_states[paste(dgp,roles,sep="_")],roles)
  assign(".Random.seed",states$source,envir=.GlobalEnv)
  L <- matrix(rnorm(n*5L),n,5L)%*%chol(p$Sigma)
  dimnames(L) <- list(paste0("s",seq_len(n)),colnames(p$Sigma))
  assign(".Random.seed",states$target,envir=.GlobalEnv)
  L0 <- sweep(matrix(rnorm(n*5L),n,5L)%*%chol(p$Sigma),2L,c(p$d,-p$d,0,0,0),"+")
  dimnames(L0) <- list(paste0("t",seq_len(n)),colnames(p$Sigma))
  scores <- allocation_scores(L,dgp)
  assign(".Random.seed",states$errors,envir=.GlobalEnv)
  errors <- matrix(rnorm(n*2L),n,2L)%*%chol(matrix(c(1,p$error_correlation,p$error_correlation,1),2L))
  dimnames(errors) <- list(rownames(L),c("1","2"))
  assign(".Random.seed",states$folds,envir=.GlobalEnv)
  fold_id <- setNames(sample.int(5L,n,replace=TRUE),rownames(L))
  assign(".Random.seed",states$uniforms,envir=.GlobalEnv)
  uniforms <- setNames(runif(n),rownames(L))
  assign(".Random.seed",states$rf,envir=.GlobalEnv)
  rf_seeds <- setNames(sample.int(.Machine$integer.max,length(p$allocation)),names(p$allocation))
  list(dgp=dgp,n=as.integer(n),replication_id=as.integer(replication_id),seed=as.integer(seed),
       source=list(L=L,h=L[,c("L1","L2"),drop=FALSE],scores=scores,
         Y_potential=scores$m[,c("1","2"),drop=FALSE]+errors,errors=errors),
       target=list(h=L0[,c("L1","L2"),drop=FALSE]),fold_id=fold_id,
       uniforms=uniforms,rf_seeds=rf_seeds,rng_states=states)
}

# Unweighted ranger forests use the raw covariates and external iid folds.
# min.node.size governs splitting; min.bucket enforces terminal-node size.
ALLOCATION_RF <- list(predictors=paste0("L",1:5),num_trees=500L,mtry=3L,
                min_node_size=5L,min_bucket=5L,replace=TRUE,sample_fraction=1,
                splitrule="variance",num_threads=1L)

# One external seed is used for all arm/fold fits within this allocation.
# The core orchestrator constructs training-only inputs and both OOF predictions.
fit_allocation_forest <- function(X,Y,A,pi,folds,seed) {
  settings <- ALLOCATION_RF
  if(!all(settings$predictors%in%colnames(X)) || anyDuplicated(settings$predictors) ||
     !length(settings$predictors))stop("RF predictors must be distinct observed covariates.")
  X <- X[,settings$predictors,drop=FALSE]
  learner <- make_random_forest_learner(outcome_type="continuous",seed=seed,
    num_trees=settings$num_trees,mtry=settings$mtry,min_node_size=settings$min_node_size,
    sample_fraction=settings$sample_fraction,replace=settings$replace,
    splitrule=settings$splitrule,num_threads=settings$num_threads,weighting="none")
  if(!is.null(settings$mtry) && settings$mtry>ncol(X))stop("RF mtry exceeds the number of selected predictors.")
  if(!requireNamespace("ranger",quietly=TRUE) || !"min.bucket"%in%names(formals(ranger::ranger)))
    stop("The installed ranger backend must support explicit terminal-node size min.bucket.")
  if(length(settings$min_bucket)!=1L || !is.numeric(settings$min_bucket) ||
     !is.finite(settings$min_bucket) || settings$min_bucket<1 || settings$min_bucket!=floor(settings$min_bucket))
    stop("min_bucket must be a positive integer.")
  calls <- list(); completed <- 0L
  fit_fun <- function(train) {
    .learner_training(train)
    if(nrow(train$X)<settings$min_bucket)stop("insufficient_training: fewer rows than min_bucket.")
    index <- length(calls)+1L
    calls[[index]] <<- list(arm=train$arm,n_train=nrow(train$X),seed=seed,
                           predictors=colnames(train$X),completed=FALSE,warnings=character())
    warnings <- character()
    model <- withCallingHandlers(ranger::ranger(x=train$X,y=unname(train$Y),
      num.trees=settings$num_trees,mtry=settings$mtry,min.node.size=settings$min_node_size,
      min.bucket=settings$min_bucket,replace=settings$replace,sample.fraction=settings$sample_fraction,
      splitrule=settings$splitrule,num.threads=settings$num_threads,seed=seed,
      write.forest=TRUE,keep.inbag=FALSE,oob.error=FALSE,importance="none",verbose=FALSE,na.action="na.fail"),
      warning=function(w){warnings<<-c(warnings,conditionMessage(w));invokeRestart("muffleWarning")})
    if(is.null(model$forest))stop("ranger returned no forest.")
    completed <<- completed+1L
    calls[[index]]$completed <<- TRUE; calls[[index]]$warnings <<- unique(warnings)
    list(fit=model,predictor_names=colnames(train$X),outcome_type="continuous",seed=seed,
         num_threads=settings$num_threads,weighting="none",training_row_id=train$row_id,
         diagnostics=list(settings=settings,backend_version=as.character(numeric_version(getNamespaceVersion(loadNamespace("ranger")))),
                          warnings=unique(warnings)))
  }
  answer <- crossfit_augmentation(X,Y,A,pi,folds,fit_fun,learner$predict_fun)
  # The core stops on the first failed fit; realized training sizes still exist
  # for every fold/arm, including fits not reached after that failure.
  answer$diagnostics$n_train <- vapply(colnames(pi),function(arm)
    vapply(seq_len(folds$K),function(k)sum(folds$fold_id!=k & A==arm),integer(1L)),integer(folds$K))
  rownames(answer$diagnostics$n_train) <- as.character(seq_len(folds$K))
  if(!answer$success && grepl("^insufficient_training:",answer$message))answer$status <- "insufficient_training"
  answer$diagnostics$rf <- list(settings=settings,backend="ranger",version=as.character(numeric_version(getNamespaceVersion(loadNamespace("ranger")))),
    seed=seed,planned=2L*folds$K,eligible=2L*sum(tabulate(folds$fold_id,nbins=folds$K)>0L),
    attempted=length(calls),completed=completed,calls=calls,
    seed_scope="Same fixed external seed for each arm/fold fit in this allocation; no call counter.")
  answer
}

# Compact observed-weight diagnostics; no stored individual weight vectors.
.allocation_weight_summary <- function(w) {
  if(!length(w) || any(!is.finite(w)) || any(w<0) || sum(w)<=0)
    return(c(n=length(w),ESS=NA_real_,mean=NA_real_,sd=NA_real_,min=NA_real_,max=NA_real_))
  c(n=length(w),ESS=sum(w)^2/sum(w^2),mean=mean(w),sd=if(length(w)>1L)sd(w)else NA_real_,min=min(w),max=max(w))
}

# Preserve separate point/covariance states and full 2x2 matrices on estimator scale.
.allocation_method_result <- function(point,source,empirical,known) {
  active <- c("nu1","nu2","delta12"); arms <- active[1:2]
  covariance <- function(target)tryCatch(infer_effects(point,source,target,mode="exact"),
                                        error=function(e)list(error=conditionMessage(e)))
  estimated <- covariance(empirical); population <- covariance(known)
  empty <- matrix(NA_real_,2L,2L,dimnames=list(arms,arms))
  value <- c(point$estimate,delta12=unname(point$estimate[1L]-point$estimate[2L]))
  ps <- c(point$point_status,delta12=if(all(point$point_status=="ok"))"ok"else "point_unavailable")
  vs <- ks <- setNames(rep("covariance_error",3L),active)
  matrices <- setNames(rep(list(empty),5L),c("source","target_empirical","target_known","total_empirical","total_known"))
  if(is.null(estimated$error)) {
    vs <- estimated$inference_status[active]
    matrices$source <- estimated$source_covariance[arms,arms,drop=FALSE]
    matrices$target_empirical <- estimated$target_covariance[arms,arms,drop=FALSE]
    matrices$total_empirical <- estimated$covariance[arms,arms,drop=FALSE]
  }
  if(is.null(population$error)) {
    ks <- population$inference_status[active]
    matrices$target_known <- population$target_covariance[arms,arms,drop=FALSE]
    matrices$total_known <- population$covariance[arms,arms,drop=FALSE]
  }
  loadings <- source$target_loading
  if(is.null(loadings))loadings <- matrix(NA_real_,2L,2L,dimnames=list(arms,names(empirical$eta)))
  fit <- point$fit
  weights <- if(point$method%in%c("MAIC_Hajek","TMAIC_Hajek"))
    cbind(fit$r,fit$r)/point$design$pi else fit$arm_weights
  arm_weights <- lapply(1:2,function(j).allocation_weight_summary(if(is.null(weights))numeric()else weights[point$A==as.character(j),j]))
  names(arm_weights) <- c("1","2")
  list(estimate=value,point_status=ps,covariance_status=vs,known_covariance_status=ks,
       covariance=matrices,target_loading=loadings,scale="estimator covariance; loading d(nu)/d(eta)",
       diagnostics=list(weight_status=fit$status,weight_message=fit$message,
         weight_fit=if(point$method%in%c("MAIC_Hajek","TMAIC_Hajek"))NULL else fit$diagnostics,
         source_status=source$inference_status,
         covariance_errors=c(empirical=estimated$error,known=population$error),arm_weights=arm_weights))
}

# Calibration is common to the allocations. Each method retains its own
# point and covariance status, including failures.
allocation_replication <- function(dgp, n, replication_id, seed, population) {
  p <- allocation_parameters()
  allocation_order <- names(p$allocation)
  old_kind <- RNGkind()
  old_seed <- if(exists(".Random.seed",.GlobalEnv,inherits=FALSE))get(".Random.seed",.GlobalEnv)else NULL
  on.exit({do.call(RNGkind,as.list(old_kind));if(is.null(old_seed)) {
    if(exists(".Random.seed",.GlobalEnv,inherits=FALSE))rm(".Random.seed",envir=.GlobalEnv)
  } else assign(".Random.seed",old_seed,envir=.GlobalEnv)},add=TRUE)

  # One fresh pair and one sampled release for all seven allocations.
  data <- generate_allocation_pair(dgp,n,replication_id,seed)
  eta <- colMeans(data$target$h)
  centered_h0 <- sweep(data$target$h,2L,eta,"-")
  Sigma_hat <- crossprod(centered_h0)/n
  empirical <- target_release(eta,n,covariance=Sigma_hat,covariance_scale="sqrt_n_target",
    covariance_kind="estimated",covariance_validity="consistent",provenance="Target sample h moments; divisor n_target")
  known <- target_release(eta,n,covariance=population$Sigma_h,covariance_scale="sqrt_n_target",
    covariance_kind="known",covariance_validity="consistent",provenance="Study 1 population covariance of h")
  calibration <- maic_calibrate(data$source$h,eta)
  folds <- external_folds(data$fold_id,rownames(data$source$L),5L,
                          provenance="Five external individual iid labels; separate L'Ecuyer role, no balancing/redraw")
  methods <- p$methods[[dgp]]
  allocations <- setNames(vector("list",length(allocation_order)),allocation_order)
  for(allocation in allocation_order) {
    prob <- p$allocation[[allocation]]
    # The shared kernel consumes these supplied uniforms without another draw.
    generated <- rand_A1(rep(prob,n),uniforms=data$uniforms)
    A <- setNames(generated$A,rownames(data$source$L))
    pi <- cbind(`1`=rep(prob,n),`2`=rep(1-prob,n));rownames(pi) <- names(A)
    Y <- setNames(data$source$Y_potential[cbind(seq_len(n),as.integer(A))],names(A))
    # One constant group represents homogeneous Bernoulli, never the prognostic Z.
    G <- setNames(rep("all",n),names(A))
    design <- maic_design(pi,G,route="car",strata="all",
      V_Delta=matrix(prob*(1-prob),1L,dimnames=list("all","all")),
      V_Delta_provenance="Homogeneous iid Bernoulli: Var((N1-n*p)/sqrt(n))=p*(1-p)")
    rf <- fit_allocation_forest(data$source$L,Y,A,pi,folds,data$rf_seeds[[allocation]])
    common <- maic_inference_common(calibration,Y,A,design)
    point <- list(MAIC=maic_estimate(calibration,Y,A,design),
                  TMAIC_oracle=maic_estimate(calibration,Y,A,design,data$source$scores$m[,c("1","2")]),
                  TMAIC_RF=maic_estimate(calibration,Y,A,design,rf))
    source <- lapply(point,maic_source_inference,common=common)

    # Each competitor estimates its own original joint nuisance system.
    chen_oracle <- fit_chen_weights(data$source$h,eta,A,design,
      G_C=data$source$scores$chen_oracle,margin_model="original")
    two_stage_oracle <- fit_remiro_azocar_weights(calibration,A,design,
      Z=data$source$scores$propensity_oracle,margin_model="original")
    two_stage_naive <- fit_remiro_azocar_weights(calibration,A,design,
      Z=data$source$L,margin_model="original")
    point$Chen_oracle <- chen_estimate(chen_oracle,Y,A,design)
    point$`2SMAIC_oracle` <- remiro_azocar_estimate(two_stage_oracle,Y,A,design)
    point$`2SMAIC_naive` <- remiro_azocar_estimate(two_stage_naive,Y,A,design)
    if(dgp=="int") {
      chen_naive <- fit_chen_weights(data$source$h,eta,A,design,
        G_C=data$source$L[,c("L3","L4","L5"),drop=FALSE],margin_model="original")
      point$Chen_naive <- chen_estimate(chen_naive,Y,A,design)
    }
    source$Chen_oracle <- chen_source_inference(point$Chen_oracle)
    source$`2SMAIC_oracle` <- remiro_azocar_source_inference(point$`2SMAIC_oracle`)
    source$`2SMAIC_naive` <- remiro_azocar_source_inference(point$`2SMAIC_naive`)
    if(dgp=="int")source$Chen_naive <- chen_source_inference(point$Chen_naive)
    records <- setNames(vector("list",length(methods)),methods)
    for(method in methods)records[[method]] <- .allocation_method_result(point[[method]],source[[method]],empirical,known)
    rf_error <- setNames(rep(NA_real_,2L),c("nu1","nu2"))
    if(rf$success && calibration$success)rf_error[] <- colMeans(
      (rf$predictions-data$source$scores$m[,c("1","2")])^2*calibration$r^2*(1-pi)/pi)
    allocations[[allocation]] <- list(p=prob,methods=records,
      diagnostics=list(arm_n=setNames(tabulate(as.integer(A),2L),c("1","2")),
        rf=list(status=rf$status,message=rf$message,fit=rf$diagnostics$rf,
                n_train=rf$diagnostics$n_train,weighted_prediction_error=rf_error)))
    rm(rf)
  }
  answer <- list(dgp=dgp,n=as.integer(n),replication_id=as.integer(replication_id),
    seed=as.integer(seed),rng_states=data$rng_states,rf_seeds=data$rf_seeds,
    release=list(eta=eta,Sigma_h_hat=Sigma_hat,Sigma_h=population$Sigma_h,
      marginal_variances=diag(Sigma_hat),correlation=stats::cov2cor(Sigma_hat),
      covariance_scale="sqrt_n_target",divisor=n),
    calibration=list(status=calibration$status,message=calibration$message,
      diagnostics=calibration$diagnostics,weights=.allocation_weight_summary(calibration$r)),
    fold_sizes=tabulate(data$fold_id,nbins=5L),allocations=allocations,
    exclusions=if(dgp=="lin")c(Chen_naive="not_applicable")else setNames(character(),character()))
  answer
}

# Check the record against the requested sample, model and ID. A failed
# estimate is retained when it has a documented failure status.
validate_replica <- function(x, config, id) {
  p <- allocation_parameters()
  dgp <- config$dgp
  n <- as.integer(config$n)
  id <- as.integer(id)
  tryCatch({
    active <- c("nu1","nu2","delta12");axes <- list(active[1:2],active[1:2])
    status <- function(x)is.character(x)&&!anyNA(x)&&all(nzchar(x))
    matrix_axes <- function(x,axes)is.matrix(x)&&is.numeric(x)&&identical(dimnames(x),axes)
    whole <- function(x)is.numeric(x)&&!anyNA(x)&&all(is.finite(x)&x>=0&x==floor(x))
    if(!is.list(x) ||
       !identical(x$dgp,dgp) || !identical(x$n,n) || !identical(x$replication_id,id) ||
       !identical(x$seed,config$seed) || !identical(names(x$allocations),names(p$allocation)) ||
       !identical(names(x$release$eta),c("L1","L2")) || any(!is.finite(x$release$eta)) ||
       !identical(x$release$divisor,n) || !whole(x$fold_sizes) || length(x$fold_sizes)!=5L || sum(x$fold_sizes)!=n ||
       !identical(x$release$covariance_scale,"sqrt_n_target"))return(FALSE)
    h_axes <- rep(list(c("L1","L2")),2L)
    for(sigma in list(x$release$Sigma_h_hat,x$release$Sigma_h))
      if(!matrix_axes(sigma,h_axes)||any(!is.finite(sigma))||!isTRUE(all.equal(sigma,t(sigma),tolerance=1e-12)))return(FALSE)
    if(!identical(names(x$rng_states),c("source","target","errors","folds","uniforms","rf")) ||
       !all(vapply(x$rng_states,function(s)is.integer(s)&&length(s)==7L&&!anyNA(s),logical(1L))) ||
       !identical(names(x$rf_seeds),names(p$allocation)) ||
       !whole(x$rf_seeds)||any(x$rf_seeds<1L))return(FALSE)
    for(ratio in names(x$allocations)) {
      allocation <- x$allocations[[ratio]]
      if(!identical(allocation$p,p$allocation[[ratio]]) ||
         !identical(names(allocation$methods),p$methods[[dgp]]) ||
         !whole(allocation$diagnostics$arm_n)||length(allocation$diagnostics$arm_n)!=2L ||
         sum(allocation$diagnostics$arm_n)!=n)return(FALSE)
      rf <- allocation$diagnostics$rf$fit;train <- allocation$diagnostics$rf$n_train
      if(!identical(rf$settings,ALLOCATION_RF)||!identical(rf$seed,x$rf_seeds[[ratio]])||
         !identical(rf$backend,"ranger")||!identical(rf$planned,10L)||
         !whole(c(rf$attempted,rf$completed,rf$eligible))||length(rf$calls)!=rf$attempted ||
         rf$completed>rf$attempted||rf$attempted>rf$eligible||rf$eligible>10L||
         !matrix_axes(train,list(as.character(1:5),c("1","2")))||!whole(train)||any(train>n))return(FALSE)
      for(m in allocation$methods) {
        if(!is.numeric(m$estimate) || !identical(names(m$estimate),active) ||
           !identical(names(m$point_status),active) || !status(m$point_status) ||
           any(m$point_status=="ok" & !is.finite(m$estimate)) ||
           !identical(names(m$covariance_status),active) || !status(m$covariance_status) ||
           !identical(names(m$known_covariance_status),active) || !status(m$known_covariance_status) ||
           !identical(names(m$covariance),c("source","target_empirical","target_known","total_empirical","total_known")))return(FALSE)
        for(matrix in m$covariance)if(!matrix_axes(matrix,axes))return(FALSE)
        if(!matrix_axes(m$target_loading,list(active[1:2],c("L1","L2"))))return(FALSE)
        for(kind in c("empirical","known")) {
          states <- if(kind=="empirical")m$covariance_status else m$known_covariance_status
          for(j in 1:3)if(states[j]=="ok") {
            if(m$point_status[j]!="ok")return(FALSE)
            needed <- if(j<3L)cbind(j,j)else as.matrix(expand.grid(1:2,1:2))
            for(component in c("source",paste0("target_",kind),paste0("total_",kind)))
              if(any(!is.finite(m$covariance[[component]][needed])))return(FALSE)
            total <- m$covariance[[paste0("total_",kind)]]
            variance <- if(j<3L)total[j,j]else total[1,1]+total[2,2]-total[1,2]-total[2,1]
            if(variance<0 || any(!is.finite(m$target_loading[if(j<3L)j else 1:2,,drop=FALSE])))return(FALSE)
          }
        }
      }
    }
    TRUE
  },error=function(e)FALSE)
}
