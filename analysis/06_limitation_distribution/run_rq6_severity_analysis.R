options(survey.lonely.psu = "adjust")
suppressPackageStartupMessages(library(splines))

input <- "work/rq6_severity_main_slim.csv.gz"
outdir <- "outputs/rq6_functional_limitation_severity_analysis"
dir.create(file.path(outdir, "figures"), recursive=TRUE, showWarnings=FALSE)
d <- read.csv(gzfile(input), stringsAsFactors=FALSE)
d$unit <- ifelse(d$study == "SHARE", paste0("SHARE-", d$country_code), d$study)
d$person_cluster <- interaction(d$unit, d$person_id, drop=TRUE)
d$moderate2 <- as.integer(d$adl5_limit_count >= 2)
d$severe3 <- as.integer(d$adl5_limit_count >= 3)
d$analysis_weight <- ave(d$rq1_analysis_weight_mean1, interaction(d$unit,d$wave),
                         FUN=function(z) z/mean(z))
std_grid <- expand.grid(age=60:89, sex_male=c(0,1))

cluster_vcov <- function(fit, x) {
  X <- fit$x; mu <- fitted(fit); w <- x$analysis_weight
  score_i <- X * as.vector(w * (fit$y - mu))
  score_g <- rowsum(score_i, x$person_cluster, reorder=FALSE)
  if (fit$family$family == "poisson") {
    bread <- solve(crossprod(X, X * as.vector(w * mu)))
  } else if (fit$family$family == "gaussian") {
    bread <- solve(crossprod(X, X * as.vector(w)))
  } else {
    bread <- solve(crossprod(X, X * as.vector(w * mu * (1-mu))))
  }
  G <- nrow(score_g); n <- nrow(X); k <- ncol(X)
  correction <- (G/(G-1))*((n-1)/(n-k))
  correction * bread %*% crossprod(score_g) %*% bread
}

fit_one <- function(x, outcome, family, estimand) {
  x$wave_f <- droplevels(factor(x$wave, levels=sort(unique(x$wave))))
  x <- x[order(x$person_cluster, x$wave),]
  f <- as.formula(paste(outcome, "~ wave_f + ns(age, knots=c(66,73), Boundary.knots=c(60,85)) + sex_male"))
  fit <- glm(f, x, weights=analysis_weight, family=family, x=TRUE, y=TRUE,
             control=glm.control(maxit=100, epsilon=1e-9))
  V <- cluster_vcov(fit,x); b <- coef(fit); waves <- levels(x$wave_f); ref <- waves[1]
  ans <- list(); grads <- list()
  for (w in waves) {
    nd <- std_grid; nd$wave_f <- factor(w, levels=waves)
    X <- model.matrix(delete.response(terms(fit)),nd,contrasts.arg=fit$contrasts)
    X <- X[,names(b),drop=FALSE]
    eta <- drop(X%*%b)
    pred <- if (family$family=="poisson") exp(eta) else if(family$family=="gaussian") eta else plogis(eta)
    deriv <- if (family$family=="poisson") pred else if(family$family=="gaussian") rep(1,length(pred)) else pred*(1-pred)
    g <- colMeans(X*as.vector(deriv)); grads[[w]] <- g
    m <- mean(pred); se <- sqrt(max(0,drop(t(g)%*%V%*%g)))
    ans[[w]] <- data.frame(unit=x$unit[1],study=x$study[1],country_code=x$country_code[1],
      country_name=x$country_name[1],estimand=estimand,wave=as.numeric(w),reference_wave=as.numeric(ref),
      n=sum(x$wave==as.numeric(w)),participants=length(unique(x$person_id[x$wave==as.numeric(w)])),
      estimate=m,se=se,lcl=max(0,m-1.96*se),ucl=m+1.96*se)
  }
  out <- do.call(rbind,ans); g0 <- grads[[ref]]; m0 <- out$estimate[out$wave==as.numeric(ref)]
  out$difference <- out$difference_se <- out$difference_lcl <- out$difference_ucl <- NA_real_
  for(i in seq_len(nrow(out))){
    gd <- grads[[as.character(out$wave[i])]]-g0
    sed <- sqrt(max(0,drop(t(gd)%*%V%*%gd))); dif <- out$estimate[i]-m0
    out$difference[i] <- if(out$wave[i]==as.numeric(ref)) 0 else dif
    out$difference_se[i] <- if(out$wave[i]==as.numeric(ref)) 0 else sed
    out$difference_lcl[i] <- if(out$wave[i]==as.numeric(ref)) 0 else dif-1.96*sed
    out$difference_ucl[i] <- if(out$wave[i]==as.numeric(ref)) 0 else dif+1.96*sed
  }
  wi <- grep('^wave_f',names(b)); q <- drop(t(b[wi])%*%solve(V[wi,wi,drop=FALSE],b[wi]))
  diag <- data.frame(unit=x$unit[1],estimand=estimand,observations=nrow(x),
    participants=length(unique(x$person_id)),waves=length(waves),converged=isTRUE(fit$converged),
    max_abs_beta=max(abs(b)),min_eigen_vcov=min(eigen(V,symmetric=TRUE,only.values=TRUE)$values),
    wave_wald=q,wave_df=length(wi),wave_omnibus_p=pchisq(q,length(wi),lower.tail=FALSE))
  list(est=out,diag=diag)
}

all <- list(); diagnostics <- list(); ix <- 0
for(u in sort(unique(d$unit))){
  x <- d[d$unit==u,]
  specs <- list(
    list(y='adl5_limit_count',fam=poisson('log'),label='Mean ADL5 limitation count'),
    list(y='moderate2',fam=binomial('logit'),label='Probability of 2+ ADL5 limitations'),
    list(y='severe3',fam=binomial('logit'),label='Probability of 3+ ADL5 limitations'))
  for(s in specs){
    ix <- ix+1; z <- fit_one(x,s$y,s$fam,s$label)
    all[[ix]] <- z$est; diagnostics[[ix]] <- z$diag
  }
}
est <- do.call(rbind,all); diag <- do.call(rbind,diagnostics)
latest <- do.call(rbind,lapply(split(est,list(est$unit,est$estimand),drop=TRUE),function(z)z[which.max(z$wave),]))
latest <- latest[order(latest$estimand,latest$study,latest$country_name),]
write.csv(est,file.path(outdir,'rq6_standardized_severity_by_wave.csv'),row.names=FALSE)
write.csv(latest,file.path(outdir,'rq6_latest_vs_earliest_severity.csv'),row.names=FALSE)
write.csv(diag,file.path(outdir,'rq6_model_diagnostics.csv'),row.names=FALSE)
saveRDS(list(estimates=est,latest=latest,diagnostics=diag,standardization_grid=std_grid),
        file.path(outdir,'rq6_model_results.rds'))

# Exact compact display table in original units and percentage points.
disp <- latest
isprob <- grepl('Probability',disp$estimand)
disp$earliest <- disp$estimate-disp$difference
disp$display_difference <- ifelse(isprob,100*disp$difference,disp$difference)
disp$display_lcl <- ifelse(isprob,100*disp$difference_lcl,disp$difference_lcl)
disp$display_ucl <- ifelse(isprob,100*disp$difference_ucl,disp$difference_ucl)
write.csv(disp,file.path(outdir,'rq6_exact_numeric_summary.csv'),row.names=FALSE)

# Mean-model sensitivity: identity-link linear mean model with the same robust
# person-cluster covariance and standardization target.
sens <- list(); sensdiag <- list()
for(u in sort(unique(d$unit))){
  z <- fit_one(d[d$unit==u,], 'adl5_limit_count', gaussian('identity'),
               'Mean count Gaussian identity sensitivity')
  sens[[u]] <- z$est; sensdiag[[u]] <- z$diag
}
sens <- do.call(rbind,sens); senslatest <- do.call(rbind,lapply(split(sens,sens$unit),function(z)z[which.max(z$wave),]))
write.csv(senslatest,file.path(outdir,'rq6_mean_count_identity_link_sensitivity.csv'),row.names=FALSE)
write.csv(do.call(rbind,sensdiag),file.path(outdir,'rq6_mean_count_identity_link_diagnostics.csv'),row.names=FALSE)
