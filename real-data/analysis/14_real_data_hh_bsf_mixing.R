#!/usr/bin/env Rscript
# Authorized refits: fixed priors/data/bases, improved computational controls.
source('R/revision_config.R')
source('R/real_data_orchestrator.R')
spconf_load_real_analysis_code()
spconf_apply_runtime(spconf_runtime(1L))
stopifnot(requireNamespace('posterior', quietly=TRUE))
out <- 'revision-artifacts/figures-hh-bsf-20261013'
dir.create(out,recursive=TRUE,showWarnings=FALSE)
specs <- spconf_real_dataset_specs()
run_case <- function(case) {
 ds <- case$dataset; mid <- case$method; k <- case$k
 path <- file.path(out, sprintf('%s-%s-k%02d.rds',ds,mid,k))
 if(file.exists(path)) return(path)
 spec <- specs[[ds]]; object <- .spconf_real_load_dataset(ds,spconf_project_root())
 prepared <- .spconf_real_prepare_data(ds,object,spec)
 chains <- lapply(1:4,function(ch) {
  seed <- spconf_seed(sprintf('HHBSF-MIXING::%s::%s::%d::%d',ds,mid,k,ch))
  cp <- file.path(out,sprintf('%s-%s-k%02d-chain%d.rds',ds,mid,k,ch))
  if(file.exists(cp)) return(readRDS(cp))
  fitter <- if(mid=='hh') fit_model_hh else fit_model_bsf
  start <- proc.time()[['elapsed']]
  r <- fitter(prepared$dat,prepared$dat[[spec$offset]],prepared$spatial$W,
    attractive_grid=k,outcome=spec$response,covariate=spec$exposures,
    seed=seed,minit=120000L,maxit=120000L,tune=list(sigma.s=.04),
    verbose=FALSE,parallel=FALSE)$results[[1]]
  if(is.null(r$fit)) stop(r$error)
  # The package does not discard initialization. Explicitly retain 100k draws
  # after 20k warm-up; never claim the package's whole-chain ESS as post-warm-up.
  ix <- 20001:120000
  draws <- cbind(r$fit$beta.sample[ix,,drop=FALSE],
    tau_s=r$fit$tau.s.sample[ix],r$fit$gamma.sample[ix,,drop=FALSE])
  colnames(draws) <- c(names(r$fit$coefficients),'tau_s',paste0('gamma_',seq_len(k)))
  z <- list(draws=draws,seed=seed,iterations=r$fit$iter,warmup=20000L,
    retained=length(ix),proposal_sd=.04,acceptance=r$mcmc$acceptance,
    runtime_seconds=proc.time()[['elapsed']]-start,
    structural_diagnostics=r$diagnostics[r$diagnostics$required,],
    hyper=r$fit$hyper,tune=r$fit$tune,basis_metadata=r$basis_metadata)
  saveRDS(z,cp,compress=TRUE); z
 })
 a <- array(NA_real_,c(100000L,4L,ncol(chains[[1]]$draws)),
   dimnames=list(NULL,NULL,colnames(chains[[1]]$draws)))
 for(ch in 1:4) a[,ch,] <- chains[[ch]]$draws
 summary <- as.data.frame(posterior::summarise_draws(posterior::as_draws_array(a),
   'mean','sd','mcse_mean','rhat','ess_bulk','ess_tail'))
 summary$mcse_sd_ratio <- summary$mcse_mean/summary$sd
 target <- summary[summary$variable==spec$exposures,]
 tau <- summary[summary$variable=='tau_s',]
 structural <- all(vapply(chains,function(x) all(x$structural_diagnostics$passed),logical(1)))
 checks <- c(structural,all(is.finite(a)), all(is.finite(summary$rhat)&summary$rhat<=1.01),
   target$ess_bulk>=400 && target$ess_tail>=400,tau$ess_bulk>=400 && tau$ess_tail>=400,
   target$mcse_sd_ratio<=.05 && tau$mcse_sd_ratio<=.05)
 d <- data.frame(method_id=mid,diagnostic=c('package_structure','draws_finite','all_parameter_rhat',
   'target_bulk_tail_ess','precision_bulk_tail_ess','target_precision_relative_mcse'),
   value=c(structural,all(is.finite(a)),max(summary$rhat),min(target$ess_bulk,target$ess_tail),
   min(tau$ess_bulk,tau$ess_tail),max(target$mcse_sd_ratio,tau$mcse_sd_ratio)),
   threshold=c('passed','finite','<=1.01','>=400','>=400','<=.05'),required=TRUE,
   passed=checks,detail='Four seeded package chains; first 20k of 120k states discarded per chain.')
 pooled <- as.vector(a[,,spec$exposures]); hpd <- coda::HPDinterval(coda::as.mcmc(pooled),prob=.95)
 tid <- sprintf('attractive_%04d_repulsive_0000',k)
 e <- data.frame(dataset_id=ds,method_id=mid,target='delta',term=spec$exposures,
   effect_scale='link_per_exposure_sd',estimate=mean(pooled),std_error=sd(pooled),
   lower=hpd[1,'lower'],upper=hpd[1,'upper'],interval_level=.95,interval_type='credible_hpd',
   interval_method='coda pooled HPD; four chains, 100k retained draws each, 20k warm-up each',
   eligible=TRUE,status=if(all(checks)) 'ok' else 'failed',tuning_id=tid,attractive=k,repulsive=0,
   ess_bulk=target$ess_bulk,ess_tail=target$ess_tail,rhat=target$rhat,
   max_rhat=max(summary$rhat),precision_ess=min(tau$ess_bulk,tau$ess_tail),
   mcse_sd_ratio=target$mcse_sd_ratio,proposal_sd=.04,chains=4L,
   iterations_per_chain=120000L,retained_per_chain=100000L,warmup_per_chain=20000L,
   reason=if(all(checks)) NA_character_ else paste(d$diagnostic[!checks],collapse=';'))
 e$attempt_id <- paste(ds,mid,'delta',spec$exposures,tid,sep='::'); d$attempt_id <- e$attempt_id
 exploratory <- e
 if(!all(checks)) e[c('estimate','std_error','lower','upper')] <- NA_real_
 scale <- object$metadata$scaling[[spec$exposures]]$scale
 for(v in c('estimate','lower','upper')) e[[paste0('original_unit_',v)]] <- e[[v]]/scale
 e$exposure_sd <- scale
 controls <- spconf_real_controls('production'); controls$hh_bsf_grid <- k
 controls$hh_bsf_mcmc <- list(minit=120000L,maxit=120000L,tune=list(sigma.s=.04),parallel=FALSE,verbose=FALSE)
 metadata <- .spconf_real_metadata(ds,resolve_spconf_method(ds,mid),object,prepared,spec,controls,
   chains[[1]]$seed,sum(vapply(chains,function(x)x$runtime_seconds,numeric(1))),
   if(all(checks)) character() else e$reason,
   'Rscript --vanilla analysis/14_real_data_hh_bsf_mixing.R',
   list(chains=4L,chain_seeds=vapply(chains,function(x)x$seed,integer(1)),
     warmup=20000L,retained=100000L,tune=list(sigma.s=.04),
     priors=chains[[1]]$hyper,tau_s_prior=list(shape=.5,scale=2000),heterogeneity=FALSE,
     basis_metadata=chains[[1]]$basis_metadata),spconf_project_root())
 metadata$model$priors <- list(beta_sd=100,tau_s_shape=.5,tau_s_scale=2000)
 metadata$computation$chains <- 4L
 metadata$implementation$departures <- 'Computational refit only: same model, data, graph, priors, basis; explicit warm-up and four chains.'
 saveRDS(list(estimates=e,diagnostics=d,metadata=metadata,parameter_diagnostics=summary,
   exploratory_estimates=exploratory,chain_manifest=lapply(chains,function(x)x[names(x)!='draws'])),path)
 cat(ds,mid,k,e$status,'max Rhat',round(e$max_rhat,4),'beta ESS',round(e$ess_bulk),'\n'); flush.console()
 path
}
grid <- expand.grid(dataset=c('scotland','slovenia','pennsylvania','dowry'),method=c('hh','bsf'),k=c(5L,10L,20L),stringsAsFactors=FALSE)
results <- parallel::mclapply(seq_len(nrow(grid)),function(i) tryCatch(run_case(as.list(grid[i,])),error=function(e) {cat('ERROR',paste(grid[i,],collapse=' '),conditionMessage(e),'\n');flush.console();structure(conditionMessage(e),class='try-error')}),
  mc.cores=4L,mc.preschedule=FALSE,mc.set.seed=FALSE)
stopifnot(!any(vapply(results,inherits,logical(1),'try-error')))
