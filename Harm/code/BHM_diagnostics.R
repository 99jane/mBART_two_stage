# Save chain-preserving convergence diagnostics after each BHM fit.
save_bhm_diagnostics <- function(stanfit, sim_id, stage, eta, c_value,
                                 outdir, max_treedepth = 10L) {
  if (!requireNamespace("posterior", quietly = TRUE)) {
    stop("The posterior package is required for BHM diagnostics.")
  }
  
  draws <- rstan::extract(stanfit, permuted = FALSE, inc_warmup = FALSE)
  parameters <- as.data.frame(posterior::summarise_draws(
    posterior::as_draws_array(draws), "rhat", "ess_bulk", "ess_tail"
  ))
  names(parameters)[names(parameters) == "rhat"] <- "Rhat"
  
  sampler <- rstan::get_sampler_params(stanfit, inc_warmup = FALSE)
  chains <- do.call(rbind, lapply(seq_along(sampler), function(j) {
    z <- sampler[[j]]
    data.frame(
      chain = j,
      n_draws = nrow(z),
      divergences = sum(z[, "divergent__"]),
      treedepth_hits = sum(z[, "treedepth__"] >= max_treedepth)
    )
  }))
  
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  path <- file.path(outdir, sprintf(
    "BHM_eta%.3f_c%.6f_sim%d_stage%d.rds", eta, c_value, sim_id, stage
  ))
  saveRDS(list(
    sim_id = sim_id, stage = stage, eta = eta, c_value = c_value,
    max_treedepth = max_treedepth,
    parameters = parameters, chains = chains
  ), path)
  invisible(path)
}
