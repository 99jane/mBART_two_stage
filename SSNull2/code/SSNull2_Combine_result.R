# assume in SLURM use SCRATCH
outdir <- Sys.getenv("SCRATCH")

scenario_name <- "SSNull2"

# Construct your output directories
sub_result_outdir <- file.path(outdir, "mBART_two_stage", scenario_name, "results", "subgroup")
result_outdir     <- file.path(outdir, "mBART_two_stage", scenario_name, "results")

expected_trials <- 1000L
methods <- c("mBART", "Tree", "BHM")
requested <- commandArgs(trailingOnly = TRUE)
stopifnot(nzchar(outdir), length(requested) <= 1L, all(requested %in% methods))

setwd(sub_result_outdir)

available_mean <- function(x) if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE)

summarize_cell <- function(method, e) {
  prefix <- sprintf("%s_%s_eta%d_eff5_train3000_test3000", scenario_name, method, e)
  files <- list.files(sub_result_outdir, full.names = TRUE,
                      pattern = paste0("^", prefix, "_s[0-9]+_e[0-9]+\\.rds$"))
  if (!length(files)) stop("No batches for ", prefix)
  d <- do.call(rbind, lapply(files, function(f) readRDS(f)[[1L]]))
  if (nrow(d) != expected_trials || anyNA(d$id) || anyDuplicated(d$id) ||
      !setequal(d$id, seq_len(expected_trials)) || !all(d$eta == e / 100) ||
      !all(d$status %in% c("Ful_ineligible", "Ful_sens", "Ful_treat", "Ful_final", "efficacy")) ||
      !all(d$power == (d$status == "efficacy"))) {
    stop("Incomplete, duplicate or inconsistent results for ", prefix)
  }

  eff <- d$status == "efficacy"
  small <- d$status == "Ful_sens"
  p <- mean(eff)
  data.frame(
    Scenario = scenario_name, Model = if (method == "Tree") "BART" else method,
    eta = e / 100, n_completed = nrow(d), n_efficacy = sum(eff),
    type_I_error = p, power = p, MCSE = sqrt(p * (1 - p) / nrow(d)),
    Pr_size_futility = mean(small),
    Pr_size_futility_stage2 = mean(small & d$N_end == 600),
    Pr_size_futility_stage3 = mean(small & d$N_end == 1000),
    Pr_ineligible = mean(d$status == "Ful_ineligible"),
    Pr_treat_futility = mean(d$status == "Ful_treat"),
    Pr_final_no_efficacy = mean(d$status == "Ful_final"),
    n_stage2 = sum(!is.na(d$rho_hat_stage2)),
    n_stage3 = sum(!is.na(d$rho_hat_stage3)),
    rho_hat_eligible = mean(d$rho_hat_eligible),
    rho_hat_stage2 = available_mean(d$rho_hat_stage2),
    rho_hat_stage3 = available_mean(d$rho_hat_stage3),
    n_nonempty_stage2 = sum(d$rho_hat_stage2 > 0, na.rm = TRUE),
    n_nonempty_stage3 = sum(d$rho_hat_stage3 > 0, na.rm = TRUE),
    true_ATE_selected_efficacy = available_mean(d$ATE_hatS[eff]),
    ATE_true = mean(d$ATE_true), N_end = mean(d$N_end),
    runtime_min = mean(d$runtime_min)
  )
}

rows <- lapply(if (length(requested)) requested else methods, function(m) {
  do.call(rbind, lapply(seq(60, 90, 5), function(e) summarize_cell(m, e)))
})
summary_table <- do.call(rbind, rows)
setwd(result_outdir)
stem <- file.path(result_outdir, paste0(scenario_name, if (length(requested)) paste0("_", requested),
                                     "_c5_summary"))
saveRDS(summary_table, paste0(stem, ".rds"))
write.csv(summary_table, paste0(stem, ".csv"), row.names = FALSE)
print(summary_table[, c("Scenario", "Model", "eta", "n_completed", "type_I_error",
                        "MCSE", "Pr_size_futility")], row.names = FALSE)
