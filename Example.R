run_example <- function(seed = 17L, eta = 0.80, root = ".") {
 suppressPackageStartupMessages(library(dplyr))
  if (!requireNamespace("BART", quietly = TRUE)) stop("Please install BART.")
  source(file.path(root, "func.R"), local = TRUE)
  source(file.path(root, "func_select.R"), local = TRUE)
  source(file.path(root, "Alt1/code/Alt1_DGP.R"), local = TRUE)

  # Use manuscript notation in all samples, including replenishment batches.
  # Y = 1 denotes the primary event and Z = 1 the favorable auxiliary response.
  generate <- simulate_current
  simulate_current <- function(n, seed) {
    raw <- generate(n, seed)
    data.frame(raw[c("ID", paste0("X", 1:5), "Trt")],
               Y = raw$D, Z = raw$Y, J = raw$J)
  }

  mbart <- function(..., nskip, ndpost) {
    BART::mbart(..., nskip = 32L, ndpost = 64L)
  }
  # The joint outcome J encodes (Y, Z) as (0,1), (0,0), (1,1), (1,0).
  fit <- function(x) {
    compute_BART_Joint(x, make_test(x), x, seed = seed)$model
  }

  # These names are also used by the original screening and refill helpers.
  time <- seed
  Delta_ind <- 0
  Pool1 <- Pool2 <- 3000L
  N_total <- 400L + Pool1 + Pool2
  ref <- simulate_current(n = 1000000L, seed = 2002L)[1:5000, ]
  dat <- simulate_current(n = N_total, seed = seed)
  train <- dat[1:400, ]
  pool1 <- dat[400L + seq_len(Pool1), ]
  pool2 <- dat[400L + Pool1 + seq_len(Pool2), ]

  # Stage I. Freeze the harm screen for both subsequent analyses.
  message("Stage I harm screening at n = 400")
  model_stage1 <- fit(train)
  harm <- predict_PTE_model(model_stage1, ref)$PTE
  eligible <- compute_phi_harm(harm, Delta_ind) < eta
  history <- data.frame(look = "Stage I", n = nrow(train),
                        eligible = mean(eligible), sensitive = NA_real_,
                        ATE = NA_real_, Pr_benefit = NA_real_,
                        decision = if (mean(eligible) < 0.10) "Ful_ineligible" else "continue")
  if (mean(eligible) < 0.10) {
    return(list(summary = history, enrolled = train$ID, ate_draws = NULL,
                outcomes = train[c("ID", "Trt", "Y", "Z")]))
  }

  # Stage II. Select within the original eligible set and average only over
  # selected profiles. Prevalence uses all 5,000 reference profiles.
  assess <- function(model, look, threshold, final = FALSE) {
    pte <- predict_PTE_model(model, ref)$PTE
    group <- compute_ATESk_benefit_in_A(pte, eligible, eta,
                                        n_min = 0.10 * nrow(ref),
                                        Delta_ind = 0, Delta_trial = 0,
                                        gamma_futil = 0.80)
    rho <- group$nS / nrow(ref)
    draws <- group$ATE_s
    prob <- if (rho >= 0.10) posterior_prob_eff(draws, 0) else NA_real_
    decision <- if (rho < 0.10) {
      "Ful_sens"
    } else if (prob > threshold) {
      "efficacy"
    } else if (final) {
      "Ful_final"
    } else if (group$Futil) {
      "Ful_treat"
    } else "continue"

    row <- data.frame(look = look, n = nrow(train), eligible = mean(eligible),
                      sensitive = rho, ATE = mean(draws), Pr_benefit = prob,
                      decision = decision)
    list(row = row, draws = draws)
  }

  # At the interim analysis, all accrued participants contribute to the fit.
  first <- screen_until_m(pool1, 200L, pool1_eligibility, draw_more_pool1,
                          selection_seed = seed)
  train <- rbind(train, first$enroll)
  message("Stage II interim analysis at n = 600")
  model_stage2 <- fit(train)
  result <- assess(model_stage2, "Interim", threshold = 0.995)
  history <- rbind(history, result$row)

  # Only candidates passing both screening rules can enter the final cohort.
  if (result$row$decision == "continue") {
    select <- function(x) pool2_eligibility(x, model_stage1, model_stage2, eta, Delta_ind)
    second <- screen_until_m(pool2, 400L, select, draw_more_pool2,
                             selection_seed = seed + 1000L)
    train <- rbind(train, second$enroll)
    message("Stage II final analysis at n = 1000")
    result <- assess(fit(train), "Final", threshold = 0.990, final = TRUE)
    history <- rbind(history, result$row)
  }
  list(summary = history, enrolled = train$ID, ate_draws = result$draws,
       outcomes = train[c("ID", "Trt", "Y", "Z")])
}

if (sys.nframe() == 0L) {
  script <- grep("^--file=", commandArgs(FALSE), value = TRUE)[1]
  root <- dirname(normalizePath(sub("^--file=", "", script)))
  invisible(capture.output(trial <- run_example(root = root)))
  print(trial$summary, row.names = FALSE)
}
