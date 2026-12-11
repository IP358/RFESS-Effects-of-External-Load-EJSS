
# Two functions used for data processing prior to statistical analysis: linear time normalisation and linear piecewise registration
linear_time_normalise <- function(data, signal_cols, metadata_cols = NULL, n_points = 101, time_col = "time_s", conc_onset_col = "conc_onset") {
  
  # Separate metadata and signals
  if (!is.null(metadata_cols)) {
    metadata <- data[1, metadata_cols, drop = FALSE]  # Keep first row's metadata
    signals <- data[, signal_cols, drop = FALSE]
  } else {
    metadata <- NULL
    signals <- data
  }
  
  # Get current number of frames
  current_frames <- nrow(signals)
  
  # Create normalized time vectors
  original_time <- seq(0, 100, length.out = current_frames)
  normalized_time <- seq(0, 100, length.out = n_points)
  
  
  # Interpolate each signal column
  normalized_signals <- lapply(signal_cols, function(col) {
    approx(
      x = original_time,
      y = signals[[col]],
      xout = normalized_time,
      method = "linear",
      rule = 2  # Use nearest value for extrapolation if needed
    )$y
  })
  
  # Create output dataframe
  result <- as.data.frame(setNames(normalized_signals, signal_cols))
  result$time_s <- normalized_time/100
  
  # Add metadata back (replicated for all normalized rows)
  if (!is.null(metadata_cols)) {
    for (col in metadata_cols) {
      result[[col]] <- metadata[[col]][1]
    }
  }
  
  # Normalize conc_onset if it exists in the data
  if (conc_onset_col %in% names(data)) {
    # Get the total duration from the original data
    total_duration <- data[[time_col]][nrow(data)]
    conc_onset_absolute <- data[[conc_onset_col]][1]
    
    # Calculate normalized conc_onset as proportion of total duration
    conc_onset_normalized <- conc_onset_absolute / total_duration
    
    # Add to result (replicated for all rows)
    result[[paste0(conc_onset_col, "")]] <- conc_onset_normalized
  }
  
  # Also include the length of the repetition in absolute value
  result$rep_duration <- nrow(signals)/100
  
  return(result)
}

piecewise_linear_registration <- function(df_group, group_keys, signal_col, landmark_column, output_name){
  # Performing piecewise linear warping on a tfd_reg object
  landmark <- df_group[[landmark_column]][1]
  
  signal <- df_group[[signal_col]]
  
  original_grid <- df_group$time_s
  
  # Normalize time grid
  time_min <- min(original_grid)
  time_max <- max(original_grid)
  original_grid_normalized <- (original_grid - time_min) / (time_max - time_min)
  
  # Inverse warp function
  inverse_warp <- function(t) {
    ifelse(t <= 0.5,
           t * (landmark / 0.5),
           landmark + (t - 0.5) * ((1 - landmark) / 0.5))
  }
  
  # New normalized grid
  new_grid_normalized <- seq(0, 1, length.out = length(original_grid))
  original_points_normalized <- inverse_warp(new_grid_normalized)
  
  # Interpolate
  warped_values <- approx(x = original_grid_normalized, 
                          y = signal, 
                          xout = original_points_normalized, 
                          method = "linear",
                          rule = 2)$y
  
  # Add warped signal as new column
  df_group <- df_group |>
    mutate(!!output_name := warped_values) |>
    relocate(all_of(output_name), .after = all_of(signal_col))
  
  return(df_group)
}

# Helper function for smoothing
smooth_fit <- function(y) {
  d <- data.frame(y = y, t = argvals)
  as.numeric(
    gam(y ~ s(t, bs = "cr", k = nknots + 1), data = d, method = "REML")$fitted.values
  )
}

#' Global envelope (simultaneous band) from bootstrap curves, adapted following the authors' code
#' (Myllymaki et al. 2017; GET::central_region / spptest::rank_envelope)
#'
#' @param curves L x B matrix of bootstrap curves for ONE parameter (no NA columns)
#' @param alpha  1 - confidence level
#' @param type   "rank": k_alpha-th smallest/largest value at each point (needs large B, ~2500;
#'               with few curves k_alpha is often 1, i.e. the band is the min/max of ALL curves).
#'               "erl": extreme rank length ordering (ties broken); band is the range of the
#'               floor((1-alpha)*B) most central curves. Works with smaller B.
#' @return list(lower, upper, k_alpha (NA for erl), n_kept)
rank_band <- function(curves, alpha = 0.05, type = c("rank", "erl")) {
  type  <- match.arg(type)
  B     <- ncol(curves)
  r_low <- t(apply(curves, 1, rank, ties.method = "average"))   # L x B pointwise ranks (low -> high)
  r2    <- pmin(r_low, B + 1 - r_low)                           # two-sided pointwise ranks
  if(type == "rank"){
    M <- apply(r2, 2, min)                                      # extreme rank R_i of every curve
    k <- sort(M, decreasing = TRUE)[floor((1 - alpha) * B)]     # critical rank, as GET::critical()
    k <- max(1, floor(k))
    lower  <- apply(curves, 1, function(x) sort(x)[k])
    upper  <- apply(curves, 1, function(x) sort(x, decreasing = TRUE)[k])
    n_kept <- sum(M >= k)
  }else{
    sortranks <- apply(r2, 2, sort)                             # L x B, each curve's ranks ascending
    ord       <- do.call(order, split(sortranks, row(sortranks)))  # lexical order, most extreme first
    n_keep    <- floor((1 - alpha) * B)
    kept      <- ord[(B - n_keep + 1):B]                        # most central curves
    lower  <- apply(curves[, kept, drop = FALSE], 1, min)
    upper  <- apply(curves[, kept, drop = FALSE], 1, max)
    k <- NA_real_; n_kept <- n_keep
  }
  list(lower = lower, upper = upper, k_alpha = k, n_kept = n_kept)
}


#' Fit longitudinal function-on-scalar regression using the proposed 3-step approach
#' The lfosr3s function is adapted from Cui et al. (2022) doi: 10.1080/10618600.2021.1950006 . The original code is provided in their supplementary material
#' The adapted function uses R2mlm package developed by Rights & Sterba (2019) https://doi.org/10.1037/met0000184
#' The simultaneous band calculation was implemented into the lfosr3s function using Anthropic Sonnet 5.5 AI model (used in November of 2026).
#' 
#' @param formula two-sided formula object in lmer() format, except that the response is a matrix
#' @param data data frame containing variables in formula
#' @param family GLM family of the response
#' @param argvals locations of observations on the functional domain
#' @param var whether to estimate variance (bootstrap). By default FALSE
#' @param analytic whether to use the analytic inference approach
#' @param parallel whether to run parallel computing (step 1)
#' @param silent whether to show descriptions of each step
#' @param boot_iters number of bootstrap iterations
#' @param var_only_total only bootstrap the "total" r2mlm quantities
#' @param id_var name of the subject identifier column (resampling unit)
#' @param alpha 1 - confidence level for the pointwise CI and the global band
#' @param band_type "rank" (Myllymaki et al. 2017, needs B ~ 2500) or "erl" (ties broken, works with smaller B)
#' @export
#' @return a list containing estimated beta(s), and (if var = TRUE) pointwise CIs and simultaneous rank bands
lfosr3s <- function(formula, data, family = "gaussian", argvals = NULL, var = TRUE, analytic = FALSE,
                    parallel = TRUE, silent = FALSE, boot_iters = 2500, var_only_total = FALSE,
                    diagnostic_plots = FALSE, id_var = "id", alpha = 0.05,
                    band_type = c("rank", "erl")){
  library(lme4)       ## mixed models
  library(refund)     ## fpca.face
  library(dplyr)      ## organize lapply results
  library(progress)   ## display progress bar
  library(mgcv)       ## smoothing in step 2
  library(mvtnorm)    ## joint CI
  library(parallel)   ## mclapply
  library(pbmcapply)  ## track progress in parallel bootstrap processing
  library(r2mlm)      ## for R2 estimates
  library(abind)      ## stack bootstrap results
  
  band_type <- match.arg(band_type)
  
  if(family != "gaussian") analytic <- FALSE ## bootstrap inference for non-Gaussian family
  
  ## Organize the input
  model_formula <- as.character(formula)
  stopifnot(model_formula[1] == "~" & length(model_formula) == 3)
  
  ##########################################################################################
  ## Step 1
  ##########################################################################################
  if(silent == FALSE) print("Step 1: Massive Univariate Mixed Models")
  
  L <- ncol(data[, model_formula[2]]) ## number of observations on the functional domain
  if(is.null(argvals)) argvals <- 1:L
  
  ## function "unimm" fits univariate mixed model at location l
  unimm <- function(l){
    data$Yl <- unclass(data[, model_formula[2]][, l])
    if(family == "gaussian"){
      fit_uni <- suppressMessages(lmer(formula = as.formula(paste0("Yl ~ ", model_formula[3])),
                                       data = data, control = lmerControl(optimizer = "bobyqa")))
    }else{
      fit_uni <- suppressMessages(glmer(formula = as.formula(paste0("Yl ~ ", model_formula[3])),
                                        data = data, family = family, control = glmerControl(optimizer = "bobyqa")))
    }
    betaTilde <- lme4::fixef(fit_uni)
    
    if(analytic == TRUE){
      varcorr <- as.data.frame(VarCorr(fit_uni))
      var_random <- varcorr[, 4] ## variance/covariance estimates
      ind_var <- which(is.na(varcorr[, 3]) & varcorr[, 1] != "Residual") ## variance of random components
      names(var_random)[ind_var] <- paste0("var.", varcorr[ind_var, 1], ".", varcorr[ind_var, 2])
      names(var_random)[which(varcorr[, 1] == "Residual")] <- "var.Residual"
      names(var_random)[which(!is.na(as.data.frame(VarCorr(fit_uni))[, 3]))] <- "cov"
      return(list(betaTilde = betaTilde, var_random = var_random, group = varcorr[1, 1], fit_uni = fit_uni))
    }else{
      return(list(betaTilde = betaTilde, group = as.data.frame(VarCorr(fit_uni))[1, 1], fit_uni = fit_uni))
    }
  }
  
  ## fit massive univariate mixed models
  if(parallel == TRUE){
    massmm <- mclapply(argvals, unimm, mc.cores = detectCores() - 3)
  }else{
    massmm <- lapply(argvals, unimm)
  }
  
  ## obtain betaTilde (p x L)
  betaTilde <- t(lapply(massmm, '[[', 1) %>% bind_rows())
  colnames(betaTilde) <- argvals
  
  ##########################################################################################
  ## R2mlm at every time point (observed data)
  ##########################################################################################
  if(silent == FALSE) print("Computing r2mlm at every time point")
  
  library(patchwork)
  r2mlm_results <- lapply(massmm, function(mm){
    tryCatch({
      r2mlm(mm$fit_uni, bargraph = FALSE)
    }, error = function(e){
      warning("r2mlm failed at a time point: ", conditionMessage(e))
      NULL
    })
  })
  names(r2mlm_results) <- argvals
  
  ##########################################################################################
  ## Step 2
  ##########################################################################################
  if(silent == FALSE) print("Step 2: Smoothing")
  
  nknots <- min(round(L/4), 35) ## number of knots for penalized splines smoothing
  
  betaHat <- t(apply(betaTilde, 1, function(x) gam(x ~ s(argvals, bs = "cr", k = (nknots + 1)), method = "REML")$fitted.values))
  
  rownames(betaHat) <- rownames(betaTilde)
  colnames(betaHat) <- 1:L
  
  ##########################################################################################
  ## Step 3: subject-level (cluster) nonparametric bootstrap
  ##########################################################################################
  if(var == TRUE){
    
    if(silent == FALSE) print("Step 3: Bootstrap")
    
    idx_list <- split(seq_len(nrow(data)), data[[id_var]])   # row indices of every subject
    n_id     <- length(idx_list)                             # n = number of unique subjects
    B        <- boot_iters
    if(silent == FALSE) message("Number of subjects (n): ", n_id)
    
    ## coefficient names from a pilot fit
    data$Yl <- unclass(data[, model_formula[2]][, 1])
    fit_pilot <- lmer(formula = as.formula(paste0("Yl ~ ", model_formula[3])),
                      data = data, control = lmerControl(optimizer = "bobyqa"))
    fixef_names <- names(lme4::fixef(fit_pilot))
    
    r2mlm_names <- if(var_only_total){
      c("f_total", "v_total", "m_total", "fv_total", "fvm_total")
    }else{
      c("f1_total", "f1_within", "f2_total", "f2_between", "v_total", "v_within",
        "m_total", "m_between", "f_total", "fv_total", "fv_within", "fvm_total")
    }
    
    ## one full bootstrap iteration across ALL time points
    one_boot <- function(b){
      ## resample subjects with replacement; every draw gets a NEW id, so a subject
      ## drawn twice is treated as two independent clusters by lmer
      s         <- sample(n_id, size = n_id, replace = TRUE)
      dat.ind   <- unlist(idx_list[s], use.names = FALSE)
      boot_data <- data[dat.ind, ]
      boot_data[[id_var]] <- factor(rep(seq_along(s), times = lengths(idx_list[s])))
      
      boot_l <- function(l){
        boot_data$Yl <- unclass(boot_data[, model_formula[2]][, l])
        
        na_out <- list(
          betaTilde = setNames(rep(NA_real_, length(fixef_names)), fixef_names),
          r2mlm     = setNames(rep(NA_real_, length(r2mlm_names)), r2mlm_names),
          converged = FALSE)
        
        fit_boot <- tryCatch(
          suppressMessages(lmer(formula = as.formula(paste0("Yl ~ ", model_formula[3])),
                                data = boot_data, control = lmerControl(optimizer = "bobyqa"))),
          error = function(e) NULL)
        if(is.null(fit_boot)) return(na_out)
        
        ## align coefficients by name (a bootstrap fit can drop an aliased term)
        fe   <- lme4::fixef(fit_boot)
        beta <- na_out$betaTilde
        beta[intersect(names(fe), fixef_names)] <- fe[intersect(names(fe), fixef_names)]
        
        ## r2mlm: element-wise safe extraction, names are "<row>_<column>" of R2s
        R2s <- tryCatch(r2mlm(fit_boot, bargraph = FALSE)$R2s, error = function(e) NULL)
        r2  <- na_out$r2mlm
        if(!is.null(R2s)){
          r2[] <- vapply(r2mlm_names, function(nm){
            p <- strsplit(nm, "_")[[1]]
            tryCatch(as.numeric(R2s[p[1], p[2]]), error = function(e) NA_real_)
          }, numeric(1))
        }
        
        list(betaTilde = beta, r2mlm = r2, converged = TRUE)
      }
      
      results <- lapply(argvals, boot_l)
      list(beta_mat  = do.call(rbind, lapply(results, `[[`, "betaTilde")),   # L x p (unsmoothed)
           r2mlm_mat = do.call(rbind, lapply(results, `[[`, "r2mlm")),       # L x q
           converged = sapply(results, `[[`, "converged"))                   # length L
    }
    
    print("running bootstrap")
    boot_results <- pbmclapply(1:B, one_boot, mc.cores = detectCores() - 3)
    print("bootstrap finished")
    
    all_beta     <- lapply(boot_results, `[[`, "beta_mat")
    all_r2       <- lapply(boot_results, `[[`, "r2mlm_mat")
    converge_mat <- do.call(rbind, lapply(boot_results, `[[`, "converged"))  # B x L
    colnames(converge_mat) <- paste0("t", seq_along(argvals))
    
    convergence_summary <- data.frame(
      timepoint  = seq_along(argvals),
      argval     = argvals,
      n_failed   = colSums(!converge_mat),
      pct_failed = round(100 * colSums(!converge_mat) / B, 2))
    
    failed_timepoints <- convergence_summary[convergence_summary$n_failed > 0, ]
    if(nrow(failed_timepoints) == 0){
      message("Bootstrap convergence: all models converged at all time points.")
    }else{
      message(sprintf("Bootstrap convergence failures across %d/%d time points:",
                      nrow(failed_timepoints), length(argvals)))
      print(failed_timepoints)
    }
    
    beta_array <- abind(all_beta, along = 3)   # L x p x B
    r2_array   <- abind(all_r2,   along = 3)   # L x q x B
    
    ## pointwise percentile CI (kept for comparison) -> [2 x L x p]
    ci <- function(arr, probs = c(alpha / 2, 1 - alpha / 2)){
      lower <- apply(arr, c(1, 2), quantile, probs = probs[1], na.rm = TRUE)
      upper <- apply(arr, c(1, 2), quantile, probs = probs[2], na.rm = TRUE)
      res <- abind(lower, upper, along = 0)
      dimnames(res)[[1]] <- paste0(100 * probs, "%")
      res
    }
    
    ## simultaneous rank band per parameter; bootstrap curves with any NA are dropped
    band_for <- function(arr, nms){
      out <- lapply(seq_len(dim(arr)[2]), function(k){
        curves <- arr[, k, ]
        ok <- colSums(is.na(curves)) == 0
        if(sum(ok) < 20){
          warning("Fewer than 20 complete bootstrap curves for ", nms[k], "; band set to NA")
          return(list(lower = rep(NA_real_, nrow(curves)), upper = rep(NA_real_, nrow(curves)),
                      k_alpha = NA_real_, n_kept = 0, n_used = sum(ok)))
        }
        c(rank_band(curves[, ok, drop = FALSE], alpha, band_type), n_used = sum(ok))
      })
      names(out) <- nms
      k_alpha <- sapply(out, `[[`, "k_alpha")
      if(band_type == "rank" && any(k_alpha == 1, na.rm = TRUE))
        warning("k_alpha = 1 for: ", paste(nms[which(k_alpha == 1)], collapse = ", "),
                ". The band is then the min/max of ALL bootstrap curves (very conservative). ",
                "Increase boot_iters (~2500) or use band_type = 'erl'.")
      list(lower   = sapply(out, `[[`, "lower"),   # L x p
           upper   = sapply(out, `[[`, "upper"),
           k_alpha = k_alpha,
           n_used  = sapply(out, `[[`, "n_used"))
    }
    
    beta_band <- band_for(beta_array, fixef_names)
    r2_band   <- band_for(r2_array,   r2mlm_names)
    
    return(list(betaHat = betaHat, betaTilde = betaTilde, r2mlm = r2mlm_results,
                boot_results = boot_results,
                beta_ci = ci(beta_array), r2_ci = ci(r2_array),
                beta_band = beta_band, r2_band = r2_band,
                n_subjects = n_id, convergence_summary = convergence_summary))
  }else{
    return(list(betaHat = betaHat))
  }
}


# This is a helper function used in R scripts to format the dataset into the format needed for lfosr3s
# This is an example of the input_formula for load-velocity interaction: Y ~ load_cb + load_cwc + pvel_mean_cb + pvel_mean_cwc + pvel_mean_cb:load_cwc + asym_cb + asym_cwc + (1 + load_cwc | id)
R2.fosr_bootsrap_rank <- function(data, outcome_var, predictors, input_formula, boot_iterations, R2_total_only = FALSE, diagnostics = FALSE){
  
  # Make this function dynamic where we could pass a list of variables to be selected and the formula into this function too
  print(paste0("Performing calculation for: ", outcome_var))

  df <- data |>
    mutate(
      load_cb = mean(load), # cluster mean (between-person)
      load_cwc = load - mean(load), # cluster-within-person centered
      pvel_mean_cb = mean(peak_conc_vel),
      pvel_mean_cwc = peak_conc_vel - mean(peak_conc_vel),
      step_length_cb = mean(step_length),
      step_length_cwc = step_length - mean(step_length),
      asym_cb = mean(dominant_asymmetry),
      asym_cwc = dominant_asymmetry - mean(dominant_asymmetry)
    ) |>
    ungroup()
  
  df_wide <- df |> 
    pivot_wider(
      names_from = time_s,
      values_from = outcome_var,
      names_prefix = "V")
  
  Y_matrix <- df_wide |> 
    select(starts_with("V")) |> 
    as.matrix()
  
  vars_to_select <- c("unique_id", "id", predictors)
  
  # Create the data frame with predictors and response
  model_data <- df_wide  |> 
    select(all_of(vars_to_select)) |> #, load_cb, load_cwc, vel_mean_cb, vel_mean_cwc) |> 
    mutate(Y = Y_matrix)  # Add matrix as a column
  
  model_data <- as.data.frame(model_data)
  
  formula <- input_formula
  
  if(diagnostics){
    df$time_s <- df$time_s * 100
    
    hist_plot <- ggplot(df, aes(x = !!sym(outcome_var))) +
      geom_histogram(fill = "skyblue", color = "black", bins = 30) +
      facet_wrap(~ time_s, nrow = 20, ncol = 6, scales = "free") +
      labs(x = paste0(outcome_var), y = "Frequency") +
      theme_minimal()
    
    root_path <- "placeholder"
    
    ggsave(paste0(root_path, outcome_var, ".jpg"), plot = hist_plot, width = 15, height = 21, device = "jpg")
  }
  
  results <- lfosr3s(formula, model_data, family = "gaussian", analytic = FALSE, var = TRUE,
                     parallel = TRUE, silent = FALSE, boot_iters = boot_iterations, var_only_total = R2_total_only, diagnostic_plots = diagnostics)
  
  return(results)
}

# This is a function used for discrete variable analysis, such as the interaction of phase (eccentric vs concentric) with external load on pelvis velocity
boot_lmer_cluster <- function(data,
                              outcome,
                              id_var   = "id",
                              n_boot   = 1000,
                              seed     = 12345,
                              ncores   = max(1, parallel::detectCores() - 3),
                              fixed_rhs = "dominant_asymmetry + load_c * phase") {
  
  form <- as.formula(paste0(outcome, " ~ ", fixed_rhs, " + (1 | ", id_var, ")"))
  
  ids   <- unique(data[[id_var]])
  n_ids <- length(ids)
  
  # Original model fit -> point estimates
  fit0     <- lmer(form, data = data, REML = TRUE,
                   control = lmerControl(optimizer = "bobyqa"))
  point_est <- fixef(fit0)
  term_names <- names(point_est)
  
  # Reproducible parallel RNG
  RNGkind("L'Ecuyer-CMRG")
  set.seed(seed)
  
  one_boot <- function(b) {
    boot_ids <- sample(ids, size = n_ids, replace = TRUE)
    
    boot_data <- do.call(rbind, lapply(seq_along(boot_ids), function(i) {
      d <- data[data[[id_var]] == boot_ids[i], , drop = FALSE]
      d[[id_var]] <- paste0("b", i)   # relabel so repeated draws aren't pooled as one cluster
      d
    }))
    
    conv_ok <- TRUE
    fit_b <- tryCatch(
      withCallingHandlers(
        lmer(form, data = boot_data, REML = TRUE,
             control = lmerControl(optimizer = "bobyqa",
                                   check.conv.singular = "ignore")),
        warning = function(w) {
          conv_ok <<- FALSE
          invokeRestart("muffleWarning")
        }
      ),
      error = function(e) NULL
    )
    
    if (is.null(fit_b)) {
      out <- rep(NA_real_, length(term_names))
    } else {
      out <- fixef(fit_b)[term_names]
    }
    c(out, converged = as.numeric(conv_ok & !is.null(fit_b)))
  }
  
  boot_list <- pbmclapply(seq_len(n_boot), one_boot,
                          mc.cores = ncores, mc.set.seed = TRUE)
  
  boot_mat <- do.call(rbind, boot_list)
  colnames(boot_mat) <- c(term_names, "converged")
  
  est_mat <- boot_mat[, term_names, drop = FALSE]
  
  ci <- t(apply(est_mat, 2, quantile, probs = c(0.025, 0.975), na.rm = TRUE))
  
  results <- data.frame(
    term      = term_names,
    estimate  = point_est,
    ci_lower  = ci[, 1],
    ci_upper  = ci[, 2],
    row.names = NULL
  )
  
  list(
    outcome    = outcome,
    results    = results,
    boot_mat   = est_mat,
    n_boot     = n_boot,
    n_converged = sum(boot_mat[, "converged"] == 1)
  )
}
