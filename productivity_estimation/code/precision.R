check_precision <- function(input, estimates, final, lower, upper, hessian) {
  model <- TMB::MakeADFun(input, estimates, random = "BetaT",
                          DLL = "spmodel_sst_link_pella", silent = TRUE)
  x <- final$par
  for (i in 0:6) {
    value <- model$fn(x)
    g <- model$gr(x)
    active <- (abs(x - lower) < 1e-6 & g > 0) | (abs(x - upper) < 1e-6 & g < 0)
    g[active] <- 0
    if (max(abs(g)) < 1e-6 || i == 6) break
    step <- numeric(length(x))
    step[!active] <- solve(hessian[!active, !active, drop = FALSE], g[!active])
    accepted <- FALSE
    for (scale in 2^-(0:12)) {
      trial <- pmax(lower, pmin(upper, x - scale * step))
      trial_value <- model$fn(trial)
      if (is.finite(trial_value) && trial_value <= value + 1e-10) {
        x <- trial
        accepted <- TRUE
        break
      }
    }
    if (!accepted) break
  }
  model$fn(x)
  theta <- model$env$parList(x)$BetaT
  h <- optimHess(x, model$fn, model$gr)
  gradient <- model$gr(x)
  active <- (abs(x - lower) < 1e-6 & gradient > 0) | (abs(x - upper) < 1e-6 & gradient < 0)
  gradient[active] <- 0
  check <- data.frame(steps = i, objective_improvement = final$objective - model$fn(x),
                      max_abs_projected_gradient = max(abs(gradient)),
                      min_free_hessian_eigenvalue = min(eigen(h[!active, !active, drop = FALSE],
                        symmetric = TRUE, only.values = TRUE)$values),
                      max_abs_BetaT_change = max(abs(theta - estimates$BetaT)))
  save_csv(check, "precision_check.csv")
  if (check$max_abs_projected_gradient > 0.001 || check$min_free_hessian_eigenvalue <= 0)
    stop("Local precision check failed. Inspect results before using this fit.")
}
