compile_model <- function() {
  src <- normalizePath("code/spmodel_sst_link_pella.cpp", mustWork = TRUE)
  build <- tempfile("productivity_")
  stopifnot(dir.create(build), file.copy(src, build))
  previous <- setwd(build)
  on.exit(setwd(previous))
  flags <- "-O2 -g0"
  if (Sys.info()[["sysname"]] == "Darwin") {
    sdk <- system2("xcrun", "--show-sdk-path", stdout = TRUE)
    flags <- paste(flags, "-isysroot", shQuote(sdk), "-isystem",
                   shQuote(file.path(sdk, "usr/include/c++/v1")))
  }
  TMB::compile(basename(src), flags = flags)
  dyn.load(normalizePath(TMB::dynlib("spmodel_sst_link_pella")))
}

fit_productivity <- function(d) {
  compile_model()
  stocks <- levels(d$StockID)
  n <- length(stocks)
  input <- list(Nstocks = n, Nobs = nrow(d), p = 0.55, StockID = d$StockID,
                B_t = d$tb_sd, P_t = d$sp_sd, Temp_t = d$mean_sst_sd)
  init <- list(ln_B0 = setNames(rep(log(1.5), n), stocks), ln_r = rep(log(0.4), n),
               BetaT = rep(0, n), ln_sigmaP = rep(-2.5, n), mu_T = 0, ln_sd_T = -1.25)
  model <- TMB::MakeADFun(input, init, random = "BetaT", DLL = "spmodel_sst_link_pella", silent = TRUE)
  nm <- names(model$par)
  lower <- setNames(rep(-Inf, length(nm)), nm)
  upper <- setNames(rep(Inf, length(nm)), nm)
  lower[nm == "ln_sigmaP"] <- log(0.001)
  upper[nm == "ln_sigmaP"] <- log(1)
  lower[nm == "ln_r"] <- log(0.01)
  upper[nm == "ln_r"] <- log(5)
  optimize <- function(start, iter, evals) {
    nlminb(start, model$fn, model$gr, lower = lower, upper = upper,
           control = list(iter.max = iter, eval.max = evals))
  }
  message("Fitting ", n, " stocks jointly using ", nrow(d), " observations.")
  first <- optimize(model$par, 1000, 1000)
  message("First pass: ", first$message)
  final <- optimize(first$par, 10000, 50000)
  message("Second pass: ", final$message)
  if (final$convergence != 0L) stop("Second optimization did not converge.")
  grad <- model$gr(final$par)
  h <- optimHess(final$par, model$fn, model$gr)
  sd <- TMB::sdreport(model, par.fixed = final$par, hessian.fixed = h)
  model$fn(final$par)
  par <- model$env$parList(final$par)
  se <- summary(sd, "random")[, 2]
  diag <- data.frame(stage1_code = first$convergence, stage2_code = final$convergence,
                     objective = final$objective, pdHess = sd$pdHess, max_abs_gradient = max(abs(grad)),
                     min_hessian_eigenvalue = min(eigen(h, symmetric = TRUE, only.values = TRUE)$values),
                     mu_T = par$mu_T, sd_T = exp(par$ln_sd_T))
  save_csv(diag, "convergence.csv")
  stopifnot(diag$pdHess, diag$min_hessian_eigenvalue > 0, length(se) == n,
            all(is.finite(se)), all(is.finite(final$par)))
  estimates <- data.frame(stockid = stocks, r = exp(par$ln_r), k_scaled = exp(par$ln_B0),
                          theta = par$BetaT, theta_se = unname(se), p = input$p,
                          sigmaP = exp(par$ln_sigmaP), row.names = NULL)
  # Check local precision separately. MSY always uses the second nlminb solution.
  check_precision(input, par, final, lower, upper, h)
  estimates
}
