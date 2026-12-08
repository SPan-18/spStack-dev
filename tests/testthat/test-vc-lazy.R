# Lazy sampling in svcLMstack() and stvcLMstack(). The parallel test uses the
# installed package.

vc_dat <- function(model, rows = 1:60){
  if(model == "stvc") simSpaceTime[rows, ] else simSpatial[rows, ]
}

vc_setups <- list(
  list(model = "svc", cor.fn = "exponential", process.type = "independent.shared"),
  list(model = "svc", cor.fn = "matern", process.type = "independent"),
  list(model = "stvc", cor.fn = "gneiting-decay", process.type = "independent.shared"),
  list(model = "stvc", cor.fn = "gneiting-decay", process.type = "independent"))

# 2 values of the process parameters x 3 noise_sp_ratio: 6 candidates
vc_cand <- function(s){
  indep <- s$process.type == "independent"
  val <- function(...){
    v <- c(...)
    if(indep) lapply(v, rep, 2) else v
  }
  pars <- if(s$model == "stvc"){
    list(phi_s = val(2, 4), phi_t = val(4))
  }else{
    list(phi = val(3, 6))
  }
  if(s$cor.fn == "matern") pars$nu <- val(1.5)
  pars$noise_sp_ratio <- val(0.25, 1, 4)
  candidateModels(pars, "cartesian")
}

vc_args <- function(s){
  dat <- vc_dat(s$model)
  co <- as.matrix(dat[, c("s1", "s2")])
  args <- list(data = dat, cor.fn = s$cor.fn, process.type = s$process.type,
               n.samples = 50, verbose = FALSE)
  if(s$model == "stvc"){
    args$formula <- y_gauss ~ x1 + x2 + (x1)
    args$sp_coords <- co
    args$time_coords <- as.matrix(dat[, "t_coords"])
  }else{
    args$formula <- y_svc ~ x1 + x2 + (x1)
    args$coords <- co
  }
  args
}

vc_fit <- function(s, cand = vc_cand(s), ...){
  args <- vc_args(s)
  args$candidate.models <- cand
  extra <- list(...)
  args[names(extra)] <- extra
  do.call(paste0(s$model, "LMstack"), args)
}

# single fit with the parameters of candidate g of the stack m
vc_exact <- function(s, m, g, ...){
  args <- vc_args(s)
  p <- m$model.params[[g]]
  if(s$model == "stvc"){
    args$sptParams <- list(phi_s = p$phi_s, phi_t = p$phi_t)
  }else{
    args$spParams <- list(phi = p$phi)
    if(s$cor.fn == "matern") args$spParams$nu <- p$nu
  }
  args$noise_sp_ratio <- p$noise_sp_ratio
  extra <- list(...)
  args[names(extra)] <- extra
  do.call(paste0(s$model, "LMexact"), args)
}

# candidates in the order in which they are fitted (grouped by the process
# parameters)
vc_order <- function(m){
  key <- vapply(m$model.params, function(p){
    paste(unlist(p[names(p) != "noise_sp_ratio"]), collapse = " ")
  }, character(1))
  unlist(split(seq_along(key), factor(key, levels = unique(key))),
         use.names = FALSE)
}

vc_predict <- function(s, m, ...){
  dat <- vc_dat(s$model, 61:65)
  co <- as.matrix(dat[, c("s1", "s2")])
  if(s$model == "stvc") co <- list(sp = co, time = as.matrix(dat[, "t_coords"]))
  posteriorPredict(m, coords_new = co,
                   covars_new = list(fixed = cbind(1, dat$x1, dat$x2),
                                     vc = cbind(1, dat$x1)), ...)
}

vc_mock_weights <- function(w, solver = "mock", status = "optimal",
                            env = parent.frame()){
  force(w)
  testthat::local_mocked_bindings(
    get_stacking_weights = function(log_loopd, ...){
      list(weights = w, status = status, solver = solver,
           details = list(installed = "mock", requested = "mock",
                          missing.requested = character(0),
                          search.order = "mock"))
    },
    .package = "spStack", .env = env)
}

test_that("vc: weight.tol = 0 samples every model, as separate exact fits do", {
  for(s in vc_setups){
    set.seed(11)
    m <- vc_fit(s, weight.tol = 0)
    expect_null(m$active)
    expect_null(m$weights.sampling)
    set.seed(11)
    for(g in vc_order(m)){
      e <- vc_exact(s, m, g, loopd = TRUE)
      expect_equal(m$samples[[g]], e$samples, tolerance = 1e-10)
      expect_equal(m$loopd[[g]], e$loopd, tolerance = 1e-10)
    }
  }
})

test_that("vc: lazy and eager fits give the same loopd and stacking weights", {
  priors <- list("flat",
                 list(beta.norm = list(rep(0, 3), diag(10, 3)),
                      sigma.sq.ig = c(2, 0.5)))
  for(s in vc_setups){
    for(pr in priors){
      lazy <- vc_fit(s, priors = pr)
      eager <- vc_fit(s, priors = pr, weight.tol = 0)
      expect_equal(lazy$loopd, eager$loopd, tolerance = 1e-10)
      expect_equal(lazy$stacking.weights, eager$stacking.weights, tolerance = 1e-4)
      a <- lazy$diagnostics$numerical
      b <- eager$diagnostics$numerical
      expect_equal(dim(a), dim(b))
      expect_equal(a$min.cor, b$min.cor)
      expect_equal(a$max.cor, b$max.cor)
      model <- if(is.null(a$model)) seq_len(nrow(a)) else a$model
      expect_equal(a[model %in% which(lazy$active), ],
                   b[model %in% which(lazy$active), ])
    }
  }
})

test_that("vc: the samples of the active models are those of exact fits", {
  w <- c(0, 0.6, 5e-5, 1e-4, 0.3999 - 5e-5, 0)
  vc_mock_weights(w)
  for(s in vc_setups){
    set.seed(12)
    m <- vc_fit(s)
    expect_equal(m$stacking.weights, w)
    expect_equal(which(m$active), c(2L, 4L, 5L))
    expect_equal(sum(m$weights.sampling), 1)
    expect_true(all(m$weights.sampling[!m$active] == 0))
    expect_true(all(vapply(m$samples[!m$active], is.null, logical(1))))
    expect_length(m$samples, 6)
    set.seed(12)
    for(g in vc_order(m)[m$active[vc_order(m)]]){
      expect_equal(m$samples[[g]], vc_exact(s, m, g)$samples, tolerance = 1e-10)
    }
  }
})

test_that("vc: stackedSampler() and posteriorPredict() skip inactive models", {
  vc_mock_weights(c(0, 0.6, 0, 0, 0.4, 0))
  for(s in vc_setups){
    m <- vc_fit(s)
    expect_equal(dim(stackedSampler(m)$beta), c(3L, 50L))
    expect_equal(dim(stackedSampler(m)$z), c(120L, 50L))
    for(joint in c(FALSE, TRUE)){
      pp <- vc_predict(s, m, joint = joint)
      expect_true(all(vapply(pp$samples[!m$active], is.null, logical(1))))
      expect_true(all(vapply(pp$samples[m$active], function(x)
        all(c("z.pred", "mu.pred", "y.pred") %in% names(x)), logical(1))))
      expect_equal(dim(stackedSampler(pp)$y.pred), c(5L, 50L))
    }
  }
})

test_that("vc: every model is sampled if the weights cannot be computed", {
  vc_mock_weights(rep(NA_real_, 6), solver = "none", status = "failed")
  for(s in vc_setups[c(2, 3)]){
    expect_message(m <- vc_fit(s), "None of the CVXR solvers")
    expect_true(all(m$active))
    expect_null(m$weights.sampling)
    expect_false(any(vapply(m$samples, is.null, logical(1))))
  }
})

test_that("vc: PSIS samples every model whatever weight.tol is", {
  for(s in vc_setups[c(1, 4)]){
    set.seed(31)
    expect_no_message(a <- vc_fit(s, loopd.method = "PSIS"))
    set.seed(31)
    b <- vc_fit(s, loopd.method = "PSIS", weight.tol = 0)
    expect_null(a$active)
    expect_equal(a$samples, b$samples)
    expect_equal(a$loopd, b$loopd)
    expect_message(vc_fit(s, loopd.method = "PSIS", weight.tol = 1e-3),
                   "weight.tol is ignored")
  }
})

test_that("vc: a single candidate, and weight.tol above every weight", {
  for(s in vc_setups){
    one <- vc_cand(s)[1]
    class(one) <- "candidateModels"
    out <- capture.output(m <- vc_fit(s, cand = one, verbose = TRUE))
    expect_true(any(grepl("1 of 1 candidate models", out)))
    expect_equal(m$weights.sampling, 1)
    expect_equal(dim(stackedSampler(m)$beta), c(3L, 50L))
    m <- vc_fit(s, weight.tol = 2)
    expect_equal(m$active, m$stacking.weights == max(m$stacking.weights))
    expect_equal(dim(stackedSampler(m)$beta), c(3L, 50L))
  }
})

test_that("vc: invalid weight.tol is refused", {
  for(s in vc_setups[c(1, 3)]){
    for(bad in list(-1, c(0.1, 0.2), NA_real_, Inf, "0.1")){
      expect_error(vc_fit(s, weight.tol = bad), "weight.tol")
    }
  }
})

test_that("vc: lazy sampling with parallel = TRUE", {
  skip_on_cran()
  skip_if(parallel::detectCores() < 3)
  old <- future::plan(future::multisession, workers = 2)
  on.exit(future::plan(old), add = TRUE)
  for(s in vc_setups[c(2, 3)]){
    future::plan(future::multisession, workers = 2)
    a <- vc_fit(s, parallel = TRUE)
    future::plan(old)
    b <- vc_fit(s)
    expect_equal(a$loopd, b$loopd, tolerance = 1e-10)
    expect_equal(a$active, b$active)
    expect_false(any(vapply(a$samples[a$active], is.null, logical(1))))
  }
})
