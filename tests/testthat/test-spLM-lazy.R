# Lazy sampling in spLMstack(). The parallel test uses the installed package.

lazy_dat <- function(n = 60) simSpatial[1:n, ]

lazy_fit <- function(cor.fn = "matern", cand = NULL, n.samples = 100, ...){
  dat <- lazy_dat()
  if(is.null(cand)){
    pars <- list(phi = c(3, 6), noise_sp_ratio = c(0.25, 1, 4))
    if(cor.fn == "matern") pars$nu <- c(0.5, 1.5)
    cand <- candidateModels(pars, "cartesian")
  }
  args <- list(formula = y_gauss ~ x1 + x2, data = dat,
               coords = as.matrix(dat[, c("s1", "s2")]), cor.fn = cor.fn,
               candidate.models = cand, n.samples = n.samples,
               loopd.method = "exact", verbose = FALSE)
  extra <- list(...)
  args[names(extra)] <- extra
  do.call("spLMstack", args)
}

max_rel_diff <- function(a, b){
  max(abs(unlist(a) - unlist(b)) / pmax(abs(unlist(b)), 1))
}

mock_weights <- function(w, solver = "mock", status = "optimal",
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

test_that("weight.tol = 0 samples every model, as separate spLMexact() fits do", {
  for(cf in c("exponential", "matern")){
    set.seed(11)
    m <- lazy_fit(cf, weight.tol = 0)
    expect_null(m$active)
    expect_null(m$weights.sampling)
    # draws follow the (phi, nu) groups
    key <- vapply(m$model.params, function(p) paste(p$phi, p$nu), character(1))
    ord <- unlist(split(seq_along(key), factor(key, levels = unique(key))),
                  use.names = FALSE)
    dat <- lazy_dat()
    set.seed(11)
    for(g in ord){
      p <- m$model.params[[g]]
      spp <- if(cf == "matern") list(phi = p$phi, nu = p$nu) else list(phi = p$phi)
      e <- spLMexact(y_gauss ~ x1 + x2, data = dat,
                     coords = as.matrix(dat[, c("s1", "s2")]), cor.fn = cf,
                     spParams = spp, noise_sp_ratio = p$noise_sp_ratio,
                     n.samples = 100, loopd = TRUE, loopd.method = "exact",
                     verbose = FALSE)
      expect_equal(m$samples[[g]], e$samples, tolerance = 1e-12)
      expect_equal(m$loopd[[g]], e$loopd, tolerance = 1e-12)
    }
  }
})

test_that("lazy and eager fits give the same loopd and stacking weights", {
  priors <- list("flat",
                 list(beta.norm = list(rep(0, 3), diag(10, 3)),
                      sigma.sq.ig = c(2, 0.5)))
  for(cf in c("exponential", "matern")){
    for(pr in priors){
      lazy <- lazy_fit(cf, priors = pr)
      eager <- lazy_fit(cf, priors = pr, weight.tol = 0)
      expect_lt(max_rel_diff(lazy$loopd, eager$loopd), 1e-10)
      expect_equal(lazy$stacking.weights, eager$stacking.weights, tolerance = 1e-4)
      expect_equal(lazy$stacking.summary, eager$stacking.summary, tolerance = 1e-2)
      expect_equal(dim(lazy$diagnostics$numerical), dim(eager$diagnostics$numerical))
      expect_equal(lazy$diagnostics$numerical[lazy$active, ],
                   eager$diagnostics$numerical[lazy$active, ])
    }
  }
})

test_that("posterior summaries of the sampled models agree with the eager fit", {
  S <- 4000
  set.seed(21)
  lazy <- lazy_fit(n.samples = S)
  set.seed(22)
  eager <- lazy_fit(n.samples = S, weight.tol = 0)
  for(g in which(lazy$active)){
    for(par in c("beta", "sigmaSq", "z")){
      a <- rbind(lazy$samples[[g]][[par]])
      b <- rbind(eager$samples[[g]][[par]])
      sdev <- sqrt((apply(a, 1, var) + apply(b, 1, var)) / 2)
      expect_lt(max(abs(rowMeans(a) - rowMeans(b)) / (sdev * sqrt(2 / S))), 5.5)
      qa <- apply(a, 1, quantile, c(0.025, 0.5, 0.975))
      qb <- apply(b, 1, quantile, c(0.025, 0.5, 0.975))
      expect_lt(max(abs(sweep(qa - qb, 2, sdev, "/"))), 0.35)
    }
  }
})

test_that("models below weight.tol are not sampled and never used", {
  G <- 12
  w <- c(0, 0.6, 5e-5, 1e-4, 0.3999 - 5e-5, rep(0, G - 5))
  mock_weights(w)
  m <- lazy_fit()
  expect_equal(m$n.models, G)
  expect_length(m$samples, G)
  expect_equal(m$stacking.weights, w)
  expect_equal(which(m$active), c(2L, 4L, 5L))
  expect_equal(sum(m$weights.sampling), 1)
  expect_true(all(m$weights.sampling[!m$active] == 0))
  expect_true(all(vapply(m$samples[!m$active], is.null, logical(1))))
  expect_true(all(vapply(m$samples[m$active], function(s)
    identical(names(s), c("beta", "sigmaSq", "sigmaSq.z", "z")), logical(1))))

  post <- stackedSampler(m)
  expect_equal(dim(post$beta), c(3L, 100L))

  dat <- simSpatial[61:65, ]
  pp <- posteriorPredict(m, coords_new = as.matrix(dat[, c("s1", "s2")]),
                         covars_new = cbind(1, dat$x1, dat$x2))
  expect_true(all(vapply(pp$samples[!m$active], is.null, logical(1))))
  expect_true(all(vapply(pp$samples[m$active], function(s)
    all(c("z.pred", "mu.pred", "y.pred") %in% names(s)), logical(1))))
  post_pp <- stackedSampler(pp)
  expect_equal(dim(post_pp$y.pred), c(5L, 100L))
})

test_that("stackedSampler() and posteriorPredict() work with the actual solver", {
  # a poor candidate first, so that samples[[1]] is NULL
  cand <- candidateModels(list(phi = c(500, 3, 6), noise_sp_ratio = c(100, 0.25, 1)),
                          "simple")
  m <- lazy_fit("exponential", cand = cand, weight.tol = 2)
  expect_equal(m$active, m$stacking.weights == max(m$stacking.weights))
  expect_null(m$samples[[1]])
  expect_equal(sum(m$weights.sampling), 1)
  dat <- simSpatial[61:65, ]
  pp <- posteriorPredict(m, coords_new = as.matrix(dat[, c("s1", "s2")]),
                         covars_new = cbind(1, dat$x1, dat$x2), joint = TRUE)
  expect_equal(dim(stackedSampler(m)$z), c(60L, 100L))
  expect_equal(dim(stackedSampler(pp, n.samples = 50)$z.pred), c(5L, 50L))
})

test_that("every model is sampled if the weights cannot be computed", {
  mock_weights(rep(NA_real_, 12), solver = "none", status = "failed")
  expect_message(m <- lazy_fit(), "None of the CVXR solvers")
  expect_true(all(m$active))
  expect_null(m$weights.sampling)
  expect_false(any(vapply(m$samples, is.null, logical(1))))
})

test_that("PSIS samples every model whatever weight.tol is", {
  set.seed(31)
  expect_no_message(a <- lazy_fit(loopd.method = "PSIS"))
  set.seed(31)
  b <- lazy_fit(loopd.method = "PSIS", weight.tol = 0)
  expect_null(a$active)
  expect_equal(a$samples, b$samples)
  expect_equal(a$loopd, b$loopd)
  expect_message(lazy_fit(loopd.method = "PSIS", weight.tol = 1e-3),
                 "weight.tol is ignored")
})

test_that("a single candidate and identical candidates", {
  for(cf in c("exponential", "matern")){
    pars <- list(phi = 4, noise_sp_ratio = 0.5)
    if(cf == "matern") pars$nu <- 1.5
    out <- capture.output(
      m <- lazy_fit(cf, cand = candidateModels(pars, "simple"), verbose = TRUE))
    expect_true(any(grepl("1 of 1 candidate models", out)))
    expect_true(m$active)
    expect_equal(m$weights.sampling, 1)
    expect_equal(dim(stackedSampler(m)$beta), c(3L, 100L))
  }
  cand <- candidateModels(list(phi = rep(4, 3), noise_sp_ratio = rep(0.5, 3)),
                          "simple")
  m <- lazy_fit("exponential", cand = cand)
  expect_true(all(m$active))
  expect_equal(m$weights.sampling, rep(1 / 3, 3), tolerance = 1e-3)
})

test_that("invalid weight.tol is refused", {
  for(bad in list(-1, c(0.1, 0.2), NA_real_, Inf, "0.1")){
    expect_error(lazy_fit(weight.tol = bad), "weight.tol")
  }
})

test_that("lazy sampling with parallel = TRUE", {
  skip_on_cran()
  skip_if(parallel::detectCores() < 3)
  old <- future::plan(future::multisession, workers = 2)
  on.exit(future::plan(old), add = TRUE)
  set.seed(41)
  a <- lazy_fit(parallel = TRUE)
  future::plan(old)
  b <- lazy_fit()
  expect_lt(max_rel_diff(a$loopd, b$loopd), 1e-10)
  expect_equal(a$active, b$active)
  expect_false(any(vapply(a$samples[a$active], is.null, logical(1))))
})
