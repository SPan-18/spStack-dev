# Legacy loopd.method = "rowdel" (row-deletion Cholesky updates) must give the
# same leave-one-out predictive densities as the closed-form method "exact".

rowdel_fit <- function(method, priors, n = 50){
  dat <- simSpatial[1:n, ]
  spLMexact(y_gauss ~ x1 + x2, data = dat,
            coords = as.matrix(dat[, c("s1", "s2")]), cor.fn = "matern",
            priors = priors, spParams = list(phi = 4, nu = 1.5),
            noise_sp_ratio = 0.3, n.samples = 10, loopd = TRUE,
            loopd.method = method, verbose = FALSE)
}

test_that("rowdel matches exact under the flat prior", {
  a <- rowdel_fit("exact", "flat")
  b <- rowdel_fit("rowdel", "flat")
  expect_equal(b$loopd, a$loopd, tolerance = 1e-8)
})

test_that("rowdel matches exact under a proper prior", {
  pr <- list(beta.norm = list(rep(0, 3), diag(10, 3)),
             sigma.sq.ig = c(2, 0.5))
  a <- rowdel_fit("exact", pr)
  b <- rowdel_fit("rowdel", pr)
  expect_equal(b$loopd, a$loopd, tolerance = 1e-8)
})

test_that("rowdel is accepted by spLMstack and samples every candidate", {
  dat <- simSpatial[1:40, ]
  cand <- candidateModels(list(phi = c(3, 6), nu = 1.5,
                               noise_sp_ratio = c(0.25, 1)), "cartesian")
  args <- list(formula = y_gauss ~ x1 + x2, data = dat,
               coords = as.matrix(dat[, c("s1", "s2")]), cor.fn = "matern",
               candidate.models = cand, n.samples = 20, verbose = FALSE)
  a <- do.call("spLMstack", c(args, list(loopd.method = "exact", weight.tol = 0)))
  b <- do.call("spLMstack", c(args, list(loopd.method = "rowdel")))
  expect_equal(b$stacking.weights, a$stacking.weights, tolerance = 1e-6)
})
