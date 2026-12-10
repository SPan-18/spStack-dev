# Sample from the stacked posterior distribution

A helper function to sample from the stacked posterior distribution to
obtain final posterior samples that can be used for subsequent analysis.
This function applies on outputs of functions
[`spLMstack()`](https://span-18.github.io/spStack-dev/reference/spLMstack.md),
[`spGLMstack()`](https://span-18.github.io/spStack-dev/reference/spGLMstack.md),
[`svcLMstack()`](https://span-18.github.io/spStack-dev/reference/svcLMstack.md),
[`svcGLMstack()`](https://span-18.github.io/spStack-dev/reference/svcGLMstack.md),
[`stvcGLMstack()`](https://span-18.github.io/spStack-dev/reference/stvcGLMstack.md)
and
[`stvcLMstack()`](https://span-18.github.io/spStack-dev/reference/stvcLMstack.md).

## Usage

``` r
stackedSampler(mod_out, n.samples)
```

## Arguments

- mod_out:

  an object that is an output of a model fit or a prediction task, i.e.,
  the class should be either `spLMstack`, `pp.spLMstack`, `spGLMstack`,
  `pp.spGLMstack`, `stvcGLMstack`, `pp.stvcGLMstack`, `stvcLMstack`,
  `pp.stvcLMstack`, `svcLMstack`, `pp.svcLMstack`, `svcGLMstack` or
  `pp.svcGLMstack`.

- n.samples:

  (optional) If missing, inherits the number of posterior samples from
  the original output. Otherwise, it specifies number of posterior
  samples to draw from the stacked posterior. If it exceeds the number
  of posterior draws used in the original function, then a message is
  thrown and the samples are obtained by resampling. We recommended
  running the original model fit/prediction with enough samples.

## Value

An object of class `stacked_posterior`, which is a list that includes
the following tags -

- beta:

  samples of the fixed effect from the stacked joint posterior.

- z:

  samples of the spatial random effects from the stacked joint
  posterior.

The list may also include other scale parameters corresponding to the
model.

## Details

After obtaining the optimal stacking weights \\\hat{w}\_1, \ldots,
\hat{w}\_G\\, posterior inference of quantities of interest subsequently
proceed from the *stacked* posterior, \$\$ \tilde{p}(\cdot \mid y) =
\sum\_{g = 1}^G \hat{w}\_g p(\cdot \mid y, M_g), \$\$ where
\\\mathcal{M} = \\M_1, \ldots, M_g\\\\ is the collection of candidate
models.

If the fit used lazy sampling (see the argument `weight.tol` of
[`spLMstack()`](https://span-18.github.io/spStack-dev/reference/spLMstack.md),
[`svcLMstack()`](https://span-18.github.io/spStack-dev/reference/svcLMstack.md)
and
[`stvcLMstack()`](https://span-18.github.io/spStack-dev/reference/stvcLMstack.md)),
only the sampled models are drawn from, with probabilities given by its
element `weights.sampling`.

## See also

[`spLMstack()`](https://span-18.github.io/spStack-dev/reference/spLMstack.md),
[`spGLMstack()`](https://span-18.github.io/spStack-dev/reference/spGLMstack.md),
[`svcLMstack()`](https://span-18.github.io/spStack-dev/reference/svcLMstack.md),
[`svcGLMstack()`](https://span-18.github.io/spStack-dev/reference/svcGLMstack.md),
[`stvcGLMstack()`](https://span-18.github.io/spStack-dev/reference/stvcGLMstack.md),
[`stvcLMstack()`](https://span-18.github.io/spStack-dev/reference/stvcLMstack.md)

## Author

Soumyakanti Pan <span18@ucla.edu>,  
Sudipto Banerjee <sudipto@ucla.edu>

## Examples

``` r
set.seed(1234)
data(simSpatial)
dat <- simSpatial[1:100, ]
cand.mod <- candidateModels(list(phi = c(2, 4, 6),
                                 nu = c(1, 1.5, 1.75),
                                 noise_sp_ratio = c(0.1)), "cartesian")

mod1 <- spLMstack(y_gauss ~ x1 + x2, data = dat,
                  coords = as.matrix(dat[, c("s1", "s2")]),
                  cor.fn = "matern",
                  candidate.models = cand.mod,
                  n.samples = 1000, loopd.method = "exact",
                  parallel = FALSE, verbose = TRUE)
#> 
#> STACKING WEIGHTS:
#> 
#>           | phi | nu   | noise_sp_ratio | weight |
#> +---------+-----+------+----------------+--------+
#> | Model 1 |    2|  1.00|             0.1| 0      |
#> | Model 2 |    4|  1.00|             0.1| 0      |
#> | Model 3 |    6|  1.00|             0.1| 0      |
#> | Model 4 |    2|  1.50|             0.1| 0      |
#> | Model 5 |    4|  1.50|             0.1| 0      |
#> | Model 6 |    6|  1.50|             0.1| 0      |
#> | Model 7 |    2|  1.75|             0.1| 0      |
#> | Model 8 |    4|  1.75|             0.1| 1      |
#> | Model 9 |    6|  1.75|             0.1| 0      |
#> +---------+-----+------+----------------+--------+
#> 
#> Posterior samples drawn for 1 of 9 candidate models (weight.tol = 1e-04).
#> 
print(mod1$diagnostics$solver$used)
#> [1] "CVXR:CLARABEL"
print(mod1$diagnostics$solver$status)
#> [1] "optimal"
print(mod1$run.time)
#>    user  system elapsed 
#>   0.053   0.000   0.037 

post_samps <- stackedSampler(mod1)
post_beta <- post_samps$beta
print(t(apply(post_beta, 1, function(x) quantile(x, c(0.025, 0.5, 0.975)))))
#>                   2.5%       50%      97.5%
#> (Intercept)  0.3332542  1.985130  3.7620710
#> x1           4.8251824  4.909284  5.0005015
#> x2          -1.1021335 -1.008064 -0.9040943
```
