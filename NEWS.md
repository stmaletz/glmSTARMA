# glmSTARMA 1.2.0

## Interface changes

- In `dglmstarma()`, rename `mean_model` and `dispersion_model` to `model_mean` and `model_dispersion`. In both `dglmstarma()` and `dglmstarma.sim()`, rename `mean_family`, `mean_covariates`, and `dispersion_covariates` to `family`, `covariates_mean`, and `covariates_dispersion`, respectively. Update calls that use the old argument names.
- All four fitting and simulation functions now accept named control options through `...`. They can be used alongside a `control` list, with an error for duplicate options.
- `residuals(type = "deviance")` now returns signed square roots of the deviance contributions. Use `ignore_dispersion = FALSE` to account for fitted dispersion.
- `logLik()` returns a `logLik` object with the coefficient count and effective number of location-time observations. `AIC()` and `BIC()` can compare multiple fits. Supply `k` for AIC and `adjust` for either criterion by name. DGLM BIC now uses the effective number of location-time observations.

## New features

- Added optional Fisher-information scaling for `method = "optim"` via `fisher_scaling` in `glmstarma.control()` and `dglmstarma.control()`.
- Simulation results now have `print()`, `summary()`, and `plot()` methods, as well as accessors for their data and model settings.
- `generateW()` returns a `generateW` object with `print()`, `summary()`, and `plot()` methods. Spatially constant covariates gain a `plot()` method, and printing of spatially or temporally constant covariates is clearer.

## Bug fixes and robustness

- Corrected fitted values for models without feedback, and corrected the design matrix and derivatives for models with feedback. Fixed covariate weight initialization in GLM fitting and simulation, and corrected which coefficients are constrained during optimization.
- Corrected Gamma log-likelihood calculations, DGLM iteration and convergence checks, and the final reported likelihood and fit histories. Aligned dispersion covariates with pseudo-observations and fixed the fast constant-dispersion estimator, covariance estimates for single-parameter dispersion models, and simulation with constant dispersion.
- Corrected forecast alignment for time-varying covariates and DGLM dispersion. Forecasts accept named subsets of covariates and observations for the first part of the horizon, warn when reusing the last known time-varying covariates, and use the fitted or predicted dispersion when sampling.
- Corrected calculations for location-specific binomial trial counts and dispersion-scaled quasi-Poisson Pearson residuals. Fixed negative binomial deviance and sampling, and use the Poisson limit for negative dispersion estimates in negative binomial GLM fits.
- Improved quasi-binomial and quasi-Poisson sampling, inverse Gaussian sampling, and numerical stability of the softplus and softclipping links. Quasi-Poisson branching now rejects underdispersion and copulas.
- Improved checks for model terms, lag orders, covariates, starting values, simulation parameters, spatial weights, and prediction inputs. Simulations now honor explicit initial link matrices, and the dense backend accepts sparse weight matrices.
- Corrected neighbor handling for line and rectangular weights. Failed dataset downloads preserve the existing cache, and failed cache deletions are reported.

## Performance and maintenance

- Reduced redundant computations and memory allocations in fitting, forecasting, simulation, and spatial weight generation.
- Long computations respond to user interrupts and release native resources on interruption or error.
- Updated the help pages, reorganized the R and C++ source, and expanded tests that run without network access.

# glmSTARMA 1.1.0

## New Features
- Added the argument `const` to the `vgamma()` family function. It is used in the transformation of past observations when the log-link is used: past observations are now transformed as `log(y + const)` instead of `log(y)`.
- Added the argument `dispersion_constant` to the `dglmstarma.control()` and `glmstarma_sim.control()` functions. Its value is passed to the `const` argument of `vgamma()` when the log-link is used for the dispersion model in `dglmstarma()`.

## Minor Improvements
- The log-likelihood of the `QuasiBinomial` family is now more robust against numerical issues.
- Removed redundant checks for `NA` and infinite values in the `ts` argument of the `glmstarma()` and `dglmstarma()` functions.
- Removed unused C++ methods that were left over from a preliminary version of the package.
- Added `withr` to the `Suggests` field in the `DESCRIPTION` file; it is now used in the `test-data.R` test.

## Bug Fixes
- Fixed a bug that prevented a dispersion model with an identity link from being fitted.
- Fixed a bug in the `variance()` and `dev.resids()` functions of the `vbinomial()` and `vquasibinomial()` family functions.
- Fixed a bug in the `dev.resids()` function of the `vbinomial()` and `vquasibinomial()` family functions that caused problems when observed values were on the boundary of the support.
- Fixed a bug in the `variance()` function of the `vnormal()` family function, which now returns the correct dimensions when `ignore_dispersion = TRUE` and `mu` is not a matrix.
- The default dispersion parameter for `vquasibinomial()` is now correctly set to `1` instead of `0` (not allowed) if the user does not specify a value and it must be estimated.
- Fixed a bug in the `vnegative.binomial()` family that did not allow zero values in the dispersion argument. For zero-values in the dispersion, the Negative Binomial distribution reduces to a Poisson distribution.
- Fixed a bug in the `variance_fun` of the `InversGauss` family in `C++`.
- Changed the observation transformation for `vpoisson("sqrt")`, `vquasipoisson("sqrt")`, and `vnegative.binomial("sqrt")` to `sqrt(x)`, as `sqrt(x + 3/8) * 2` was causing problems.
- Fixed a bug in the `link_trafo()` and `derivative_link_trafo()` functions of the `SoftClippingBinomial` and `SoftClippingQuasiBinomial` family functions in `C++`, which caused problems when different values of `n` were used across locations.
- Fixed a bug in `dglmstarma.control()` where `parameter_init_dispersion` was not checked.
- Fixed a bug in `predict.dglmstarma()` that ignored the specified copula for prediction type `"sample"`.
- Fixed bugs in `glmstarma_predict()` and `dglmstarma_predict()` that always caused warnings when time-varying covariates were included in the model.
- Fixed a bug in `predict.glmstarma()` that prevented predictions for models with a homogeneous intercept.
- Fixed a bug in `fitted.dglmstarma()` that prevented initial time points from being removed when `drop_init = TRUE`.
- Fixed a bug that prevented residuals of a model from being scaled by the variance.
- `print.summary.glmstarma()` and `print.summary.dglmstarma()` can now handle empty models.
- `delete_glmSTARMA_data()` now gives correct messages when datasets do not exist in the cache.
- The documentation of the `SST` dataset now lists the correct number of locations/grid points.
- Removed an incorrect reference to a `vgarch` family from the `stfamily` help page.
