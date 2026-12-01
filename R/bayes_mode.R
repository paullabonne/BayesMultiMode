#' Bayesian mode inference
#' 
#' Bayesian inference on the modes in a univariate mixture estimated with MCMC methods, see \insertCite{Cross2024;textual}{BayesMultiMode}.
#' Provides posterior probabilities of the number of modes and their locations.
#' Under the hood it calls the function [mix_mode()] to find the modes in each MCMC draw.
#' 
#' @param BayesMix An object of class `bayes_mixture` generated with either [bayes_fit()] or [bayes_mixture()].
#' @param rd (for continuous mixtures) Integer indicating the number of decimal places when rounding the distribution's support.
#' It is necessary to compute posterior probabilities of mode locations.
#' @param tol_mixp Components with a mixture proportion below `tol_mixp` are discarded when estimating modes;
#' note that this does not apply to the biggest component so that it is not possible to discard all components;
#' should be between `0` and `1`; default is `0`.
#' @param tol_x (for continuous mixtures) Tolerance parameter for distance in-between modes; default is `sd(data)/10`
#' where data is the vector of observations from `BayesMix`.
#' If two modes are closer than `tol_x`, only the first estimated mode is kept.
#' @param tol_conv (for continuous mixtures) Tolerance parameter for convergence of the algorithm; default is `1e-8`.
#' @param inside_range Report only mode locations within `range` (default `TRUE`).
#' If any locations are excluded, one warning gives the number of affected draws.
#' Set to `FALSE` to report all detected modes.
#' @param range Inclusive reporting interval; defaults to the observed data range.
#' @return A list of class `bayes_mode` containing:
#'  \item{data}{From `BayesMix`.}
#'  \item{dist}{From `BayesMix`.}
#'  \item{dist_type}{From `BayesMix`.}
#'  \item{pars_names}{From `BayesMix`.}
#'  \item{modes}{Matrix with a row for each draw and columns showing modes.}
#'  \item{p1}{Posterior probability of unimodality.}
#'  \item{p_nb_modes}{Matrix showing posterior probabilities for the number of modes.}
#'  \item{p_mode_loc}{Matrix showing posterior probabilities for mode locations.}
#'  \item{mix_density}{Mixture density on the mode-location grid, using normalized occupied weights when available.}
#'  \item{algo}{Algorithm used for mode estimation.}
#'  \item{range}{Range outside which modes are discarded if `inside_range` is `TRUE`.}
#'  \item{BayesMix}{`BayesMix`.}
#' 
#' @details
#' When allocation counts are available, only occupied components contribute to mode inference.
#' Without occupancy information, all saved components are eligible. For Poisson and negative
#' binomial mixtures (shifted or not), the search runs from zero to one past the rightmost
#' component mode in each draw, regardless of the reporting interval. Mode counts and
#' location probabilities use only the reported peaks; a draw may have zero such peaks.
#'
#' Each draw from the MCMC output after burnin, \eqn{\theta^{(d)}, \quad d = 1,...,D}, leads to a posterior predictive probability
#' density/mass function: 
#' \deqn{p(y | \theta^{(d)}) =\sum_{k=1}^{K} \pi_k^{(d)} p(y | \theta_k^{(d)}).}
#' Using this function, the mode in draw \eqn{d} \eqn{y_{m}^{(d)}}, \eqn{m = 1,..., M^{(d)}},
#' where \eqn{M^{(d)}} is the number of modes, are estimated using the algorithm mentioned
#' in the description above.
#' 
#' After running this procedure across all retained posterior draws, 
#' we compute the posterior probability for the number of modes being \eqn{M} as:
#' \deqn{P(\#\text{modes}=M)=\frac{1}{D}\sum_{d=1}^{D}1(M^{(d)} = M).}
#' Similarly, posterior probabilities for locations of the modes are given by:
#' \deqn{P(y=\text{mode})=\frac{1}{D}\sum_{d=1}^{D} \sum_{m=1}^{M^{(d)}} 1(y = y_m^{(d)}),}
#' for each reported location \eqn{y}.
#' continuous data are not defined on a discrete support;
#' it is therefore necessary to choose a rounding decimal to discretize their support (with the \code{rd} argument).
#' 
#' @references
#' \insertAllCited{}
#
#' @importFrom assertthat assert_that
#' @importFrom assertthat is.scalar
#' @importFrom tidyr as_tibble
#' 
#' @examples
#' # Example with galaxy data ================================================
#' set.seed(123) 
#' 
#' # retrieve galaxy data
#' y = galaxy
#'
#' # estimation
#' bayesmix = bayes_fit(data = y,
#'                            K = 5, #not many to run the example rapidly
#'                            dist = "normal",
#'                            nb_iter = 500, #not many to run the example rapidly
#'                            burnin = 100)
#' 
#' # mode estimation
#' BayesMode = bayes_mode(bayesmix)
#'
#' # plot 
#' # plot(BayesMode, max_size = 200)
#'
#' # summary 
#' # summary(BayesMode)
#' 
#' # Example with DNA data ================================================
#' set.seed(123) 
#' 
#' # retrieve DNA data
#' y = d4z4
#'
#' # estimation
#' bayesmix = bayes_fit(data = y,
#'                            K = 5, #not many to run the example rapidly
#'                            dist = "shifted_poisson",
#'                            nb_iter = 500, #not many to run the example rapidly
#'                            burnin = 100)
#' 
#' # mode estimation
#' BayesMode = bayes_mode(bayesmix)
#'
#' # plot 
#' # plot(BayesMode, max_size = 200)
#'
#' # summary 
#' # summary(BayesMode)
#' 
#' # Example with a Student t ================================================
#' mu = c(0.5,6)
#' sigma = c(1,2)
#' nu = c(5,5)
#' p = c(0.8,0.2)#'
#' data = c(sn::rst(p[1]*1000, mu[1], sigma[1], nu = nu[1]),
#'          sn::rst(p[2]*1000, mu[2], sigma[2], nu = nu[2]))
#'
#' fit = c(eta = p, mu = mu, sigma = sigma, nu = nu, xi = c(0,0))
#' fit = rbind(fit, fit)
#' 
#' pdf_func = function(x, pars) {
#'   sn::dst(x, pars["mu"], pars["sigma"], pars["xi"], pars["nu"])
#' }
#' 
#' dist_type = "continuous"
#' 
#' bayesmix = bayes_mixture(fit, data, burnin = 1, 
#' pdf_func = pdf_func, dist_type = dist_type, loc = "mu")
#' 
#' BayesMode = bayes_mode(bayesmix)
#' 
#' # plot 
#' # plot(BayesMode, max_size = 200)
#'
#' # summary 
#' # summary(BayesMode)
#'
#' @export
bayes_mode <- function(BayesMix, rd = 1, tol_mixp = 0, tol_x = sd(BayesMix$data)/10, tol_conv = 1e-8, inside_range = TRUE, range = c(min(BayesMix$data), max(BayesMix$data))) {
  assert_that(inherits(BayesMix, "bayes_mixture"), msg = "BayesMix should be an object of class bayes_mixture")
  assert_that(all(c("data", "mcmc", "mcmc_all",
                    "loglik", "K", "dist",
                    "dist_type", "pdf_func", "pars_names",
                    "loc", "nb_var") %in% names(BayesMix)),
              msg = "BayesMix is not a proper bayes_mixture object.") 
  
  assert_that(is.scalar(rd), rd >= 0, round(rd) == rd, msg = "rd should be an integer greater or equal than zero")
  if (BayesMix$dist_type == "continuous") assert_that(is.scalar(tol_x) & tol_x > 0, msg = "tol_x should be a positive scalar")
  assert_that(is.scalar(tol_mixp) & tol_mixp >= 0 & tol_mixp < 1, msg = "tol_mixp should be a positive scalar between 0 and 1")
  assert_that(is.scalar(tol_conv) & tol_conv > 0, msg = "tol_conv should be a positive scalar")
  
  dist = BayesMix$dist
  data = BayesMix$data
  mcmc = occupied_mode_draws(BayesMix)
  dist_type = BayesMix$dist_type
  pdf_func = BayesMix$pdf_func
  pars_names = BayesMix$pars_names
  loc = BayesMix$loc
  count_family <- dist %in% c("poisson", "shifted_poisson", "neg_binomial", "shifted_neg_binomial")
  if (is.null(inside_range)) inside_range <- TRUE
  
    assert_that(is.vector(range) & length(range) == 2,
                msg = "range should be a vector of length 2")
    assert_that(all(is.finite(range)),
                msg = "lower and upper limits of range should be finite")
    assert_that(range[2] > range[1] || (count_family && range[2] == range[1]),
                msg = "upper limit of range not greater than lower limit")
    
    if (dist %in% c("poisson", "shifted_poisson", "neg_binomial", "shifted_neg_binomial")) {
      assert_that(all(range>=0),
                  msg = "lower limit should be greater or equal than zero when using the Poisson, shifted Poisson, negative binomial or shifted negative binomial.")
    }
  
  if (dist_type == "continuous") {
    peaks <- lapply(seq_len(nrow(mcmc)), function(draw) {
      locations <- mix_mode_estimates(mcmc[draw, ], dist = dist, pdf_func = pdf_func,
        dist_type = dist_type, tol_mixp = tol_mixp, tol_x = tol_x, tol_conv = tol_conv,
        loc = loc, range = range, inside_range = FALSE)
      as.list(locations[!is.na(locations)])
    })
    if (!is.na(dist) & dist == "normal") {
      algo = "fixed-point"
    } else {
      algo = "Modal Expectation-Maximization (MEM)"
    }
    
  }
  
  if (dist_type == "discrete") {
    draws <- lapply(seq_len(nrow(mcmc)), function(draw) {
      pars <- na.omit(vec_to_mat(mcmc[draw, ], pars_names))
      threshold <- min(tol_mixp, max(pars[, "eta"]))
      pars <- pars[pars[, "eta"] >= threshold, , drop = FALSE]
      grid <- if (count_family) count_mode_range(pars) else range
      peaks <- discrete_peaks(pars, pdf_func, grid)
      list(peaks = peaks, upper = grid[2])
    })
    peaks <- lapply(draws, `[[`, "peaks")
    if (count_family && !inside_range) range <- c(0, max(range[2], vapply(draws, `[[`, numeric(1), "upper")))
    algo = "discrete"
  }
  if (inside_range) {
    outside <- vapply(peaks, function(draw_peaks) {
      locations <- unlist(draw_peaks, use.names = FALSE)
      any(locations < range[1] | locations > range[2])
    }, logical(1))
    if (any(outside)) {
      warning(sprintf(paste0("Mode locations outside the reporting range [%g, %g] were excluded in %d of %d retained draws. ",
        "If those locations are implausible, consider choosing a different distribution."),
        range[1], range[2], sum(outside), length(peaks)), call. = FALSE)
      peaks[outside] <- lapply(peaks[outside], function(draw_peaks) {
        clipped <- lapply(draw_peaks, function(peak) peak[peak >= range[1] & peak <= range[2]])
        clipped[lengths(clipped) > 0L]
      })
    }
  }
  n_modes <- lengths(peaks)
  modes <- matrix(NA_real_, nrow(mcmc), max(n_modes))
  for (draw in seq_along(peaks)) modes[draw, seq_len(n_modes[draw])] <- vapply(peaks[[draw]], max, numeric(1))
  vec_modes <- unlist(peaks, use.names = FALSE)
  if (dist_type == "continuous") {
    vec_modes <- round(as.numeric(vec_modes), rd)
    mode_range <- if (length(vec_modes)) seq(min(vec_modes), max(vec_modes), by = 10^-rd) else range
    if (inside_range) {
      vec_modes <- pmin(pmax(vec_modes, range[1]), range[2])
      mode_range <- unique(pmin(pmax(mode_range, range[1]), range[2]))
    }
  } else {
    mode_range <- if (length(vec_modes)) min(vec_modes):max(vec_modes) else range[1]:range[2]
  }
  if (ncol(modes)) colnames(modes) <- paste("mode", seq_len(ncol(modes)))
  
  ### Posterior probability of being a mode for each location
  sum_modes = unlist(lapply(mode_range,
                            FUN = counting,
                            vec = vec_modes))
  
  probs_modes = sum_modes/nrow(mcmc)
  
  p_mode_loc = rbind(mode_range, probs_modes)
  rownames(p_mode_loc) = c("mode location", "posterior probability")
  
  ##### testing unimodality
  p1 = 0 # posterior probability of unimodality
  
  if(any(n_modes==1)){
    p1 = length(n_modes[n_modes==1])/nrow(modes)
  }
  
  # Test for number of modes : number of modes and their posterior probability
  unique_modes = unique(n_modes) #possible number of modes
  prob_nb_modes = rep(NA_real_,length(unique_modes))
  for (i in 1:length(unique_modes)){
    prob_nb_modes[i] = length(n_modes[n_modes==unique_modes[i]])/nrow(modes)
  }
  p_nb_modes = rbind(unique_modes,prob_nb_modes)
  rownames(p_nb_modes) = c("number of modes", "posterior probability")
  # ordering
  p_nb_modes = p_nb_modes[, order(unique_modes), drop = FALSE]

  # mixture density
  mix_density = apply(mcmc,1, FUN = dmix, x = mode_range,
         pars_names = pars_names,
         pdf_func = pdf_func)

  mix_density = matrix(mix_density, nrow = length(mode_range))     
  mix_density = cbind(mode_range, mix_density)
  colnames(mix_density) = c("x", paste0("draw",1:nrow(mcmc)))
  mix_density = as_tibble(mix_density)
  
  bayes_mode = list()
  bayes_mode$data = data
  bayes_mode$dist = dist
  bayes_mode$dist_type = dist_type
  bayes_mode$pars_names = pars_names
  bayes_mode$modes = modes
  bayes_mode$p1 = p1
  bayes_mode$p_nb_modes = p_nb_modes
  bayes_mode$p_mode_loc = p_mode_loc
  bayes_mode$algo = algo
  bayes_mode$BayesMix = BayesMix
  bayes_mode$range = range
  bayes_mode$mix_density = mix_density
  
  class(bayes_mode) <- "bayes_mode"
  
  return(bayes_mode)
}

#' @keywords internal
occupied_mode_draws <- function(fit, rows = seq_len(nrow(fit$mcmc))) {
  draws <- fit$mcmc[rows, , drop = FALSE]
  if (!is.null(fit[["N"]])) {
    occupied <- fit$N[rows, , drop = FALSE] > 0
  } else if (identical(fit$sampler, "telescoping")) {
    occupied <- outer(fit$state[rows, "Kplus"], seq_len(fit$K), `>=`)
  } else {
    return(draws)
  }
  for (field in fit$pars_names) {
    columns <- grep(paste0("^", field, "[0-9]*$"), colnames(draws))
    draws[, columns] <- replace(draws[, columns, drop = FALSE], !occupied, NA_real_)
  }
  weights <- grep("^eta[0-9]*$", colnames(draws))
  draws[, weights] <- draws[, weights, drop = FALSE] / rowSums(draws[, weights, drop = FALSE], na.rm = TRUE)
  draws
}

count_mode_range <- function(pars) {
  if ("lambda" %in% colnames(pars)) {
    locations <- floor(pars[, "lambda"])
  } else {
    size <- (1 - pars[, "rtilde"]) / pars[, "rtilde"]
    locations <- floor(pmax(0, pars[, "mu"] * (1 - 1 / size)))
  }
  if ("kappa" %in% colnames(pars)) locations <- locations + pars[, "kappa"]
  c(0, max(locations) + 1)
}

mix_mode_estimates <- function(mcmc, dist = NA_character_, dist_type = NA_character_,
                               tol_mixp, tol_x, tol_conv,
                               pdf_func = NULL, type = "all", range = NULL,
                               loc = NA_character_, inside_range = TRUE) {
  output = rep(NA_real_, length(mcmc))
  
  mix = mixture(mcmc, dist = dist, pdf_func = pdf_func,
                    dist_type = dist_type, range = range, loc = loc)

  modes = mix_mode(mix, tol_mixp, tol_x, tol_conv, type = type, inside_range = inside_range)$mode_estimates
  output[seq_along(modes)] = modes
  
  return(output)
}

#' @keywords internal
dmix <- function(x, pars, pars_names, pdf_func) {
  pars_mat = vec_to_mat(pars, pars_names)
  pars_mat = na.omit(pars_mat) # when mcmc contains NA (i.e. BNPmix)
  pdf_func_mix(x, pars_mat, pdf_func)
}

#' @keywords internal
counting <- function(x, vec) {
  length(vec[vec==x])
}