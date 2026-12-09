## This file is part of SimInf, a framework for stochastic
## disease spread simulations.
##
## Copyright (C) 2015 -- 2026 Stefan Widgren
##
## SimInf is free software: you can redistribute it and/or modify
## it under the terms of the GNU General Public License as published by
## the Free Software Foundation, either version 3 of the License, or
## (at your option) any later version.
##
## SimInf is distributed in the hope that it will be useful,
## but WITHOUT ANY WARRANTY; without even the implied warranty of
## MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
## GNU General Public License for more details.
##
## You should have received a copy of the GNU General Public License
## along with this program.  If not, see <https://www.gnu.org/licenses/>.

##' Class \code{SimInf_if2}
##'
##' Storage class for the results of iterated filtering on a
##' \code{SimInf_model}, see \code{\link{if2}}.
##'
##' @slot model The \code{SimInf_model} object to estimate parameters
##'     in.
##' @slot target Character vector (\code{"gdata"} or \code{"ldata"})
##'     that determines if the iterated filtering algorithm estimates
##'     parameters in \code{model@@gdata} (global data) or in
##'     \code{model@@ldata} (local data).
##' @slot n_particles An integer with the number of particles in the
##'     parameter swarm.
##' @slot cooling_fraction A numeric scalar with the fraction of the
##'     perturbation scale that remains after 50 iterations. The
##'     perturbation scales are multiplied by
##'     \code{cooling_fraction^(i/50)} at iteration \code{i}.
##' @slot loglik A numeric vector with the estimated log-likelihood of
##'     the perturbed model for each iteration of the iterated
##'     filtering. The final estimate is available with
##'     \code{\link[=logLik,SimInf_if2-method]{logLik}}. Note that the
##'     estimates are inflated close to the maximum and are not
##'     suitable for likelihood-based inference on the focal model.
##' @slot ess A matrix with the effective sample size, with one row
##'     per observation time and one column per iteration. Entries are
##'     \code{NA} for intervals that were not reached in an iteration,
##'     e.g. if the swarm degenerated.
##' @include SimInf_model.R
##' @export
setClass(
    "SimInf_if2",
    slots = c(model = "SimInf_model",
              target = "character",
              n_particles = "integer",
              cooling_fraction = "numeric",
              theta = "array",
              cond_loglik = "matrix",
              ess = "matrix")
)

##' Check if a SimInf_if2 object is valid
##'
##' @param object The SimInf_if2 object to check.
##' @noRd
valid_SimInf_if2_object <- function(object) {
    ## Check model
    validObject(object@model)

    errors <- valid_target(object)

    if (length(errors))
        return(errors)
    TRUE
}

## Assign the validity method for the SimInf_if2 class.
setValidity("SimInf_if2", valid_SimInf_if2_object)

setAs(
    from = "SimInf_if2",
    to = "data.frame",
    def = function(from) {
        ## Transform theta to a matrix.
        m <- matrix(
            aperm(from@theta, perm = c(1L, 3L, 2L)),
            nrow = dim(from@theta)[1L] * dim(from@theta)[3L],
            dimnames = list(NULL, dimnames(from@theta)[[2L]]))

        ## Combine with iteration.
        cbind(iteration = rep(seq_len(dim(from@theta)[3L]) - 1L,
                              each = dim(from@theta)[1L]),
              as.data.frame(m))
    }
)

##' Coerce a \code{SimInf_if2} object to a \code{data.frame}
##'
##' Convert the results of an iterated filtering analysis into a
##' single \code{data.frame}. This function extracts the particle
##' parameters, and the iteration number for every particle across all
##' iterations. The initial parameter values are indicated with
##' iteration 0.
##'
##' The resulting \code{data.frame} has one row per particle per
##' iteration. The columns include:
##' \itemize{
##'   \item \code{iteration}: The iteration number (integer).
##'   \item \strong{Parameter columns}: One column per parameter in
##'     \code{rw_sd}.
##' }
##'
##' @param x A \code{SimInf_if2} object.
##' @param ... Additional arguments (currently ignored).
##' @return A \code{data.frame} containing all particles from all
##'     generations.
##' @seealso \code{\link{if2}} for running the iterated filtering
##'     analysis, and \code{\linkS4class{SimInf_if2}} for the class
##'     definition.
##' @method as.data.frame SimInf_if2
##' @export
as.data.frame.SimInf_if2 <- function(x, ...) {
    methods::as(x, "data.frame")
}

##' Brief summary of a \code{SimInf_if2} object
##'
##' @param object The \code{SimInf_if2} object.
##' @return \code{invisible(object)}.
##' @export
setMethod(
    "show",
    signature(object = "SimInf_if2"),
    function(object) {
        cat(sprintf("Number of particles: %i\n", object@n_particles))
        cat(sprintf("Log-likelihood: %f\n", logLik(object)))

        invisible(object)
    }
)

##' Detailed summary of a \code{SimInf_if2} object
##'
##' @param object The \code{SimInf_if2} object
##' @param ... Not used.
##' @return None (invisible 'NULL').
##' @export
setMethod(
    "summary",
    signature(object = "SimInf_if2"),
    function(object, ...) {
        cat("Iterated filtering\n")
        cat("------------------\n")
        cat(sprintf("Number of particles: %i\n", object@n_particles))
        cat(sprintf("Cooling fraction: %.2f\n", object@cooling_fraction))
        cat(sprintf("Log-likelihood: %f\n", logLik(object)))

        invisible(NULL)
    }
)

##' Run a prepared particle model through one observation interval.
##'
##' Optionally apply the 'post_perturbation' callback to the model,
##' then propagate it over the interval and extract the final state.
##' The callback gives the modeller an opportunity to make any
##' per-interval adjustments to the model, such as recalculating a
##' transmission kernel, before the model is propagated. The callback
##' is called with the prepared model and must return a 'SimInf_model'
##' object with the same structure: the dimensions of 'ldata' and the
##' length of 'gdata' must not change, since the per-particle states
##' and parameters are indexed positionally against the structure of
##' the template model.
##' @param m The prepared 'SimInf_model' object to propagate: a single
##'     particle (if2_gdata) or the expanded model with one node per
##'     particle (if2_ldata), with the states and perturbed parameter
##'     values for the coming interval already assigned.
##' @param model The template 'SimInf_model' object, only used to
##'     validate that 'post_perturbation' does not change the
##'     structure of the model.
##' @param post_perturbation Optional callback, called with 'm' after
##'     the parameter values for the coming interval have been
##'     assigned. Writes to the parameter rows or elements of 'm'
##'     affect the simulation of the current interval only, and are
##'     not reflected in the recorded parameter swarm ('theta').
##' @return The propagated model 'x' with the state at the last time
##'     point in 'tspan': if the interval spans two time points,
##'     'tspan', 'U' and 'V' are sliced to the final time point.
##' @noRd
if2_run_interval <- function(m, model, post_perturbation) {
    if (is.function(post_perturbation)) {
        m <- post_perturbation(m)
        if (!methods::is(m, "SimInf_model")) {
            stop("'post_perturbation' must return a 'SimInf_model' object.",
                 call. = FALSE)
        }

        ## Guard against 'post_perturbation' changing the
        ## structure of the model.
        if (!identical(dim(m@ldata), dim(model@ldata)) ||
            !identical(length(m@gdata), length(model@gdata))) {
            stop("'post_perturbation' must not change the dimensions ",
                 "of 'ldata' or 'gdata'.", call. = FALSE)
        }
    }

    ## Propagate the model.
    x <- run(m)
    if (length(x@tspan) > 1L) {
        ## Extract the final state of each particle.
        x@tspan <- x@tspan[2L]
        x@U <- x@U[, 2L, drop = FALSE]
        x@V <- x@V[, 2L, drop = FALSE]
    }

    x
}

##' Run iterated filtering on a model.
##' @noRd
if2_gdata <- function(model,
                      events,
                      obs_process,
                      data,
                      theta,
                      rw_sd,
                      n_particles,
                      tspan,
                      cooling,
                      init_model,
                      post_perturbation) {
    n_tspan <- nrow(tspan)
    ess <- rep(NA_real_, n_tspan)
    cond_loglik <- rep(NA_real_, n_tspan)

    ## Keep track of the states in the compartments and the continuous
    ## states in every particle. Only the states from the latest
    ## observation time are needed to rebuild u0 and v0 for the coming
    ## interval.
    U <- matrix(data = as.integer(model@u0),
                nrow = prod(dim(model@u0)),
                ncol = n_particles)
    V <- matrix(data = as.numeric(model@v0),
                nrow = prod(dim(model@v0)),
                ncol = n_particles)
    if (is.function(init_model)) {
        ## Loop over the particles and initialise each model.
        for (p in seq_len(n_particles)) {
            ## Initialise the model.
            m <- init_model(model)
            if (!methods::is(m, "SimInf_model")) {
                stop("'init_model' must return a 'SimInf_model' object.",
                     call. = FALSE)
            }

            ## Guard against 'init_model' changing the structure of
            ## the model: the particle blocks in 'U' and 'V' are
            ## filled with the template layout, so 'u0' and 'v0' must
            ## keep the dimensions of the template.
            if (!identical(dim(m@u0), dim(model@u0)) ||
                !identical(dim(m@v0), dim(model@v0))) {
                stop("'init_model' must not change the dimensions ",
                     "of 'u0' or 'v0'.", call. = FALSE)
            }

            ## Save the initial u0 and v0 states.
            U[, p] <- as.integer(m@u0)
            V[, p] <- as.numeric(m@v0)
        }
    }

    ## Loop over time series.
    for (i in seq_len(n_tspan)) {
        if (is.na(tspan[i, 1L])) {
            model@tspan <- tspan[i, 2L]
        } else {
            model@tspan <- tspan[i, 1:2]
        }

        ## Initialise events for the interval.
        if (!is.null(events))
            model@events <- events[[i]]

        ## Perturb the parameters for the coming interval.
        theta <- if2_perturb_theta(theta, cooling, rw_sd$sd)

        ## Loop over the particles.
        w <- rep(NA_real_, n_particles)
        for (p in seq_len(n_particles)) {
            ## Initialise the model.
            m <- model
            m@u0[] <- U[, p]
            m@v0[] <- V[, p]

            ## Assign the perturbed parameters for the particle.
            m@gdata[rw_sd$pars] <-
                if2_partrans_from_est(theta[, p, drop = FALSE],
                                      rw_sd$transform)

            ## Propagate and set the weight for the particle.
            x <- if2_run_interval(m, model, post_perturbation)
            w_particle <- obs_process(x, data[[i]])
            if (!identical(length(w_particle), 1L) ||
                !is.vector(w_particle, "numeric")) {
                stop("Invalid observation process: weight must be ",
                     "a numeric vector of length 1.",
                     call. = FALSE)
            }
            w[p] <- w_particle

            ## Save the final state of the particle.
            U[, p] <- as.integer(x@U)
            V[, p] <- as.numeric(x@V)
        }

        out <- pfilter_normalise_weights(w, n_particles)
        if (is.null(out)) {
            ## Signal a degenerate swarm to the outer loop.
            cond_loglik[i] <- -Inf

            return(list(ok = FALSE,
                        theta = theta,
                        cond_loglik = cond_loglik,
                        ess = ess))
        }
        cond_loglik[i] <- out$loglik
        ess[i] <- out$ess

        ## Carry the final state of the interval over to the next
        ## interval, and let each particle inherit the state and the
        ## parameter value of its resampled ancestor.
        U[] <- U[, out$ancestor]
        V[] <- V[, out$ancestor]
        theta[] <- theta[, out$ancestor]
    }

    list(ok = TRUE,
         theta = theta,
         cond_loglik = cond_loglik,
         ess = ess)
}

##' Run iterated filtering on a model.
##' @noRd
if2_ldata <- function(model,
                      events,
                      obs_process,
                      data,
                      theta,
                      rw_sd,
                      n_particles,
                      tspan,
                      cooling,
                      init_model,
                      post_perturbation) {
    n_tspan <- nrow(tspan)
    ess <- rep(NA_real_, n_tspan)
    cond_loglik <- rep(NA_real_, n_tspan)

    ## Optionally initialise the initial state of every particle with
    ## the 'init_model' callback. The callback is called once per
    ## iteration with the expanded model, and only 'u0' and 'v0' are
    ## extracted from the returned model: writes to any other slot,
    ## including 'ldata', 'gdata' and 'events', are discarded. Only
    ## the states from the latest observation time are needed to
    ## rebuild u0 and v0 for the coming interval.
    if (is.function(init_model)) {
        ## Initialise the model.
        m <- init_model(model)
        if (!methods::is(m, "SimInf_model")) {
            stop("'init_model' must return a 'SimInf_model' object.",
                 call. = FALSE)
        }

        ## Guard against 'init_model' changing the structure of the
        ## model: each node in the expanded model is one particle, so
        ## 'u0' and 'v0' must keep the dimensions of the template for
        ## the per-particle states.
        if (!identical(dim(m@u0), dim(model@u0)) ||
            !identical(dim(m@v0), dim(model@v0))) {
            stop("'init_model' must not change the dimensions ",
                 "of 'u0' or 'v0'.", call. = FALSE)
        }

        model@u0[] <- as.integer(m@u0)
        model@v0[] <- as.numeric(m@v0)
    }

    ## Loop over time series.
    for (i in seq_len(n_tspan)) {
        m <- model

        if (is.na(tspan[i, 1L])) {
            m@tspan <- tspan[i, 2L]
        } else {
            m@tspan <- tspan[i, 1:2]
        }

        ## Initialise events for the interval.
        if (!is.null(events))
            m@events <- events[[i]]

        ## Perturb the parameters for the coming interval.
        theta <- if2_perturb_theta(theta, cooling, rw_sd$sd)
        m@ldata[rw_sd$pars, ] <-
            if2_partrans_from_est(theta, rw_sd$transform)

        ## Propagate and set the weight for the particles.
        x <- if2_run_interval(m, model, post_perturbation)
        w <- obs_process(x, data[[i]])

        out <- pfilter_normalise_weights(w, n_particles)
        if (is.null(out)) {
            ## Signal a degenerate swarm to the outer loop.
            cond_loglik[i] <- -Inf

            return(list(ok = FALSE,
                        theta = theta,
                        cond_loglik = cond_loglik,
                        ess = ess))
        }
        cond_loglik[i] <- out$loglik
        ess[i] <- out$ess

        ## Carry the final state of the interval over to the next
        ## interval, and let each particle inherit the state and the
        ## parameter value of its resampled ancestor. Copy v0 only if
        ## its dimensions are greater than zero.
        model@u0[] <- x@U
        model@u0[] <- model@u0[, out$ancestor]
        if (isFALSE(identical(dim(model@v0), c(0L, 0L)))) {
            model@v0[] <- x@V
            model@v0[] <- model@v0[, out$ancestor]
        }
        theta[] <- theta[, out$ancestor]
    }

    list(ok = TRUE,
         theta = theta,
         cond_loglik = cond_loglik,
         ess = ess)
}

if2_internal <- function(model,
                         events,
                         obs_process,
                         data,
                         rw_sd,
                         theta,
                         target,
                         n_particles,
                         n_iterations,
                         tspan,
                         cooling_fraction,
                         init_model,
                         post_perturbation,
                         verbose) {
    if2_fn <- switch(target,
                     "gdata" = if2_gdata,
                     "ldata" = if2_ldata,
                     stop("Unknown target: ", target, call. = FALSE))

    n_tspan <- nrow(tspan)
    cond_loglik <- matrix(NA_real_, nrow = n_tspan, ncol = n_iterations)
    ess <- matrix(NA_real_, nrow = n_tspan, ncol = n_iterations)

    trace_theta <- array(
        data = NA_real_,
        dim = c(n_particles, nrow(theta), n_iterations + 1L),
        dimnames = list(particle = NULL,
                        parameter = rownames(theta),
                        iteration = seq(from = 0L, to = n_iterations)))

    trace_theta[, , 1L] <- t(if2_partrans_from_est(theta, rw_sd$transform))

    cooling_rate <- cooling_fraction^(1 / 50)
    for (i in seq_len(n_iterations)) {
        cooling <- cooling_rate^(i - 1L)

        out <- if2_fn(model = model,
                      events = events,
                      obs_process = obs_process,
                      data = data,
                      theta = theta,
                      rw_sd = rw_sd,
                      n_particles = n_particles,
                      tspan = tspan,
                      cooling = cooling,
                      init_model = init_model,
                      post_perturbation = post_perturbation)

        theta <- out$theta
        trace_theta[, , i + 1L] <-
            t(if2_partrans_from_est(theta, rw_sd$transform))
        cond_loglik[, i] <- out$cond_loglik
        ess[, i] <- out$ess

        if (!isTRUE(out$ok)) {
            warning(sprintf(
                "Degenerate swarm at iteration %i at interval %i",
                i, min(which(is.na(out$ess)))),
                call. = FALSE)
            stop("Not implemented.")
        }

        if (isTRUE(i %% verbose == 0L)) {
            message(sprintf(
                "Iteration: %i of %i. Time: %s. Loglik: %.3f",
                i, n_iterations, format(Sys.time(), "%T"),
                sum(out$cond_loglik, na.rm = TRUE)))
        }
    }

    methods::new("SimInf_if2",
                 model = model,
                 target = target,
                 n_particles = n_particles,
                 cooling_fraction = cooling_fraction,
                 theta = trace_theta,
                 cond_loglik = cond_loglik,
                 ess = ess)
}

##' Parse the 'rw_sd' argument for iterated filtering
##'
##' The 'rw_sd' argument specifies the parameter random-walk proposals
##' for the iterated filtering, with formulas on the form 'parameter ~
##' sd' or 'parameter ~ sd|transform', where 'sd' is the standard
##' deviation of the random walk for the parameter on the estimation
##' scale, and 'transform' optionally selects how the parameter is
##' transformed from the estimation scale to the natural scale. Supply
##' either a single formula or a list (or vector) of formulas,
##' e.g. 'rw_sd = c(beta ~ 0.02|log, gamma ~ 0.1)'. The standard
##' deviation must be a finite numeric > 0, and the transformation
##' must be one of 'identity' (default), 'log' or 'logit'. A parameter
##' may appear at most once, and parameter names must be non-empty.
##' @param rw_sd A formula, a list of formulas, or a vector of
##'     formulas (e.g. from 'c()'), each specifying a parameter random
##'     walk.
##' @return A data.frame with one row per parameter, with columns
##'     'parameter' (character), 'sd' (numeric) and 'transform'
##'     (character: 'identity', 'log' or 'logit'). This is the
##'     'proposals' table consumed by the internal 'if2_gdata' and
##'     'if2_ldata' functions, which trust that the values have been
##'     validated.
##' @noRd
parse_rw_sd <- function(rw_sd) {
    err_str <- "Invalid formula specification for 'rw_sd'."

    if (is.list(rw_sd)) {
        if (length(rw_sd) == 0 ||
            !all(vapply(rw_sd, methods::is, logical(1), "formula"))) {
            stop(err_str, call. = FALSE)
        }
    } else if (!methods::is(rw_sd, "formula")) {
        stop(err_str, call. = FALSE)
    } else {
        rw_sd <- list(rw_sd)
    }

    ## Determine rw_sd for parameters in the model
    rw_sd <- do.call("rbind", lapply(rw_sd, function(x) {
        x <- as.character(x)
        if (!identical(length(x), 3L)) {
            stop(err_str, call. = FALSE)
        }

        ## Determine the parameter from the lhs.
        parameter <- x[2]

        ## Parse the rhs of the formula.
        tokens <- utils::getParseData(parse(text = x[3], keep.source = TRUE))
        tokens <- tokens[tokens$terminal, c("token", "text")]

        if (!identical(tokens$token, "NUM_CONST") &&
            !identical(tokens$token, c("NUM_CONST", "OR", "SYMBOL"))) {
            stop(err_str, call. = FALSE)
        }

        sd <- as.numeric(tokens$text[1])
        if (!is.numeric(sd) ||
            length(sd) != 1L ||
            !is.finite(sd) ||
            sd <= 0) {
            stop("'sd' must be a numeric > 0.",
                 call. = FALSE)
        }

        transform <- "identity"
        if (length(tokens$token) == 3L) {
            if (!(tokens$text[3] %in% c("identity", "log", "logit"))) {
                stop("'rw_sd' transformation must be 'identity', ",
                     "'log' or 'logit'.",
                     call. = FALSE)
            }
            transform <- tokens$text[3]
        }

        data.frame(parameter = parameter,
                   sd = as.numeric(tokens$text[1]),
                   transform = transform)
    }))

    if (any(duplicated(rw_sd$parameter)) ||
        any(nchar(rw_sd$parameter) == 0)) {
        stop("'rw_sd' must have unique, non-empty parameter names.",
             call. = FALSE)
    }

    rw_sd
}

if2_perturb_theta <- function(theta, cooling, sd) {
    for (j in seq_along(sd)) {
        theta[j, ] <- rnorm(n = ncol(theta),
                            mean = theta[j, ],
                            sd = cooling * sd[j])
    }

    theta
}

if2_partrans_to_est <- function(theta, transform) {
    ## Transform values from the natural scale according to the
    ## transform specified in transform.
    for (i in seq_along(transform)) {
        if (transform[i] == "log") {
            if (any(theta[i, ] <= 0)) {
                stop("'theta' values must be > 0 under the 'log' transform.",
                     call. = FALSE)
            }

            theta[i, ] <- log(theta[i, ])
        } else if (transform[i] == "logit") {
            if (any(theta[i, ] <= 0) || any(theta[i, ] >= 1)) {
                stop("'theta' values must be in (0, 1) under the ",
                     "'logit' transform.",
                     call. = FALSE)
            }

            theta[i, ] <- qlogis(theta[i, ])
        }
    }

    theta
}

if2_partrans_from_est <- function(theta, transform) {
    ## Transform values from the estimation scale according to the
    ## transform specified in transform.
    for (i in seq_along(transform)) {
        if (transform[i] == "log") {
            theta[i, ] <- exp(theta[i, ])
        } else if (transform[i] == "logit") {
            theta[i, ] <- plogis(theta[i, ])
        }
    }

    theta
}

if2_check_theta <- function(theta, rw_sd) {
    if (!is.data.frame(theta)) {
        stop("'theta' must be a data.frame.",
             call. = FALSE)
    }

    if (!all(rw_sd$parameter %in% names(theta))) {
        stop("All parameters in 'rw_sd' must be in 'theta'.",
             call. = FALSE)
    }

    theta <- theta[, rw_sd$parameter, drop = FALSE]
    for (i in seq_len(ncol(theta))) {
        if (!is.numeric(theta[, i])) {
            stop("All columns in 'theta' must be numeric.",
                 call. = FALSE)
        }
    }

    theta <- init_data_matrix(theta)
    if (!all(is.finite(theta))) {
        stop("All values in 'theta' must be finite.",
             call. = FALSE)
    }

    if2_partrans_to_est(theta, rw_sd$transform)
}

check_post_perturbation <- function(post_perturbation) {
    if (!is.null(post_perturbation))
        post_perturbation <- match.fun(post_perturbation)
    post_perturbation
}

check_obs_process <- function(obs_process) {
    if (is.function(obs_process))
        return(match.fun(obs_process))
    stop("'obs_process' must be a function.", call. = FALSE)
}

##' Iterated filtering algorithm
##'
##' @param model The model to simulate data from.
##' @param obs_process A function that evaluates the probability
##'     density of the observations given the simulated states. The
##'     first argument passed to the function is the result from a run
##'     of the model for the current time interval: a trajectory with
##'     one replicate per particle for that time-point, see
##'     \code{\link{trajectory,SimInf_model-method}}. The second
##'     argument is a \code{data.frame} containing the rows in
##'     \code{data} for the time-point that the function is called
##'     for. The function must return a numeric vector with one entry
##'     per replicate, containing the log of the density of the
##'     observation. A value of \code{-Inf} is valid and means that
##'     the observation is impossible for that replicate, in which case
##'     the replicate is assigned zero weight. \code{NA}, \code{NaN}
##'     and \code{+Inf} raise an error.
##' @template data-param
##' @param rw_sd A formula, or a list or vector of formulas, that
##'     specifies the parameter random-walk proposals for the iterated
##'     filtering, on the form \code{parameter ~ sd} or
##'     \code{parameter ~ sd|transform}, e.g. \code{rw_sd = c(beta ~
##'     0.02|log, gamma ~ 0.1)}. The \code{sd} is the standard
##'     deviation of the random walk for the parameter on the
##'     estimation scale, and \code{transform} optionally selects how
##'     the parameter is transformed from the estimation scale to the
##'     natural scale: one of \code{identity} (default), \code{log} or
##'     \code{logit}. The standard deviation must be a finite numeric
##'     > 0. A parameter may appear at most once in \code{rw_sd}.
##' @param theta A \code{data.frame} with the initial parameter values
##'     for the particle swarm, with one row per particle and one
##'     column per parameter named in \code{rw_sd} (in any
##'     order). Values are on the natural scale and are transformed
##'     internally according to the \code{transform} specified in
##'     \code{rw_sd}. The number of particles is given by the number
##'     of rows in \code{theta}, which must be at least 2. To start
##'     from a point estimate, replicate the values across the desired
##'     number of particles, e.g.  \code{theta[rep(1, 50), ]}. The
##'     model's own parameter values for these parameters are not
##'     used.
##' @param n_iterations The number of iterations of the iterated
##'     filtering algorithm to perform. Each iteration is a complete
##'     filtering pass over the time series, with the parameter
##'     random-walk intensities drawn down according to the cooling
##'     schedule, so the number of iterations also determines how far
##'     the cooling progresses.
##' @param cooling_fraction A numeric in (0, 1) specifying the cooling
##'     schedule for the parameter random walks, for the parameters in
##'     \code{rw_sd}. The perturbation standard deviations are
##'     multiplied by \code{cooling_fraction^(m/50)} at iteration
##'     \code{m}, so \code{cooling_fraction} is the cooling fraction
##'     after 50 iterations. With the default 0.5, the intensity
##'     halves every 50 iterations. This implements a geometric
##'     cooling schedule.
##' @param init_model An optional function that, if non-\code{NULL},
##'     is called once per particle to set up the initial state of the
##'     model. The function must accept one argument, a
##'     \code{SimInf_model}, and must return a \code{SimInf_model}
##'     object. Only the returned model's \code{u0} and \code{v0}
##'     slots are used, which makes it suitable for specifying, for
##'     example, a stochastic initial state per particle by drawing
##'     \code{u0} or \code{v0} from an initial-state
##'     distribution. Writes to any other slot of the returned model
##'     are discarded.
##' @param post_perturbation An optional function that, if
##'     non-\code{NULL}, is applied on the model after the parameter
##'     values for the coming interval have been perturbed and written
##'     to the model, but before running the simulator. The function
##'     must accept one argument, a \code{SimInf_model}, and must
##'     return a \code{SimInf_model} object, which is then used to
##'     propagate the swarm over the interval. This can be useful to
##'     update, for example, derived quantities in \code{ldata} or
##'     \code{gdata} before running a trajectory with the proposed
##'     parameters, such as recalculating a transmission kernel.
##'     Adjustments made in the callback apply to the current interval
##'     only: the model is rebuilt from its template at the start of
##'     the next interval. Note that the filter records and resamples
##'     the parameter values on the estimation scale (\code{theta}),
##'     so writes to the parameter rows of \code{ldata} or elements of
##'     \code{gdata} that hold perturbed parameters affect the
##'     simulation of the current interval but are not reflected in
##'     the returned parameters, the parameter random walk, or the
##'     iterated-filtering update. Use the \code{transform} mechanism
##'     in \code{rw_sd} to constrain parameters to their support
##'     instead.
##' @template verbose-param
##' @references
##'
##' \Ionides2015
##' @export
## nolint start: brace_linter
setGeneric(
    "if2",
    signature = "model",
    function(model,
             obs_process,
             data,
             rw_sd,
             theta,
             n_iterations,
             cooling_fraction = 0.5,
             init_model = NULL,
             post_perturbation = NULL,
             verbose = FALSE)
        standardGeneric("if2")
)
## nolint end

##' @rdname if2
##' @export
setMethod(
    "if2",
    signature(model = "SimInf_model"),
    function(model,
             obs_process,
             data,
             rw_sd,
             theta,
             n_iterations,
             cooling_fraction,
             init_model,
             post_perturbation,
             verbose) {
        if (isFALSE(identical(dim(model@U_sparse), c(0L, 0L))) ||
            isFALSE(identical(dim(model@V_sparse), c(0L, 0L)))) {
            stop("'if2' cannot run a model with a sparse result matrix.",
                 call. = FALSE)
        }

        if (!identical(model@replicates, 1L)) {
            stop("'if2' must run a model with one replicate.",
                 call. = FALSE)
        }

        rw_sd <- parse_rw_sd(rw_sd)
        pars <- match_target(model, rw_sd)
        rw_sd$pars <- pars$pars
        theta <- if2_check_theta(theta, rw_sd)
        n_particles <- check_n_particles(ncol(theta))
        n_iterations <- check_n_iterations(n_iterations, FALSE)
        cooling_fraction <- check_cooling_fraction(cooling_fraction)
        obs_process <- check_obs_process(obs_process)
        init_model <- check_init_model(init_model)
        post_perturbation <- check_post_perturbation(post_perturbation)
        verbose <- check_verbose(verbose)

        data <- split_data(model, data)
        tspan <- split_tspan(model, data)
        if (pars$target == "ldata") {
            n_events <- length(model@events@event)
            model <- replicate_first_node(model, n_particles, n_events)
        }
        events <- split_events(model@events, tspan[, 2] - 1)

        if2_internal(model = model,
                     events = events,
                     obs_process = obs_process,
                     data = data,
                     rw_sd = rw_sd,
                     theta = theta,
                     target = pars$target,
                     n_particles = n_particles,
                     n_iterations = n_iterations,
                     tspan = tspan,
                     cooling_fraction = cooling_fraction,
                     init_model = init_model,
                     post_perturbation = post_perturbation,
                     verbose = verbose)
    }
)

##' Extract the log-likelihood
##'
##' Extract the estimated log-likelihood from a \code{SimInf_if2}
##' object.
##'
##' @details The log-likelihood is recorded for each iteration of the
##'     iterated filtering, and this method returns the estimate from
##'     the final iteration. Note that iterated filtering estimates
##'     the likelihood of the perturbed model, which is typically
##'     inflated close to the maximum, so the returned value is not
##'     suitable for likelihood-based inference on the focal model. To
##'     obtain a log-likelihood estimate at the parameter values in
##'     the result, run
##'     \code{\link[=pfilter,SimInf_model-method]{pfilter}} on the
##'     model with the estimated parameters.
##'
##' @param object The \code{\linkS4class{SimInf_if2}} object.
##' @return The estimated log-likelihood, returned as a numeric
##'     scalar. Or \code{NA} if the final iteration was degenerate.
##' @seealso \code{\link{if2}} for running iterated filtering and
##'     creating \code{SimInf_if2} objects,
##'     \code{\linkS4class{SimInf_if2}} for the class definition.
##' @export
setMethod(
    "logLik",
    signature(object = "SimInf_if2"),
    function(object) {
        sum(object@cond_loglik[, ncol(object@cond_loglik)], na.rm = TRUE)
    }
)
