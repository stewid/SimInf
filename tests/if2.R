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

library(SimInf)
library(tools)
source("util/check.R")

## Define a tolerance
tol <- 1e-8

## Specify the number of threads to use.
set_num_threads(1)

## For debugging
sessionInfo()

## Check that an invalid rw_sd argument raises an error.
res <- assertError(SimInf:::parse_rw_sd(list()))
check_error(res, "Invalid formula specification for 'rw_sd'.")

res <- assertError(SimInf:::parse_rw_sd(c("beta ~ 1e-4 | log",
                                          gamma ~ 0.04 | logit)))
check_error(res, "Invalid formula specification for 'rw_sd'.")

res <- assertError(SimInf:::parse_rw_sd("beta~ 1e-4 | log"))
check_error(res, "Invalid formula specification for 'rw_sd'.")

res <- assertError(SimInf:::parse_rw_sd(~ .))
check_error(res, "Invalid formula specification for 'rw_sd'.")

res <- assertError(SimInf:::parse_rw_sd(beta ~ .))
check_error(res, "Invalid formula specification for 'rw_sd'.")

res <- assertError(SimInf:::parse_rw_sd(beta ~ 1 + 2))
check_error(res, "Invalid formula specification for 'rw_sd'.")

res <- assertError(SimInf:::parse_rw_sd(beta ~ 0))
check_error(res, "'sd' must be a numeric > 0.")

res <- assertError(SimInf:::parse_rw_sd(beta ~ 0.1 | test))
check_error(res, "'rw_sd' transformation must be 'identity', 'log' or 'logit'.")

res <- assertError(SimInf:::parse_rw_sd(c(beta ~ 0.2 | log,
                                          beta ~ 0.04 | logit)))
check_error(res, "'rw_sd' must have unique, non-empty parameter names.")

## Check that a valid rw_sd argument returns a data.frame.
stopifnot(identical(
    SimInf:::parse_rw_sd(beta ~ 1),
    data.frame(parameter = "beta", sd = 1, transform = "identity")))

## Check that an invalid theta raises an error.
res <- assertError(
    SimInf:::if2_check_theta(
                 theta = c(beta = 1),
                 rw_sd = data.frame(parameter = "beta",
                                    sd = 1,
                                    transform = "identity")))
check_error(res, "'theta' must be a data.frame.")

res <- assertError(
    SimInf:::if2_check_theta(
                 theta = data.frame(beta = 1),
                 rw_sd = data.frame(parameter = c("beta", "gamma"),
                                    sd = c(1, 2),
                                    transform = c("log", "identity"))))
check_error(res, "All parameters in 'rw_sd' must be in 'theta'.")

res <- assertError(
    SimInf:::if2_check_theta(
                 theta = data.frame(beta = c(1, 2),
                                    gamma = c(3, Inf)),
                 rw_sd = data.frame(parameter = c("beta", "gamma"),
                                    sd = c(1, 2),
                                    transform = c("log", "identity"))))
check_error(res, "All values in 'theta' must be finite.")

## Check that a valid rw_sd argument returns a matrix.
m <- SimInf:::if2_check_theta(
                  theta = data.frame(
                      beta = c(1, 2),
                      gamma = c(0.3, 0.4),
                      alpha = c(5, 6)),
                  rw_sd = data.frame(
                      parameter = c("beta", "gamma", "alpha"),
                      sd = c(1, 2, 3),
                      transform = c("log", "logit", "identity")))
stopifnot(is.null(rownames(m)))
stopifnot(identical(colnames(m), c("beta", "gamma", "alpha")))
stopifnot(is.matrix(m))
stopifnot(all(abs(
    as.numeric(m) - c(log(c(1, 2)), qlogis(c(0.3, 0.4)), 5, 6)) < tol))

## Check that an invalid argument to partrans raises an error.
res <- assertError(SimInf:::if2_partrans_to_est(matrix(-1), "log"))
check_error(
    res,
    "'theta' values must be > 0 under the 'log' transform.")

res <- assertError(SimInf:::if2_partrans_to_est(matrix(-1), "logit"))
check_error(
    res,
    "'theta' values must be in (0, 1) under the 'logit' transform.")

res <- assertError(SimInf:::if2_partrans_to_est(matrix(1), "logit"))
check_error(
    res,
    "'theta' values must be in (0, 1) under the 'logit' transform.")

## Check parameter transformation from estimation scale.
m <- SimInf:::if2_partrans_from_est(
                  theta = matrix(
                      data = c(log(c(1, 2)), qlogis(c(0.3, 0.4)), 5, 6),
                      ncol = 3,
                      dimnames = list(NULL, c("beta", "gamma", "alpha"))),
                  transform = c("log", "logit", "identity"))
stopifnot(is.null(rownames(m)))
stopifnot(identical(colnames(m), c("beta", "gamma", "alpha")))
stopifnot(is.matrix(m))
stopifnot(all(abs(
    as.numeric(m) - c(1, 2, 0.3, 0.4, 5, 6)) < tol))
