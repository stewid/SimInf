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
