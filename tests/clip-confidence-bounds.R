library(logistf)

# Duplicating a separated fit should recover its single-fit profile interval.
data <- data.frame(trt = rep(0:1, each = 35), y = c(rep(1, 11), rep(0, 59)))
profile <- logistf(y ~ trt, data = data)
expected <- unname(c(profile$ci.lower["trt"], profile$ci.upper["trt"]))
fit <- logistf(y ~ trt, data = data, pl = FALSE, dataout = TRUE)
args <- list(obj = list(fit, fit), variable = "trt", data = list(data, data))

fitted_bounds <- do.call(CLIP.confint, args)
lower <- c(-10, -5)
upper <- c(-3, 0)
supplied_bounds <- do.call(CLIP.confint, c(args, list(bound.lo = lower, bound.up = upper)))
stopifnot(abs(fitted_bounds$ci[1, ] - expected) < 1e-3,
          abs(supplied_bounds$ci[1, ] - expected) < 1e-3,
          identical(as.numeric(supplied_bounds$bound.lo), lower),
          identical(as.numeric(supplied_bounds$bound.up), upper))

message <- tryCatch(do.call(CLIP.confint, c(args, list(bound.lo = c(5, 5.01)))),
                    error = conditionMessage)
stopifnot(is.character(message), grepl("lower boundary for the lower confidence limit", message, fixed = TRUE))
