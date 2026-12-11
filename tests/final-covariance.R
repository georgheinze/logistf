library(logistf)

covariance_at <- function(x, beta, weight = rep(1, nrow(x)),
                          offset = rep(0, nrow(x)), tau = 0.5,
                          columns = seq_len(ncol(x))) {
  probability <- as.vector(plogis(x %*% beta + offset))
  variance <- probability * (1 - probability)
  weighted <- x * sqrt(weight * variance)
  hat <- rowSums((weighted %*% solve(crossprod(weighted))) * weighted)
  augmented <- x[, columns, drop = FALSE] * sqrt((weight + 2 * tau * hat) * variance)
  result <- matrix(0, ncol(x), ncol(x))
  result[columns, columns] <- solve(crossprod(augmented))
  result
}

set.seed(139)
n <- 1000
g <- integer(n)
g[sample(n, 8)] <- sample(1:2, 8, replace = TRUE)
cv <- rnorm(n)
y <- rbinom(n, 1, plogis(-2.5 + 0.4 * cv))
y[g > 0] <- 1
rare <- data.frame(y, g, cv)
x <- model.matrix(y ~ g + cv, rare)

for (method in c("NR", "IRLS")) {
  fit <- logistf(y ~ g + cv, rare, pl = FALSE,
                 control = logistf.control(fit = method))
  stopifnot(isTRUE(all.equal(fit$var, covariance_at(x, coef(fit)), tolerance = 1e-10)))
}

rare$weight <- rep(c(1, 2), length.out = n)
rare$offset <- 0.1 * rare$cv
columns <- c(1, 3)
tau <- 0.35
for (method in c("NR", "IRLS")) {
  fit <- logistf(y ~ g + cv + offset(offset), rare, weights = weight, pl = FALSE,
                 control = logistf.control(fit = method),
                 modcontrol = logistf.mod.control(tau = tau, terms.fit = columns))
  expected <- covariance_at(x, coef(fit), rare$weight, rare$offset, tau, columns)
  stopifnot(isTRUE(all.equal(fit$var, expected, tolerance = 1e-10)))
}

# The last allowed trial can trigger an extra half-step before returning beta.
set.seed(404)
predictor <- rnorm(50)
outcome <- rbinom(50, 1, plogis(-0.5 + 3 * predictor))
half_step <- data.frame(outcome, predictor)
fit <- suppressWarnings(logistf(outcome ~ predictor, half_step, pl = FALSE,
                               init = c(-1, -1),
                               control = logistf.control(maxit = 1, maxhs = 1, maxstep = 10)))
x <- model.matrix(outcome ~ predictor, half_step)
stopifnot(isTRUE(all.equal(fit$var, covariance_at(x, coef(fit)), tolerance = 1e-10)))
