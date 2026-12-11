library(logistf)

data(sex2)
category <- rep(c("a", "b", "c", "d"), length.out = nrow(sex2))
for (x in list(category, factor(category, levels = c("c", "a", "d", "b")))) {
  train <- transform(sex2, group = x)
  fit <- logistf(case ~ age + group, data = train, pl = FALSE)
  expected_link <- predict(fit, type = "link", se.fit = TRUE)
  expected_response <- predict(fit, type = "response")

  for (levels in list("b", c("b", "d"))) {
    rows <- rev(which(category %in% levels))
    newdata <- droplevels(train[rows, , drop = FALSE])
    result <- predict(fit, newdata = newdata, type = "link", se.fit = TRUE)
    stopifnot(isTRUE(all.equal(result$fit, unname(expected_link$fit[rows]))),
              isTRUE(all.equal(result$se.fit, expected_link$se.fit[rows])),
              isTRUE(all.equal(predict(fit, newdata, type = "response"),
                               unname(expected_response[rows]))))
  }
}
