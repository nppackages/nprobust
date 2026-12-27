## covgrid=TRUE should return symmetric covariance matrices whose diagonal
## equals se.us^2 / se.rb^2 at each eval point.

test_that("covgrid diagonal matches squared SEs", {
  fx <- make_fixture(n = 400)
  est <- lprobust(fx$y, fx$x, eval = seq(0.2, 0.8, length.out = 5),
                  covgrid = TRUE)

  expect_equal(dim(est$cov.us), c(5, 5))
  expect_equal(dim(est$cov.rb), c(5, 5))
  expect_true(isSymmetric(est$cov.us))
  expect_true(isSymmetric(est$cov.rb))

  expect_equal(diag(est$cov.us), as.numeric(est$Estimate[, "se.us"]^2),
               tolerance = 1e-10)
  expect_equal(diag(est$cov.rb), as.numeric(est$Estimate[, "se.rb"]^2),
               tolerance = 1e-10)
})

test_that("covgrid scaling is correct for deriv >= 2", {
  ## Previously V.us.i had factorial(deriv)^2 baked in, so
  ## (V.us.i %*% t(V.us.j))[d+1,d+1] picked up factorial(deriv)^4 instead
  ## of factorial(deriv)^2 -- inflating cov entries by factorial(deriv)^2
  ## for deriv >= 2 (factor 4 at deriv=2; 36 at deriv=3).
  fx <- make_fixture(n = 600)
  for (d in c(0, 1, 2, 3)) {
    est <- lprobust(fx$y, fx$x, p = d + 1, deriv = d,
                    eval = c(0.2, 0.5, 0.7), covgrid = TRUE)
    expect_equal(diag(est$cov.us), as.numeric(est$Estimate[, "se.us"]^2),
                 tolerance = 1e-10,
                 label = sprintf("deriv=%d cov.us diag", d))
    expect_equal(diag(est$cov.rb), as.numeric(est$Estimate[, "se.rb"]^2),
                 tolerance = 1e-10,
                 label = sprintf("deriv=%d cov.rb diag", d))
  }
})

test_that("covgrid uses weights and clusters between evaluation points", {
  ## Two equal evaluation points have the same estimate. All entries of the
  ## matrix are then equal to its variance.
  fx <- make_fixture(n = 400)
  w <- rep(c(0, 0.5, 1, 2), 100)
  g <- rep(1:40, 10)
  for (a in list(list(weights = w), list(weights = w, vce = "hc2"),
                 list(cluster = g), list(cluster = g, vce = "cr2"),
                 list(cluster = g, vce = "cr3", weights = w),
                 list(cluster = g, p = 3, deriv = 2))) {
    est <- do.call(lprobust, c(list(fx$y, fx$x, eval = c(0.2, 0.2), h = 0.4,
                                    covgrid = TRUE), a))
    expect_equal(as.vector(est$cov.us), rep(est$Estimate[1, "se.us"]^2, 4),
                 ignore_attr = TRUE, label = paste(names(a), collapse = " "))
    expect_equal(as.vector(est$cov.rb), rep(est$Estimate[1, "se.rb"]^2, 4),
                 ignore_attr = TRUE, label = paste(names(a), collapse = " "))
  }
})

test_that("clusters without data near a point do not contribute to covgrid", {
  fx <- make_fixture(n = 400)
  g <- rep(1:40, each = 10)
  est <- lprobust(fx$y, fx$x, eval = c(-0.7, 0.7), h = 0.2, cluster = g,
                  covgrid = TRUE)
  expect_equal(est$cov.us[1, 2], 0)
  expect_equal(diag(est$cov.rb), as.numeric(est$Estimate[, "se.rb"]^2))
})
