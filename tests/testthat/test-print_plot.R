test_that("print summarizes a single design and returns it invisibly", {
  res <- bop2count(H0 = 0.8, H1 = 0.4, n = c(10, 8, 8), size = 1)
  out <- capture.output(vis <- withVisible(print(res)))
  txt <- paste(out, collapse = "\n")
  expect_match(txt, "Optimal design")
  expect_match(txt, "type I error")
  expect_match(txt, "Boundary")
  expect_false(vis$visible)
  expect_identical(vis$value, res)
})

test_that("print reconstructs a representative boundary for the dropout design", {
  g <- seq(0, 1, length.out = 10)
  resd <- bop2count(H0 = 0.8, H1 = 0.4, n = c(6, 6), size = 1,
                    dropout = 0.2, M = 3, lambda = g, gamma = g)
  txt <- paste(capture.output(print(resd)), collapse = "\n")
  expect_match(txt, "Boundary")
  expect_match(txt, "Dropout")
  expect_match(txt, "single_dropout")
})

test_that("print handles an empty design table", {
  g <- seq(0, 1, length.out = 8)
  suppressWarnings(
    res_none <- bop2count(H0 = 0.8, H1 = 0.4, n = c(10, 8, 8), size = 1,
                          lambda = g, gamma = g, t1e = -1)
  )
  txt <- paste(capture.output(print(res_none)), collapse = "\n")
  expect_match(txt, "No design met")
})

test_that("plot draws without error and returns the object invisibly", {
  res <- bop2count(H0 = 0.8, H1 = 0.4, n = c(10, 8, 8), size = 1)
  g <- seq(0, 1, length.out = 10)
  resd <- bop2count(H0 = 0.8, H1 = 0.4, n = c(6, 6), size = 1,
                    dropout = 0.2, M = 3, lambda = g, gamma = g)
  pdf(NULL)
  on.exit(dev.off())
  expect_s3_class(plot(res), "bop2count")
  expect_s3_class(plot(res, base_size = 1.2, lty = 2, lwd = 3,
                       col = c(futility = "#B2182B")), "bop2count")
  expect_s3_class(plot(res, show_header = FALSE, show_oc = FALSE,
                       show_boundary = FALSE), "bop2count")
  expect_s3_class(plot(resd), "bop2count")
})
