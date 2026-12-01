# Tests for the two-step design selection rule of Zhou et al. (2017). Step 2
# retains the designs whose type I error rate is closest to and not higher than
# the largest attainable value, and step 3 maximizes power within that set.

test_that("selection retains the designs closest to the largest type I error", {
  out <- data.frame(
    typeI = c(0.0500, 0.0980, 0.0985, 0.0900, 0.0999),
    power = c(0.99, 0.80, 0.95, 0.97, 0.70),
    EN_H0 = c(50, 30, 32, 28, 25)
  )
  res <- select_bop2_design(out, t1e_window = 0.002)
  # the window is [0.0979, 0.0999], holding the second, third and fifth rows
  expect_equal(attr(res, "n_in_window"), 3L)
  # among those the greatest power is 0.95
  expect_equal(res$power[1], 0.95)
  expect_equal(res$typeI[1], 0.0985)
  # the design with the highest power overall is not selected
  expect_false(res$power[1] == max(out$power))
})

test_that("ties in power are broken by the expected sample size", {
  out <- data.frame(
    typeI = c(0.0990, 0.0995, 0.0991),
    power = c(0.90, 0.90, 0.90),
    EN_H0 = c(40, 35, 30)
  )
  res <- select_bop2_design(out, t1e_window = 0.002)
  expect_equal(res$EN_H0[1], 30)
  expect_false(is.unsorted(res$EN_H0))
})

test_that("a wider window can only enlarge the retained set", {
  out <- data.frame(
    typeI = c(0.0700, 0.0900, 0.0995),
    power = c(0.99, 0.95, 0.80),
    EN_H0 = c(50, 40, 30)
  )
  narrow <- select_bop2_design(out, t1e_window = 0.002)
  wide <- select_bop2_design(out, t1e_window = 0.05)
  expect_equal(attr(narrow, "n_in_window"), 1L)
  expect_equal(attr(wide, "n_in_window"), 3L)
  expect_true(wide$power[1] >= narrow$power[1])
})

test_that("an empty candidate table is returned unchanged", {
  out <- data.frame(typeI = numeric(0), power = numeric(0), EN_H0 = numeric(0))
  res <- select_bop2_design(out, t1e_window = 0.002)
  expect_equal(nrow(res), 0L)
  expect_identical(names(res), names(out))
})
