test_that("snake_case handles sylph column names", {
  expect_equal(sylph2lab:::snake_case(c("ANI_5-95_percentile", "Eff_cov",
                                        "Sample_file")),
               c("ani_5_95_percentile", "eff_cov", "sample_file"))
})

test_that("dates are parsed in common forms", {
  d <- sylph2lab:::as_date(c("2025-09-10", "2025/09/10", "09/10/2025",
                             "missing", NA, "2025"))
  expect_equal(d[1:3], rep(as.Date("2025-09-10"), 3))
  expect_true(all(is.na(d[4:6])))
  expect_error(sylph2lab:::as_date(45000), "ambiguous")
})

test_that("clr_rows centres log abundances with a pseudocount", {
  m <- rbind(a = c(10, 90, 0), b = c(50, 50, 0))
  out <- sylph2lab:::clr_rows(m, 1)
  expect_equal(rowSums(out), c(a = 0, b = 0))
  expect_equal(unname(out[1, 1]), log(10) - mean(log(c(10, 90, 1))))
})
