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

test_that("wrap_label() leaves short labels, NAs and long words alone", {
  expect_equal(wrap_label(c("ErmB", NA), 40), c("ErmB", NA))
  w <- paste(rep("x", 50), collapse = "")
  expect_equal(wrap_label(w, 40), w)
  expect_equal(wrap_label("aaa bbb ccc", 7), "aaa bbb\nccc")

  # never more than two lines: wider lines instead
  ripp <- paste("ribosomally synthesized and post-translationally modified",
                "peptide antibiotics")
  w <- strsplit(wrap_label(ripp, 40), "\n")[[1]]
  expect_length(w, 2)
  expect_equal(paste(w, collapse = " "), ripp)
  expect_length(strsplit(wrap_label(ripp, 20, max_lines = 3), "\n")[[1]], 3)

  # gives the same lines as strwrap() when breaking at spaces
  mupa <- "Staphylococcus aureus mupA conferring resistance to mupirocin"
  expect_equal(wrap_label(mupa, 40),
               paste(strwrap(mupa, 41), collapse = "\n"))
})

test_that("wrap_label() breaks after semicolons, keeping them", {
  lin <- "d__Bacteria;p__Pseudomonadota;c__Gammaproteobacteria;o__Enterobacterales"
  w <- wrap_label(lin, 40)
  expect_equal(w, "d__Bacteria;p__Pseudomonadota;\nc__Gammaproteobacteria;o__Enterobacterales")
  expect_equal(gsub("\n", "", w), lin)
  # "; " separators: the space is dropped at the break
  expect_equal(wrap_label("aaa; bbb; ccc", 9), "aaa; bbb;\nccc")
  expect_equal(wrap_label("aaa;bbb;ccc", 8), "aaa;bbb;\nccc")
  expect_equal(wrap_label("aaa;bbb;ccc", 7), "aaa;\nbbb;ccc")
})
