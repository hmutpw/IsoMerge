test_that("get_tss works correctly", {
  expect_equal(get_tss("+", 100, 500), 100)
  expect_equal(get_tss("-", 100, 500), 500)
})

test_that("get_tes works correctly", {
  expect_equal(get_tes("+", 100, 500), 500)
  expect_equal(get_tes("-", 100, 500), 100)
})

test_that("calc_rep_coord works", {
  expect_equal(calc_rep_coord(c(100, 200, 100), "+", "common"), 100L)
  expect_equal(calc_rep_coord(c(100, 200, 300), "+", "longest", "tss"), 100)
  expect_equal(calc_rep_coord(c(100, 200, 300), "-", "longest", "tss"), 300)
  expect_equal(calc_rep_coord(c(100, 200, 300), "+", "longest", "tes"), 300)
  expect_equal(calc_rep_coord(c(100), "+", "common"), 100)
  expect_equal(calc_rep_coord(integer(0), "+", "common"), NA_integer_)
})

test_that("chr_order sorts correctly", {
  chrs <- c("chr2", "chr1", "chrX", "chrM", "chr10")
  expected_order <- c(2, 1, 4, 5, 3)
  expect_equal(order(chr_order(chrs)), expected_order)
})

test_that("CLASS_DESC has all gffcompare codes", {
  expected <- c("=", "~", "c", "k", "j", "m", "n", "e", "o", "i",
                "p", "x", "s", "y", "r", "u", ".")
  expect_true(all(expected %in% CLASS_DESC$class_code))
})
