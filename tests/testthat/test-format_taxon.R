test_that("format_taxon works", {
  expect_equal(format_taxon("Pseudomonas_B"), "*Pseudomonas* B")
})

test_that("format_taxon handles other existing cases", {
  expect_equal(format_taxon("Pseudomonas"), "*Pseudomonas*")
  expect_equal(format_taxon("UAB"), "UAB")
  expect_equal(format_taxon("  Pseudomonas  "), "*Pseudomonas*")
})

test_that("format_taxon handles rank-prefixed strings", {
  expect_equal(format_taxon("f__Pseudomonaceae_B"), "f *Pseudomonaceae* B")
  expect_equal(format_taxon("f__Pseudomonaceae"), "f *Pseudomonaceae*")
  expect_equal(format_taxon("p_Proteobacteria"), "p *Proteobacteria*")
  expect_equal(format_taxon("g___Pseudomonas"), "g *Pseudomonas*")
  expect_equal(format_taxon("o__UAB"), "o UAB")
  expect_equal(
    format_taxon(c("f__Pseudomonaceae_B", "Pseudomonas_B", "UAB")),
    c("f *Pseudomonaceae* B", "*Pseudomonas* B", "UAB")
  )
})

test_that("format_taxon omits the rank letter when it matches `rank`", {
  expect_equal(format_taxon("g__Pseudomonas", rank = "Genus"), "*Pseudomonas*")
  expect_equal(format_taxon("g_Pseudomonas", rank = "g"), "*Pseudomonas*")
  expect_equal(format_taxon("f__Pseudomonaceae_B", rank = "family"),
               "*Pseudomonaceae* B")
  expect_equal(format_taxon("o__UAB", rank = "Order"), "UAB")
  # Non-matching prefixes are kept
  expect_equal(format_taxon("f__Pseudomonaceae", rank = "Genus"),
               "f *Pseudomonaceae*")
  # Strings without a prefix are unaffected
  expect_equal(format_taxon("Pseudomonas_B", rank = "Genus"), "*Pseudomonas* B")
  # rank can be a vector
  expect_equal(
    format_taxon(c("g__Pseudomonas", "f__Pseudomonaceae"),
                 rank = c("Genus", "Genus")),
    c("*Pseudomonas*", "f *Pseudomonaceae*")
  )
  # Default keeps the prefix
  expect_equal(format_taxon("g__Pseudomonas"), "g *Pseudomonas*")
  expect_error(format_taxon(c("a", "b", "c"), rank = c("g", "f")), "rank")
})
