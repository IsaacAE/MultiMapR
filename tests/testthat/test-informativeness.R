# Parsimony informativeness of characters, checked against examples and published
# matrices from the literature and against independent implementations
# (phangorn's Fitch parsimony, TreeSearch's minimum/maximum length).

info <- function(...) {
  vals <- c(...)
  df <- data.frame(Species = paste0("t", seq_along(vals)), x = vals, stringsAsFactors = FALSE)
  character_informativeness(df)
}
informative <- function(...) info(...)$informative
steps <- function(...) { r <- info(...); c(m = r$min_steps, g = r$max_steps) }


# 1. Textbook examples ----------------------------------------------------------

test_that("four-taxon site patterns from lecture notes get the stated verdict", {
  # Larget (U. Wisconsin, Genetics/Statistics 629, outline 2): AAAA, AGGG, AAGG
  # Auckland COMPSCI 369 lecture 28: AGCC is uninformative, AACC informative
  skip_on_cran()
  expect_false(informative("A", "A", "A", "A"))
  expect_false(informative("A", "G", "G", "G"))
  expect_true(informative("A", "A", "G", "G"))
  expect_false(informative("A", "G", "C", "C"))
  expect_true(informative("A", "A", "C", "C"))
})

test_that("Scarr's four-taxon worked example (Memorial University) reproduces the steps it states", {
  # https://www.mun.ca/biology/scarr/4900_Parsimony_Analysis.html
  # State of taxa A, B, C, D in positions 2-7 and the steps the page gives on the
  # three possible trees (A+B | C+D, A+C | B+D, A+D | B+C).
  scarr <- list(
    p2 = list(states = c("g", "a", "a", "a"), steps = c(1, 1, 1), informative = FALSE),
    p3 = list(states = c("a", "c", "g", "t"), steps = c(3, 3, 3), informative = FALSE),
    p4 = list(states = c("a", "a", "c", "g"), steps = c(2, 2, 2), informative = FALSE),
    p5 = list(states = c("a", "a", "g", "g"), steps = c(1, 2, 2), informative = TRUE),
    p6 = list(states = c("c", "t", "c", "t"), steps = c(2, 1, 2), informative = TRUE),
    p7 = list(states = c("g", "a", "a", "g"), steps = c(2, 2, 1), informative = TRUE)
  )
  for (nm in names(scarr)) {
    p <- scarr[[nm]]
    s <- steps(p$states)
    expect_identical(informative(p$states), p$informative, label = nm)
    expect_equal(unname(s["m"]), min(p$steps), label = paste(nm, "minimum"))
    expect_equal(unname(s["g"]), max(p$steps), label = paste(nm, "maximum"))
  }
  expect_equal(character_informativeness(data.frame(Species = paste0("t", 1:4), x = "a"))$parsimony_class,
               "constant")        # position 1, invariant
})


# 2. The counting rule, exhaustively --------------------------------------------

test_that("without polymorphisms it is 'two states, each in two taxa or more'", {
  skip_on_cran()
  grid <- expand.grid(rep(list(c("0", "1", "2", "3", "?")), 6), stringsAsFactors = FALSE)
  rule <- apply(grid, 1, function(v) {
    v <- v[v != "?"]
    sum(table(v) >= 2) >= 2
  })
  df <- data.frame(Species = paste0("t", 1:6), t(grid), stringsAsFactors = FALSE)
  got <- character_informativeness(df)$informative
  expect_identical(unname(got), unname(rule))
})


# 3. Exactness with polymorphisms against every possible tree ------------------------

# Fitch parsimony of phangorn (independent implementation) with each polymorphism
# coded as an ambiguity: the character is informative if its length is not the
# same on every tree (Farris 1989: minimum steps m smaller than maximum steps g).
phangorn_lengths <- function(M, trees) {
  tokens <- c("0", "1", "2", "0/1", "0/2", "1/2", "?")
  cm <- rbind(diag(3), c(1, 1, 0), c(1, 0, 1), c(0, 1, 1), c(1, 1, 1))
  dimnames(cm) <- list(c("0", "1", "2", "a", "b", "c", "?"), c("0", "1", "2"))
  code <- c("0" = "0", "1" = "1", "2" = "2", "0/1" = "a", "0/2" = "b", "1/2" = "c", "?" = "?")
  m <- matrix(code[M], nrow = nrow(M), dimnames = list(paste0("t", seq_len(nrow(M))), NULL))
  dat <- phangorn::phyDat(m, type = "USER", levels = c("0", "1", "2"), contrast = cm)
  idx <- attr(dat, "index")
  sapply(trees, function(tr) phangorn::parsimony(tr, dat, method = "fitch", site = "site")[idx])
}

check_against_all_trees <- function(n, M) {
  trees <- phangorn::allTrees(n, rooted = FALSE, tip.label = paste0("t", seq_len(n)))
  len <- phangorn_lengths(M, trees)
  varies <- apply(len, 1, function(r) length(unique(r)) > 1)
  df <- data.frame(Species = paste0("t", seq_len(n)), M, stringsAsFactors = FALSE)
  res <- character_informativeness(df)
  list(res = res, varies = varies, len = len)
}

test_that("m < g matches 'length differs between trees' for every 4-taxon pattern", {
  skip_if_not_installed("phangorn")
  skip_on_cran()
  tokens <- c("0", "1", "2", "0/1", "0/2", "1/2", "?")
  M <- t(as.matrix(expand.grid(rep(list(tokens), 4), stringsAsFactors = FALSE)))
  chk <- check_against_all_trees(4, M)
  expect_identical(unname(chk$res$informative), unname(chk$varies))
  expect_equal(chk$res$min_steps[chk$res$n_scored >= 2], unname(apply(chk$len, 1, min))[chk$res$n_scored >= 2])
})

test_that("m and g match the shortest and longest tree for random 5-taxon patterns", {
  skip_if_not_installed("phangorn")
  skip_on_cran()
  set.seed(2024)
  tokens <- c("0", "1", "2", "0/1", "0/2", "1/2", "?")
  M <- matrix(sample(tokens, 5 * 400, replace = TRUE, prob = c(3, 3, 2, 1, 1, 1, 1)), nrow = 5)
  chk <- check_against_all_trees(5, M)
  expect_identical(unname(chk$res$informative), unname(chk$varies))
  ok <- chk$res$n_scored >= 2
  expect_equal(chk$res$min_steps[ok], unname(apply(chk$len, 1, min))[ok])
  expect_equal(chk$res$max_steps[ok], unname(apply(chk$len, 1, max))[ok])
})

test_that("counting rules for polymorphic taxa are not exact, m < g is", {
  # '1 0 1/2 2 0 0': ignoring the polymorphic taxon says "uninformative" but it is informative
  expect_true(informative("1", "0", "1/2", "2", "0", "0"))
  expect_equal(steps("1", "0", "1/2", "2", "0", "0"), c(m = 2, g = 3))
  # '0 ? 0 0 0/2 0/2': counting the polymorphism for each state says "informative" but it is not
  expect_false(informative("0", "?", "0", "0", "0/2", "0/2"))
})

test_that("every notation of a polymorphism gives the same answer", {
  a <- informative("0", "0", "[01]", "1", "2", "2")
  expect_identical(a, informative("0", "0", "0/1", "1", "2", "2"))
  expect_identical(a, informative("0", "0", "01", "1", "2", "2"))
  expect_identical(a, informative("0", "0", "{0 1}", "1", "2", "2"))
})


# 4. Published matrices -----------------------------------------------------------

test_that("agrees with TreeSearch's minimum and maximum length on published morphological matrices", {
  # TreeSearch::inapplicable.phyData: 30 published matrices (Agnarsson 2004 ...
  # Zhu 2013). Inapplicable tokens are treated as missing, as in MultiMapR's Fitch.
  skip_if_not_installed("TreeSearch")
  skip_if_not_installed("TreeTools")
  skip_on_cran()
  for (nm in c("Longrich2010", "Sansom2010", "Vinther2008", "Wills2012")) {
    x <- TreeSearch::inapplicable.phyData[[nm]]
    m <- TreeTools::PhyDatToMatrix(x)
    m[m == "-"] <- "?"
    df <- data.frame(Species = rownames(m), m, stringsAsFactors = FALSE, check.names = FALSE)
    colnames(df) <- c("Species", paste0("c", seq_len(ncol(m))))
    mine <- character_informativeness(df)
    ts_min <- ts_max <- rep(NA_real_, ncol(m))
    for (i in seq_len(ncol(m))) {
      xi <- TreeTools::MatrixToPhyDat(m[, i, drop = FALSE])
      ts_min[i] <- tryCatch(suppressWarnings(TreeSearch::MinimumLength(xi, compress = FALSE)),
                            error = function(e) NA_real_)
      ts_max[i] <- tryCatch(suppressWarnings(TreeSearch::MaximumLength(xi, compress = FALSE)),
                            error = function(e) NA_real_)
    }
    ok <- !is.na(ts_min) & !is.na(ts_max)
    expect_gt(sum(ok), 0.9 * ncol(m))
    expect_identical(mine$informative[ok], (ts_min < ts_max)[ok], label = nm)
    expect_equal(mine$min_steps[ok], ts_min[ok], label = paste(nm, "min"))
    expect_equal(mine$max_steps[ok], ts_max[ok], label = paste(nm, "max"))
  }
})

test_that("agrees with site-wise Fitch parsimony over trees on a DNA alignment", {
  # ape::woodmouse (15 taxa, 965 sites). A site is informative when its parsimony
  # score is not the same on every tree.
  skip_if_not_installed("phangorn")
  skip_on_cran()
  data(woodmouse, package = "ape")
  phy <- phangorn::as.phyDat(woodmouse)
  m <- as.character(phy)
  m[] <- toupper(m)
  m[!m %in% c("A", "C", "G", "T")] <- "?"
  df <- data.frame(Species = rownames(m), m, stringsAsFactors = FALSE, check.names = FALSE)
  colnames(df) <- c("Species", paste0("s", seq_len(ncol(m))))
  mine <- character_informativeness(df)
  set.seed(1)
  scores <- sapply(1:150, function(i)
    phangorn::parsimony(ape::rtree(length(phy), tip.label = names(phy), br = NULL), phy,
                        method = "fitch", site = "site"))
  varies <- apply(scores, 1, function(r) length(unique(r)) > 1)[attr(phy, "index")]
  expect_identical(mine$informative, unname(varies))
  expect_equal(sum(mine$informative), 22)
})


# 5. Integration ------------------------------------------------------------------

test_that("character_stats carries the parsimony columns", {
  chars <- data.frame(Species = paste0("t", 1:6),
                      const = c(0, 0, 0, 0, 0, 0),
                      auta  = c(0, 0, 0, 0, 0, 1),
                      inf   = c(0, 0, 0, 1, 1, 1),
                      none  = rep("?", 6), stringsAsFactors = FALSE)
  st <- character_stats(chars)
  body <- st[st$character != "TOTAL", ]
  expect_identical(body$parsimony_class, c("constant", "autapomorphic", "informative", "no_data"))
  expect_identical(body$informative, c(FALSE, FALSE, TRUE, FALSE))
  expect_true(is.na(st$informative[st$character == "TOTAL"]))
})
