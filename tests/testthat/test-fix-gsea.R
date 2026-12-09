## Regression tests for the five GSEA/DSEA fixes reviewed on 2026-12-09.
## Each issue gets one focused test. Expected values are hand-computed from the
## input (or from a structural property of the input), never from the output of
## the function under test.

library(testthat)

## ---- #1: logcpm size factors must be on the linear scale --------------------

test_that("#1: .dsea_sizefactors() returns median-of-ratios on the linear scale", {
    ## Fully specified input. s5 is doubled in every row, so each row's log
    ## values sum to 14 ln2 and the row mean is 14 ln2/5 = 2.8 ln2. For s1-s4
    ## the median log-ratio is 3 ln2 - 2.8 ln2 = ln2/5, giving sf = 2^(1/5).
    ## For s5 four rows give 4 ln2 - 2.8 ln2 = 6 ln2/5 and one gives
    ## 2 ln2 - 2.8 ln2 = -4 ln2/5, so its median is 6 ln2/5 and sf = 2^(6/5).
    cnt <- matrix(c(2, 8, 8, 8, 16,
                    8, 2, 8, 8, 16,
                    8, 8, 2, 8, 16,
                    8, 8, 8, 2, 16,
                    8, 8, 8, 8, 4),
                  nrow = 5, byrow = TRUE,
                  dimnames = list(paste0("g", 1:5), paste0("s", 1:5)))

    sf <- enrichit:::.dsea_sizefactors(cnt)
    expected <- c(rep(2^(1/5), 4), 2^(6/5))

    expect_equal(unname(sf), expected, tolerance = 1e-10)
    ## s1 and s2 have identical library sizes (34) -> identical size factors,
    ## while s5 (library size 68) gets a different one
    expect_equal(unname(sf[["s1"]]), unname(sf[["s2"]]))
    expect_gt(sf[["s5"]], sf[["s1"]])

    ## A second fully specified matrix where every row has one 2 and four 8s
    ## (rotated across samples): the row mean is 13 ln2/5 and every median
    ## log-ratio is 2 ln2/5, so every size factor is 2^(2/5) ~ 1.32.
    balanced <- matrix(c(2, 8, 8, 8, 8,
                         8, 2, 8, 8, 8,
                         8, 8, 2, 8, 8,
                         8, 8, 8, 2, 8,
                         8, 8, 8, 8, 2),
                       nrow = 5, byrow = TRUE,
                       dimnames = list(paste0("g", 1:5), paste0("s", 1:5)))
    sf2 <- enrichit:::.dsea_sizefactors(balanced)
    expect_equal(unname(sf2), rep(2^(2/5), 5), tolerance = 1e-10)
    expect_true(all(abs(sf2 - 1) < 0.5))
})

## ---- #2: logcpm scoring must not require DESeq2 ----------------------------

test_that("#2: dsea_scores(transform = 'logcpm') works without DESeq2", {
    set.seed(2)
    G <- 300L; n <- 6L
    mu <- 2^runif(G, 3, 8)
    cnt <- matrix(rnbinom(G * n, mu = rep(mu, n), size = 20), G, n,
                  dimnames = list(paste0("g", 1:G), paste0("s", 1:n)))
    sets <- list(A = paste0("g", 1:50))

    ## requireNamespace lives in base, not in the enrichit namespace, so mock it
    ## there. This simulates DESeq2 being absent without uninstalling it.
    sc <- with_mocked_bindings(
        dsea_scores(cnt, sets, transform = "logcpm"),
        requireNamespace = function(package, ...) FALSE,
        .package = "base"
    )

    expect_s3_class(sc, "DseaScores")
    expect_identical(dim(sc$scores), c(1L, n))
    expect_true(all(is.finite(sc$scores)))
    ## the metadata no longer insists on a DESeq2 version
    expect_true(is.na(sc$meta$vst_version))
})

## ---- #3: @geneList must match the rank column under weight -----------------

test_that("#3: gsea_gson() stores the actually-ranked vector under weight", {
    skip_if_not_installed("gson")

    ## G1 is LAST in the caller's vector (value 1) but is weighted to the top.
    ## The single-member set makes the reported rank and the first core gene
    ## the same gene, so the assertion is unambiguous.
    gl <- c(G1 = 1, setNames(80:2, paste0("G", 2:80)))
    gl <- sort(gl, decreasing = TRUE)
    w <- setNames(rep(1, 80), paste0("G", 1:80))
    w[["G1"]] <- 200

    g <- gson::gson(
        gsid2gene = data.frame(gsid = "One", gene = "G1"),
        gsid2name = data.frame(gsid = "One", name = "One")
    )
    res <- suppressWarnings(suppressMessages(gsea_gson(
        gl, g, weight = w, method = "sample", nPerm = 100,
        pvalueCutoff = 1, minGSSize = 1, maxGSSize = 100,
        seed = 1, verbose = FALSE
    )))

    expect_s4_class(res, "gseaResult")
    rank <- res@result$rank[[1]]
    core <- strsplit(res@result$core_enrichment[[1]], "/")[[1]]
    expect_identical(names(res@geneList)[rank], core[[1]])

    ## and the whole stored vector is the post-weight ranking, not the caller's
    expected_names <- names(sort(gl * w[names(gl)], decreasing = TRUE))
    expect_identical(names(res@geneList), expected_names)
})

## ---- #4: the NA-p-value warning must not name a nonexistent argument -------

test_that("#4: the NA-p-value warning does not advise reportNA in gsea()", {
    gl <- setNames(c(seq(50, 1), seq(0, -49)), paste0("G", 1:100))
    sets <- list(A = paste0("G", 1:20))

    ## A degenerate null is hard to reach with real permutations, so mock the
    ## engine to return one NA p-value and capture the warning verbatim.
    fake <- function(...) data.frame(
        ID = "A", enrichmentScore = 0.5, NES = NA_real_,
        pvalue = NA_real_, log2err = NA_real_, setSize = 20L,
        rank = 1L, leading_edge = "tags=100%, list=1%, signal=99%",
        core_enrichment = "G1/G2"
    )
    warns <- with_mocked_bindings(
        capture_warnings(gsea(gl, sets, method = "multilevel",
                              nPermSimple = 20, seed = 1, verbose = FALSE)),
        gsea_multilevel_cpp = fake,
        .package = "enrichit"
    )

    expect_true(any(grepl("P-values were not calculated properly", warns)))
    expect_false(any(grepl("reportNA", warns)))
})

## ---- #5: nPerm must be validated at entry ----------------------------------

test_that("#5: gsea() rejects non-integer and out-of-range nPerm", {
    gl <- setNames(seq(60, 1), paste0("G", 1:60))
    sets <- list(A = paste0("G", 1:20))

    ## list(), not c(): a mixed vector would be coerced to character and every
    ## case would exercise only the type branch.
    for (bad in list(0, -1, 2.5, NA_integer_, Inf, "100")) {
        expect_error(
            gsea(gl, sets, nPerm = bad, method = "sample", verbose = FALSE),
            "nPerm` must be a single positive integer",
            fixed = TRUE
        )
    }

    ## the smallest valid value still runs
    expect_s3_class(
        suppressWarnings(gsea(gl, sets, nPerm = 1, method = "sample",
                              seed = 1, verbose = FALSE)),
        "data.frame"
    )
})

## ---- coverage: the documented rlog branch of dsea_scores() -----------------

test_that("dsea_scores(transform = 'rlog') works on bare counts matrices", {
    skip_if_not_installed("DESeq2")

    set.seed(99)
    G <- 400L; n <- 6L
    cnt <- matrix(rnbinom(G * n, mu = rep(2^runif(G, 4, 7), n), size = 20), G, n,
                  dimnames = list(paste0("g", 1:G), paste0("s", 1:n)))
    sets <- list(A = paste0("g", 1:60), B = paste0("g", 100:180))

    sc <- suppressMessages(dsea_scores(cnt, sets, transform = "rlog"))

    expect_s3_class(sc, "DseaScores")
    expect_identical(dim(sc$scores), c(2L, n))
    expect_identical(sc$meta$transform, "rlog")
    expect_true(all(is.finite(sc$scores)))
})
