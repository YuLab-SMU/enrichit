library(testthat)

## Regression tests for the C++ guards fixed in this round:
##   gsea_multilevel_cpp: sampleSize < 3 / even, all-equal samples, nPermSimple = 0
##   gsea_adaptive_cpp:   nPerm must count real draws (minPerm > maxPerm)
##   rwr_eigen_cpp:       restart / threshold / max_iter validation
## All inputs below are fully specified; expected values follow from the guards.

make_rank <- function(n = 100L, seed = 1L) {
    ids <- sprintf("G%04d", seq_len(n))
    set.seed(seed)
    gl <- sort(setNames(rnorm(n), ids), decreasing = TRUE)
    gl[1:20] <- gl[1:20] + 5
    sort(gl, decreasing = TRUE)
}

call_multilevel <- function(gl, sets, sampleSize, nPermSimple = 200L) {
    enrichit:::gsea_multilevel_cpp(
        geneList = gl,
        gene_sets = sets,
        gene_set_names = names(sets),
        minPerm = 100L,
        maxPerm = 1000L,
        pvalThreshold = 0.1,
        exponent = 1,
        method = "multilevel",
        eps = 0,
        sampleSize = sampleSize,
        seed = 1L,
        nPermSimple = nPermSimple,
        scoreType = "std"
    )
}

test_that("gsea_multilevel_cpp: sampleSize=1 no longer segfaults", {
    gl <- make_rank()
    ids <- names(gl)

    ## The reported reproduction: with sampleSize = 1, resampleGenesets() saw a
    ## single trivially-equal sample, appended no Level, and extend() then
    ## dereferenced levels.back() (R abort). The C++ entry now clamps to 3.
    ## nPermSimple = 5 forces the multilevel refinement even at that size, so
    ## the clamped call must behave exactly like sampleSize = 3 (p < 1); an
    ## unclamped single sample leaves incorrectRuler set and returns p = 1.
    res <- call_multilevel(gl, list(top = ids[1:20]), sampleSize = 1L,
                           nPermSimple = 5L)
    expect_s3_class(res, "data.frame")
    expect_identical(nrow(res), 1L)
    expect_identical(res$ID, "top")
    expect_lt(res$pvalue, 1)

    ## Even sample sizes are normalised to the next odd value as well.
    res2 <- call_multilevel(gl, list(top = ids[1:20]), sampleSize = 2L)
    expect_s3_class(res2, "data.frame")
    expect_identical(nrow(res2), 1L)

    ## A set covering the whole list makes every sampled ES identical, so the
    ## all-equal branch is still exercised after sampleSize is clamped to 3.
    ## It must stop before levels.back(): a NaN p-value, not a crash.
    res3 <- call_multilevel(gl, list(all = ids), sampleSize = 1L)
    expect_s3_class(res3, "data.frame")
    expect_identical(nrow(res3), 1L)
    expect_true(is.na(res3$pvalue))
})

test_that("gsea_adaptive_cpp: nPerm counts real draws when minPerm > maxPerm", {
    gl <- make_rank()
    sets <- list(top = names(gl)[1:10], mid = names(gl)[51:60])

    res <- enrichit:::gsea_adaptive_cpp(
        gl, sets, names(sets),
        minPerm = 5000L, maxPerm = 1000L,
        pvalThreshold = 0.1, exponent = 1, method = "sample", seed = 1L
    )

    expect_setequal(res$GeneSet, names(sets))
    ## Only maxPerm permutations fit in the budget. Adding the full batch to
    ## total_perms unconditionally used to report 5000 for 1000 real draws.
    expect_true(all(res$nPerm >= 1L))
    expect_true(all(res$nPerm <= 1000L))
    expect_identical(as.integer(res$nPerm), rep(1000L, length(sets)))
})

test_that("rwr_eigen_cpp rejects invalid restart, threshold and max_iter", {
    A <- Matrix::sparseMatrix(i = c(1L, 2L, 2L, 3L),
                              j = c(2L, 1L, 3L, 2L),
                              x = c(1, 1, 1, 1), dims = c(3L, 3L))
    v <- c(1, 0, 0)

    ## One guard per assertion: the regexp names the parameter so an error
    ## from a different guard cannot satisfy it.
    expect_error(enrichit:::rwr_eigen_cpp(A, v, 1.5, 1e-8, 100L), "restart")
    expect_error(enrichit:::rwr_eigen_cpp(A, v, -0.5, 1e-8, 100L), "restart")
    expect_error(enrichit:::rwr_eigen_cpp(A, v, 0.5, 0, 100L), "threshold")
    expect_error(enrichit:::rwr_eigen_cpp(A, v, 0.5, -1, 100L), "threshold")
    expect_error(enrichit:::rwr_eigen_cpp(A, v, 0.5, 1e-8, 0L), "max_iter")

    ok <- enrichit:::rwr_eigen_cpp(A, v, 0.5, 1e-8, 100L)
    expect_named(ok, c("score", "iterations"))
    expect_length(ok$score, 3L)
    expect_gte(ok$iterations, 1L)
})

test_that("nPermSimple=0 errors instead of returning an all-NA table", {
    gl <- make_rank()
    sets <- list(top = names(gl)[1:20])

    ## The direct C++ guard names the parameter and the bound.
    expect_error(
        call_multilevel(gl, sets, sampleSize = 101L, nPermSimple = 0L),
        "nPermSimple.*at least 1"
    )

    ## Public entry point: the R layer may guard first, so match on the
    ## parameter name rather than the wording of a specific layer.
    expect_error(
        suppressMessages(suppressWarnings(enrichit::gsea(
            geneList = gl, gene_sets = sets, method = "multilevel",
            nPermSimple = 0, verbose = FALSE
        ))),
        "nPermSimple"
    )
})
