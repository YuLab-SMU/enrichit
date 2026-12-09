library(testthat)

## Regression tests for the seven ORA / converter fixes. Each test is
## deliberately structural or hand-computable from the declared inputs; none
## depends on a timing measurement or on a value read back from the code it
## checks.

## ---- issue 1: zScore NaN when a set spans the whole universe -------------
test_that("issue 1: zScore is NA, not NaN, when a gene set equals the universe", {
    skip_if_not_installed("gson")
    gsid2gene <- data.frame(
        gsid = rep("all", 5), gene = paste0("g", 1:5), stringsAsFactors = FALSE
    )
    gson_obj <- gson::gson(
        gsid2gene = gsid2gene,
        gsid2name = data.frame(gsid = "all", name = "All genes", stringsAsFactors = FALSE),
        species = "test", gsname = "test", version = "test",
        accessed_date = as.character(Sys.Date()), keytype = "UNKNOWN"
    )
    ## query == universe == set, so n = N, M = N, sigma = 0 and k - mu = 0:
    ## the unguarded (k - mu)/sqrt(sigma) is 0/0 = NaN.
    res <- suppressWarnings(suppressMessages(ora_gson(
        gene = paste0("g", 1:5), pvalueCutoff = 1,
        universe = paste0("g", 1:5), minGSSize = 1, maxGSSize = 10,
        qvalueCutoff = 1, gson = gson_obj
    )))
    expect_s4_class(res, "enrichResult")
    z <- res@result$zScore
    expect_length(z, 1L)
    expect_true(is.na(z))          # NA and NaN both satisfy is.na()
    expect_false(any(is.nan(z)))   # ... so explicitly rule out NaN
})

## ---- issue 2: all-non-positive weights silently became unweighted --------
test_that("issue 2: all-zero weights are rejected, not silently unweighted", {
    skip_if_not_installed("BiasedUrn")
    genes <- paste0("g", 1:20)
    de <- genes[1:3]
    gene_sets <- list(P = genes[1:6])

    ## the same call with a valid weight vector does run, so BiasedUrn is
    ## really exercised by the error case below
    good <- stats::setNames(rep(1, length(genes)), genes)
    expect_true(is.data.frame(suppressWarnings(
        ora(de, gene_sets, genes, weight = good)
    )))

    zero_weights <- stats::setNames(rep(0, length(genes)), genes)
    ## "finite positive" pins the new guard; the old code only warned about
    ## "strictly positive" and returned unweighted p-values without erroring.
    expect_error(
        ora(de, gene_sets, genes, weight = zero_weights),
        "finite positive"
    )
})

## ---- issue 3: BgRatio/RichFactor with diverging IDs ----------------------
test_that("issue 3: BgRatio/RichFactor are NA when IDs diverge from geneSets names", {
    df <- data.frame(
        ID = c("T1", "T1"),
        pvalue = c(0.01, 0.02),
        geneID = c("g1/g2", "g3/g4"),
        stringsAsFactors = FALSE
    )
    geneSets <- list(T1 = c("g1", "g2", "g3", "g4"))
    x <- suppressWarnings(suppressMessages(as_enrichResult(
        df, geneSets = geneSets, gene = c("g1", "g2", "g3", "g4")
    )))

    ## .finalize_ids() renames the duplicate ID to T1.1, but the gene set is
    ## still named T1: the unmatched row used to get "0/4" and RichFactor Inf.
    expect_identical(x@result$ID, c("T1", "T1.1"))
    expect_identical(x@result$BgRatio, c("4/4", NA_character_))
    expect_identical(x@result$RichFactor, c(0.5, NA_real_))
    expect_false(any(is.infinite(x@result$RichFactor)))
})

## ---- issue 4: weighted ORA must preserve the odds numerically ------------
test_that("issue 4: weighted ORA agrees with a direct odds computation", {
    skip_if_not_installed("BiasedUrn")
    genes <- paste0("g", 1:10)
    de <- genes[1:3]
    gene_sets <- list(P = genes[1:5])
    w <- stats::setNames(as.numeric(1:10), genes)

    got <- ora(de, gene_sets, genes, weight = w)$pvalue

    ## spec: odds = mean(in-set weight) / mean(out-of-set weight), worked out
    ## from the declared inputs only (sum_in = 15, sum_out = 40, odds = 3/8).
    in_set <- genes[1:5]
    out_set <- setdiff(genes, in_set)
    expect_equal(mean(w[in_set]), 3)
    expect_equal(mean(w[out_set]), 8)
    odds <- mean(w[in_set]) / mean(w[out_set])
    reference <- 1 - BiasedUrn::pWNCHypergeo(
        length(de) - 1, length(in_set), length(out_set), length(de), odds
    )
    expect_equal(got, reference, tolerance = 1e-12)
})

## ---- issue 5: qvalueCutoff = 1 must not warn about NA bypass --------------
mk_qvalue_result <- function(qvalue, qvalueCutoff) {
    rd <- data.frame(
        ID = c("A", "B", "C"),
        Description = c("a", "b", "c"),
        GeneRatio = c("2/3", "1/3", "1/3"),
        BgRatio = c("2/10", "4/10", "4/10"),
        RichFactor = c(1, 0.25, 0.25),
        FoldEnrichment = c(5, 1.25, 1.25),
        pvalue = c(0.001, 0.02, 0.03),
        p.adjust = c(0.002, 0.03, 0.03),
        qvalue = qvalue,
        geneID = c("G1/G2", "G3", "G4"),
        Count = c(2L, 1L, 1L),
        stringsAsFactors = FALSE
    )
    rownames(rd) <- rd$ID
    methods::new(
        "enrichResult", result = rd, pvalueCutoff = 1,
        pAdjustMethod = "BH", qvalueCutoff = qvalueCutoff,
        organism = "human", ontology = "TEST",
        gene = c("G1", "G2", "G3", "G4"), keytype = "SYMBOL",
        universe = paste0("G", LETTERS[1:10]),
        gene2Symbol = character(),
        geneSets = list(A = c("G1", "G2"), B = "G3", C = "G4"),
        readable = FALSE, termsim = matrix(0, 0, 0),
        method = "ORA", dr = list()
    )
}

test_that("issue 5: qvalueCutoff = 1 does not warn about NA qvalues", {
    warnings <- capture_warnings(
        res <- get_enriched(mk_qvalue_result(c(0.002, 0.03, NA), qvalueCutoff = 1))
    )
    expect_identical(nrow(res@result), 3L)
    expect_length(warnings, 0L)

    ## with a real cutoff the same partial-NA column must still warn, so the
    ## fix is a guard and not a removal of the diagnostic
    warns2 <- capture_warnings(
        get_enriched(mk_qvalue_result(c(0.002, 0.03, NA), qvalueCutoff = 0.02))
    )
    expect_true(any(grepl("bypass qvalueCutoff", warns2, fixed = TRUE)))
})

## ---- issue 6: check_gene_id must not consume the caller's RNG ------------
test_that("issue 6: a failed ora_gson leaves .Random.seed untouched", {
    skip_if_not_installed("gson")
    gsid2gene <- data.frame(
        gsid = rep("s1", 20), gene = paste0("a", 1:20), stringsAsFactors = FALSE
    )
    gson_obj <- gson::gson(
        gsid2gene = gsid2gene,
        gsid2name = data.frame(gsid = "s1", name = "S1", stringsAsFactors = FALSE),
        species = "test", gsname = "test", version = "test",
        accessed_date = as.character(Sys.Date()), keytype = "UNKNOWN"
    )

    ## keep the global RNG state as we found it
    old_seed <- if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
        get(".Random.seed", envir = .GlobalEnv)
    } else {
        NULL
    }
    on.exit({
        if (is.null(old_seed)) {
            if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
                rm(".Random.seed", envir = .GlobalEnv)
            }
        } else {
            assign(".Random.seed", old_seed, envir = .GlobalEnv)
        }
    }, add = TRUE)

    set.seed(20261209)
    before <- .Random.seed
    res <- suppressMessages(ora_gson(
        gene = c("no-such-gene", "neither"), pvalueCutoff = 1, gson = gson_obj
    ))
    expect_null(res)
    ## expect_true(identical()) rather than expect_identical(): the latter's
    ## numeric diff formatter overflows on differing integer seeds and hides
    ## the real assertion behind a formatting error.
    expect_true(identical(.Random.seed, before))
})

## ---- issue 7: show() params + no unexported internal for normal results --
test_that("issue 7: converted gseaResult show() prints params; normal ORA show() avoids the citation internal", {
    ## (a) as_gseaResult must populate the three keys show.gseaResult reads
    stats <- c(g1 = 3, g2 = 2, g3 = 1, g4 = -1, g5 = -2)
    df <- data.frame(
        ID = "P1", ES = 0.6, pvalue = 0.01,
        core_enrichment = "g1/g2", stringsAsFactors = FALSE
    )
    gsea <- suppressWarnings(suppressMessages(as_gseaResult(
        df, geneList = stats, geneSets = list(P1 = c("g1", "g2", "g3"))
    )))
    out <- capture.output(suppressMessages(suppressWarnings(show(gsea))))
    expect_true(any(grepl("^#\\.\\.\\.nPerm[[:space:]]+[0-9]+", out)))
    adjust <- grep("pvalues adjusted by", out, value = TRUE)
    expect_length(adjust, 1L)
    expect_match(adjust, "pvalues adjusted by 'BH' with cutoff < 1", fixed = TRUE)

    ## (b) a normal ORA result has no citation: show() must return before
    ## touching yulab.utils:::ref_knownledge, so a mocked internal that
    ## throws must never be reached.
    rd <- data.frame(
        ID = "T1", Description = "term one", GeneRatio = "2/3",
        BgRatio = "2/10", pvalue = 0.01, p.adjust = 0.02, qvalue = 0.015,
        geneID = "G1/G2", Count = 2L, stringsAsFactors = FALSE
    )
    rownames(rd) <- "T1"
    ora_obj <- methods::new(
        "enrichResult", result = rd, pvalueCutoff = 1,
        pAdjustMethod = "BH", qvalueCutoff = 1,
        organism = "human", ontology = "BP",
        gene = c("G1", "G2", "G3"), keytype = "SYMBOL",
        universe = paste0("G", 1:10), gene2Symbol = character(),
        geneSets = list(T1 = c("G1", "G2")), readable = FALSE,
        termsim = matrix(0, 0, 0), method = "ORA", dr = list()
    )
    expect_no_error(with_mocked_bindings(
        capture.output(suppressMessages(suppressWarnings(show(ora_obj)))),
        ref_knownledge = function(...) stop("citation internal was called"),
        .package = "yulab.utils"
    ))
})
