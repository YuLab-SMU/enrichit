library(testthat)
library(enrichit)

## These tests need no OrgDb: the new gene2Symbol path defines its own
## mapping contract, so it belongs here rather than in clusterProfiler.

## as.data.frame.compareClusterResult lives in enrichplot/clusterProfiler;
## register the equivalent locally so the compareCluster branch is reachable.
registerS3method("as.data.frame", "compareClusterResult",
                 function(x, ...) x@compareClusterResult,
                 envir = globalenv())

make_readable_ora <- function() {
    result <- data.frame(
        ID = c("T1", "T2"),
        Description = c("term 1", "term 2"),
        GeneRatio = c("2/3", "1/3"),
        BgRatio = c("2/10", "1/10"),
        pvalue = c(0.01, 0.02),
        qvalue = c(0.02, 0.03),
        geneID = c("1/2", "3"),
        Count = c(2L, 1L),
        stringsAsFactors = FALSE
    )
    rownames(result) <- result$ID
    new("enrichResult",
        result = result,
        pvalueCutoff = 1,
        pAdjustMethod = "BH",
        qvalueCutoff = 1,
        organism = "custom",
        ontology = "TEST",
        gene = c("1", "2", "3"),
        keytype = "ENTREZID",
        universe = as.character(1:10),
        gene2Symbol = character(0),
        geneSets = list(T1 = c("1", "2"), T2 = "3"),
        readable = FALSE,
        termsim = matrix(0, 0, 0),
        method = "ORA",
        dr = list())
}

make_readable_gsea <- function() {
    result <- data.frame(
        ID = c("T1", "T2"),
        Description = c("term 1", "term 2"),
        setSize = c(2L, 2L),
        enrichmentScore = c(0.7, -0.6),
        NES = c(1.8, -1.5),
        pvalue = c(0.01, 0.03),
        p.adjust = c(0.02, 0.03),
        qvalue = c(0.02, 0.03),
        rank = c(2L, 5L),
        leading_edge = c("tags=100%", "tags=100%"),
        core_enrichment = c("1/2", "4/5"),
        stringsAsFactors = FALSE
    )
    rownames(result) <- result$ID
    new("gseaResult",
        result = result,
        organism = "custom",
        setType = "TEST",
        geneSets = list(T1 = c("1", "2"), T2 = c("4", "5")),
        geneList = c(`1` = 3, `2` = 2, `3` = 1, `4` = -2, `5` = -3),
        keytype = "ENTREZID",
        permScores = matrix(0, 0, 0),
        params = list(pvalueCutoff = 1, pAdjustMethod = "BH"),
        gene2Symbol = character(0),
        readable = FALSE,
        termsim = matrix(0, 0, 0),
        method = "GSEA",
        dr = list())
}

make_readable_compare <- function() {
    result <- data.frame(
        Cluster = factor(c("A", "A", "B"), levels = c("A", "B")),
        ID = c("T1", "T2", "T1"),
        Description = c("term 1", "term 2", "term 1"),
        geneID = c("1/2", "3", "1/3"),
        qvalue = c(0.02, 0.03, 0.02),
        Count = c(2L, 1L, 2L),
        stringsAsFactors = FALSE
    )
    new("compareClusterResult",
        compareClusterResult = result,
        geneClusters = list(A = c("1", "2", "3"), B = c("1", "3")),
        fun = "enricher",
        gene2Symbol = character(0),
        keytype = "ENTREZID",
        readable = FALSE,
        .call = quote(compareCluster()),
        termsim = matrix(0, 0, 0),
        method = "",
        dr = list(),
        organism = "custom")
}

test_that("gene2Symbol data.frame converts IDs without an OrgDb", {
    x <- setReadable(make_readable_ora(), gene2Symbol = data.frame(
        GeneID = c("1", "2", "3"),
        NAME = c("A", "B", "C")
    ))

    expect_equal(x@result$geneID, c("A/B", "C"))
    expect_equal(x@gene2Symbol, c(`1` = "A", `2` = "B", `3` = "C"))
    expect_true(x@readable)
    expect_equal(x@keytype, "ENTREZID")
})

test_that("gene2Symbol accepts a two-column frame or a named vector", {
    df <- data.frame(id = c("1", "2", "3"), symbol = c("A", "B", "C"))
    expect_equal(setReadable(make_readable_ora(), gene2Symbol = df)@result$geneID,
                 c("A/B", "C"))

    gn <- c(`1` = "A", `2` = "B", `3` = "C")
    expect_equal(setReadable(make_readable_ora(), gene2Symbol = gn)@result$geneID,
                 c("A/B", "C"))
})

test_that("GeneID/NAME columns are used even when they are not first", {
    df <- data.frame(
        note = rep("x", 3),
        NAME = c("A", "B", "C"),
        GeneID = c("1", "2", "3")
    )

    expect_equal(setReadable(make_readable_ora(), gene2Symbol = df)@result$geneID,
                 c("A/B", "C"))
})

test_that("unmapped IDs stay unchanged and NA mapping rows are ignored", {
    x <- setReadable(make_readable_ora(), gene2Symbol = data.frame(
        id = c("1", "2", NA, "4"),
        symbol = c("A", NA, "N", "D")
    ))

    expect_equal(x@result$geneID, c("A/2", "3"))
    expect_equal(unname(x@gene2Symbol[["2"]]), "2")
})

test_that("duplicate gene IDs keep the first mapping", {
    x <- setReadable(make_readable_ora(), gene2Symbol = data.frame(
        GeneID = c("1", "1", "2", "3"),
        NAME = c("A", "FIRST", "B", "C")
    ))

    expect_equal(x@result$geneID, c("A/B", "C"))
})

test_that("gene2Symbol works for compareClusterResult (enrichplot#275)", {
    x <- setReadable(make_readable_compare(), gene2Symbol = data.frame(
        GeneID = c("1", "2", "3"),
        NAME = c("A", "B", "C")
    ))

    expect_equal(x@compareClusterResult$geneID, c("A/B", "C", "A/C"))
    expect_true(x@readable)
})

test_that("gene2Symbol works for gseaResult core_enrichment", {
    x <- setReadable(make_readable_gsea(), gene2Symbol = c(
        `1` = "A", `2` = "B", `3` = "C", `4` = "D", `5` = "E"
    ))

    expect_equal(x@result$core_enrichment, c("A/B", "D/E"))
})

test_that("custom mapping tolerates an UNKNOWN keytype", {
    x <- make_readable_ora()
    x@keytype <- "UNKNOWN"

    y <- setReadable(x, gene2Symbol = c(`1` = "A", `2` = "B", `3` = "C"))
    expect_equal(y@keytype, "UNKNOWN")
    expect_equal(y@result$geneID, c("A/B", "C"))
})

test_that("gene2Symbol validates its inputs", {
    expect_error(setReadable(make_readable_ora()), "provide 'OrgDb' or 'gene2Symbol'")
    expect_error(setReadable(make_readable_ora(), gene2Symbol = c("A", "B")),
                 "must be named by gene ID")
    expect_error(setReadable(make_readable_ora(),
                             gene2Symbol = data.frame(id = "1")),
                 "at least two columns")
    expect_error(setReadable(make_readable_ora(), gene2Symbol = list(`1` = "A")),
                 "must be a named character vector or a data.frame")
    expect_error(setReadable(make_readable_ora(), OrgDb = "org.Hs.eg.db",
                             gene2Symbol = c(`1` = "A")),
                 "not both")
})
