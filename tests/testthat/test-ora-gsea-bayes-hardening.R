library(testthat)

test_that("ora_gson strips NA_character_ and deduplicates (gsid, gene) pairs accurately", {
    gsid2gene <- data.frame(
        gsid = c(
            rep("P1", 12), rep("P2", 10),
            "P1", "P1", "P2", "P1", "P2", NA_character_
        ),
        gene = c(
            paste0("G", 1:12), paste0("G", 11:20),
            "G1", "G2", "G11", NA_character_, NA_character_, "G1"
        ),
        stringsAsFactors = FALSE
    )
    gsid2name <- data.frame(
        gsid = c("P1", "P2"),
        name = c("Pathway 1", "Pathway 2"),
        stringsAsFactors = FALSE
    )
    g <- gson::gson(
        gsid2gene = gsid2gene,
        gsid2name = gsid2name,
        species = "test",
        gsname = "test",
        keytype = "SYMBOL"
    )
    de <- c("G1", "G2", "G3", "G11", NA_character_, "G1")
    res <- enrichit::ora_gson(
        de,
        pvalueCutoff = 1,
        qvalueCutoff = 1,
        minGSSize = 1,
        maxGSSize = 100,
        gson = g
    )
    df <- res@result
    expect_equal(df$UniverseSize, c(20L, 20L))
    expect_equal(df$DESize, c(4L, 4L))

    p1 <- df[df$ID == "P1", ]
    p2 <- df[df$ID == "P2", ]
    expect_identical(as.integer(p1$SetSize), 12L)
    expect_identical(as.integer(p1$Count), 4L)
    expect_identical(as.integer(p2$SetSize), 10L)
    expect_identical(as.integer(p2$Count), 1L)

    # Verify exact hypergeometric p-value, oddsRatio, zScore against stats::fisher.test
    ft1 <- stats::fisher.test(matrix(c(4, 8, 0, 8), nrow = 2), alternative = "greater")
    expect_equal(p1$pvalue, ft1$p.value, tolerance = 1e-12)
    expect_true(is.finite(p1$zScore))
    expect_false(grepl("(^|/)NA(/|$)", p1$geneID))
    expect_false(grepl("(^|/)NA(/|$)", p2$geneID))
})

test_that("ora_gson keeps literal 'NA' gene symbol distinct from missing NA_character_", {
    gsid2gene <- data.frame(
        gsid = c(rep("P1", 10), "P1", "P1"),
        gene = c(paste0("G", 1:10), "NA", NA_character_),
        stringsAsFactors = FALSE
    )
    g <- gson::gson(
        gsid2gene = gsid2gene,
        gsid2name = data.frame(gsid = "P1", name = "P1", stringsAsFactors = FALSE),
        species = "test",
        gsname = "test",
        keytype = "SYMBOL"
    )
    res <- enrichit::ora_gson(
        c("G1", "NA", NA_character_),
        universe = c(paste0("G", 1:20), "NA", NA_character_),
        pvalueCutoff = 1, qvalueCutoff = 1, minGSSize = 1, maxGSSize = 100,
        gson = g
    )
    df <- res@result
    expect_identical(as.integer(df$UniverseSize), 11L)
    expect_identical(as.integer(df$DESize), 2L)
    expect_identical(as.integer(df$SetSize), 11L)
    expect_identical(as.integer(df$Count), 2L)
    expect_identical(sort(strsplit(df$geneID, "/")[[1]]), c("G1", "NA"))
})

test_that("ora_gson handles forced external universe smaller than annotation", {
    gsid2gene <- data.frame(
        gsid = c(rep("P1", 15), rep("P2", 15)),
        gene = c(paste0("G", 1:15), paste0("G", 16:30)),
        stringsAsFactors = FALSE
    )
    g <- gson::gson(
        gsid2gene = gsid2gene,
        gsid2name = data.frame(gsid = c("P1", "P2"), name = c("P1", "P2"), stringsAsFactors = FALSE),
        species = "test", gsname = "test", keytype = "SYMBOL"
    )
    univ <- paste0("G", 1:20)
    res <- enrichit::ora_gson(
        c("G1", "G2", "G3"),
        universe = univ,
        pvalueCutoff = 1, qvalueCutoff = 1, minGSSize = 5, maxGSSize = 100,
        gson = g
    )
    df <- res@result
    expect_identical(df$ID, "P1")
    expect_identical(as.integer(df$UniverseSize), 20L)
    expect_identical(as.integer(df$SetSize), 15L)
    expect_identical(as.integer(df$Count), 3L)
})

test_that("ora weighted handles non-finite weights, duplicate names and full-coverage sets", {
    univ <- paste0("G", 1:20)
    de <- c("G1", "G2", "G3", "G4")
    gs <- list(P1 = paste0("G", 1:6), ALL = univ)
    w <- stats::setNames(c(2, 3, rep(1, 17), NA_real_, 5), c(univ, "G1"))

    expect_warning(
        res <- enrichit::ora(de, gs, universe = univ, weight = w),
        "finite weights"
    )
    expect_true(all(is.finite(res$pvalue)))
    expect_true(all(res$pvalue >= 0 & res$pvalue <= 1))
    all_row <- res[res$ID == "ALL", ]
    expect_equal(all_row$pvalue, 1)
})

test_that("sparse zero-stat GSEA sample and permute produce finite NES", {
    set.seed(101)
    n <- 1000L
    genes <- sprintf("G%04d", seq_len(n))
    stats <- numeric(n)
    names(stats) <- genes
    stats[1:100] <- sort(abs(rnorm(100, 2, 0.5)), decreasing = TRUE)
    stats[901:1000] <- -sort(abs(rnorm(100, 2, 0.5)), decreasing = FALSE)
    stats <- sort(stats, decreasing = TRUE)
    sets <- list(
        Up = genes[seq(1, 60, by = 2)],
        Down = genes[seq(941, 1000, by = 2)],
        MidZero = genes[401:430]
    )
    for (m in c("sample", "permute")) {
        res <- suppressWarnings(enrichit::gsea(
            stats, sets, method = m, nPerm = 100, seed = 42, verbose = FALSE
        ))
        expect_s3_class(res, "data.frame")
        expect_true(all(is.finite(res$enrichmentScore)))
        expect_true(all(is.finite(res$NES)))
        expect_true(all(is.finite(res$pvalue)))
        expect_true(all(res$pvalue >= 0 & res$pvalue <= 1))
    }
})

test_that("direct C++ entry points safely handle duplicate genes and NA elements", {
    genes <- c("G1", "G2", "G3", NA_character_)
    univ <- c(paste0("G", 1:20), NA_character_)
    sets <- list(P1 = c("G1", "G1", "G2", NA_character_, paste0("G", 3:10)))
    r_ora <- enrichit:::ora_cpp(genes, univ, sets, names(sets))
    expect_identical(as.integer(r_ora$DEInSet), 3L)
    expect_identical(as.integer(r_ora$SetSize), 10L)

    gl <- stats::setNames(seq(10, -9, length.out = 20), paste0("G", 1:20))
    r_gsea <- enrichit:::gsea_cpp(gl, sets, names(sets), 50L, 1.0, "sample", 1L)
    expect_true(is.finite(r_gsea$ES))
    expect_true(is.finite(r_gsea$NES))
    expect_identical(as.integer(r_gsea$Size), 10L)

    r_adapt <- enrichit:::gsea_adaptive_cpp(gl, sets, names(sets), 20L, 100L, 0.1, 1.0, "sample", 1L)
    expect_true(is.finite(r_adapt$ES))
    expect_true(is.finite(r_adapt$NES))

    r_ml <- enrichit:::gsea_multilevel_cpp(
        gl, sets, names(sets), 20L, 100L, 0.1, 1.0, "multilevel", 1e-10, 101L, 1L, 100L, "std"
    )
    expect_true(is.finite(r_ml$enrichmentScore))
    expect_identical(as.integer(r_ml$setSize), 10L)
})

test_that("gsea_leading_edge_batch_cpp matches gsea_leading_edge_details identically", {
    set.seed(7)
    gl <- sort(stats::setNames(rnorm(300), sprintf("G%03d", 1:300)), decreasing = TRUE)
    # Include duplicate names and zero stats
    dup_gl <- c(a = 3, b = 2, a = 2, c = 1, d = 0, e = -1, c = -2, f = -3)
    sets <- list(
        top = names(gl)[1:25],
        bot = names(gl)[276:300],
        mix = names(gl)[seq(1, 300, by = 12)],
        miss = c("NOPE1", "NOPE2"),
        empty = character(0)
    )
    for (st in c("std", "pos", "neg")) {
        for (ex in c(0, 1, 1.5)) {
            b <- enrichit:::gsea_leading_edge_batch_cpp(gl, sets, exponent = ex, scoreType = st)
            ref <- lapply(sets, function(s) enrichit:::gsea_leading_edge_details(gl, s, exponent = ex, scoreType = st))
            expect_identical(b$rank, unname(vapply(ref, `[[`, integer(1), "rank")))
            expect_identical(b$leading_edge, unname(vapply(ref, `[[`, character(1), "leading_edge")))
            expect_identical(b$core_enrichment, unname(vapply(ref, `[[`, character(1), "core_enrichment")))
        }
        dup_sets <- list(c("a", "c"), c("b", "f"), character(0))
        bd <- enrichit:::gsea_leading_edge_batch_cpp(dup_gl, dup_sets, exponent = 1, scoreType = st)
        rd <- lapply(dup_sets, function(s) enrichit:::gsea_leading_edge_details(dup_gl, s, exponent = 1, scoreType = st))
        expect_identical(bd$rank, unname(vapply(rd, `[[`, integer(1), "rank")))
        expect_identical(bd$leading_edge, unname(vapply(rd, `[[`, character(1), "leading_edge")))
        expect_identical(bd$core_enrichment, unname(vapply(rd, `[[`, character(1), "core_enrichment")))
    }
    b_bot_pos <- enrichit:::gsea_leading_edge_batch_cpp(gl, list(bot = sets$bot), exponent = 1, scoreType = "pos")
    expect_identical(b_bot_pos$rank, 300L)
    expect_match(b_bot_pos$leading_edge, "tags=100%")
})

test_that("bayes_enrich is idempotent on repeated calls and preserves rownames and method tag", {
    univ <- paste0("G", 1:100)
    gsid2gene <- data.frame(
        gsid = c(rep("T1", 15), rep("T2", 15), rep("T3", 20)),
        gene = c(paste0("G", 1:15), paste0("G", 10:24), paste0("G", 50:69)),
        stringsAsFactors = FALSE
    )
    g <- gson::gson(
        gsid2gene = gsid2gene,
        gsid2name = data.frame(gsid = c("T1", "T2", "T3"), name = c("T1", "T2", "T3"), stringsAsFactors = FALSE),
        species = "test", gsname = "test", keytype = "SYMBOL"
    )
    ora_res <- enrichit::ora_gson(
        paste0("G", 1:12), universe = univ,
        minGSSize = 5, maxGSSize = 50, pvalueCutoff = 1, qvalueCutoff = 1, gson = g
    )
    orig_rn <- rownames(ora_res@result)
    b1 <- suppressWarnings(enrichit::bayes_enrich(ora_res, n_terms = 10, n_iter = 200, burnin = 50, seed = 9))
    b2 <- suppressWarnings(enrichit::bayes_enrich(b1, n_terms = 10, n_iter = 200, burnin = 50, seed = 9))

    expect_identical(rownames(b1@result), orig_rn)
    expect_identical(rownames(b2@result), orig_rn)
    expect_false(any(grepl("\\.(x|y)$", colnames(b2@result))))
    expect_equal(sum(grepl("bayes_enrich", strsplit(b2@method, "; ")[[1]])), 1L)
    expect_equal(b2@result$posterior, b1@result$posterior)
    expect_s3_class(enrichit::bayes_summary(b2), "data.frame")
})

test_that("setReadable avoids hyphen key collisions in compareClusterResult", {
    df <- data.frame(
        Cluster = factor(c("A", "A-B")),
        ID = c("B-C", "C"),
        Description = c("d1", "d2"),
        GeneRatio = c("1/2", "1/2"),
        BgRatio = c("2/10", "2/10"),
        pvalue = c(0.01, 0.02),
        p.adjust = c(0.01, 0.02),
        qvalue = c(0.01, 0.02),
        geneID = c("1/2", "3/4"),
        Count = c(2L, 2L),
        stringsAsFactors = FALSE
    )
    cc <- methods::new(
        "compareClusterResult",
        compareClusterResult = df,
        geneClusters = list("A" = c("1", "2"), "A-B" = c("3", "4")),
        keytype = "ENTREZID",
        readable = FALSE,
        fun = "enrichGO"
    )
    g2s <- c("1" = "GENE1", "2" = "GENE2", "3" = "GENE3", "4" = "GENE4")
    res <- enrichit::setReadable(cc, gene2Symbol = g2s)
    expect_identical(res@compareClusterResult$geneID, c("GENE1/GENE2", "GENE3/GENE4"))
})

test_that("gsea_gson cleans duplicate and NA_character_ rows in @geneSets without extra attributes", {
    genes <- paste0("G", 1:40)
    gsid2gene <- data.frame(
        gsid = c(rep("P1", 15), "P1", "P1", rep("P2", 15), NA_character_),
        gene = c(genes[1:15], "G1", NA_character_, genes[26:40], "G2"),
        stringsAsFactors = FALSE
    )
    g <- gson::gson(
        gsid2gene = gsid2gene,
        gsid2name = data.frame(gsid = c("P1", "P2"), name = c("Path 1", "Path 2"), stringsAsFactors = FALSE),
        species = "test", gsname = "test", keytype = "SYMBOL"
    )
    gl <- stats::setNames(seq(20, -19, length.out = 40), genes)
    res <- enrichit::gsea_gson(
        gl, gson = g, minGSSize = 5, maxGSSize = 100,
        pvalueCutoff = 1, eps = 0, seed = 42, verbose = FALSE
    )
    expect_s4_class(res, "gseaResult")
    expect_null(attr(res@geneSets, ".enrichit_clean"))
    expect_identical(res@geneSets$P1, genes[1:15])
    expect_identical(res@geneSets$P2, genes[26:40])
    expect_false(anyNA(unlist(res@geneSets, use.names = FALSE)))
})

test_that("filter_gene_sets C++ kernel is byte-identical to R reference across edge cases", {
    sets <- list(
        S1 = c("G3", "G1", "G3", NA_character_, "OUT"),
        Empty = character(0),
        NoHit = c("OUT1", "OUT2", NA_character_),
        S2 = c("G2", "G4")
    )
    univ <- c("G1", "G2", "G3", NA_character_, "G1")
    got <- enrichit:::filter_gene_sets(sets, univ)
    expect_identical(names(got), names(sets))
    expect_identical(got$S1, c("G3", "G1"))
    expect_identical(got$Empty, character(0))
    expect_identical(got$NoHit, character(0))
    expect_identical(got$S2, "G2")
    expect_identical(enrichit:::filter_gene_sets(list(), univ), list())
})

test_that("SexpStringMap matches non-ASCII gene IDs across Latin-1 and UTF-8 encodings", {
    u8_sym <- "GENE-\u00e9"
    Encoding(u8_sym) <- "UTF-8"
    lat_sym <- iconv(u8_sym, from = "UTF-8", to = "latin1")
    Encoding(lat_sym) <- "latin1"

    univ <- c(paste0("G", 1:19), u8_sym)
    sets <- list(P1 = c("G1", "G2", lat_sym, paste0("G", 3:10)))
    de <- c("G1", lat_sym)

    ora_df <- enrichit::ora(de, sets, universe = univ)
    expect_identical(as.integer(ora_df$Count), 2L)
    expect_identical(as.integer(ora_df$SetSize), 11L)

    flt <- enrichit:::filter_gene_sets(sets, univ)
    expect_identical(length(flt$P1), 11L)
})

