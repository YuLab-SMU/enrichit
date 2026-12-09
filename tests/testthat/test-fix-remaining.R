library(testthat)
library(enrichit)

test_that("zero-weight sets use the same ES sentinel in every engine", {
    st <- setNames(c(10, 9, 8, 7, 6, 5, 4, 3, 0, 0), paste0("g", 1:10))
    gs <- list(A = c("g9", "g10"))   # both hits have zero weight

    got <- suppressWarnings(suppressMessages(
        gsea(st, gs, minGSSize = 1, nPerm = 10, method = "sample")
    ))

    expect_equal(got$enrichmentScore, 0)
    expect_equal(got$rank, 0)
    expect_equal(got$core_enrichment, "")
    expect_equal(unname(gsea_es_all_cpp(st, gs, 1, "std")), 0)

    led <- enrichit:::gsea_leading_edge_details(st, c("g9", "g10"), 1, "std")
    expect_equal(led$rank, 0)

    sc <- gsea_scores_cpp(st, c(rep(FALSE, 8), TRUE, TRUE), 1)
    expect_true(all(sc$runningScore == 0))
    expect_true(all(sc$position == 0))
})

test_that("output_space = 'gene' keeps only mapped gene targets", {
    n1 <- data.frame(from = c("p1", "p2"), to = c("p2", "p1"), weight = c(1, 1))
    n2 <- data.frame(from = c("q1", "q2"), to = c("q2", "q1"), weight = c(1, 1))
    net <- prepare_multilayer_network(list(rna = n1, prot = n2))
    prop <- suppressMessages(propagate_multilayer(
        list(rna = c(p1 = 1), prot = c(q1 = 1)), net, p = 0.5
    ))
    mapping <- data.frame(source_id = c("p1", "p2", "q1"),
                          target_id = c("G1", "G2", "G1"))

    union <- collapse_multilayer_scores(prop, collapse = "mean",
                                        mapping = mapping, output_space = "union")
    gene <- collapse_multilayer_scores(prop, collapse = "mean",
                                       mapping = mapping, output_space = "gene")

    expect_true(all(c("G1", "G2", "q2") %in% names(union$score)))
    expect_true(all(c("G1", "G2") %in% names(gene$score)))
    expect_false("q2" %in% names(gene$score))

    ## With no mapping every source id is a gene node, so both spaces agree.
    u0 <- collapse_multilayer_scores(prop, collapse = "mean", output_space = "union")
    g0 <- collapse_multilayer_scores(prop, collapse = "mean", output_space = "gene")
    expect_equal(u0$score, g0$score)
})
