library(testthat)
library(enrichit)

## ---------------------------------------------------------------------------
## Shared, fully specified fixtures (hand-computable expectations)
## ---------------------------------------------------------------------------

.fix_net <- function() {
    data.frame(
        from = c("A", "B"),
        to = c("B", "C"),
        weight = c(1, 1),
        stringsAsFactors = FALSE
    )
}

## Build a small mnseaResult directly, so the pathway is guaranteed to contain
## an intra-layer edge (A--B--C in the rna layer).
.make_fix_mnsea_res <- function(include_coupling = FALSE) {
    nets <- list(rna = .fix_net())
    cpl <- data.frame(
        from_layer = character(0), from_id = character(0),
        to_layer = character(0), to_id = character(0),
        weight = numeric(0), stringsAsFactors = FALSE
    )
    layer_scores <- list(rna = c(A = 1, B = 0.5, C = 0.25))
    lw <- c(rna = 1)
    collapsed <- c(A = 1, B = 0.5, C = 0.25)
    feats <- c("rna::A", "rna::B", "rna::C")
    if (include_coupling) {
        nets$protein <- data.frame(from = "C", to = "D", weight = 1,
                                   stringsAsFactors = FALSE)
        cpl <- data.frame(
            from_layer = "rna", from_id = "C",
            to_layer = "protein", to_id = "C",
            weight = 5, stringsAsFactors = FALSE
        )
        layer_scores$protein <- c(C = 0.75, D = 0.6)
        lw <- c(rna = 1, protein = 1)
        collapsed <- c(collapsed, D = 0.6)
        feats <- c(feats, "protein::C", "protein::D")
    }
    ml <- prepare_multilayer_network(nets, cpl)

    feature_df <- data.frame(
        ID = rep("P1", length(feats)),
        Description = rep("P1", length(feats)),
        Feature = sub("^.*::", "", feats),
        layer = sub("::.*$", "", feats),
        score = seq_along(feats) / length(feats),
        abs_score = seq_along(feats) / length(feats),
        is_core = TRUE,
        stringsAsFactors = FALSE
    )
    pc <- data.frame(
        ID = "P1", Description = "P1", layer = names(layer_scores),
        contribution = rep(1, length(layer_scores)),
        share = rep(1, length(layer_scores)),
        n_feature = length(feats), stringsAsFactors = FALSE
    )

    new("mnseaResult",
        result = data.frame(
            ID = "P1", Description = "P1", setSize = length(feats),
            enrichmentScore = 0, NES = 0, pvalue = 0.01, p.adjust = 0.01,
            qvalue = 0.01, rank = 1L, leading_edge = "",
            core_enrichment = "A/B/C", stringsAsFactors = FALSE
        ),
        organism = "test", setType = "test",
        geneSets = list(P1 = c("A", "B", "C")),
        geneList = c(A = 1, B = 0.5, C = 0.25), keytype = "SYMBOL",
        permScores = matrix(0, 0, 0),
        params = list(pvalueCutoff = 1, pAdjustMethod = "BH"),
        gene2Symbol = character(0), readable = FALSE,
        termsim = matrix(0, 0, 0), method = "NSEA", dr = list(),
        multilayer_network = ml, layer_scores = layer_scores,
        collapsed_scores = collapsed, layer_weights = lw,
        coupling_table = cpl, mode = "evidence", iterations = 1L,
        restart_prob = 0.5, collapse_method = "mean", target_layer = "",
        output_space = "union", pathway_contribution = pc,
        feature_contribution = feature_df)
}

## ---------------------------------------------------------------------------
## Issue 1: combined adjacency must be column-stochastic
## ---------------------------------------------------------------------------
test_that("issue 1: multi-layer adjacency column sums are 1 at any strength", {
    networks <- list(
        rna = data.frame(from = c("A", "B"), to = c("B", "C"),
                         weight = c(1, 2), stringsAsFactors = FALSE),
        protein = data.frame(from = c("A", "B"), to = c("B", "C"),
                             weight = c(1, 1), stringsAsFactors = FALSE)
    )
    couplings <- data.frame(
        from_layer = c("rna", "rna"), from_id = c("A", "C"),
        to_layer = c("protein", "protein"), to_id = c("A", "C"),
        weight = c(1, 3), stringsAsFactors = FALSE
    )

    for (strength in c(1, 2)) {
        ml <- prepare_multilayer_network(
            networks, couplings, interlayer_strength = strength
        )
        cs <- as.numeric(Matrix::colSums(ml$adjacency))
        expect_equal(cs, rep(1, length(cs)), tolerance = 1e-12,
                     info = paste("interlayer_strength =", strength))
        expect_identical(rownames(ml$adjacency), ml$node_index$key)
    }
})

## ---------------------------------------------------------------------------
## Issue 2: intra-edge extraction must use rownames (colnames are dropped)
## ---------------------------------------------------------------------------
test_that("issue 2: intra-edge extraction returns the right to-nodes", {
    res <- .make_fix_mnsea_res(include_coupling = FALSE)
    subnet <- extract_mnsea_subnetwork(res, pathway_id = "P1")

    intra <- subnet$edges[subnet$edges$edge_type == "intra", , drop = FALSE]
    expect_equal(nrow(intra), 4L)
    expect_setequal(intra$to, c("rna::A", "rna::B", "rna::C"))
    expect_setequal(intra$to_feature, c("A", "B", "C"))
    expect_true(all(intra$to == paste0("rna::", intra$to_feature)))
})

## ---------------------------------------------------------------------------
## Issue 3: p outside [0, 1) must be rejected at every R entry point
## ---------------------------------------------------------------------------
test_that("issue 3: nsea/propagate/mnsea reject invalid restart probability", {
    gl <- c(A = 1, B = 0.5, C = 0.25)
    gs <- list(P1 = c("A", "B", "C"))
    net <- .fix_net()
    nets <- list(rna = net)
    ml <- prepare_multilayer_network(nets, NULL)

    for (bad in list(-0.5, 1, NA_real_, Inf)) {
        expect_error(nsea(gl, net, gs, p = bad, verbose = FALSE),
                     "Restart probability 'p'")
        expect_error(propagate_multilayer(list(rna = c(A = 1)), ml, p = bad),
                     "Restart probability 'p'")
    }
    expect_error(
        mnsea(list(rna = c(A = 1, B = 0.5, C = 0.25)), nets, NULL, gs,
              p = -0.5, minGSSize = 1, verbose = FALSE),
        "Restart probability 'p'"
    )
})

test_that("issue 3: GSON entry points reject invalid restart probability", {
    skip_if_not_installed("gson")
    gl <- c(A = 1, B = 0.5, C = 0.25)
    gs <- data.frame(gsid = c("P1", "P1", "P1"),
                     gene = c("A", "B", "C"), stringsAsFactors = FALSE)
    gson_obj <- gson::gson(gsid2gene = gs,
                           gsid2name = data.frame(gsid = "P1", name = "P1"))
    nets <- list(rna = .fix_net())
    expect_error(nsea_gson(gl, nets$rna, gson_obj, p = -0.5, verbose = FALSE),
                 "Restart probability 'p'")
    expect_error(
        mnsea_gson(list(rna = c(A = 1, B = 0.5, C = 0.25)), nets, NULL,
                   gson_obj, p = -0.5, minGSSize = 1, verbose = FALSE),
        "Restart probability 'p'"
    )
})

## ---------------------------------------------------------------------------
## Issue 4: cutoff-emptied nsea_gson keeps the 0-row S4 contract
## ---------------------------------------------------------------------------
test_that("issue 4: cutoff-emptied nsea_gson returns a 0-row nseaResult", {
    skip_if_not_installed("gson")
    gl <- c(A = 1, B = 0.5, C = 0.25, D = 0.1)
    nets <- list(rna = data.frame(from = c("A", "B", "C"),
                                  to = c("B", "C", "D"),
                                  weight = c(1, 1, 1), stringsAsFactors = FALSE))
    gson_obj <- gson::gson(
        gsid2gene = data.frame(gsid = c("P1", "P1", "P1"),
                               gene = c("A", "B", "C"), stringsAsFactors = FALSE),
        gsid2name = data.frame(gsid = "P1", name = "Pathway 1")
    )

    ## nPerm = 10 -> smallest possible p is 1/11, so cutoff 0 empties the table
    res <- suppressMessages(nsea_gson(
        gl, nets$rna, gson_obj, pvalueCutoff = 0, nPerm = 10,
        minGSSize = 1, maxGSSize = 10, seed = 1, verbose = FALSE
    ))

    expect_s4_class(res, "nseaResult")
    expect_equal(nrow(res@result), 0L)
    expect_true(all(c("ID", "Description", "pvalue", "p.adjust", "qvalue")
                    %in% colnames(res@result)))
})

## ---------------------------------------------------------------------------
## Issue 5: named weights align by name, not by position
## ---------------------------------------------------------------------------
test_that("issue 5: named aggregation weights align by column name", {
    ## rna = 10, prot = 1; weights rna = 3, prot = 1
    ## -> (10*3 + 1*1) / (3+1) = 7.75 (positional would give 3.25)
    mat <- matrix(c(10, 1), nrow = 1,
                  dimnames = list("g1", c("rna", "prot")))
    res <- aggregate_omics(mat, method = "weighted_mean",
                           input = "signed_score",
                           weights = c(prot = 1, rna = 3))
    expect_equal(unname(res$score), 7.75)
})

## ---------------------------------------------------------------------------
## Issue 6: invalid weights error; non-finite scores are dropped
## ---------------------------------------------------------------------------
test_that("issue 6: negative/zero weights error and Inf scores are dropped", {
    mat <- matrix(c(10, 1), nrow = 1,
                  dimnames = list("g1", c("rna", "prot")))
    expect_error(
        aggregate_omics(mat, method = "weighted_mean", input = "signed_score",
                        weights = c(1, -1)),
        "'weights' must be non-negative"
    )
    expect_error(
        aggregate_omics(mat, method = "weighted_mean", input = "signed_score",
                        weights = c(0, 0)),
        "[Ss]um of 'weights' must be positive"
    )

    ## g1 has Inf in rna -> aggregated score Inf -> must be removed
    mat2 <- matrix(c(Inf, 1, 2, 3), nrow = 2, byrow = TRUE,
                   dimnames = list(c("g1", "g2"), c("rna", "prot")))
    res2 <- aggregate_omics(mat2, method = "weighted_mean",
                            input = "signed_score",
                            weights = c(rna = 1, prot = 1))
    expect_identical(res2$feature_id, "g2")
    expect_equal(unname(res2$score), 2.5)
})

## ---------------------------------------------------------------------------
## Issue 7: edge weights must be numeric and finite
## ---------------------------------------------------------------------------
test_that("issue 7: prepare_network rejects bad edge weights", {
    txt <- data.frame(from = c("A", "B"), to = c("B", "C"),
                      weight = c("1", "oops"), stringsAsFactors = FALSE)
    expect_error(prepare_network(txt), "Network edge weights")

    na_net <- data.frame(from = c("A", "B"), to = c("B", "C"),
                         weight = c(1, NA), stringsAsFactors = FALSE)
    expect_error(prepare_network(na_net), "Network edge weights")

    inf_net <- data.frame(from = c("A", "B"), to = c("B", "C"),
                          weight = c(1, Inf), stringsAsFactors = FALSE)
    expect_error(prepare_network(inf_net), "Network edge weights")
})

## ---------------------------------------------------------------------------
## Issue 8: indexed single-pass collapse matches the old per-cell result
## ---------------------------------------------------------------------------
test_that("issue 8: collapse_multilayer_scores matches per-cell reference", {
    prop <- structure(list(
        scores = c(A = 1),
        layer_scores = list(rna = c(A = 1, B = 2, C = 3),
                            protein = c(A = 4, B = 5)),
        mode = "evidence", iterations = 1L, restart_prob = 0.5,
        layer_weights = c(rna = 1, protein = 2),
        target_layer = NULL, network = NULL
    ), class = "multilayer_propagation")

    ## A->G1, B->G1 (two values in the rna/G1 cell); C->G2, A->G2, B->G2
    mapping <- data.frame(
        source_id = c("A", "B", "C", "A", "B"),
        target_id = c("G1", "G1", "G2", "G2", "G2"),
        layer = c("rna", "rna", "rna", "protein", "protein"),
        stringsAsFactors = FALSE
    )

    got <- collapse_multilayer_scores(
        prop, collapse = "weighted_mean",
        layer_weights = c(rna = 1, protein = 2), mapping = mapping
    )

    ## Reference: rebuild the same long table, then the original nested loop.
    long_df <- do.call(rbind, lapply(names(prop$layer_scores), function(layer) {
        s <- prop$layer_scores[[layer]]
        data.frame(layer = layer, source_id = names(s), score = as.numeric(s),
                   stringsAsFactors = FALSE)
    }))
    long_df <- merge(long_df, mapping, by = c("layer", "source_id"),
                     all.x = TRUE, sort = FALSE)
    long_df$target_id[is.na(long_df$target_id)] <-
        long_df$source_id[is.na(long_df$target_id)]
    feature_ids <- unique(long_df$target_id)
    layer_names <- unique(long_df$layer)
    ref <- matrix(NA_real_, nrow = length(feature_ids), ncol = length(layer_names),
                  dimnames = list(feature_ids, layer_names))
    for (f in feature_ids) {
        for (l in layer_names) {
            vals <- long_df$score[long_df$target_id == f & long_df$layer == l]
            if (length(vals) == 0) next
            ref[f, l] <- enrichit:::.collapse_vector(vals, method = "weighted_mean")
        }
    }

    expect_equal(got$score_matrix, ref)
    ## G1: mean(1, 2) = 1.5 (no protein row) -> 1.5
    ## G2: mean(3) = 3 in rna, mean(4, 5) = 4.5 in protein
    ##     weighted mean (3*1 + 4.5*2)/(1+2) = 4
    expect_equal(unname(got$score[c("G1", "G2")]), c(1.5, 4))
})

## ---------------------------------------------------------------------------
## Additional (a): all-zero seeds in signed mode must be rejected
## ---------------------------------------------------------------------------
test_that("additional a: all-zero signed seeds stop instead of returning zeros", {
    nets <- list(rna = .fix_net())
    ml <- prepare_multilayer_network(nets, NULL)
    expect_error(
        propagate_multilayer(list(rna = c(A = 0, B = 0, C = 0)), ml,
                             mode = "signed"),
        "All seed values are zero"
    )
})

## ---------------------------------------------------------------------------
## Additional (b): intra and coupling weights share one scale
## ---------------------------------------------------------------------------
test_that("additional b: coupling edge weights are on the intra scale", {
    res <- .make_fix_mnsea_res(include_coupling = TRUE)
    subnet <- extract_mnsea_subnetwork(res, pathway_id = "P1")
    edges <- subnet$edges
    cp <- edges[edges$edge_type == "coupling", , drop = FALSE]

    expect_equal(nrow(cp), 1L)
    ## raw coupling weight was 5, column-normalized coupling matrix has 1
    expect_equal(cp$weight, 1)
    ## every edge (intra and coupling) is column-stochastic-scaled (<= 1)
    expect_true(all(edges$weight <= 1 + 1e-12))
})
