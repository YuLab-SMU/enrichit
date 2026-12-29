#' Over-Representation Analysis (ORA)
#'
#' Perform over-representation analysis using hypergeometric test (Fisher's exact test).
#'
#' @param gene Character vector of differentially expressed genes (or gene list of interest).
#' @param universe Character vector of background genes (e.g., all genes in the platform).
#' @param weight A named numeric vector of weights for background genes. If provided, Weighted ORA will be performed using Wallenius' noncentral hypergeometric distribution (requires 'BiasedUrn' package). The names should match the universe genes.
#' @inheritParams enrichit_params
#'
#' @return A data.frame with columns:
#' \item{GeneSet}{Gene set name}
#' \item{SetSize}{Number of genes in the gene set (intersected with universe)}
#' \item{DEInSet}{Number of differentially expressed genes in the gene set}
#' \item{DESize}{Total number of differentially expressed genes in universe}
#' \item{PValue}{Raw p-value from hypergeometric test}
#'
#' @examples
#' # Example data
#' de_genes <- c("Gene1", "Gene2", "Gene3", "Gene4", "Gene5")
#' all_genes <- paste0("Gene", 1:1000)
#' 
#' gs1 <- paste0("Gene", 1:50)
#' gs2 <- paste0("Gene", 51:150)
#' gs3 <- paste0("Gene", 151:300)
#' gene_sets <- list(Pathway1 = gs1, Pathway2 = gs2, Pathway3 = gs3)
#' 
#' result <- ora(gene=de_genes, gene_sets=gene_sets, universe=all_genes)
#' head(result)
#'
#' @export
ora <- function(gene, gene_sets, universe, weight = NULL) {
    
    # Validate inputs
    if (!is.character(gene)) {
        stop("gene must be a character vector")
    }
    if (!is.character(universe)) {
        stop("universe must be a character vector")
    }
    
    gene_sets <- validate_gene_sets(gene_sets)
    
    # Remove missing values and duplicates while preserving input order
    gene <- unique(gene[!is.na(gene)])
    universe <- unique(universe[!is.na(universe)])
    
    gene_set_names <- names(gene_sets)
    
    # Call C++ function through Rcpp (using the Rcpp-generated ora_cpp function)
    result <- ora_cpp(gene, universe, gene_sets, gene_set_names)
    
    if (!is.null(weight)) {
        if (!is.numeric(weight) || is.null(names(weight))) {
            stop("weight must be a named numeric vector")
        }
        rlang::check_installed('BiasedUrn', 'for weighted ORA.')
        
        weight_map <- weight[universe]
        names(weight_map) <- universe
        finite_input <- weight[is.finite(weight)]
        if (any(!is.finite(weight_map))) {
            if (!any(is.finite(weight) & weight > 0)) {
                stop("weight must contain at least one finite positive value; ",
                     "cannot run weighted ORA when all background weights are ",
                     "non-positive or non-finite")
            }
            warning("Some background genes do not have finite weights. Assigning median weight.")
            weight_map[!is.finite(weight_map)] <- stats::median(finite_input, na.rm = TRUE)
        }
        ## BiasedUrn needs strictly positive, finite odds weights. If every
        ## background weight is non-positive (or non-finite) the mean ratio
        ## below becomes Inf/Inf -> NaN, which used to silently collapse to
        ## odds = 1, i.e. plain unweighted ORA. Fail loudly instead.
        if (!any(is.finite(weight_map) & weight_map > 0)) {
            stop("weight must contain at least one finite positive value; ",
                 "cannot run weighted ORA when all background weights are ",
                 "non-positive or non-finite")
        }
        if (any(weight_map <= 0, na.rm = TRUE)) {
            warning("Weights must be strictly positive for BiasedUrn. Adjusting non-positive weights.")
            min_pos <- min(weight_map[weight_map > 0], na.rm = TRUE)
            weight_map[weight_map <= 0] <- min_pos
        }

        ## The in-set and out-of-set means are complementary parts of one
        ## total: sum(w_out) = w_total - sum(w_in). Computing the total once
        ## avoids re-scanning the whole universe (intersect + setdiff + mean)
        ## for every gene set; the odds are numerically the same.
        ## Intersect all gene sets with universe in one vectorized pass and index
        ## positionally (`gs_in_univ[[i]]`) so duplicate/empty GeneSet names never
        ## cross-contaminate m1 against row i's DEInSet.
        gs_in_univ <- filter_gene_sets(gene_sets, universe)
        w_total <- sum(weight_map, na.rm = TRUE)
        n_univ <- length(universe)
        pvals <- numeric(nrow(result))
        for (i in seq_len(nrow(result))) {
            genes_in_set <- gs_in_univ[[i]]

            m1 <- length(genes_in_set)
            m2 <- n_univ - m1
            x <- result$DEInSet[i]
            n <- result$DESize[i]

            ## m2 == 0 means the gene set covers the entire universe: every draw
            ## from the universe is deterministically in the set (P(X >= x) = 1).
            if (m1 == 0L || x == 0L || m2 == 0L) {
                pvals[i] <- 1.0
                next
            }

            sum_in <- sum(weight_map[genes_in_set], na.rm = TRUE)
            w_in <- sum_in / m1
            w_out <- max(w_total - sum_in, .Machine$double.eps) / m2

            odds <- w_in / w_out
            if (is.na(odds) || !is.finite(odds) || odds <= 0) odds <- 1.0

            pvals[i] <- BiasedUrn::pWNCHypergeo(x - 1, m1, m2, n, odds, lower.tail = FALSE)
        }
        result$PValue <- pmin(pmax(pvals, 0.0), 1.0)
    }
    
    # Rename columns to standard names
    # C++ returns: GeneSet, SetSize, DEInSet, DESize, UniverseSize, PValue, geneID
    names(result)[names(result) == "GeneSet"] <- "ID"
    names(result)[names(result) == "PValue"] <- "pvalue"
    names(result)[names(result) == "DEInSet"] <- "Count"
    
    # Calculate derived columns
    # GeneRatio = Count / DESize
    result$GeneRatio <- paste0(result$Count, "/", result$DESize)
    
    # BgRatio = SetSize / UniverseSize
    result$BgRatio <- paste0(result$SetSize, "/", result$UniverseSize)
    
    # RichFactor = Count / SetSize
    result$RichFactor <- result$Count / result$SetSize
    
    # FoldEnrichment = (Count/DESize) / (SetSize/UniverseSize)
    result$FoldEnrichment <- (result$Count / result$DESize) / (result$SetSize / result$UniverseSize)

    # Fisher's exact odds ratio for the 2x2 table below. FoldEnrichment is a ratio
    # of proportions, whereas the odds ratio is the effect size the test is built
    # on. A degenerate table gives 0 or Inf, as fisher.test() reports.
    #
    #                in gene set     not in gene set
    #  in DE list       Count         DESize - Count
    #  not in list  SetSize - Count   (the remainder)
    result$oddsRatio <- with(result,
        (Count * (UniverseSize - SetSize - DESize + Count)) /
            ((DESize - Count) * (SetSize - Count))
    )
    
    # Sort by p-value
    result <- result[order(result$pvalue), ]
    rownames(result) <- NULL
    
    return(result)
}


