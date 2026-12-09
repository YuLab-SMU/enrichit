#' Extract pathway subnetwork data from a `mnseaResult`
#'
#' @param res A `mnseaResult` object.
#' @param pathway_id Optional pathway ID. If `NULL`, the top pathway is used.
#' @param include_couplings Logical, whether to include inter-layer coupling
#'   edges. Default is `TRUE`.
#' @param include_isolated Logical, whether to keep nodes without retained
#'   edges. Default is `TRUE`.
#'
#' @return A list with `pathway`, `layer_contribution`, `nodes`, and `edges`.
#' @export
extract_mnsea_subnetwork <- function(res,
                                     pathway_id = NULL,
                                     include_couplings = TRUE,
                                     include_isolated = TRUE) {
    if (!inherits(res, "mnseaResult")) {
        stop("res must be a mnseaResult object.")
    }
    if (nrow(res@result) == 0) {
        stop("The mnseaResult is empty.")
    }
    
    if (is.null(pathway_id)) {
        pathway_id <- as.character(res@result$ID[1])
        message("pathway_id not provided. Using the top pathway: ", pathway_id)
    }
    if (!pathway_id %in% res@result$ID) {
        stop("pathway_id not found in the mnseaResult.")
    }
    
    pathway_row <- res@result[res@result$ID == pathway_id, , drop = FALSE]
    layer_contribution <- res@pathway_contribution[
        res@pathway_contribution$ID == pathway_id,
        ,
        drop = FALSE
    ]
    nodes <- res@feature_contribution[
        res@feature_contribution$ID == pathway_id,
        ,
        drop = FALSE
    ]
    
    if (nrow(nodes) == 0) {
        return(list(
            pathway = pathway_row,
            layer_contribution = layer_contribution,
            nodes = nodes,
            edges = data.frame(
                from = character(0),
                to = character(0),
                from_layer = character(0),
                to_layer = character(0),
                from_feature = character(0),
                to_feature = character(0),
                weight = numeric(0),
                edge_type = character(0),
                stringsAsFactors = FALSE
            )
        ))
    }
    
    nodes$node_key <- paste(nodes$layer, nodes$Feature, sep = "::")
    nodes$collapsed_score <- unname(res@collapsed_scores[nodes$Feature])
    layer_weight_lookup <- res@layer_weights
    nodes$layer_weight <- unname(layer_weight_lookup[nodes$layer])
    
    edge_tables <- list()
    edge_idx <- 1L
    layer_names <- unique(nodes$layer)
    
    for (layer in layer_names) {
        layer_nodes <- unique(nodes$Feature[nodes$layer == layer])
        A <- res@multilayer_network$intra_matrices[[layer]]
        valid_nodes <- intersect(layer_nodes, rownames(A))
        if (length(valid_nodes) == 0) {
            next
        }
        
        idx <- match(valid_nodes, rownames(A))
        idx <- idx[!is.na(idx)]
        if (length(idx) == 0) {
            next
        }
        subA <- A[idx, idx, drop = FALSE]
        sm <- Matrix::summary(subA)
        if (nrow(sm) == 0) {
            next
        }
        
        edge_tables[[edge_idx]] <- data.frame(
            ## prepare_network() column-normalizes with A %*% Diagonal(...),
            ## which keeps rownames but drops colnames. Use rownames for both
            ## endpoints (the matrix is square).
            from = paste(layer, rownames(A)[idx][sm$i], sep = "::"),
            to = paste(layer, rownames(A)[idx][sm$j], sep = "::"),
            from_layer = layer,
            to_layer = layer,
            from_feature = rownames(A)[idx][sm$i],
            to_feature = rownames(A)[idx][sm$j],
            weight = sm$x,
            edge_type = "intra",
            stringsAsFactors = FALSE
        )
        edge_idx <- edge_idx + 1L
    }
    
    if (include_couplings && nrow(res@coupling_table) > 0) {
        coupling_edges <- res@coupling_table
        node_keys <- unique(nodes$node_key)
        keep <- paste(coupling_edges$from_layer, coupling_edges$from_id, sep = "::") %in% node_keys &
            paste(coupling_edges$to_layer, coupling_edges$to_id, sep = "::") %in% node_keys
        coupling_edges <- coupling_edges[keep, , drop = FALSE]
        
        if (nrow(coupling_edges) > 0) {
            ## Intra edges carry column-normalized weights (prepare_network
            ## scale), while the coupling table holds raw weights. Read the
            ## coupling weight from the stored, column-normalized coupling
            ## matrix so both edge_types share one scale in `weight`.
            cw <- coupling_edges$weight
            cmat <- res@multilayer_network$coupling_matrix
            if (!is.null(cmat) && nrow(cmat) > 0) {
                ri <- match(paste(coupling_edges$from_layer, coupling_edges$from_id, sep = "::"),
                            rownames(cmat))
                ci <- match(paste(coupling_edges$to_layer, coupling_edges$to_id, sep = "::"),
                            rownames(cmat))
                if (all(!is.na(ri) & !is.na(ci))) {
                    cw <- as.numeric(cmat[cbind(ri, ci)])
                }
            }
            edge_tables[[edge_idx]] <- data.frame(
                from = paste(coupling_edges$from_layer, coupling_edges$from_id, sep = "::"),
                to = paste(coupling_edges$to_layer, coupling_edges$to_id, sep = "::"),
                from_layer = coupling_edges$from_layer,
                to_layer = coupling_edges$to_layer,
                from_feature = coupling_edges$from_id,
                to_feature = coupling_edges$to_id,
                weight = cw,
                edge_type = "coupling",
                stringsAsFactors = FALSE
            )
        }
    }
    
    edges <- do.call(rbind, edge_tables)
    if (is.null(edges)) {
        edges <- data.frame(
            from = character(0),
            to = character(0),
            from_layer = character(0),
            to_layer = character(0),
            from_feature = character(0),
            to_feature = character(0),
            weight = numeric(0),
            edge_type = character(0),
            stringsAsFactors = FALSE
        )
    }
    
    if (!include_isolated && nrow(edges) > 0) {
        keep_nodes <- unique(c(edges$from, edges$to))
        nodes <- nodes[nodes$node_key %in% keep_nodes, , drop = FALSE]
    }
    
    list(
        pathway = pathway_row,
        layer_contribution = layer_contribution,
        nodes = nodes,
        edges = edges
    )
}
