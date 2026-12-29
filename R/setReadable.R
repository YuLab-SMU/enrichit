#' mapping geneID to gene Symbol
#'
#' `gene2Symbol` supplies an external ID-to-symbol mapping for organisms without
#' an `OrgDb`. Gene IDs missing from the mapping are kept unchanged, as in
#' [EXTID2NAME()].
#'
#' @title setReadable
#' @param x enrichResult Object
#' @param OrgDb OrgDb; not needed when `gene2Symbol` is supplied.
#' @param keyType keyType of gene
#' @param toType ID type of the output (ignored when `gene2Symbol` is supplied).
#' @param gene2Symbol optional named character vector (names are gene IDs) or
#'   two-column data.frame (gene ID, symbol) giving the ID-to-symbol mapping.
#'   For a data.frame with columns `GeneID` and `NAME` those columns are used;
#'   otherwise the first two columns are used. Rows with missing values are
#'   dropped and duplicate IDs keep their first mapping.
#' @return enrichResult Object
#' @author Guangchuang Yu
# @importFrom yulab.utils load_OrgDb
#' @export
setReadable <- function(x, OrgDb = NULL, keyType="auto", toType="SYMBOL",
                        gene2Symbol = NULL) {
    if (!(is(x, "enrichResult") || is(x, "groupGOResult") || is(x, "gseaResult") || is(x,"compareClusterResult")))
        stop("input should be an 'enrichResult' , 'gseaResult' or 'compareClusterResult' object...")

    custom <- !is.null(gene2Symbol)
    if (custom && !is.null(OrgDb)) {
        stop("provide either 'OrgDb' or 'gene2Symbol', not both...")
    }
    if (!custom && is.null(OrgDb)) {
        stop("provide 'OrgDb' or 'gene2Symbol' to convert gene IDs...")
    }

    if (!custom) {
        OrgDb <- load_OrgDb(OrgDb)
        if (!toType %in% AnnotationDbi::columns(OrgDb)) {
            warning("Fail to convert input geneID to ", toType, " since no ", toType, " information available in the provided OrgDb...")
        }
    }

    isGSEA <- FALSE
    isCompare <- FALSE
    if (is(x, 'gseaResult'))
        isGSEA <- TRUE

    if (is(x, 'compareClusterResult'))
        isCompare <- TRUE

    if (keyType == "auto") {
        keyType <- x@keytype
        if (keyType == 'UNKNOWN' && !custom) {
            stop("can't determine keyType automatically; need to set 'keyType' explicitly...")
        }
    }

    if (x@readable)
        return(x)

    gc <- geneInCategory(x)
    res_slot <- if (isCompare) x@compareClusterResult else x@result
    has_core <- "core_enrichment" %in% colnames(res_slot)
    if (isGSEA) {
        genes <- names(x@geneList)
    } else if (isCompare) {
        if (has_core) {
            geneslist <- x@geneClusters
            names(geneslist) <- NULL
            genes <- unique(names(unlist(geneslist)))
        } else {
            genes <- unique(unlist(x@geneClusters))
        }     
    } else {
        genes <- x@gene
    }

    gn <- if (custom) {
        .as_gene2symbol(gene2Symbol, genes)
    } else {
        EXTID2NAME(OrgDb, genes, keyType, toType)
    }


    if (isCompare) {
        sep_key <- "\037"
        res <- x@compareClusterResult
        lens <- lengths(gc)
        if (sum(lens) > 0L) {
            cl_names <- rep(names(gc), lens)
            id_names <- unlist(lapply(gc, names), use.names = FALSE)
            gc_flat <- unlist(gc, recursive = FALSE, use.names = FALSE)
            names(gc_flat) <- paste(cl_names, id_names, sep = sep_key)
            keys <- paste(as.character(res$Cluster), as.character(res$ID), sep = sep_key)
            gc <- lapply(gc_flat[keys], function(i) gn[i])
        } else {
            gc <- vector("list", nrow(res))
        }
    } else {
        gc <- lapply(gc, function(i) gn[i])
        res <- x@result
        gc <- gc[as.character(res$ID)]
    }

    ## names(gc) should be identical to res$ID

    ## gc <- gc[as.character(res$ID)]


    geneID <- vapply(gc, function(i) {
        if (is.null(i) || length(i) == 0L) "" else paste0(i, collapse = "/")
    }, character(1))
    # if (isGSEA) {
    if (has_core) {
        res$core_enrichment <- unname(geneID)
    } else {
        res$geneID <- unname(geneID)
    }
    x@gene2Symbol <- gn
    x@keytype <- keyType
    x@readable <- TRUE
    if(isCompare){
        x@compareClusterResult <- res
    } else {
        x@result <- res
    }


    return(x)
}

#' mapping gene ID to gene Symbol
#'
#'
#' @title EXTID2NAME
#' @param OrgDb OrgDb
#' @param geneID entrez gene ID
#' @param keytype keytype
#' @param toType ID type of the output
#' @return gene symbol
# @importFrom yulab.utils load_OrgDb
#' @export
#' @author Guangchuang Yu \url{https://yulab-smu.top}
EXTID2NAME <- function(OrgDb, geneID, keytype, toType = "SYMBOL") {
    OrgDb <- load_OrgDb(OrgDb)
    kt <- AnnotationDbi::keytypes(OrgDb)
    if (! keytype %in% kt) {
        stop("keytype is not supported...")
    }

    gn.df <- suppressMessages(
        AnnotationDbi::select(OrgDb, keys=geneID, keytype=keytype, columns=toType)
    )

    gn.df <- unique(gn.df)
    colnames(gn.df) <- c("GeneID", "NAME")

    ## A key can be present in the OrgDb yet have no value for `toType` (e.g. a
    ## TAIR id with no SYMBOL, enrichplot#231). select() still returns a row for
    ## it, with NA in the value column, so it must not count as mapped: drop the
    ## row and let the pass-through below keep the original ID, instead of
    ## letting NA reach paste() in setReadable() as the string "NA".
    has_value <- !is.na(gn.df$NAME) & gn.df$NAME != ""
    gn.df <- gn.df[has_value, , drop = FALSE]

    unmap_geneID <- geneID[!geneID %in% gn.df$GeneID]
    if (length(unmap_geneID) != 0) {
        unmap_geneID.df = data.frame(GeneID = unmap_geneID,
                                     NAME = unmap_geneID)
        gn.df <- rbind(gn.df, unmap_geneID.df)
    }

    gn <- gn.df$NAME
    names(gn) <- gn.df$GeneID
    return(gn)
}


#' build a named ID-to-symbol vector from a user-supplied mapping
#'
#' @param mapping named character vector or two-column data.frame
#' @param genes gene IDs used by the result object
#' @return named character vector; gene IDs absent from `mapping` map to themselves
#' @noRd
.as_gene2symbol <- function(mapping, genes) {
    if (is.data.frame(mapping)) {
        cols <- names(mapping)
        if (all(c("GeneID", "NAME") %in% cols)) {
            ids <- mapping[["GeneID"]]
            syms <- mapping[["NAME"]]
        } else {
            if (ncol(mapping) < 2) {
                stop("'gene2Symbol' data.frame needs at least two columns: gene ID and symbol...")
            }
            ids <- mapping[[1]]
            syms <- mapping[[2]]
        }
    } else if (is.character(mapping)) {
        if (is.null(names(mapping))) {
            stop("'gene2Symbol' character vector must be named by gene ID...")
        }
        ids <- names(mapping)
        syms <- mapping
    } else {
        stop("'gene2Symbol' must be a named character vector or a data.frame...")
    }

    ids <- as.character(ids)
    syms <- as.character(syms)
    keep <- !is.na(ids) & ids != "" & !is.na(syms) & syms != ""
    ids <- ids[keep]
    syms <- syms[keep]
    dup <- !duplicated(ids)
    gn <- stats::setNames(syms[dup], ids[dup])

    missing <- genes[!is.na(genes) & !(genes %in% names(gn))]
    if (length(missing)) {
        gn <- c(gn, stats::setNames(missing, missing))
    }
    gn
}

# to remove and imported from yulab.utils
load_OrgDb <- function(OrgDb) {
    #if (is(OrgDb, "character")) {
    #    require(OrgDb, character.only = TRUE)
    #    OrgDb <- eval(parse(text=OrgDb))
    #}
    if (is(OrgDb, "character")) {
        OrgDb <- utils::getFromNamespace(OrgDb, OrgDb)
    } 
    
    return(OrgDb)
}
