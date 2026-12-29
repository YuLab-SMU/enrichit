#include "enrichit.h"
#include <algorithm>

namespace enrichit {

Rcpp::DataFrame ora(const Rcpp::CharacterVector& gene,
                    const Rcpp::CharacterVector& universe,
                    const Rcpp::List& gene_sets,
                    const Rcpp::CharacterVector& gene_set_names) {
    
    int n_sets = gene_sets.size();
    Rcpp::IntegerVector overlap(n_sets);
    Rcpp::IntegerVector set_size(n_sets);
    Rcpp::IntegerVector de_size(n_sets);
    Rcpp::NumericVector p_value(n_sets);
    Rcpp::CharacterVector gene_id(n_sets);
    Rcpp::IntegerVector universe_size(n_sets);
    
    // Map unique non-NA universe genes to dense integer IDs [0, N).
    // Skipping NA_STRING prevents Rcpp::as<std::string> from turning missing
    // values into a fabricated literal gene "NA", while genuine gene symbols
    // named "NA" (non-NA_STRING) remain intact.
    SexpStringMap bg_map;
    int N = bg_map.build_dense(universe);
    
    // Unique non-NA DE genes present in universe, preserving exact caller input order.
    std::vector<int> de_rank(N, -1);
    std::vector<SEXP> de_sexps;
    de_sexps.reserve(static_cast<size_t>(gene.size()));
    for (R_xlen_t i = 0; i < gene.size(); ++i) {
        SEXP s = STRING_ELT(gene, i);
        int uid = bg_map.find(s);
        if (uid >= 0 && de_rank[uid] < 0) {
            de_rank[uid] = static_cast<int>(de_sexps.size());
            de_sexps.push_back(s);
        }
    }
    int K = static_cast<int>(de_sexps.size());
    
    // Reusable generation-stamped array and hit buffer: 0 hash-table allocations per set
    std::vector<int> seen_stamp(N, 0);
    std::vector<int> hit_ranks;
    hit_ranks.reserve(256);
    std::string id_buf;
    id_buf.reserve(1024);
    
    for (int i = 0; i < n_sets; ++i) {
        SEXP gs_el = gene_sets[i];
        Rcpp::CharacterVector gs_guard;
        SEXP gs_sexp = gs_el;
        if (TYPEOF(gs_el) != STRSXP) {
            gs_guard = Rcpp::as<Rcpp::CharacterVector>(gs_el);
            gs_sexp = gs_guard;
        }
        R_xlen_t gs_len = Rf_xlength(gs_sexp);
        int stamp = i + 1;
        int M = 0;
        hit_ranks.clear();
        
        for (R_xlen_t j = 0; j < gs_len; ++j) {
            int uid = bg_map.find(STRING_ELT(gs_sexp, j));
            if (uid >= 0 && seen_stamp[uid] != stamp) {
                seen_stamp[uid] = stamp;
                ++M;
                int r = de_rank[uid];
                if (r >= 0) {
                    hit_ranks.push_back(r);
                }
            }
        }
        
        int count = static_cast<int>(hit_ranks.size());
        set_size[i] = M;
        universe_size[i] = N;
        overlap[i] = count;
        de_size[i] = K;
        
        if (count == 0) {
            gene_id[i] = "";
            p_value[i] = 1.0;
            continue;
        }
        
        if (count > 1) {
            std::sort(hit_ranks.begin(), hit_ranks.end());
        }
        id_buf.clear();
        const void* vmax = vmaxget();
        for (int idx = 0; idx < count; ++idx) {
            if (idx > 0) id_buf.push_back('/');
            SEXP ds = de_sexps[static_cast<size_t>(hit_ranks[idx])];
            if (SexpStringMap::is_ascii_charsxp(ds)) {
                id_buf.append(CHAR(ds), static_cast<size_t>(LENGTH(ds)));
            } else {
                id_buf.append(Rf_translateCharUTF8(ds));
            }
        }
        vmaxset(vmax);
        gene_id[i] = Rf_mkCharLenCE(id_buf.data(), static_cast<int>(id_buf.size()), CE_UTF8);
        
        // Calculate Fisher's exact test upper-tail p-value
        double p_val = R::phyper(static_cast<double>(count - 1),
                                 static_cast<double>(M),
                                 static_cast<double>(N - M),
                                 static_cast<double>(K), 0, 0);
        if (p_val < 0.0) p_val = 0.0;
        if (p_val > 1.0) p_val = 1.0;
        p_value[i] = p_val;
    }
    
    Rcpp::DataFrame result = Rcpp::DataFrame::create(
        Rcpp::Named("GeneSet") = gene_set_names,
        Rcpp::Named("SetSize") = set_size,
        Rcpp::Named("DEInSet") = overlap,
        Rcpp::Named("DESize") = de_size,
        Rcpp::Named("UniverseSize") = universe_size,
        Rcpp::Named("PValue") = p_value,
        Rcpp::Named("geneID") = gene_id
    );
    
    return result;
}

} // namespace enrichit

// [[Rcpp::export]]
Rcpp::DataFrame ora_cpp(const Rcpp::CharacterVector& gene,
                        const Rcpp::CharacterVector& universe,
                        const Rcpp::List& gene_sets,
                        const Rcpp::CharacterVector& gene_set_names) {
    return enrichit::ora(gene, universe, gene_sets, gene_set_names);
}

// Extract deduplicated, NA-free gene sets and unique annotated genes from a
// GSON (gsid, gene) table in a single CSR + generation-stamped pass, reusing
// existing CHARSXP pointers with zero string re-allocation.
// [[Rcpp::export]]
Rcpp::List gson_extract_sets_cpp(const Rcpp::CharacterVector& gsid,
                                 const Rcpp::CharacterVector& gene) {
    R_xlen_t n_rows = gsid.size();
    if (gene.size() != n_rows) {
        Rcpp::stop("gsid and gene columns must have the same length");
    }

    enrichit::SexpStringMap gs_map;
    enrichit::SexpStringMap gn_map;
    gs_map.reserve(4096);
    gn_map.reserve(16384);

    std::vector<int> row_sid;
    std::vector<int> row_gid;
    row_sid.reserve(static_cast<size_t>(n_rows));
    row_gid.reserve(static_cast<size_t>(n_rows));

    for (R_xlen_t r = 0; r < n_rows; ++r) {
        SEXP s_gs = STRING_ELT(gsid, r);
        SEXP s_gn = STRING_ELT(gene, r);
        if (s_gs == NA_STRING || s_gn == NA_STRING) continue;
        int sid = gs_map.insert_dense(s_gs);
        int gid = gn_map.insert_dense(s_gn);
        row_sid.push_back(sid);
        row_gid.push_back(gid);
    }

    int S = gs_map.dense_size();
    int G = gn_map.dense_size();

    Rcpp::CharacterVector uniq_gsids(S);
    for (int s = 0; s < S; ++s) {
        SET_STRING_ELT(uniq_gsids, s, gs_map.canonical_sexp(s));
    }

    Rcpp::CharacterVector uniq_genes(G);
    for (int g = 0; g < G; ++g) {
        SET_STRING_ELT(uniq_genes, g, gn_map.canonical_sexp(g));
    }

    if (S == 0 || G == 0) {
        return Rcpp::List::create(
            Rcpp::Named("sets") = Rcpp::List(0),
            Rcpp::Named("gsids") = uniq_gsids,
            Rcpp::Named("genes") = uniq_genes
        );
    }

    size_t V = row_sid.size();
    std::vector<int> offsets(static_cast<size_t>(S) + 1, 0);
    for (size_t k = 0; k < V; ++k) {
        offsets[static_cast<size_t>(row_sid[k]) + 1]++;
    }
    for (int s = 0; s < S; ++s) {
        offsets[static_cast<size_t>(s) + 1] += offsets[static_cast<size_t>(s)];
    }

    std::vector<int> cursor = offsets;
    std::vector<int> csr_gids(V);
    for (size_t k = 0; k < V; ++k) {
        int sid = row_sid[k];
        csr_gids[static_cast<size_t>(cursor[static_cast<size_t>(sid)]++)] = row_gid[k];
    }

    Rcpp::List sets(S);
    std::vector<int> seen_gid(static_cast<size_t>(G), 0);
    std::vector<int> buf;
    buf.reserve(256);

    for (int sid = 0; sid < S; ++sid) {
        int stamp = sid + 1;
        buf.clear();
        int start = offsets[static_cast<size_t>(sid)];
        int end = offsets[static_cast<size_t>(sid) + 1];
        for (int p = start; p < end; ++p) {
            int gid = csr_gids[static_cast<size_t>(p)];
            if (seen_gid[static_cast<size_t>(gid)] != stamp) {
                seen_gid[static_cast<size_t>(gid)] = stamp;
                buf.push_back(gid);
            }
        }
        R_xlen_t m = static_cast<R_xlen_t>(buf.size());
        Rcpp::CharacterVector cv(m);
        for (R_xlen_t j = 0; j < m; ++j) {
            SET_STRING_ELT(cv, j, gn_map.canonical_sexp(buf[static_cast<size_t>(j)]));
        }
        sets[sid] = cv;
    }

    return Rcpp::List::create(
        Rcpp::Named("sets") = sets,
        Rcpp::Named("gsids") = uniq_gsids,
        Rcpp::Named("genes") = uniq_genes
    );
}

// Intersect every gene set with `universe` in a single generation-stamped pass,
// preserving set names, first-seen element order, deduplication, NA stripping,
// and empty character(0) sets identically to the R reference implementation.
// [[Rcpp::export]]
Rcpp::List filter_gene_sets_cpp(const Rcpp::List& gene_sets,
                                const Rcpp::CharacterVector& universe) {
    int n_sets = gene_sets.size();
    if (n_sets == 0) {
        return Rcpp::List(0);
    }

    enrichit::SexpStringMap u_map;
    int U = u_map.build_dense(universe);

    Rcpp::List out(n_sets);
    std::vector<int> seen_stamp(static_cast<size_t>(U), 0);
    std::vector<SEXP> buf;
    buf.reserve(256);

    for (int i = 0; i < n_sets; ++i) {
        SEXP el = gene_sets[i];
        if (U == 0 || Rf_isNull(el)) {
            out[i] = Rcpp::CharacterVector(0);
            continue;
        }
        Rcpp::CharacterVector guard;
        SEXP gs_sexp = el;
        if (TYPEOF(el) != STRSXP) {
            guard = Rcpp::as<Rcpp::CharacterVector>(el);
            gs_sexp = guard;
        }
        R_xlen_t m = Rf_xlength(gs_sexp);
        int stamp = i + 1;
        buf.clear();
        for (R_xlen_t j = 0; j < m; ++j) {
            SEXP s = STRING_ELT(gs_sexp, j);
            int uid = u_map.find(s);
            if (uid >= 0 && seen_stamp[static_cast<size_t>(uid)] != stamp) {
                seen_stamp[static_cast<size_t>(uid)] = stamp;
                buf.push_back(s);
            }
        }
        R_xlen_t k_len = static_cast<R_xlen_t>(buf.size());
        Rcpp::CharacterVector cv(k_len);
        for (R_xlen_t k = 0; k < k_len; ++k) {
            SET_STRING_ELT(cv, k, buf[static_cast<size_t>(k)]);
        }
        out[i] = cv;
    }

    out.attr("names") = gene_sets.attr("names");
    return out;
}
