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
    // Two ordering traps live here: `Rcpp::unique()` does not preserve input order
    // (it is hash-based), and iterating a std::unordered_set is not stable across
    // processes (measured 2026-10-18). Sorting hit ranks restores exact input order.
    std::vector<int> de_rank(N, -1);
    std::vector<std::string> de_genes;
    de_genes.reserve(static_cast<size_t>(gene.size()));
    for (R_xlen_t i = 0; i < gene.size(); ++i) {
        SEXP s = STRING_ELT(gene, i);
        int uid = bg_map.find(s);
        if (uid >= 0 && de_rank[uid] < 0) {
            de_rank[uid] = static_cast<int>(de_genes.size());
            de_genes.emplace_back(Rf_translateCharUTF8(s));
        }
    }
    int K = static_cast<int>(de_genes.size());
    
    // Reusable generation-stamped array and hit buffer: 0 hash-table allocations per set
    std::vector<int> seen_stamp(N, 0);
    std::vector<int> hit_ranks;
    hit_ranks.reserve(256);
    std::string id_buf;
    id_buf.reserve(1024);
    
    for (int i = 0; i < n_sets; ++i) {
        Rcpp::CharacterVector gs = gene_sets[i];
        int stamp = i + 1;
        int M = 0;
        hit_ranks.clear();
        
        for (R_xlen_t j = 0; j < gs.size(); ++j) {
            int uid = bg_map.find(STRING_ELT(gs, j));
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
        
        std::sort(hit_ranks.begin(), hit_ranks.end());
        size_t total_chars = static_cast<size_t>(count - 1);
        for (int r : hit_ranks) {
            total_chars += de_genes[r].size();
        }
        id_buf.clear();
        if (id_buf.capacity() < total_chars) {
            id_buf.reserve(total_chars);
        }
        for (int idx = 0; idx < count; ++idx) {
            if (idx > 0) id_buf.push_back('/');
            id_buf.append(de_genes[hit_ranks[idx]]);
        }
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
    
    // Create result DataFrame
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
