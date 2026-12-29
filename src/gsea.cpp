#include "enrichit.h"
#include <random>
#include <sstream>
#include <iomanip>
#include <numeric>
#include <algorithm>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace enrichit {

// Structure to hold ES and leading edge info
struct GSEA_Result {
    double ES;
    int rank;
    double tags;
    double list;
    double signal;
    std::string core_enrichment;
};

// Helper to calculate Enrichment Score (ES) and leading edge info
GSEA_Result calculate_es_details(const std::vector<double>& weights,
                                 const std::vector<bool>& in_set,
                                 const Rcpp::CharacterVector& gene_names) {
    
    long double N_R_ld = 0.0L; // Sum of weights for genes in set
    int N_H = 0;      // Number of hits (genes in set)
    int N = static_cast<int>(weights.size());
    
    for (int i = 0; i < N; ++i) {
        if (in_set[i]) {
            N_R_ld += weights[i];
            N_H++;
        }
    }
    double N_R = static_cast<double>(N_R_ld);
    
    GSEA_Result res;
    res.ES = 0.0;
    res.rank = 0;
    res.tags = 0.0;
    res.list = 0.0;
    res.signal = 0.0;
    res.core_enrichment = "";
    
    if (N_H == 0 || N == 0) return res;

    // Every hit has zero weight, so hits contribute NaN (0/0) to P_hit and
    // the running sum only records misses. That fabricates a negative ES and
    // a leading edge. Match gsea_es_all_cpp() and gsea_leading_edge_details():
    // an unenriched set gets the zero/empty sentinel.
    if (N_R == 0.0 || !std::isfinite(N_R)) return res;

    long double P_hit_ld = 0.0L;
    int miss_count = 0;
    double max_dev = 0.0;
    int peak_idx = 0;
    
    int N_miss_int = N - N_H;
    double N_miss = static_cast<double>(N_miss_int);
    
    for (int i = 0; i < N; ++i) {
        if (in_set[i]) {
            P_hit_ld += weights[i] / N_R;
        } else {
            miss_count++;
        }
        
        double P_miss = (N_miss_int > 0) ? (static_cast<double>(miss_count) / N_miss) : 0.0;
        double dev = static_cast<double>(P_hit_ld) - P_miss;
        if (std::abs(dev) > std::abs(max_dev)) {
            max_dev = dev;
            peak_idx = i;
        }
    }
    
    res.ES = max_dev;
    
    if (res.ES >= 0) {
        res.rank = peak_idx + 1;
    } else {
        res.rank = N - peak_idx;
    }
    
    int hits_in_ledge = 0;
    std::string core_buf;
    core_buf.reserve(256);
    
    if (res.ES >= 0) {
        for (int i = 0; i <= peak_idx; ++i) {
            if (in_set[i]) {
                if (hits_in_ledge > 0) core_buf.push_back('/');
                SEXP s = STRING_ELT(gene_names, i);
                if (s != NA_STRING) core_buf.append(Rf_translateCharUTF8(s));
                hits_in_ledge++;
            }
        }
        res.tags = static_cast<double>(hits_in_ledge) / N_H;
        res.list = static_cast<double>(peak_idx + 1) / N;
    } else {
        for (int i = peak_idx; i < N; ++i) {
            if (in_set[i]) {
                if (hits_in_ledge > 0) core_buf.push_back('/');
                SEXP s = STRING_ELT(gene_names, i);
                if (s != NA_STRING) core_buf.append(Rf_translateCharUTF8(s));
                hits_in_ledge++;
            }
        }
        res.tags = static_cast<double>(hits_in_ledge) / N_H;
        res.list = static_cast<double>(N - peak_idx) / N;
    }
    
    res.signal = res.tags * (1.0 - res.list) * (static_cast<double>(N) / std::max(1.0, N_miss));
    res.core_enrichment = std::move(core_buf);
    
    return res;
}

// Simplified ES calculation for "permute" method (label permutation)
double calculate_es_permute(const std::vector<double>& weights,
                            const std::vector<bool>& in_set,
                            const std::vector<int>& perm_idx) {
    
    double N_R = 0.0;
    int N_H = 0;
    int N = static_cast<int>(weights.size());
    
    for (int i = 0; i < N; ++i) {
        if (in_set[perm_idx[i]]) {
            N_R += weights[i];
            N_H++;
        }
    }
    
    if (N_H == 0 || N_R == 0.0 || !std::isfinite(N_R)) return 0.0;
    
    double P_hit = 0.0;
    double P_miss = 0.0;
    double max_dev = 0.0;
    double N_miss = static_cast<double>(N - N_H);
    double inv_miss = (N_miss > 0.0) ? (1.0 / N_miss) : 0.0;
    
    for (int i = 0; i < N; ++i) {
        if (in_set[perm_idx[i]]) {
            P_hit += weights[i] / N_R;
        } else {
            P_miss += inv_miss;
        }
        double dev = P_hit - P_miss;
        if (std::abs(dev) > std::abs(max_dev)) {
            max_dev = dev;
        }
    }
    return max_dev;
}

// Optimized ES calculation for "sample" method (random sampling)
// Takes sorted unique indices of hits
double calculate_es_sparse(const std::vector<double>& weights,
                           const std::vector<int>& hit_indices) {
    
    int N = static_cast<int>(weights.size());
    int N_H = static_cast<int>(hit_indices.size());
    
    if (N_H == 0) return 0.0;
    
    double N_R = 0.0;
    for (int idx : hit_indices) {
        N_R += weights[idx];
    }
    if (N_R == 0.0 || !std::isfinite(N_R)) return 0.0;
    
    double P_hit = 0.0;
    double P_miss = 0.0;
    double max_dev = 0.0;
    double N_miss = static_cast<double>(N - N_H);
    double dec_per_miss = (N_miss > 0.0) ? (1.0 / N_miss) : 0.0;
    
    int last_idx = -1;
    
    for (int idx : hit_indices) {
        // Process misses before this hit
        int misses = idx - last_idx - 1;
        if (misses > 0 && N_miss > 0.0) {
            P_miss += misses * dec_per_miss;
            double dev = P_hit - P_miss;
            if (std::abs(dev) > std::abs(max_dev)) max_dev = dev;
        }
        
        // Process hit
        P_hit += weights[idx] / N_R;
        double dev = P_hit - P_miss;
        if (std::abs(dev) > std::abs(max_dev)) max_dev = dev;
        
        last_idx = idx;
    }
    
    // Process remaining misses
    int remaining_misses = N - 1 - last_idx;
    if (remaining_misses > 0 && N_miss > 0.0) {
        P_miss += remaining_misses * dec_per_miss;
        double dev = P_hit - P_miss;
        if (std::abs(dev) > std::abs(max_dev)) max_dev = dev;
    }
    
    return max_dev;
}

static std::vector<double> compute_abs_weights(const Rcpp::NumericVector& stats, double exponent) {
    int n_genes = stats.size();
    std::vector<double> weights(n_genes);
    bool unit_exp = (std::abs(exponent - 1.0) <= 1.4901161193847656e-8);
    if (unit_exp) {
        for (int i = 0; i < n_genes; ++i) {
            weights[i] = std::abs(stats[i]);
        }
    } else {
        for (int i = 0; i < n_genes; ++i) {
            weights[i] = std::pow(std::abs(stats[i]), exponent);
        }
    }
    return weights;
}

Rcpp::DataFrame gsea(const Rcpp::NumericVector& stats,
                     const Rcpp::List& gene_sets,
                     const Rcpp::CharacterVector& gene_set_names,
                     int nPerm,
                     double exponent,
                     std::string method,
                     int seed) {
    if (nPerm < 1) {
        Rcpp::stop("`nPerm` must be at least 1; got %d.", nPerm);
    }
    
    int n_sets = gene_sets.size();
    int n_genes = stats.size();
    
    std::vector<double> weights = compute_abs_weights(stats, exponent);
    Rcpp::CharacterVector gene_names = stats.names();
    
    SexpStringMap gene_map;
    gene_map.build_positional(gene_names);
    
    std::vector<std::vector<bool>> gs_bools(n_sets, std::vector<bool>(n_genes, false));
    std::vector<int> gs_sizes(n_sets, 0);
    
    for (int i = 0; i < n_sets; ++i) {
        Rcpp::CharacterVector gs = gene_sets[i];
        int count = 0;
        for (R_xlen_t j = 0; j < gs.size(); ++j) {
            int pos = gene_map.find(STRING_ELT(gs, j));
            if (pos >= 0 && !gs_bools[i][pos]) {
                gs_bools[i][pos] = true;
                count++;
            }
        }
        gs_sizes[i] = count;
    }
    
    Rcpp::NumericVector es(n_sets);
    Rcpp::IntegerVector rank(n_sets);
    Rcpp::NumericVector tags(n_sets);
    Rcpp::NumericVector list(n_sets);
    Rcpp::NumericVector signal(n_sets);
    Rcpp::CharacterVector core_enrichment(n_sets);
    
    for (int i = 0; i < n_sets; ++i) {
        if (gs_sizes[i] > 0) {
            GSEA_Result res = calculate_es_details(weights, gs_bools[i], gene_names);
            es[i] = res.ES;
            rank[i] = res.rank;
            tags[i] = res.tags;
            list[i] = res.list;
            signal[i] = res.signal;
            core_enrichment[i] = res.core_enrichment;
        } else {
            es[i] = 0.0;
            rank[i] = 0;
            tags[i] = 0.0;
            list[i] = 0.0;
            signal[i] = 0.0;
            core_enrichment[i] = "";
        }
    }
    
    std::vector<std::vector<double>> perm_es(n_sets, std::vector<double>(nPerm));
    std::mt19937 rng(static_cast<uint32_t>(seed));
    
    if (method == "permute") {
        // Label permutation: shuffle indices once per permutation
        std::vector<int> perm_idx(n_genes);
        std::iota(perm_idx.begin(), perm_idx.end(), 0);
        
        for (int p = 0; p < nPerm; ++p) {
            std::shuffle(perm_idx.begin(), perm_idx.end(), rng);
            for (int i = 0; i < n_sets; ++i) {
                if (gs_sizes[i] > 0) {
                    perm_es[i][p] = calculate_es_permute(weights, gs_bools[i], perm_idx);
                } else {
                    perm_es[i][p] = 0.0;
                }
            }
        }
    } else {
        // Random sampling: sample K positions for each set
        std::vector<int> universe(n_genes);
        std::iota(universe.begin(), universe.end(), 0);
        
        for (int i = 0; i < n_sets; ++i) {
            int k = gs_sizes[i];
            if (k == 0) {
                for (int p = 0; p < nPerm; ++p) perm_es[i][p] = 0.0;
                continue;
            }
            
            std::vector<int> sample(k);
            for (int p = 0; p < nPerm; ++p) {
                // Partial shuffle to get k random indices
                for (int j = 0; j < k; ++j) {
                    std::uniform_int_distribution<> dis(j, n_genes - 1);
                    int swap_idx = dis(rng);
                    std::swap(universe[j], universe[swap_idx]);
                    sample[j] = universe[j];
                }
                std::sort(sample.begin(), sample.end());
                perm_es[i][p] = calculate_es_sparse(weights, sample);
            }
        }
    }
    
    Rcpp::NumericVector pvalues(n_sets);
    Rcpp::NumericVector nes(n_sets);
    
    for (int i = 0; i < n_sets; ++i) {
        double obs_es = es[i];
        
        if (gs_sizes[i] == 0) {
            pvalues[i] = 1.0;
            nes[i] = 0.0;
            continue;
        }
        
        int count_ge_es = 0;
        int count_le_es = 0;
        double sum_pos_es = 0.0;
        double sum_neg_es = 0.0;
        int count_pos = 0;
        int count_neg = 0;

        for (int p = 0; p < nPerm; ++p) {
            double pes = perm_es[i][p];
            if (pes >= obs_es) count_ge_es++;
            if (pes <= obs_es) count_le_es++;
            if (pes >= 0) { sum_pos_es += pes; count_pos++; }
            else { sum_neg_es += pes; count_neg++; }
        }

        // Sign-conditioned p-value (same-side denominator), as in fgsea and the multilevel engine.
        double p_ge = (count_ge_es + 1.0) / (count_pos + 1.0);
        double p_le = (count_le_es + 1.0) / (count_neg + 1.0);
        pvalues[i] = std::min(p_le, p_ge);
        
        if (obs_es > 0) {
            double mean_pos = (count_pos > 0 && sum_pos_es > 0.0) ? (sum_pos_es / count_pos) : 1.0;
            nes[i] = obs_es / mean_pos;
        } else if (obs_es < 0) {
            double mean_neg = (count_neg > 0 && sum_neg_es < 0.0) ? (sum_neg_es / count_neg) : -1.0;
            nes[i] = obs_es / std::abs(mean_neg);
        } else {
            nes[i] = 0.0;
        }
    }
    
    Rcpp::CharacterVector leading_edge_str(n_sets);
    for (int i = 0; i < n_sets; ++i) {
        std::stringstream ss;
        ss << "tags=" << std::round(tags[i] * 100) << "%"
           << ", list=" << std::round(list[i] * 100) << "%"
           << ", signal=" << std::round(signal[i] * 100) << "%";
        leading_edge_str[i] = ss.str();
    }
    
    return Rcpp::DataFrame::create(
        Rcpp::Named("GeneSet") = gene_set_names,
        Rcpp::Named("ES") = es,
        Rcpp::Named("NES") = nes,
        Rcpp::Named("PValue") = pvalues,
        Rcpp::Named("Size") = Rcpp::wrap(gs_sizes),
        Rcpp::Named("rank") = rank,
        Rcpp::Named("leading_edge") = leading_edge_str,
        Rcpp::Named("core_enrichment") = core_enrichment
    );
}

} // namespace enrichit

// Adaptive GSEA with early-stopping and geometric batch scaling
namespace enrichit {

Rcpp::DataFrame gsea_adaptive(const Rcpp::NumericVector& stats,
                              const Rcpp::List& gene_sets,
                              const Rcpp::CharacterVector& gene_set_names,
                              int minPerm,
                              int maxPerm,
                              double pvalThreshold,
                              double exponent,
                              std::string method,
                              int seed) {
    
    int n_sets = gene_sets.size();
    int n_genes = stats.size();
    
    std::vector<double> weights = compute_abs_weights(stats, exponent);
    Rcpp::CharacterVector gene_names = stats.names();
    
    SexpStringMap gene_map;
    gene_map.build_positional(gene_names);
    
    std::vector<std::vector<bool>> gs_bools(n_sets, std::vector<bool>(n_genes, false));
    std::vector<int> gs_sizes(n_sets, 0);
    
    for (int i = 0; i < n_sets; ++i) {
        Rcpp::CharacterVector gs = gene_sets[i];
        int count = 0;
        for (R_xlen_t j = 0; j < gs.size(); ++j) {
            int pos = gene_map.find(STRING_ELT(gs, j));
            if (pos >= 0 && !gs_bools[i][pos]) {
                gs_bools[i][pos] = true;
                count++;
            }
        }
        gs_sizes[i] = count;
    }
    
    // Calculate observed ES and details for all gene sets
    Rcpp::NumericVector es(n_sets);
    Rcpp::IntegerVector rank(n_sets);
    Rcpp::NumericVector tags(n_sets);
    Rcpp::NumericVector list(n_sets);
    Rcpp::NumericVector signal(n_sets);
    Rcpp::CharacterVector core_enrichment(n_sets);
    
    for (int i = 0; i < n_sets; ++i) {
        if (gs_sizes[i] > 0) {
            GSEA_Result res = calculate_es_details(weights, gs_bools[i], gene_names);
            es[i] = res.ES;
            rank[i] = res.rank;
            tags[i] = res.tags;
            list[i] = res.list;
            signal[i] = res.signal;
            core_enrichment[i] = res.core_enrichment;
        } else {
            es[i] = 0.0;
            rank[i] = 0;
            tags[i] = 0.0;
            list[i] = 0.0;
            signal[i] = 0.0;
            core_enrichment[i] = "";
        }
    }
    
    // Adaptive permutation results
    Rcpp::NumericVector pvalues(n_sets);
    Rcpp::NumericVector nes(n_sets);
    Rcpp::IntegerVector actual_perms(n_sets);
    
    // Process each gene set with adaptive permutation
    #ifdef _OPENMP
    #pragma omp parallel for schedule(dynamic)
    #endif
    for (int i = 0; i < n_sets; ++i) {
        double obs_es = es[i];
        
        if (gs_sizes[i] == 0) {
            pvalues[i] = 1.0;
            nes[i] = 0.0;
            actual_perms[i] = 0;
            continue;
        }
        
        // Thread-local RNG for thread safety
        std::mt19937 rng(static_cast<uint32_t>(seed + i * 1000));
        
        int total_perms = 0;
        int count_ge_es = 0;
        int count_le_es = 0;
        double sum_pos_es = 0.0;
        double sum_neg_es = 0.0;
        int count_pos = 0;
        int count_neg = 0;
        
        int batch_size = minPerm;
        bool converged = false;
        
        // Prepare for sampling method
        std::vector<int> universe(n_genes);
        std::iota(universe.begin(), universe.end(), 0);
        int k = gs_sizes[i];
        std::vector<int> sample(k);
        
        // Prepare for permute method
        std::vector<int> perm_idx(n_genes);
        std::iota(perm_idx.begin(), perm_idx.end(), 0);
        
        while (!converged && total_perms < maxPerm) {
            // A batch may be larger than the remaining budget: minPerm can
            // exceed maxPerm, and geometric growth can overshoot. Count only
            // the permutations actually drawn, otherwise nPerm over-reports.
            int effective_batch = std::min(batch_size, maxPerm - total_perms);
            if (effective_batch <= 0) break;

            // Run batch of permutations
            for (int p = 0; p < effective_batch; ++p) {
                double perm_es;
                
                if (method == "permute") {
                    std::shuffle(perm_idx.begin(), perm_idx.end(), rng);
                    perm_es = calculate_es_permute(weights, gs_bools[i], perm_idx);
                } else {
                    // Sample method - faster
                    for (int j = 0; j < k; ++j) {
                        std::uniform_int_distribution<> dis(j, n_genes - 1);
                        int swap_idx = dis(rng);
                        std::swap(universe[j], universe[swap_idx]);
                        sample[j] = universe[j];
                    }
                    std::sort(sample.begin(), sample.end());
                    perm_es = calculate_es_sparse(weights, sample);
                }
                
                // Update counts
                if (perm_es >= obs_es) count_ge_es++;
                if (perm_es <= obs_es) count_le_es++;
                if (perm_es >= 0) { sum_pos_es += perm_es; count_pos++; }
                else { sum_neg_es += perm_es; count_neg++; }
            }
            
            total_perms += effective_batch;

            // Calculate current p-value
            double current_pval = std::min(
                (count_le_es + 1.0) / (count_neg + 1.0),
                (count_ge_es + 1.0) / (count_pos + 1.0)
            );
            
            // Early stopping conditions
            if (total_perms >= minPerm) {
                if (current_pval > pvalThreshold) {
                    // Not significant, stop early
                    converged = true;
                } else if (total_perms >= maxPerm) {
                    // Reached max, stop
                    converged = true;
                } else {
                    // Significant, increase batch size geometrically
                    batch_size = std::min(batch_size * 2, maxPerm - total_perms);
                    if (batch_size <= 0) converged = true;
                }
            }
        }
        
        // Final p-value and NES calculation
        pvalues[i] = std::min(
            (count_le_es + 1.0) / (count_neg + 1.0),
            (count_ge_es + 1.0) / (count_pos + 1.0)
        );
        actual_perms[i] = total_perms;
        
        if (obs_es > 0) {
            double mean_pos = (count_pos > 0 && sum_pos_es > 0.0) ? (sum_pos_es / count_pos) : 1.0;
            nes[i] = obs_es / mean_pos;
        } else if (obs_es < 0) {
            double mean_neg = (count_neg > 0 && sum_neg_es < 0.0) ? (sum_neg_es / count_neg) : -1.0;
            nes[i] = obs_es / std::abs(mean_neg);
        } else {
            nes[i] = 0.0;
        }
    }
    
    // Create leading edge strings
    Rcpp::CharacterVector leading_edge_str(n_sets);
    for (int i = 0; i < n_sets; ++i) {
        std::stringstream ss;
        ss << "tags=" << std::round(tags[i] * 100) << "%"
           << ", list=" << std::round(list[i] * 100) << "%"
           << ", signal=" << std::round(signal[i] * 100) << "%";
        leading_edge_str[i] = ss.str();
    }
    
    return Rcpp::DataFrame::create(
        Rcpp::Named("GeneSet") = gene_set_names,
        Rcpp::Named("ES") = es,
        Rcpp::Named("NES") = nes,
        Rcpp::Named("PValue") = pvalues,
        Rcpp::Named("Size") = Rcpp::wrap(gs_sizes),
        Rcpp::Named("nPerm") = actual_perms,
        Rcpp::Named("rank") = rank,
        Rcpp::Named("leading_edge") = leading_edge_str,
        Rcpp::Named("core_enrichment") = core_enrichment
    );
}

} // namespace enrichit

// [[Rcpp::export]]
Rcpp::DataFrame gsea_cpp(const Rcpp::NumericVector& stats,
                         const Rcpp::List& gene_sets,
                         const Rcpp::CharacterVector& gene_set_names,
                         int nPerm = 1000,
                         double exponent = 1.0,
                         std::string method = "sample",
                         int seed = 12345) {
    return enrichit::gsea(stats, gene_sets, gene_set_names, nPerm, exponent, method, seed);
}

// [[Rcpp::export]]
Rcpp::DataFrame gsea_adaptive_cpp(const Rcpp::NumericVector& stats,
                                  const Rcpp::List& gene_sets,
                                  const Rcpp::CharacterVector& gene_set_names,
                                  int minPerm = 1000,
                                  int maxPerm = 100000,
                                  double pvalThreshold = 0.1,
                                  double exponent = 1.0,
                                  std::string method = "sample",
                                  int seed = 12345) {
    return enrichit::gsea_adaptive(stats, gene_sets, gene_set_names, minPerm, maxPerm, pvalThreshold, exponent, method, seed);
}
