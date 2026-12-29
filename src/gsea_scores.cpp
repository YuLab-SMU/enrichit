#include "enrichit.h"
#include <Rmath.h>
#include <cmath>
#include <cstdio>
#include <algorithm>

// [[Rcpp::export]]
Rcpp::DataFrame gsea_scores_cpp(const Rcpp::NumericVector& stats,
                                const Rcpp::LogicalVector& in_set,
                                double exponent) {
    int N = stats.size();
    Rcpp::NumericVector running_es(N);
    Rcpp::IntegerVector position(N);
    Rcpp::NumericVector x(N);

    double N_R = 0.0;
    int N_H = 0;
    bool unit_exp = (std::abs(exponent - 1.0) <= 1.4901161193847656e-8);

    for (int i = 0; i < N; ++i) {
        if (in_set[i] == TRUE) {
            N_R += unit_exp ? std::abs(stats[i]) : std::pow(std::abs(stats[i]), exponent);
            N_H++;
        }
        x[i] = i + 1;
    }

    // All hits have zero weight: there is no enrichment to draw. Keep the
    // curve consistent with the ES sentinel (gsea_es_all_cpp returns 0 and
    // gsea_leading_edge_details returns an empty leading edge) instead of
    // drawing a spurious miss-only curve.
    if (N_R == 0.0 || !std::isfinite(N_R)) {
        Rcpp::NumericVector flat(N, 0.0);
        Rcpp::IntegerVector none(N, 0);
        return Rcpp::DataFrame::create(
            Rcpp::Named("x") = x,
            Rcpp::Named("runningScore") = flat,
            Rcpp::Named("position") = none
        );
    }

    double P_hit = 0.0;
    double P_miss = 0.0;
    double N_miss = static_cast<double>(N - N_H);

    for (int i = 0; i < N; ++i) {
        if (in_set[i] == TRUE) {
            double w = unit_exp ? std::abs(stats[i]) : std::pow(std::abs(stats[i]), exponent);
            P_hit += w / N_R;
            position[i] = 1;
        } else {
            if (N_miss != 0.0) {
                P_miss += 1.0 / N_miss;
            }
            position[i] = 0;
        }
        running_es[i] = P_hit - P_miss;
    }

    return Rcpp::DataFrame::create(
        Rcpp::Named("x") = x,
        Rcpp::Named("runningScore") = running_es,
        Rcpp::Named("position") = position
    );
}

namespace {

// Maps each unique non-NA gene name in `gene_names` to a linked list of all its
// 0-based positions in `gene_names`, matching `!is.na(match(genes, geneSet))`
// even when `names(geneList)` contains duplicate gene identifiers.
struct RankedNameIndex {
    enrichit::SexpStringMap dense_map;
    std::vector<int> first_pos;
    std::vector<int> next_pos;

    void build(const Rcpp::CharacterVector& gene_names) {
        int N = gene_names.size();
        int n_uniq = dense_map.build_dense(gene_names);
        first_pos.assign(n_uniq, -1);
        std::vector<int> last_pos(n_uniq, -1);
        next_pos.assign(N, -1);
        for (int i = 0; i < N; ++i) {
            SEXP s = STRING_ELT(gene_names, i);
            int uid = dense_map.find(s);
            if (uid < 0) continue;
            if (first_pos[uid] < 0) {
                first_pos[uid] = i;
            } else {
                next_pos[last_pos[uid]] = i;
            }
            last_pos[uid] = i;
        }
    }

    void collect_hits(const Rcpp::CharacterVector& gs,
                      std::vector<int>& seen_uid_stamp,
                      int stamp,
                      std::vector<int>& hits_out) {
        hits_out.clear();
        for (R_xlen_t j = 0; j < gs.size(); ++j) {
            int uid = dense_map.find(STRING_ELT(gs, j));
            if (uid >= 0 && seen_uid_stamp[uid] != stamp) {
                seen_uid_stamp[uid] = stamp;
                for (int p = first_pos[uid]; p >= 0; p = next_pos[p]) {
                    hits_out.push_back(p);
                }
            }
        }
        if (hits_out.size() > 1) {
            std::sort(hits_out.begin(), hits_out.end());
        }
    }
};

} // anonymous namespace

// Compute the classic weighted enrichment score (ES) for many gene sets at once.
// [[Rcpp::export]]
Rcpp::NumericVector gsea_es_all_cpp(const Rcpp::NumericVector& stats,
                                    const Rcpp::List& gene_sets,
                                    double exponent,
                                    std::string scoreType) {
    int n_sets = gene_sets.size();
    int N = stats.size();
    Rcpp::NumericVector es_out(n_sets);
    if (N == 0 || n_sets == 0) {
        return es_out;
    }

    Rcpp::CharacterVector gene_names = stats.names();
    RankedNameIndex name_idx;
    name_idx.build(gene_names);

    bool unit_exp = (std::abs(exponent - 1.0) <= 1.4901161193847656e-8);
    std::vector<double> weights(N);
    for (int i = 0; i < N; ++i) {
        weights[i] = unit_exp ? std::abs(stats[i]) : std::pow(std::abs(stats[i]), exponent);
    }

    std::vector<int> seen_stamp(name_idx.dense_map.dense_size(), 0);
    std::vector<int> hits;
    hits.reserve(256);

    for (int s = 0; s < n_sets; ++s) {
        Rcpp::CharacterVector gs = gene_sets[s];
        name_idx.collect_hits(gs, seen_stamp, s + 1, hits);
        if (hits.empty()) {
            es_out[s] = 0.0;
            continue;
        }

        int N_H = static_cast<int>(hits.size());
        double N_R = 0.0;
        for (int idx : hits) {
            N_R += weights[idx];
        }
        if (N_R == 0.0 || !std::isfinite(N_R)) {
            es_out[s] = 0.0;
            continue;
        }

        double N_miss = static_cast<double>(N - N_H);
        double dec_per_miss = (N_miss > 0.0) ? 1.0 / N_miss : 0.0;
        double P_hit = 0.0, P_miss = 0.0;
        double max_dev = 0.0, min_dev = 0.0;
        int last_idx = -1;

        auto update = [&](double dev) {
            if (dev > max_dev) max_dev = dev;
            if (dev < min_dev) min_dev = dev;
        };

        for (int idx : hits) {
            int misses = idx - last_idx - 1;
            if (misses > 0 && N_miss > 0.0) {
                P_miss += misses * dec_per_miss;
                update(P_hit - P_miss);
            }
            P_hit += weights[idx] / N_R;
            update(P_hit - P_miss);
            last_idx = idx;
        }
        int remaining = N - 1 - last_idx;
        if (remaining > 0 && N_miss > 0.0) {
            P_miss += remaining * dec_per_miss;
            update(P_hit - P_miss);
        }

        if (scoreType == "pos") {
            es_out[s] = max_dev;
        } else if (scoreType == "neg") {
            es_out[s] = min_dev;
        } else {
            es_out[s] = (std::abs(max_dev) >= std::abs(min_dev)) ? max_dev : min_dev;
        }
    }
    return es_out;
}

// Batch leading-edge computation matching gsea_leading_edge_details() across
// many gene sets in O(N + sum(|gs| log |gs|)) without per-set O(N) R vectors.
// [[Rcpp::export]]
Rcpp::DataFrame gsea_leading_edge_batch_cpp(const Rcpp::NumericVector& stats,
                                            const Rcpp::List& gene_sets,
                                            double exponent,
                                            std::string scoreType) {
    if (Rf_isNull(stats.attr("names"))) {
        Rcpp::stop("geneList must be a named numeric vector");
    }
    int N = stats.size();
    for (int i = 0; i < N; ++i) {
        if (!R_finite(stats[i])) {
            Rcpp::stop("Not all stats values are finite numbers");
        }
    }

    int n_sets = gene_sets.size();
    Rcpp::IntegerVector out_rank(n_sets);
    Rcpp::CharacterVector out_ledge(n_sets);
    Rcpp::CharacterVector out_core(n_sets);

    const char* zero_ledge = "tags=0%, list=0%, signal=0%";
    if (N == 0 || n_sets == 0) {
        for (int s = 0; s < n_sets; ++s) {
            out_rank[s] = 0;
            out_ledge[s] = zero_ledge;
            out_core[s] = "";
        }
        return Rcpp::DataFrame::create(
            Rcpp::Named("rank") = out_rank,
            Rcpp::Named("leading_edge") = out_ledge,
            Rcpp::Named("core_enrichment") = out_core
        );
    }

    Rcpp::CharacterVector gene_names = stats.names();
    RankedNameIndex name_idx;
    name_idx.build(gene_names);

    bool unit_exp = (std::abs(exponent - 1.0) <= 1.4901161193847656e-8);
    std::vector<double> weights(N);
    for (int i = 0; i < N; ++i) {
        weights[i] = unit_exp ? std::abs(stats[i]) : std::pow(std::abs(stats[i]), exponent);
    }

    std::vector<int> seen_stamp(name_idx.dense_map.dense_size(), 0);
    std::vector<int> hits;
    hits.reserve(256);
    std::string core_buf;
    core_buf.reserve(512);
    char ledge_buf[96];

    for (int s = 0; s < n_sets; ++s) {
        Rcpp::CharacterVector gs = gene_sets[s];
        name_idx.collect_hits(gs, seen_stamp, s + 1, hits);
        int N_H = static_cast<int>(hits.size());
        if (N_H == 0) {
            out_rank[s] = 0;
            out_ledge[s] = zero_ledge;
            out_core[s] = "";
            continue;
        }

        long double N_R_ld = 0.0L;
        for (int idx : hits) {
            N_R_ld += weights[idx];
        }
        double N_R = static_cast<double>(N_R_ld);
        if (!std::isfinite(N_R) || N_R == 0.0) {
            out_rank[s] = 0;
            out_ledge[s] = zero_ledge;
            out_core[s] = "";
            continue;
        }

        int N_miss_int = N - N_H;
        double d_miss = static_cast<double>(N_miss_int);

        // Evaluate critical extremum candidates in strictly increasing index order.
        // Within any miss-only interval [a, b], running score decreases strictly
        // with miss count k, so maxima can only occur at left endpoint a
        // (relevant at idx = 0 when h_0 > 0) or at hits, and minima can only occur
        // at right endpoints b (h_m - 1 or N - 1) or at hits.
        // Accumulate N_R and cum_hit in long double (matching R's sum/cumsum) and
        // divide integer miss count k / N_miss directly to match R bit-for-bit.
        bool has_init = false;
        double max_es = 0.0, min_es = 0.0;
        int max_idx = 0, min_idx = 0;
        bool non_finite = false;

        auto observe = [&](int idx, double dev) {
            if (!std::isfinite(dev)) {
                non_finite = true;
                return;
            }
            if (!has_init) {
                max_es = min_es = dev;
                max_idx = min_idx = idx;
                has_init = true;
            } else {
                if (dev > max_es) {
                    max_es = dev;
                    max_idx = idx;
                }
                if (dev < min_es) {
                    min_es = dev;
                    min_idx = idx;
                }
            }
        };

        long double cum_hit_ld = 0.0L;
        if (hits[0] > 0) {
            double miss_0 = (N_miss_int > 0) ? (1.0 / d_miss) : 0.0;
            observe(0, -miss_0);
        }

        for (int m = 0; m < N_H; ++m) {
            int h = hits[m];
            int prev_boundary = (m == 0) ? 1 : (hits[m - 1] + 1);
            if (h > prev_boundary && N_miss_int > 0) {
                int k_miss_pre = h - m;
                observe(h - 1, static_cast<double>(cum_hit_ld) - static_cast<double>(k_miss_pre) / d_miss);
            }
            cum_hit_ld += weights[h] / N_R;
            int k_miss_hit = h - m;
            double miss_hit = (N_miss_int > 0) ? (static_cast<double>(k_miss_hit) / d_miss) : 0.0;
            observe(h, static_cast<double>(cum_hit_ld) - miss_hit);
        }

        if (hits[N_H - 1] < N - 1 && N_miss_int > 0) {
            // Exact endpoint value matching cumsum(hit_inc)[N] - (cumsum(!in_set)[N] / N_miss)
            observe(N - 1, static_cast<double>(cum_hit_ld) - 1.0);
        }

        if (non_finite || !has_init) {
            out_rank[s] = 0;
            out_ledge[s] = zero_ledge;
            out_core[s] = "";
            continue;
        }

        int peak_idx = 0;
        double es = 0.0;
        if (scoreType == "pos") {
            peak_idx = max_idx;
            es = max_es;
        } else if (scoreType == "neg") {
            peak_idx = min_idx;
            es = min_es;
        } else {
            if (std::abs(max_es) >= std::abs(min_es)) {
                peak_idx = max_idx;
                es = max_es;
            } else {
                peak_idx = min_idx;
                es = min_es;
            }
        }

        int rank_val = 0;
        double list_frac = 0.0;
        int start_m = 0, end_m = 0;

        if (es >= 0.0) {
            rank_val = peak_idx + 1;
            list_frac = static_cast<double>(peak_idx + 1) / static_cast<double>(N);
            start_m = 0;
            end_m = static_cast<int>(std::upper_bound(hits.begin(), hits.end(), peak_idx) - hits.begin());
        } else {
            rank_val = N - peak_idx;
            list_frac = static_cast<double>(N - peak_idx) / static_cast<double>(N);
            start_m = static_cast<int>(std::lower_bound(hits.begin(), hits.end(), peak_idx) - hits.begin());
            end_m = N_H;
        }

        int hits_in_ledge = end_m - start_m;
        core_buf.clear();
        for (int m = start_m; m < end_m; ++m) {
            if (m > start_m) core_buf.push_back('/');
            SEXP gn = STRING_ELT(gene_names, hits[m]);
            if (gn != NA_STRING) {
                core_buf.append(Rf_translateCharUTF8(gn));
            }
        }

        double tags_frac = static_cast<double>(hits_in_ledge) / static_cast<double>(N_H);
        double signal_frac = tags_frac * (1.0 - list_frac) *
                             (static_cast<double>(N) / static_cast<double>(std::max(N_miss_int, 1)));

        int tags_pct   = static_cast<int>(R::fround(tags_frac * 100.0, 0));
        int list_pct   = static_cast<int>(R::fround(list_frac * 100.0, 0));
        int signal_pct = static_cast<int>(R::fround(signal_frac * 100.0, 0));
        std::snprintf(ledge_buf, sizeof(ledge_buf),
                      "tags=%d%%, list=%d%%, signal=%d%%",
                      tags_pct, list_pct, signal_pct);

        out_rank[s] = rank_val;
        out_ledge[s] = ledge_buf;
        out_core[s] = Rf_mkCharLenCE(core_buf.data(), static_cast<int>(core_buf.size()), CE_UTF8);
    }

    return Rcpp::DataFrame::create(
        Rcpp::Named("rank") = out_rank,
        Rcpp::Named("leading_edge") = out_ledge,
        Rcpp::Named("core_enrichment") = out_core
    );
}
