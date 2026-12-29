#ifndef ENRICHIT_H
#define ENRICHIT_H

#include <Rcpp.h>
#include <cstdint>
#include <vector>
#include <string>
#include <unordered_set>
#include <unordered_map>

namespace enrichit {

struct SEXPKeyHash {
    size_t operator()(SEXP x) const noexcept {
        return std::hash<uintptr_t>()(reinterpret_cast<uintptr_t>(x));
    }
};

// Fast NA_STRING-safe string-to-int mapper exploiting R's global CHARSXP pool
// with UTF-8 fallback so identical strings with different R encodings still match.
class SexpStringMap {
public:
    void reserve(size_t n) {
        sexp_map_.reserve(n * 2 + 16);
        utf8_map_.reserve(n * 2 + 16);
    }

    // Assigns dense IDs 0 .. size()-1 to unique non-NA strings
    int build_dense(const Rcpp::CharacterVector& vec) {
        R_xlen_t len = vec.size();
        reserve(static_cast<size_t>(len));
        int next_id = 0;
        for (R_xlen_t i = 0; i < len; ++i) {
            SEXP s = STRING_ELT(vec, i);
            if (s == NA_STRING) continue;
            if (sexp_map_.find(s) != sexp_map_.end()) continue;
            const char* u8 = Rf_translateCharUTF8(s);
            auto res = utf8_map_.emplace(u8, next_id);
            int id = res.first->second;
            if (res.second) ++next_id;
            sexp_map_.emplace(s, id);
        }
        dense_size_ = next_id;
        return next_id;
    }

    // Maps each non-NA string in `vec` to its 0-based position `i` (last occurrence wins, matching map[g] = i)
    void build_positional(const Rcpp::CharacterVector& vec) {
        R_xlen_t len = vec.size();
        reserve(static_cast<size_t>(len));
        for (R_xlen_t i = 0; i < len; ++i) {
            SEXP s = STRING_ELT(vec, i);
            if (s == NA_STRING) continue;
            int pos = static_cast<int>(i);
            sexp_map_[s] = pos;
            utf8_map_[Rf_translateCharUTF8(s)] = pos;
        }
    }

    inline int find(SEXP s) {
        if (s == NA_STRING) return -1;
        auto it = sexp_map_.find(s);
        if (it != sexp_map_.end()) return it->second;
        const char* u8 = Rf_translateCharUTF8(s);
        auto uit = utf8_map_.find(u8);
        int id = (uit != utf8_map_.end()) ? uit->second : -1;
        sexp_map_.emplace(s, id);
        return id;
    }

    int dense_size() const noexcept { return dense_size_; }

private:
    std::unordered_map<SEXP, int, SEXPKeyHash> sexp_map_;
    std::unordered_map<std::string, int> utf8_map_;
    int dense_size_ = 0;
};

// ORA function declaration
Rcpp::DataFrame ora(const Rcpp::CharacterVector& gene,
                    const Rcpp::CharacterVector& universe,
                    const Rcpp::List& gene_sets,
                    const Rcpp::CharacterVector& gene_set_names);

// GSEA function declaration
Rcpp::DataFrame gsea(const Rcpp::NumericVector& stats,
                     const Rcpp::List& gene_sets,
                     const Rcpp::CharacterVector& gene_set_names,
                     int nPerm,
                     double exponent,
                     std::string method,
                     int seed);

// Adaptive GSEA function declaration
Rcpp::DataFrame gsea_adaptive(const Rcpp::NumericVector& stats,
                              const Rcpp::List& gene_sets,
                              const Rcpp::CharacterVector& gene_set_names,
                              int minPerm,
                              int maxPerm,
                              double pvalThreshold,
                              double exponent,
                              std::string method,
                              int seed);

} // namespace enrichit

#endif // ENRICHIT_H
