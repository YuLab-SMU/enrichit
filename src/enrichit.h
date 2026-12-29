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

// Fast NA_STRING-safe string-to-int mapper exploiting R's global CHARSXP pool.
// R interns all pure-ASCII CHARSXPs with CE_ANY in R_StringHash, so pointer
// equality is exact for ASCII strings (zero std::string allocations). A lazy
// UTF-8 fallback handles mixed-encoding non-ASCII strings (e.g. Latin-1 vs UTF-8).
class SexpStringMap {
public:
    static inline bool is_ascii_charsxp(SEXP s) noexcept {
        const unsigned char* p = reinterpret_cast<const unsigned char*>(CHAR(s));
        int n = LENGTH(s);
        for (int i = 0; i < n; ++i) {
            if (p[i] >= 0x80u) return false;
        }
        return true;
    }

    void reserve(size_t n) {
        sexp_map_.reserve(n * 2 + 16);
        canonical_sexps_.reserve(n);
    }

    inline int insert_dense(SEXP s) {
        if (s == NA_STRING) return -1;
        auto it = sexp_map_.find(s);
        if (it != sexp_map_.end()) return it->second;

        if (is_ascii_charsxp(s)) {
            int id = static_cast<int>(canonical_sexps_.size());
            canonical_sexps_.push_back(s);
            sexp_map_.emplace(s, id);
            return id;
        }

        has_non_ascii_ = true;
        const void* vmax = vmaxget();
        const char* u8 = Rf_translateCharUTF8(s);
        int next_id = static_cast<int>(canonical_sexps_.size());
        auto res = utf8_map_.emplace(u8, next_id);
        vmaxset(vmax);
        int id = res.first->second;
        if (res.second) {
            canonical_sexps_.push_back(s);
        }
        sexp_map_.emplace(s, id);
        return id;
    }

    // Assigns dense IDs 0 .. size()-1 to unique non-NA strings
    int build_dense(const Rcpp::CharacterVector& vec) {
        R_xlen_t len = vec.size();
        reserve(static_cast<size_t>(len));
        for (R_xlen_t i = 0; i < len; ++i) {
            insert_dense(STRING_ELT(vec, i));
        }
        return static_cast<int>(canonical_sexps_.size());
    }

    // Maps each non-NA string in `vec` to its 0-based position `i` (last occurrence wins)
    void build_positional(const Rcpp::CharacterVector& vec) {
        R_xlen_t len = vec.size();
        sexp_map_.reserve(static_cast<size_t>(len) * 2 + 16);
        for (R_xlen_t i = 0; i < len; ++i) {
            SEXP s = STRING_ELT(vec, i);
            if (s == NA_STRING) continue;
            int pos = static_cast<int>(i);
            sexp_map_[s] = pos;
            if (!is_ascii_charsxp(s)) {
                has_non_ascii_ = true;
                const void* vmax = vmaxget();
                utf8_map_[Rf_translateCharUTF8(s)] = pos;
                vmaxset(vmax);
            }
        }
    }

    inline int find(SEXP s) {
        if (s == NA_STRING) return -1;
        auto it = sexp_map_.find(s);
        if (it != sexp_map_.end()) return it->second;
        if (!has_non_ascii_ || is_ascii_charsxp(s)) {
            return -1;
        }
        const void* vmax = vmaxget();
        const char* u8 = Rf_translateCharUTF8(s);
        auto uit = utf8_map_.find(u8);
        int id = (uit != utf8_map_.end()) ? uit->second : -1;
        vmaxset(vmax);
        sexp_map_.emplace(s, id);
        return id;
    }

    int dense_size() const noexcept {
        return static_cast<int>(canonical_sexps_.size());
    }

    inline SEXP canonical_sexp(int id) const noexcept {
        return canonical_sexps_[static_cast<size_t>(id)];
    }

private:
    std::unordered_map<SEXP, int, SEXPKeyHash> sexp_map_;
    std::unordered_map<std::string, int> utf8_map_;
    std::vector<SEXP> canonical_sexps_;
    bool has_non_ascii_ = false;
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
