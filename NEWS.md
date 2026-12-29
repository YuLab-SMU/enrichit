# enrichit 0.2.8.002

- `ora_gson()`, `ora()`, and C++ ORA/GSEA engines now strip `NA_character_` cleanly (while keeping literal `"NA"` symbols) and deduplicate `(gsid, gene)` pairs before counting `SetSize`, `zScore`, and `oddsRatio` (2026-12-28)
- `gsea()` validates `nPermSimple` up front, guards degenerate zero-sum/non-finite weights and NES means in sparse rankings, and replaces the per-set R leading-edge loop with a batched C++ kernel (`gsea_leading_edge_batch_cpp()`) producing identical output (2026-12-28)
- `bayes_enrich()` is now idempotent on repeated calls (dropping previous Bayesian columns, preserving row names, and avoiding duplicate method tags) and uses zero-copy differential log-likelihood updates with identical RNG draws (2026-12-28)
- `setReadable()` avoids hyphen key collisions on `compareClusterResult` objects and handles empty result tables safely (2026-12-28)
- Leading-edge rank and core genes now use identical `long double` hit accumulation and integer miss-count division in both R and C++ paths, and `setReadable()`/`geneInCategory()` work on `compareClusterResult` objects even when `enrichplot` is not attached (2026-12-28)

# enrichit 0.2.8.001

- `setReadable()` keeps the original gene ID when the OrgDb has no symbol for it, instead of writing `NA` into `geneID`/`core_enrichment` (enrichplot#231, 2026-12-09)

# enrichit 0.2.8

- Gene sets whose hits all have zero weight no longer produce a spurious enrichment score or leading edge; all GSEA engines now agree (2026-12-09)
- `output_space = "gene"` now keeps only features mapped to a gene target instead of being ignored (2026-12-09)
- `dsea_scores(transform = "logcpm")` now scales samples correctly, and the logcpm path works without DESeq2 installed (2026-12-09)
- Multi-layer network enrichment uses a column-normalized transition matrix, so RWR converges; `extract_mnsea_subnetwork()` no longer fails on pathways with internal edges (2026-12-09)
- Weighted ORA rejects all-zero weights instead of silently returning unweighted p-values; ORA `zScore` is `NA` rather than `NaN` for degenerate sets (2026-12-09)
- Converted results keep their cutoff metadata, weighted GSEA keeps the ranked gene list, and invalid restart probabilities or edge weights are rejected (2026-12-09)
- `qvalue` no longer calls nearly every term significant on random gene lists; the estimate uses a fixed lambda instead of depending on the upper tail of the p-value distribution (2026-12-09)
- GSEA and ORA now agree when no term passes the cutoff: both return an empty result object instead of `NULL`, so downstream code can inspect the result normally. Bad input (no mappable gene, no gene set in the size range) still returns `NULL` (2026-12-09)
- `setReadable()` accepts `gene2Symbol`, a data.frame or named vector of ID-to-symbol mappings, for organisms without an `OrgDb` (2026-12-08)

# enrichit 0.2.7

- GSEA handles degenerate input and short permutation runs without producing misleading values (2026-10-27)
- `qvalueCutoff` is applied to each term separately; one term with an unestimable q-value no longer disables the cutoff for the whole table (2026-10-27)
- ORA results keep `DESize`, `UniverseSize` and `SetSize`, so `GeneRatio` and `BgRatio` can be checked from the table (2026-10-27)
- `dsea()` and `dsea_scores()` add design-aware GSEA on RNA-seq counts and per-sample gene-set scores (2026-10-18)
- `bayes_enrich()` uses a more realistic default error rate, so results on real data are no longer all zero (2026-10-26)
- Large ORA runs are much faster (a 13-cluster `compareCluster()` dropped from 381 s to 197 s), and gene IDs keep input order (2026-10-18)
- NSEA reports how many permutations actually ran (2026-10-27)

# enrichit 0.2.6

- Permutation-based GSEA p-values are corrected for two-sided scoring; p-values are no longer too small under a symmetric null (2026-10-06)
- `reportNA` keeps GSEA pathways with `NA` p-values (2026-10-04)
- Leading-edge results handle zero-overlap and non-finite scores correctly (2026-10-04)
- When q-value estimation fails, `qvalue` stays `NA` instead of silently reusing `p.adjust` (2026-10-05)
- Builds against Eigen 5 (2026-10-06)

# enrichit 0.2.5

- ORA results include `oddsRatio`, the effect size behind Fisher's test, alongside `FoldEnrichment` (2026-09-22)
- `as_enrichResult()` and `as_gseaResult()` build enrichit result objects from external tools (enrichr, g:Profiler, WebGestalt, fgsea) (2026-09-22)
- Non-finite gene statistics are reported clearly instead of aborting (2026-09-22)

# enrichit 0.2.4

- No more spurious package warnings when no input gene can be mapped (2026-09-17)

# enrichit 0.2.3

- NSEA uses whole-pipeline permutations by default, giving calibrated p-values on networked data; `significance = "internal"` keeps the old behaviour (2026-08-23)
- `nsea()` gains `significance`, `nPerm`, `seed` and `exponent`; `seed` makes results reproducible (2026-08-23)
- `prepare_network()` also accepts `mechgraph` objects (2026-08-23)

# enrichit 0.2.2

- GSEA's `pvalueCutoff` now requires both raw and adjusted p-values to pass, restoring significant-pathway counts comparable to older clusterProfiler/DOSE releases (2026-08-14)
- `seed` handling is explicit: `TRUE` uses a fixed default, `FALSE` draws a fresh seed, a number is reproducible (2026-08-14)

# enrichit 0.2.1

- GSEA applies gene-set size limits to the genes actually shared with the ranked list, not to the raw gene-set size (2026-08-04)

# enrichit 0.2.0

- Multi-omics support: `aggregate_omics()`, `aggregate_enrichment()`, `mnsea()`/`mnsea_gson()`, contribution tracing and subnetwork extraction; `conflict_policy` handles conflicting directions in signed statistics. Powers `clusterProfiler::mnseGO()` and friends (2026-06-24)
- Weighted enrichment: a `weight` argument for ORA and GSEA, using gene weights for background and ranked statistics (2026-06-23)
- Network-based enrichment: `nsea()`/`nsea_gson()` with random-walk propagation. Powers `clusterProfiler::nseGO()` and friends (2026-06-23)
- GSEA ranking is closer to fgsea's, reducing drift from the long-used backend (2026-06-22)
- Zero-overlap gene sets no longer inflate ORA multiple-testing correction (2026-06-22)

# enrichit 0.1.5

- `bayes_enrich()` and `bayes_summary()` add Bayesian selection of explanatory terms from ORA results (2026-06-16)

# enrichit 0.1.4

- Fixed term-name mapping in GSON helpers, which produced malformed `Description` columns in `groupGO()` (2026-04-06)

# enrichit 0.1.3

- GSEA results now follow the input gene-list order, fixing metric and colour alignment in `gseaplot()` (2026-03-10)

# enrichit 0.1.2

- More robust q-value estimation and p-value validation; faster ORA p-value calculation (2026-02-02)

# enrichit 0.1.1

- `setReadable()` converts gene IDs to any type, not just SYMBOL (2026-01-21)

# enrichit 0.1.0

- Fixed missing columns and `NA` or duplicate IDs in result tables; more informative output columns from `ora_gson()` (2026-01-11)

# enrichit 0.0.9

- Added leading-edge analysis for GSEA (2026-01-10)

# enrichit 0.0.8

- Fixed p-values in multilevel GSEA (2025-12-10)

# enrichit 0.0.7

- Added `gseaScores()` for scoring a single gene set (2025-12-07)

# enrichit 0.0.6

- Added a vignette (2025-12-07)

# enrichit 0.0.5

- Added multilevel GSEA (2025-12-06)

# enrichit 0.0.4

- Added adaptive early-stopping GSEA (2025-12-05)

# enrichit 0.0.3

- Added `ora_gson()` and `gsea_gson()`; moved helper functions and classes from DOSE (2025-12-05)

# enrichit 0.0.2

- Added `gsea()` (2025-12-04)

# enrichit 0.0.1

- Added `ora()` (2025-12-03)
