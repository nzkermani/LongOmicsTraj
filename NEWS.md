# LongOmicsTraj NEWS

## LongOmicsTraj 0.99.5

### New features

* New `lot_joint_agreement()` estimates the probability that all groups share an OTS from joint bootstrap draws that re-estimate the workflow's centring in every draw, so it keeps the dependence between groups that centring creates. It is the preferred estimate of cross-group agreement; `lot_probabilistic_agreement()` treats groups as independent given the estimated centring.

### Bug fixes

* `lot_ots_probabilities(method = "model")` now draws independent random numbers for every feature. Before, one random vector was shared across features, which left each feature's probabilities unchanged in distribution but made draws dependent across features.

## LongOmicsTraj 0.99.4

### New features

* New `lot_ots_probabilities()` gives probabilistic Ordinal Trajectory States: for every feature and group, the probability of each OTS rather than a single label, from a moderated multivariate-t model of the subjects' changes (`method = "model"`, the default) or a bootstrap of subjects within groups (`method = "bootstrap"`). Thresholds and centring are those of the standard workflow.
* New `lot_probabilistic_agreement()` gives, for every feature, the probability that all groups share an OTS, and each group's most likely OTS.

## LongOmicsTraj 0.99.3

### New features

* New `lot_name_windows()` names clusters from any spatial domain method (BANKSY, GraphST, SpatialPCA, Seurat clustering, GASTON domains) as depth windows by user-supplied marker genes, without manual annotation. Its output goes into `lot_spatial_pseudobulk()` as `window_col`.
* `lot_spatial_pseudobulk()` and `lot_name_windows()` accept a `SummarizedExperiment`, `SingleCellExperiment` or `SpatialExperiment` directly (counts from `assay_name`, spot annotations from `colData()`). Seurat users pass the counts layer and `obj[[]]`; there is no Seurat dependency.
* The spatial vignette gains "Starting from clusters: Seurat, SpatialExperiment, BANKSY", a path that needs no depth model.

## LongOmicsTraj 0.99.2

* OTS now stands for Ordinal Trajectory States (previously Omics Trajectory Signatures) throughout the documentation, vignettes and printed output. Function names, arguments and results are unchanged.

## LongOmicsTraj 0.99.1

### New features

* `lot_compute_deltas()` gains a `center` argument (`"none"`, the default, `"median"` or `"mean"`). Centring removes visit-wide offsets that shift every feature in the same direction before changes are computed, which is needed when ordered "visits" are spatial windows (for example tissue depth) that can differ globally in capture efficiency or composition. The removed offsets are stored in `results$visit_centring`. Default behaviour is unchanged.
* `center = "relative"` removes only each group's deviation from the change shared by all groups, keeping shared (likely biological) shifts and removing group-specific (likely technical) ones. Recommended over `"median"` when there are three or more groups and many features may shift in one direction.
* New spatial helpers: `lot_consensus_restart()` picks a depth-model restart by agreement across restarts (label-free); `lot_spatial_pseudobulk()` turns spot- or cell-level counts plus a depth coordinate or layer labels into depth-window pseudobulk ready for `lot_create()`; `lot_topology_agreement()` measures how often features share the same topology across groups, with a permutation test.
* New vignette, "Spatial omics with LongOmicsTraj: a practical guide", taking spot-level counts through depth selection, pseudobulk, reproducibility, centring and cross-group queries.

## LongOmicsTraj 0.99.0

### New features

* Initial Bioconductor submission.
* Added methods for estimating longitudinal molecular trajectories using empirical, linear mixed-effects, generalized additive model (GAM), and maSigPro estimators.
* Introduced Ordinal Trajectory States (OTS) for classifying temporal molecular behaviour.
* Implemented topology-aware clustering and cluster evaluation utilities.
* Added a flexible topology-based query framework for retrieving molecular features matching simple or complex trajectory patterns across experimental groups and treatment arms.
* Included publication-quality visualisation functions for trajectories, topology composition, and cluster summaries.
* Added comprehensive documentation, runnable examples, unit tests, and vignettes.