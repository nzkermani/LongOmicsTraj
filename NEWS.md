# LongOmicsTraj NEWS

## LongOmicsTraj 0.99.5

* Internal helper functions renamed so that all internal names are 30
  characters or fewer. Exported functions are unchanged.
* The `print.lot_summary()` helpers now return the text of each section, and
  the print method writes it in one call; the printed output is unchanged.
* Added `inst/CITATION` for the bioRxiv preprint.
* Help-page examples and vignettes now show `DataFrame` results directly
  instead of converting them with `as.data.frame()`. Conversions remain only
  where the next step (dplyr, tidyr, ggplot2) needs a base `data.frame`.
* `show()` now lists the estimator as soon as trajectories are fitted,
  not only after OTS labels are assigned.
* `lot_from_lmm()` no longer prints repeated *pbkrtest*/*lmerTest* messages;
  it keeps only the marginal-mean estimates, which are unchanged.

## LongOmicsTraj 0.99.4

* matrixStats moved from Suggests to Imports, as the threshold,
  empirical-estimation and clustering code call it unconditionally.
* BiocParallel, lme4, emmeans and mgcv moved from Imports to Suggests; they are
  used only by `lot_from_lmm()` and `lot_from_gam()`, which check that they are
  installed. The corresponding tests skip when they are not.
* Fixed the x-axis label of `lot_plot_topology_deviation()`, which showed
  "u2212" instead of a minus sign.
* The GLUCOLD vignette now creates objects with the `LongOmicsTraj()`
  constructor and no longer contains commented-out code.
* The spatial vignette now uses BiocStyle, and its text matches the number of
  permutations used in the example.

## LongOmicsTraj 0.99.3

* Added an introductory vignette comparing related CRAN and Bioconductor tools.
* Added a container constructor, nested object validity checks, and validated
  component replacement methods. Package workflows use component accessors.
* Split clustering workflows into internal stages with explicit inputs and outputs.
* Removed generated vignette HTML and the duplicate NEWS.txt file.
* Added focused tests for component access and clustering stages.
* Acknowledged partial MRC PRISM support (MR/T010371/1).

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