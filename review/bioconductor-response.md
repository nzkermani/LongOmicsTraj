# Response to Bioconductor review

[Bioconductor review #125](https://github.com/Bioconductor/BiocContributions/issues/125)

This is an unposted working response for resolve-bioccheck-notes.
The validated package source passed its checks, but this is not a completed
review response. See [the remaining-note disposition](bioccheck-notes.md).
Long functions, some documentation formatting, subscription confirmation and
the metadata questions below remain open.

| Review item | Changes and evidence |
|---|---|
| Background and comparison with existing software | Replaced the placeholder main vignette with motivation, scope, installation and an executed workflow. Added a comparison table covering both CRAN task views and Bioconductor TimeCourse, Clustering and NetworkInference tools. The text explains when to use modelling, numerical clustering, time warping, OTS queries and regulatory network inference. |
| Long functions and anonymous functions | Extracted stages for input validation, assay preparation, model fitting, trajectory construction, clustering, model selection and plotting. FlexMix candidate fitting, LMM feature fitting, consensus decisions and estimator-table extraction now have named internal functions. Helpers receive explicit inputs and return the values required by the next stage. |
| Focused unit tests and coverage | Added tests for extracted filtering/scaling and consensus helpers, component validation, estimation, Boolean queries, estimator comparisons, FlexMix and clustered trajectory plots. R 4.6.2 validation passed 226 assertions without test failures or warnings. Coverage is 80.36%, compared with 46.44% in the review. |
| S4 accessors and validity | Added replacement methods for all container components, plus getters for settings, history and cache. Getters and setters explicitly validate objects. Added a LongOmicsTraj constructor and a class validity method that validates the contained MultiAssayExperiment and DataFrame objects. Direct slot access is confined to validity and accessor implementation. |
| Preserve Bioconductor representations | Component accessors return native Bioconductor objects. VMM combination, threshold combination, adjacent-change calculation and estimator comparison preserve DataFrame objects. Local conversions remain at plotting, reshaping and model APIs requiring ordinary tabular data. These conversions leave the stored components intact. |
| NEWS and generated HTML | Retained NEWS.md and removed the duplicate NEWS.txt. Removed the generated glucold-example.html and added source/build exclusions for generated and development files. |
| Unused imports | Retained BiocParallel, emmeans, lme4 and mgcv because the current model-fitting implementation calls their APIs. The imported methods functions are listed selectively. |
| Funding | Added the Medical Research Council with the fnd role and partial PRISM support under grant MR/T010371/1. |
| Vignette authorship and format | Corrected the main vignette author. The GLUCOLD vignette now uses BiocStyle HTML. Increased the trajectory-arm plotting area and reduced the number of displayed arms to improve label spacing. |
| Runnable examples | Added examples for clustering, both spaghetti plotting functions, the container constructor, spatial agreement and a small FlexMix fit. A shared two-feature example executes all four estimators. Redundant slow examples were removed; no donttest examples remain. |
| Data-generation code | Added scripts for GEO probe-to-symbol averaging, metadata mappings and generation of the four packaged example objects. The fixed 71-gene example manifest is recorded separately. Independently verified the distributed 71-by-221 expression matrix against GEO GSE36221 and GPL6244 annotations. Maximum absolute difference was 6.22e-15, and all clinical rows matched. The supplied Marchi upregulated placeholder was excluded from the reconstruction. |
| Documentation checks | Generated documentation from roxygen sources. The source-directory codoc command reports dynamically defined S4 generics as absent. Their definitions, exports, method dispatch and examples are exercised by the package tests and installed-package checks. |
| Suppressed warnings and commented code | Removed the numeric-cluster conversion suppression and the blanket suppression in spatial agreement. Removed the identified commented-out function calls. |

## Validation and open requests

[Successful workflow](https://github.com/nzkermani/LongOmicsTraj/actions/runs/49264556418)
for package-source commit `7a672f2a26c0828cc48854ee2d36d2a14732ae36`:

- R 4.6.2 and Bioconductor 3.24.
- R CMD check: Status: OK, with no errors, warnings or notes.
- Tests: 226 assertions passed, without failures, warnings or skips.
- Examples and vignette rebuilding passed; coverage: 80.36%.
- BiocCheck 1.48.1: no errors, no warnings, five notes.

The printing, diagnostic-paste and donttest notes no longer appear.
[The detailed disposition](bioccheck-notes.md) distinguishes the NEWS
source-tree false positive and proposed layout exceptions from work still open.

The literal-line request remains open: 77 functions exceed 50 lines, the
longest is 143 lines, and eleven functions still span at least 100 lines.
A separate count of at most 48 statements is not an exemption from the
reviewer's explicit request concerning literal lines. Some vignette code and
prose formatting can also still be improved. Mailing-list subscription awaits
maintainer confirmation.

Separate unchecked requests also need resolution: justify the existing GPL-3
licensing choice or obtain a decision on the requested alternative; and
address the missing BiocType field while Software remains in biocViews.
No licensing intent is assumed.

Do not post this draft as a completed response until these items have been
resolved or explicitly accepted. Main and staging remain unchanged.
