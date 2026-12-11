# Response to Bioconductor review

[Bioconductor review #125](https://github.com/Bioconductor/BiocContributions/issues/125)

This response accompanies the changes in the submission-review-fixes branch.
Final target-version build results must be checked before posting this response.

| Review item | Changes and evidence |
|---|---|
| Background and comparison with existing software | Replaced the placeholder main vignette with motivation, scope, installation and an executed workflow. Added a comparison table covering both CRAN task views and Bioconductor TimeCourse, Clustering and NetworkInference tools. The text explains when to use modelling, numerical clustering, time warping, OTS queries and regulatory network inference. |
| Long functions and anonymous functions | Extracted stages for input validation, assay preparation, model fitting, trajectory construction, clustering, model selection and plotting. FlexMix candidate fitting, LMM feature fitting, consensus decisions and estimator-table extraction now have named internal functions. Helpers receive explicit inputs and return the values required by the next stage. |
| Focused unit tests and coverage | Added tests for extracted filtering/scaling and consensus helpers, component validation, estimation, Boolean queries, estimator comparisons, FlexMix and clustered trajectory plots. Local coverage is 79.34%, compared with 46.44% in the review. |
| S4 accessors and validity | Added replacement methods for all container components, plus getters for settings, history and cache. Getters and setters explicitly validate objects. Added a LongOmicsTraj constructor and a class validity method that validates the contained MultiAssayExperiment and DataFrame objects. Direct slot access is confined to validity and accessor implementation. |
| Preserve Bioconductor representations | Component accessors return native Bioconductor objects. VMM combination, threshold combination, adjacent-change calculation and estimator comparison preserve DataFrame objects. Local conversions remain at plotting, reshaping and model APIs requiring ordinary tabular data. These conversions leave the stored components intact. |
| NEWS and generated HTML | Retained NEWS.md and removed the duplicate NEWS.txt. Removed the generated glucold-example.html and added source/build exclusions for generated and development files. |
| Unused imports | Retained BiocParallel, emmeans, lme4 and mgcv because the current model-fitting implementation calls their APIs. The imported methods functions are listed selectively. |
| Funding | Added the Medical Research Council with the fnd role and partial PRISM support under grant MR/T010371/1. |
| Vignette authorship and format | Corrected the main vignette author. The GLUCOLD vignette now uses BiocStyle HTML. Increased the trajectory-arm plotting area and reduced the number of displayed arms to improve label spacing. |
| Runnable examples | Added examples for clustering, both spaghetti plotting functions, the container constructor, spatial agreement and a small FlexMix fit. Longer multi-feature model examples explain their donttest status and how to run them explicitly. |
| Data-generation code | Added scripts for GEO probe-to-symbol averaging, metadata mappings and generation of the four packaged example objects. The fixed 71-gene example manifest is recorded separately. Independently verified the distributed 71-by-221 expression matrix against GEO GSE36221 and GPL6244 annotations. Maximum absolute difference was 6.22e-15, and all clinical rows matched. The supplied Marchi upregulated placeholder was excluded from the reconstruction. |
| Documentation checks | Generated documentation from roxygen sources. The source-directory codoc command reports dynamically defined S4 generics as absent. Their definitions, exports, method dispatch and examples are exercised by the package tests and installed-package checks. |
| Suppressed warnings and commented code | Removed the numeric-cluster conversion suppression and the blanket suppression in spatial agreement. Removed the identified commented-out function calls. |

The previous paste/collapse message note was explicitly accepted in the review.
The remaining donttest examples document their execution cost. Function-length,
line-width and indentation notes require assessment as code-style notes alongside
the extracted workflow stages.

Local validation uses R 4.5.3 and Bioconductor 3.22 in a temporary copy with the
minimum R requirement adjusted for that test only. The submission source retains
R >= 4.6.0. The draft pull request also runs checks on R 4.6. Report the final
R 4.6 check results before resubmission.
