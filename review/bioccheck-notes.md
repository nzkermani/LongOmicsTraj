# Review of the remaining BiocCheck notes

## Current follow-up revision

The follow-up refactors all eleven previously identified functions at or
above 100 lines. The source audit now finds a maximum of 98 lines, and no
function spans 100 lines. A CI audit enforces this boundary. Functions above
50 lines still trigger the advisory style recommendation; that note is not
claimed to have disappeared.

Vignette R chunks now use four-space formatting. Ordinary prose and long
chunk headers were wrapped or moved into knitr option templates. Only intact
URLs and Markdown comparison-table rows remain above 80 source characters.
The disabled external-data templates were corrected to valid R syntax; they
remain disabled because they require user-supplied inputs.

The maintainer chose GPL (>= 3). DESCRIPTION now records that choice and
BiocType: Software, with Software removed from biocViews. Version is 0.99.4.

Subscription has been submitted according to the maintainer. Email confirmation
is still awaiting confirmation; do not claim verified membership yet.

Regression comparisons with the previous implementation match for all four
centring modes, cluster centres and memberships, OTS evaluation tables, summary
selection, all five threshold rules, spatial pseudobulk output, FlexMix model
selection and result tables, and trajectory plot-layer data. The vignette
formatting audit preserves 63 chunk expression trees apart from explicit
single-statement braces; all six moved figure-option sets retain their values.
Targeted tests pass under the local R 4.5 compatibility environment. New R 4.6
validation results are recorded in PR #9; the completed validation below is historical evidence
for the preceding source commit and must not be presented as a new run.

## Previous validated revision and its note disposition

Reviewed against the [reviewer's checklist](https://github.com/Bioconductor/BiocContributions/issues/125#issuecomment-7328399107).
This is a disposition record, not a claim that every reviewer request is closed.

## Validation evidence

Package-source commit: `7a672f2a26c0828cc48854ee2d36d2a14732ae36`.

[Successful validation run](https://github.com/nzkermani/LongOmicsTraj/actions/runs/49264556418):
R 4.6.2, Bioconductor 3.24, BiocCheck 1.48.1.

- R CMD check: Status: OK; no errors, warnings or notes.
- Tests: 226 assertions passed; no failures, warnings or skips.
- Examples and vignette rebuilding passed.
- Test coverage: 80.36%.
- BiocCheck: no errors, no warnings, five notes.

The printing, diagnostic-paste and donttest-example notes are no longer reported.

## Disposition of the five notes

| Note | Evidence | Disposition |
|---|---|---|
| Function length | 77 functions exceed 50 physical lines; the longest is 143 lines. Eleven parsed source functions still span at least 100 lines. | **Open: further refactoring required.** The reviewer explicitly objects to literal hundreds of lines. A separate count of at most 48 statements does not close that request. |
| Multiple NEWS files | The checker repeats the identical LongOmicsTraj/NEWS.md path three times. The tracked tree and a clean git-export archive each contain exactly one NEWS file, NEWS.md. | **Documented source-tree false positive.** Retain NEWS.md. Workspace duplication is a possible explanation; the internal cause has not been established. |
| Long lines | 64 findings: 11 in generated Rd help and 53 in vignettes. None in package R source, tests or data-generation scripts. | **Partial style exception proposed.** Complete link targets, Markdown table rows and generator-controlled layout can reasonably remain. Ordinary long prose, chunk headers and executable vignette code remain cleanup. |
| Indentation | The checker reports 1,150 findings, with examples in help files and vignettes. R source, tests and data-generation scripts use multiples of four spaces. | **Partial style exception proposed.** Standard generated-help indentation and Markdown nesting can be retained. Two-space executable vignette code remains cleanup. |
| Bioc-Devel subscription cannot be verified | Verification requires administrator credentials. No maintainer confirmation has been supplied. | **Pending confirmation.** A verification limitation does not establish that the maintainer is subscribed. |

The reviewer generally permits code-style exceptions, but makes a stronger,
specific request about long functions. Proposed exceptions are requests for
acceptance, not acceptance already granted.

## Previous function-length inventory (now refactored)

The original 1,462-line function has been decomposed. OTS mapping, GAM fitting,
empirical aggregation and spaghetti plotting now have separately tested stages.
The following spans identified the eleven functions targeted by the current
refactoring. They are historical measurements, not the current lengths.
Line numbers refer to the validated source commit; S4 methods are named by
their generic rather than the checker's anonymous-function label.

| File and line | Function | Physical source span |
|---|---|---:|
| R/compute-deltas.R:87 | lot_compute_deltas method | 109 |
| R/flexmix-helpers.R:242 | .flexmix_construct_one_longitudinal_trajectory_per_feature | 124 |
| R/lot_from_clusters.R:56 | lot_from_clusters method | 143 |
| R/lot_from_flexmix_clusters.R:79 | lot_from_flexmix_clusters | 129 |
| R/lot_plot_cluster_topology.R:175 | lot_plot_cluster_topology | 116 |
| R/lot_plot_cluster_trajectory_arms.R:76 | lot_plot_cluster_trajectory_arms | 114 |
| R/lot_plot_trajectory.R:41 | lot_plot_trajectory | 104 |
| R/ots_metrics.R:13 | .build_cluster_eval_table | 116 |
| R/spatial.R:110 | lot_spatial_pseudobulk | 103 |
| R/summary-helpers.R:135 | .summary_summarise_ots_results | 126 |
| R/threshold-helpers.R:80 | .threshold_threshold_statistics | 103 |

Prioritise these functions, then assess the remaining 51-99-line functions.
Separate validation, calculation, aggregation, rendering and result storage
where they have distinct responsibilities. Add focused numerical, alignment
and error-condition tests for the extracted stages. Removing whitespace or
introducing arbitrary fragments is not a resolution.

## NEWS exception and its limits

Both `git ls-files '*NEWS*'` and an inventory of a clean
`git archive --format=tar` export identify one NEWS file: NEWS.md.
The CI note lists the same relative path three times. This supports treating
the source-tree finding as a false positive; it does not prove the checker's
internal cause.

Suggested reviewer response:

> The tracked source and a clean git export contain one NEWS file, NEWS.md.
> The CI checker repeats that same path three times. We have retained the
> single correctly named file.

If distinct NEWS files are reproduced in the submitted R source tarball,
investigate them rather than dismissing them using the git-export evidence.

## Formatting exceptions and remaining cleanup

An independent raw-text audit found:

| Location | Lines over 80 characters | Nonblank leading indentation not divisible by four |
|---|---:|---:|
| R source | 0 | 0 |
| Tests | 0 | 0 |
| Data-generation scripts | 0 | 0 |
| Generated man pages | 11 | 579 |
| Vignette sources | 53 | 586 |

The raw indentation count is not identical to BiocCheck's filtered count;
the two measurements should not be conflated.

Complete URLs and rows of the requested comparison table are reasonable
line-width exceptions. Splitting a Markdown table row changes its structure.
Generated help should remain consistent with its roxygen sources: source-level
wrapping and normal regeneration are preferable to hand edits that will be
overwritten.

Not all documentation formatting is unavoidable. Long explanatory prose,
long chunk headers and executable code in spatial-depth.Rmd can be reformatted.
Similarly, Markdown nesting and generated-help conventions justify only those
specific layouts, not all two-space R code in vignettes. Record this as
remaining cleanup unless the reviewer explicitly accepts the style notes.

## Subscription confirmation

The maintainer should confirm subscription using the email in DESCRIPTION,
or subscribe at https://stat.ethz.ch/mailman/listinfo/bioc-devel and complete
the confirmation process. No subscription has been created and no message
sent on the maintainer's behalf.

Only after confirmation may the response say that the maintainer is subscribed
and the automated note reflects restricted verification. Until then this item
is pending, not an exemption.

## Additional reviewer requests outside these five notes

The successful automated checks do not close every unchecked review item.
The reviewed DESCRIPTION still has:

- License: GPL-3. The reviewer requests a justification or consideration of
  GPL (>= 3). The response draft does not provide that justification.
  No change of the maintainer's licensing intent is inferred.
- No BiocType field, while Software remains in biocViews. The reviewer
  explicitly requests that metadata change.

These requests also need resolution before claiming the complete review is
addressed.

## Scope and submission status

The review/ directory is excluded by .Rbuildignore. The current follow-up
changes package code, metadata and vignette source, so it requires a new
validation run. The successful run listed above applies only to its identified
previous source commit.

Keep the PR as a draft until the new validation is complete. Do not post the
response as complete, merge into main
or update staging until the open requests have been addressed or explicitly
accepted by the reviewer.
