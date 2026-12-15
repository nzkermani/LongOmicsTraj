# BiocCheck note disposition — version 0.99.4

## Completed validation

Validated commit: `4d4547f08b3a916e41e63f1b8f8b1ce797dceaa0`.
[Successful run](https://github.com/nzkermani/LongOmicsTraj/actions/runs/49492809178),
job 152363380976, completed 15 December 2026.

- R 4.6.2; Bioconductor 3.24; BiocCheck 1.50.0.
- R CMD check: Status: OK; zero errors, warnings and notes.
- Tests: 251 assertions passed; zero failures, warnings and skips.
- Examples and vignette rebuilding passed.
- Coverage: 80.97%; CI's 70% threshold passed.
- BiocCheck: zero errors, zero warnings, five notes.
- Literal function-length audit passed: no function spans 100 lines;
  maximum 98 lines.

The printing, diagnostic-paste and donttest notes are no longer reported.
DESCRIPTION records License: GPL (>= 3) and BiocType: Software;
Software was removed from biocViews.

## Remaining notes and proposed disposition

### 1. Function length: style exception proposed

BiocCheck identifies 79 functions exceeding its recommended 50 physical
lines. The maximum is 98 lines, in
.spaghetti_build_feature_level_trajectory_matrix(). All eleven functions
previously spanning at least 100 lines have been split into named internal
stages with explicit inputs and outputs. CI prevents a return to 100-line
functions.

The residual recommendation is real, not a false positive. We propose
retaining the current bounded helpers where further splitting would separate
a coherent operation. This does not claim that every function satisfies the
50-line recommendation or that the reviewer has accepted the exception.

Focused tests cover numerical transformations, alignment and invalid inputs.
One-time comparisons with the preceding implementation matched centring,
clustering, OTS metrics, threshold rules, spatial aggregation, FlexMix model
selection and trajectory plot-layer data.

### 2. Multiple NEWS files: source-tree false positive

The current checker lists LongOmicsTraj/NEWS.md three times, with identical
paths. The tracked source and clean git-export inventory contain one NEWS
file, NEWS.md. Retain that single file; no duplicate source file is available
to remove. The internal cause of the repeated report has not been established.
If separate NEWS files occur in a submitted tarball, investigate that archive
rather than assuming this disposition applies.

### 3. Long lines: documentation layout exception proposed

Twelve vignette lines exceed 80 characters: three intact links and nine
Markdown comparison-table rows. Ordinary prose, chunk headers and executable
code have been reformatted. Splitting complete table rows would break their
Markdown structure. Preserve these specific links and table rows.

### 4. Indentation: documentation layout exception proposed

BiocCheck reports 63 lines not indented by multiples of four spaces.
Inspection of vignette sources identifies YAML metadata, numbered-list
continuations and a preformatted workflow diagram. These are document
structures, not executable R indentation. Vignette R chunks use four-space
formatting. Preserve the document nesting and diagram alignment.
Raw-text indentation inventories and the checker's filtered count differ;
do not conflate their totals.

### 5. Bioc-Devel: subscription confirmed; automated verification restricted

The maintainer completed subscription using the email in DESCRIPTION.
The welcome email was observed on 15 December 2026. No private email body,
confirmation token or mailing-list password is included in this repository.
BiocCheck explicitly states that membership verification requires
administrator credentials. The note therefore remains an automated
verification limitation, with membership independently confirmed.

## Scope and submission status

These are documented proposed exceptions, not reviewer approval. The latest
checks support the identified source commit; they do not establish that every
reviewer checklist item has been accepted.

This record and the response draft are in review/, excluded by .Rbuildignore.
Updating these records changes no package code, documentation, tests or build
inputs, so it does not require repeating the successful package checks.
PR #9 remains a draft. Main and staging have not been updated. The reviewer
response has not been posted.
