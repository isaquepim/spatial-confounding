# Spatial Confounding Rebuttal Workspace

## Purpose

This repository is the working environment for revising the Statistics Surveys manuscript *Spatial Confounding: A review of concepts, challenges, and current approaches* and preparing its point-by-point response to the reviewers and editors.

Treat the submitted manuscript, the revision blueprint, reviewer requests, code, numerical results, figures, and response letter as one linked scientific record. Do not claim that a reviewer concern has been addressed unless the relevant evidence and deliverables agree.

## Mandatory pull-request workflow

Every file change must be proposed through a pull request and validated by the user.

- Never commit or push changes directly to `main`.
- Before editing, inspect `git status` and preserve all pre-existing user changes.
- Start each change from an up-to-date `main` on a dedicated branch named `agent/<short-description>`.
- Make each change nuclear: one PR addresses one small, coherent piece of content or one reviewer request. Do not bundle unrelated reviewer comments, manuscript edits, refactors, or cleanup.
- A nuclear change may touch multiple files only when those edits are inseparable parts of the same reviewer-facing result—for example, one simulation change and its corresponding figure, manuscript passage, and response-letter entry.
- Stage explicit paths only. Never silently include unrelated or pre-existing work.
- Use a terse commit and a draft PR whose title identifies the single change.
- In the PR body, state the reviewer request, what changed, the evidence or checks performed, and the files affected.
- Do not merge a PR, mark it ready, or begin a dependent change until the user has reviewed and approved the preceding change.

Pure inspection and analysis do not require a PR. Any modification to source, prose, data, configuration, generated output, documentation, or local skills does.

## Repository map and source priority

### Submission and rebuttal: `spatial_confounding_draft/`

This directory contains the materials that will be submitted and therefore has the highest editorial priority.

- `SS_template/ss-spatial_confounding.tex`: main Statistics Surveys manuscript and primary source for the paper's claims, notation, structure, and wording.
- `sp_confounding.bib`: manuscript bibliography.
- `SS_template/reviwers_replies/`: original decision-stage reports and the authoritative source for the reviewers' and Associate Editor's exact wording. The directory name is intentionally recorded with its current spelling.
  - `AE_review_spatial_confounding.pdf`: Associate Editor's report for submission SS2602-001.
  - `reviewer_1_spatial_confouding.rtf`: Reviewer 1's report.
  - `reviwer_2_spatial_confounding.txt`: Reviewer 2's report.
- `SS_template/review/response.tex`: response-letter format. Its current example content concerns a different paper; use it only as a structural template until its content is deliberately replaced.
- `SS_template/review/references.bib`: response-letter bibliography.
- `spatial_confounding_revision_blueprint.pdf`: consolidated interpretation of the substantive criticisms and proposed revision strategy for Reviewer 1, Reviewer 2, and the Associate Editor. Check every attributed request against the original reports before acting on it or quoting it.
- `images/`: manuscript figures, including updated empirical-result figures under `images/new_run/`.
- `SS_template/`: Statistics Surveys class, styles, and supporting files needed to compile the manuscript.

For the content of a criticism, the original report in `SS_template/reviwers_replies/` takes precedence over summaries in the revision blueprint or response letter. When other sources disagree, first identify the discrepancy. Do not silently choose among the manuscript, blueprint, reviewer wording, response letter, code, or results.

### Reference material: `aux_material/`

This directory is for consultation rather than automatic modification.

- `literature/`: papers relevant to the manuscript and rebuttal.
- `example_papers/`: examples of Statistics Surveys submissions.
- `REMC_confounding_article/`, `guan-biometrika/`, and `code_submission_MARQUES/`: external implementations, simulations, and method-specific reference code.

Some reference-code directories are nested Git repositories. Treat them as external sources: do not edit, reformat, update, or commit their internals unless the user explicitly requests a dedicated change.

### Analysis code and outputs

- `analysis/`: top-level R pipeline scripts for dataset construction and continuous and discrete real-data analyses.
- `R/models/`: model implementations and registry, including Bayesian, INLA, GAM, spectral, Spatial+, RSR, and non-spatial components.
- `R/plotting/`: plotting helpers.
- `R/data_fetch.R` and `R/data_prepare.R`: data acquisition and preparation helpers.
- `stan/`: Stan model definitions used by Bayesian analyses.
- `data-raw/`: source datasets and data-fetching scripts.
- `images/results/`: generated continuous and discrete analysis figures.
- `README.md`: existing pipeline overview and dependency notes.

Assume R paths are relative to the repository root unless a script states otherwise. Preserve random seeds, model settings, software versions, warnings, and failures when producing evidence for the rebuttal.

## Working standards

- Read the exact request in the original reviewer or Associate Editor report before proposing a response; use the blueprint to support planning, not as a substitute for the report.
- Trace factual and methodological statements to the manuscript, blueprint, cited literature, or reproducible output. Do not invent citations, results, page numbers, or reviewer language.
- Keep terminology and mathematical notation consistent between the manuscript and response letter.
- For code changes, record the command, seed, relevant package versions, and output location needed to reproduce the result.
- Validate at the scale of the change: compile affected LaTeX documents, run focused R or Stan checks, and inspect regenerated tables or figures where applicable.
- Generated artifacts belong in a PR only when they are required submission outputs or direct evidence for its single change.
- Report unavailable dependencies, excessive runtimes, numerical instability, or compilation warnings explicitly rather than masking them.

## Completion criteria for a rebuttal change

A reviewer-facing change is complete only when its dedicated draft PR contains the smallest coherent diff, the affected deliverables are mutually consistent, focused validation is recorded, and the user has enough information to accept, revise, or reject it.
