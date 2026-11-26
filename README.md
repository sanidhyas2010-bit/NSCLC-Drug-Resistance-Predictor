# Baseline Transcriptomic Associations with Preclinical Response Variation in NSCLC

Independent computational oncology research using publicly available **preclinical cell-line datasets**. The project integrates response measurements, somatic mutation annotations, and baseline transcriptomic data to investigate molecular associations in non-small cell lung cancer (NSCLC) models.

This is an exploratory computational study. It is not a clinical study, does not establish causal mechanisms, and does not provide medical or treatment recommendations.

## Project overview

The work developed through four phases. The phases use different datasets and cohort definitions. In particular, **Phase 2 uses a broad lung-lineage/disease filter and is not restricted to NSCLC**, while Phase 3 explicitly uses verified NSCLC models.

## Phase 1 — Exploratory Random Forest feature ranking

**Question:** Which somatic mutation features receive the highest feature-importance rankings in an exploratory model of preclinical response `LN_IC50` variation across the analyzed NSCLC cell lines?

- **Data:** GDSC2 response measurements and COSMIC Cell Line Project mutation records.
- **Integration:** Mutation records were assembled into a binary model-by-gene matrix using `pd.crosstab(...).clip(upper=1)`. Replicate response measurements were averaged by `SANGER_MODEL_ID`.
- **Model:** `RandomForestRegressor(n_estimators=100, random_state=42)`.
- **Result:** `EGFR` ranked highest among the impurity-based Random Forest feature importances, with `TP53` and `STK11` also among the notable features.
- **Interpretation limit:** The model was fitted to the assembled data to inspect in-sample feature importances. No held-out test set or cross-validation was reported. These rankings are exploratory feature associations, not validated predictive performance or validated biomarkers.

## Phase 2 — Mutation-defined lung-lineage cohort and data integration

**Objective:** Define a small cohort using mutation annotations and harmonize sample identifiers across public preclinical datasets.

- **Disease filter:** The workflow uses `OncotreeLineage` when that column exists, otherwise `OncotreePrimaryDisease`, and retains metadata values containing `"Lung"`. This is a broad lung-lineage/disease filter, not a verified NSCLC-only cohort.
- **Mutation rule:** Models are selected using an `EGFR` hotspot criterion together with either a `TP53` hotspot or `TP53` damaging-mutation criterion.
- **Cohort:** Three models met the project's matched-data requirements.
- **Identifier handling:** Profile identifiers and model identifiers were harmonized using the `OmicsProfiles.csv` mapping.
- **Interpretation limit:** The cohort is small and its lineage definition differs from Phase 3. This phase is described as data integration and cohort construction; the showcase does not present compound rankings or treatment recommendations.

## Phase 3 — Baseline transcriptomic associations in NSCLC

**Question:** Which baseline gene-expression patterns are associated with continuous preclinical response AUC across verified NSCLC cell-line models, after accounting for broad histology categories?

- **Data:** DepMap Public 26Q3 TPM expression data, matched to preclinical response AUC and model metadata.
- **Cohort definition:** `OncotreePrimaryDisease == "Non-Small Cell Lung Cancer"`; 61 matched models (36 adenocarcinoma, 15 squamous cell carcinoma, and 10 other NSCLC models) and 19,219 genes.
- **Expression scale:** `log2(TPM + 1)`. Where technical replicate profiles were available and mapped, expression profiles were averaged on the log scale.
- **Model:** Per-gene multivariate OLS, `Expression_g ~ AUC + Histology`, with adenocarcinoma as the reference category; residual degrees of freedom were 57.
- **Pathway analysis:** GSEApy preranked analysis using the AUC partial t-statistics, `GO_Biological_Process_2021`, 1,000 permutations, seed 42, minimum set size 15, and maximum set size 500.
- **Main pathway result:** Calcium-dependent cell-cell adhesion (GO:0016339), `NES = 2.24`, pathway FDR `q = 0.003`. Leading-edge genes included `DSG1`, `CDH9`, `CDH19`, `CDH8`, `CDH13`, `CDH10`, `CDH24`, and `CDH17`.
- **Exploratory pathway result:** Epidermis development (GO:0008544), `NES = 2.07`, pathway FDR `q = 0.094` after histology adjustment. This did not meet a conventional 0.05 FDR threshold in the adjusted analysis.
- **Interpretation limit:** These are baseline observational associations in a 61-model pan-NSCLC cohort. Adjustment for broad histology does not eliminate all possible lineage, molecular-subtype, technical, or other confounding. The analysis does not demonstrate that any leading-edge gene causes preclinical response variation.

### Why Phase 3 uses a different cohort from Phase 2

Only three mutation-defined models had the required matched RNA-seq profiles. A genome-wide gene-level regression on three models would have only one residual degree of freedom under the planned model, which is not adequate for reliable genome-wide inference. The transcriptomic analysis was therefore broadened to 61 verified NSCLC models. Its conclusions apply to that pan-NSCLC cohort and should not be presented as a double-mutant-specific result.

## Phase 4 — External-validation feasibility audit

A local audit of the GDSC2 fitted dose-response workbook checked whether a matching response entry was available. The workbook checked did not contain a matching entry, so it could not provide an independent cross-dataset check for this project.

This is a **data-availability audit**, not an external validation result. The audit was run locally and is summarized in the website's Code & Reproducibility viewer.

## Main limitations

1. **Phase 1 is exploratory and in-sample.** No held-out performance estimate or cross-validation is reported.
2. **Phase 2 has only three matched models.** Its broad lung-lineage/disease filter is not equivalent to a verified NSCLC-only cohort.
3. **Phase 3 is observational.** Histology adjustment addresses the broad categories included in the model, not every possible source of confounding.
4. **Independent cross-dataset validation was not available in the workbook audited.** The findings remain computational hypotheses until tested in an independent dataset or experiment.
5. **No causal experiments were conducted.** Proposed future perturbation studies involving leading-edge genes are hypotheses for future work, not completed experiments.

## Reproducibility and data availability

The repository contains analysis scripts, generated figures, and selected derived result tables. Large or restricted source datasets are not redistributed here. To reproduce each phase, obtain the corresponding source data from the official providers and place the required files in the working directory.

The repository's `.gitignore` includes a `*.csv` rule for untracked CSV files; selected derived CSV outputs that were already committed remain part of the repository. Check individual file provenance and data-provider terms before redistributing source data.

## Core repository files

- `analysis.py` — Phase 1 exploratory Random Forest feature ranking.
- `phase3_multivariate_gsea.py` — Phase 3 histology-adjusted OLS and preranked GSEA.
- `phase3_gsea.py`, `phase3_rna_ai.py`, and related scripts — additional exploratory analyses.
- `phase3_continuous_auc_gene_associations.csv` and related files — selected derived result tables.
- PNG files — saved output figures.
- `index.html` — research showcase website (when published from the repository root with GitHub Pages).

## Data sources and tools

- Genomics of Drug Sensitivity in Cancer (GDSC) and COSMIC Cell Line Project data were used for the Phase 1 analysis.
- DepMap model metadata, mutation annotations, and RNA-seq data were used in the cohort and transcriptomic analyses.
- Public preclinical screening data were used for Phase 2 data integration.
- GSEApy was used for preranked gene-set enrichment analysis.

## Research-use statement

This repository documents an independent student computational research project using preclinical cell-line data. Results are exploratory and intended for research and educational discussion only. They are not clinical evidence, medical advice, or treatment recommendations.
