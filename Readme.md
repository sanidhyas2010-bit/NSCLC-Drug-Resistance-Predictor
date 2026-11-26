# Baseline Transcriptomic Associations with Preclinical Sangivamycin Response Variation in NSCLC

Independent computational oncology research using publicly available preclinical cell-line datasets. The project integrates preclinical dose-response measurements, somatic mutation annotations, and baseline transcriptomic data to investigate molecular associations in Non-Small Cell Lung Cancer (NSCLC) models.

*Disclaimer: This is an exploratory computational study using preclinical in vitro cell-line data. It is not a clinical study, does not establish causal mechanisms, and does not provide medical or treatment recommendations.*

---

## Project Overview

The investigation developed across four sequential phases. Because the phases draw on different public pharmacogenomic datasets, they use distinct cohort definitions. In particular, **Phase 2** applies a broad lung-lineage/disease metadata filter (`"Lung"`) across available mutation-matched screening models ($N = 3$) and is not restricted strictly to verified NSCLC models, whereas **Phase 3** explicitly restricts its transcriptomic analysis to verified NSCLC models (`OncotreePrimaryDisease == "Non-Small Cell Lung Cancer"`, $N = 61$).

---

## Phase 1 — Exploratory Random Forest Feature Ranking of Erlotinib IC50 Variation

**Question:** Which somatic mutation features receive the highest feature-importance rankings in an exploratory, in-sample regression model of preclinical **Erlotinib** `LN_IC50` variation across the analyzed NSCLC cell lines?

* **Data:** GDSC2 (Wellcome Sanger Institute) Erlotinib dose-response measurements (`LN_IC50`) and COSMIC Cell Line Project somatic mutation records.
* **Integration (`analysis.py`):** Mutation records were assembled into a binary model-by-gene matrix using `pd.crosstab(df['SANGER_MODEL_ID'], df['gene_symbol']).clip(upper=1)`. Replicate response measurements were averaged by `SANGER_MODEL_ID`.
* **Model:** Supervised `RandomForestRegressor(n_estimators=100, random_state=42)`.
* **Result:** `EGFR` (the direct kinase target of Erlotinib) ranked highest among the impurity-based Random Forest feature importances (`model.feature_importances_`), with tumor suppressors `TP53` and `STK11` also ranking among the top features (`erlotinib_resistance_chart.png`).
* **Interpretation Limit:** The regressor was fitted to the assembled dataset to inspect in-sample feature importances without a train/test split, cross-validation, or held-out performance evaluation. These rankings represent exploratory in-sample feature associations, not validated predictive performance or clinically validated biomarkers.

---

## Phase 2 — Mutation-Defined Lung-Lineage Cohort & Preclinical PRISM Screening Integration

**Objective:** Define an *EGFR + TP53* double-mutant lung cell-line cohort using DepMap mutation annotations, harmonize sample identifiers across public preclinical datasets, and summarize preclinical assay AUC distributions in the Broad Institute **PRISM Repurposing 20Q2 Secondary Screen**.

* **Disease Filter (`phase2_real_data.py`):** The workflow uses `OncotreeLineage` when that column exists in `Model.csv` (falling back to `OncotreePrimaryDisease` otherwise) and retains models containing `"Lung"`. This is a broad lung-lineage/disease filter rather than a verified NSCLC-only filter.
* **Mutation Rule:** Models were selected by intersecting `EGFR` hotspot mutations with the union of `TP53` hotspot and `TP53` damaging mutations from DepMap Public 26Q1 mutation matrices (`OmicsSomaticMutationsMatrixHotspot.csv` and `OmicsSomaticMutationsMatrixDamaging.csv`).
* **Identifier Handling & Cohort Size:** Profile identifiers (`PR-`) and model identifiers (`ACH-`) were harmonized using `OmicsProfiles.csv`, and treatment `broad_id` values were mapped to compound names (`Drug_Name`). Three models ($N = 3$) met the matched mutation and PRISM screening requirements.
* **Assay Observation:** Across evaluated compounds in the PRISM Repurposing 20Q2 library screened in all three models, the experimental nucleoside analog **Sangivamycin** exhibited the lowest mean assay Area Under the Curve (mean $\text{AUC} \approx 0.022$), followed by triptolide ($\text{AUC} \approx 0.106$) (`phase2_real_data_chart.png`).
* **Interpretation Limit:** The matched double-mutant cohort is very small ($N = 3$) and uses a broader lung-lineage definition than Phase 3. Assay-level PRISM AUC values summarize integrated preclinical cell viability across tested concentrations; they do not establish fold differences in pharmacological potency, causal p53-bypass mechanisms, or clinical efficacy.

---

## Phase 3 — Baseline Transcriptomic Associations with Sangivamycin AUC in NSCLC

**Question:** Which baseline gene-expression programs are associated with continuous preclinical **Sangivamycin** response AUC across verified NSCLC cell-line models, after accounting for broad histological categories?

* **Data:** DepMap Public 26Q3 protein-coding RNA-seq expression data (`OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv`), matched to PRISM 20Q2 continuous Sangivamycin AUC values and DepMap model metadata.
* **Cohort Definition:** Strictly filtered to `OncotreePrimaryDisease == "Non-Small Cell Lung Cancer"`, yielding **61 matched NSCLC models** (36 Adenocarcinoma, 15 Squamous Cell Carcinoma, and 10 Other NSCLC models) evaluated across **19,219 genes**.
* **Expression Scale:** $\log_2(\text{TPM} + 1)$. Where technical replicate profiles were available and mapped via `OmicsProfiles.csv`, expression profiles were averaged on the $\log_2(\text{TPM} + 1)$ scale.
* **Statistical Model (`phase3_multivariate_gsea.py`):** Per-gene vectorized multivariate Ordinary Least Squares (OLS) regression:
  $$\text{Expression}_g = \beta_{0,g} + \beta_{1,g}(\text{AUC}) + \gamma_g(\text{Histology}) + \epsilon_g$$
  with Adenocarcinoma as the reference baseline and dummy variables for `Other` and `Squamous` (`df = 57`). Because higher AUC denotes greater cell viability across doses (greater tolerance), positive partial $t$-statistics for $\beta_{1,g}$ indicate higher baseline expression in more Sangivamycin-tolerant lines conditional on broad histology.
* **Pathway Analysis:** Preranked Gene Set Enrichment Analysis (`gseapy.prerank`) using the partial $t$-statistics for $\beta_{1,g}$ against `GO_Biological_Process_2021` (`permutation_num = 1000`, `seed = 42`, `min_size = 15`, `max_size = 500`).
* **Main Pathway Result:** **Calcium-dependent cell-cell adhesion (`GO:0016339`)** retained enrichment after histology adjustment ($\text{NES} = 2.24$, pathway $\text{FDR } q = 0.003$; unadjusted $\text{NES} = 2.18, q = 0.009$). Leading-edge genes included desmosomal cadherin `DSG1`, GPI-anchored `CDH13`, and Type II/atypical cadherins (`CDH9`, `CDH19`, `CDH8`, `CDH10`, `CDH24`, `CDH17`), notably excluding classical epithelial E-cadherin (`CDH1`).
* **Exploratory Pathway Result:** **Epidermis development (`GO:0008544`)** attenuated after histology adjustment ($\text{NES} = 2.07$, pathway $\text{FDR } q = 0.094$, vs. unadjusted $\text{NES} = 2.21, q = 0.014$; leading-edge drivers included `LCE2B`, `KRT14`, `SPRR2G`, `SPRR2B`, `SPRR2E`, `SPINK5`, `KRT9`, `SPRR1A`), failing to meet the conventional $\text{FDR } q < 0.05$ threshold after conditioning on histology.
* **Interpretation Limit:** These findings represent baseline observational associations across a 61-model pan-NSCLC cohort. Adjusting for broad histology categories does not eliminate all possible lineage, molecular-subtype, or technical confounding, nor does it prove that any leading-edge gene causally drives Sangivamycin response variation.

### Why Phase 3 Uses a Different Cohort from Phase 2
Only $N = 3$ *EGFR/TP53* double-mutant models possessed matched RNA-seq and Sangivamycin PRISM profiles. Fitting a gene-level regression on 3 observations yields only 1 residual degree of freedom ($df = 3 - 2 = 1$), which is statistically invalid for genome-wide inference. The transcriptomic analysis was therefore broadened to all 61 verified pan-NSCLC models with matched data, and its conclusions apply strictly to the pan-NSCLC cohort rather than the double-mutant subset.

---

## Phase 4 — External Validation Feasibility Audit & Future Directions

To assess whether the Phase 3 Sangivamycin transcriptomic associations could be cross-validated in an independent public dataset, a local programmatic audit (`check_drug.py`) scanned the GDSC2 fitted dose-response matrix (`GDSC2_fitted_dose_response_27Oct23.xlsx`) for `Sangivamycin` in the `DRUG_NAME` column.

* **Audit Result:** Unlike Erlotinib (which is present in GDSC2 and analyzed in Phase 1), **Sangivamycin** is absent from the GDSC2 screening library. Independent cross-dataset computational validation could therefore not be performed using GDSC2.
* **Future Experimental Directions:** This phase is a data-availability feasibility audit, not an external validation result. Testing whether leading-edge adhesion genes (`DSG1` or atypical cadherins) functionally modulate Sangivamycin sensitivity would require future wet-lab perturbation experiments (such as CRISPR-Cas9 or siRNA knockdown followed by dose-response assays).

---

## Main Methodological Limitations

1. **Phase 1 is exploratory and in-sample:** No train/test split, cross-validation, or held-out performance metric is reported.
2. **Phase 2 has a small sample size ($N = 3$):** Its `"Lung"` metadata filter is broader than a verified NSCLC-only filter, and assay AUC summaries do not establish clinical efficacy.
3. **Phase 3 is observational and additive:** The OLS model ($df = 57$) assumes a common slope across broad histology categories, retains ~1.12% tied statistics at $t = 0.0$ among invariant genes, and cannot exclude residual confounding within heterogenous categories (such as the 10 `"Other NSCLC"` models).
4. **No external validation dataset or wet-lab perturbation:** Sangivamycin was absent from the audited GDSC2 workbook, and no *in vitro* knockdown experiments have been performed.

---

## Reproducibility & Data Availability

The repository contains the Python analysis scripts, generated figures, and selected derived result tables. Multi-gigabyte raw source datasets (such as the DepMap mutation/expression CSV matrices, PRISM 20Q2 screening files, and the GDSC2 `.xlsx` workbook) are not redistributed in this repository. To reproduce each phase from scratch, obtain the corresponding public files from the official providers (DepMap Portal, PRISM Lab, GDSC, and COSMIC) and place them in the project working directory.

The repository's `.gitignore` includes a `*.csv` rule for untracked raw CSV files; selected derived CSV outputs that were explicitly committed remain tracked in the repository.

### Core Repository Files
* `analysis.py` — Phase 1 exploratory Random Forest feature ranking of Erlotinib `LN_IC50` variation.
* `master_research_data.csv` & `erlotinib_resistance_chart.png` — Phase 1 processed feature table and feature-importance plot.
* `phase2_real_data.py` & `phase2_real_data_chart.png` — Phase 2 *EGFR+TP53* lung cohort intersection and PRISM 20Q2 compound AUC summary plot.
* `phase3_multivariate_gsea.py` — Phase 3 histology-adjusted multivariate OLS ($df = 57$) and preranked GSEA pipeline.
* `phase3_gsea.py`, `phase3_rna_ai.py`, `phase3_pathways.py` — Additional Phase 3 exploratory and unadjusted baseline scripts.
* `phase3_continuous_auc_gene_associations.csv` & `phase3_RNA_survival_mechanisms_NSCLC.csv` — Derived Phase 3 gene-level association tables.
* `phase3_continuous_gsea_chart.png`, `phase3_gsea_chart.png`, `phase3_volcano_plot_NSCLC.png` — Saved Phase 3 visualization figures.
* `index.html` — Interactive research showcase website (published via GitHub Pages).

---

## Data Sources, Tools & Disclosures

* **GDSC2 & COSMIC Cell Line Project:** Used for Phase 1 Erlotinib `LN_IC50` and somatic mutation feature ranking, and audited in Phase 4.
* **Broad Institute DepMap (Public 26Q1 & 26Q3) & PRISM Repurposing (20Q2):** Used for Phase 2 mutation/screening integration and Phase 3 NSCLC baseline RNA-seq modeling.
* **GSEApy (`GO_Biological_Process_2021`):** Used for preranked gene-set enrichment analysis.
* **AI-Assisted Programming Disclosure:** AI tools (Google Gemini and OpenAI ChatGPT) assisted with code implementation, debugging, and methodological auditing; research questions, local script execution, cohort decisions, and interpretation were directed by the author.
