<!--
Author: Laura Fachal
Institution: Wellcome Sanger Institute
ORCID: https://orcid.org/0000-0002-7256-9752
-->

# Step 68: create the final supplementary tables

Builds the supplementary tables for the paper from the final tables on lustre and writes them to
`~/git/IIBDGC_GWAS/plots/paper_tables/`. **Each table is its own R script and its own LSF
job**, so tables run in parallel and one failing does not stop the others.

```
scripts/qc_imputation_analysis_step_4_onwards/
  step_68_create_final_tables.md        this file: submits the jobs, documents each table
scripts/other/step_68_final_tables/
  step_68_common.R                      paths + helpers, sourced from the table script's own folder
  data_dictionary_<n>.tsv               data dictionary of each table (hand-written, checked by the job)
  s1_cohorts_curated.tsv                hand-curated cohort table, the base of S1
  step_68_table_S1.R
  step_68_table_S2.R
  step_68_table_S4.R
  step_68_table_S6.R
  step_68_table_S7.R
  step_68_table_S8.R
  step_68_table_S9.R
  step_68_table_S10.R
  step_68_table_S11.R
  step_68_table_S12.R
  step_68_table_S13.R
  step_68_table_S14.R
  ...                                   one step_68_table_<n>.R per table
```

Every table script does the same:

1. read the source table;
2. select the requested columns **by name, in the requested order** (`select_columns()`). If any
   requested column is missing, the job stops (exit code non-zero) and its log lists the missing
   names with the closest names in the source, so a renamed or misspelt column is fixed explicitly
   and never silently dropped;
3. print the source columns left out, and check row count / key uniqueness;
4. write a tab-separated file (`write_table()`). **Missing values: one code, `NA`, in every column of every
   table** (2026-11-10): empty strings in text columns are written as `NA` (counts per column in the log), and
   table-specific codes are recoded in the table script (S8: `-99` in `gps_doe_*`);
5. write its data dictionary, `Table_<n>_data_dictionary.tsv` (`write_dictionary()`), from
   `step_68_final_tables/data_dictionary_<n>.tsv`: columns `Column`, `Description`, `Value`, `Meaning`, one
   row per column or column pattern (`[a|b|c]` = one of a, b, c, e.g. `BETA_[cd|ibd|uc]`), plus continuation
   rows with an empty `Column` for each category value. The job stops if a table column has no entry or
   several, or if an entry matches no column, so a column added to or removed from a table must be added to
   or removed from its dictionary too. Cells marked `[to confirm]` are counted in the log.

### Final table list (user, 2026-11-18)

Numbering and titles for the paper. Step 68 builds S1a, S1b, S2, S4, S6-S14; the others are produced elsewhere.
2026-11-18: the classical HLA alleles table moved from S5 to S4 (script, dictionary and outputs renamed with `mv`,
content unchanged).

| Table | Title | Step 68 |
|-------|-------|---------|
| S1a | Cohorts and genotyping batches: data tier, array, quality control, deduplication and samples analysed | `step_68_table_S1.R` |
| S1b | Samples and variants analysed per genotyping array group and summary-statistics dataset | `step_68_table_S1.R` |
| S2 | Independent association signals for IBD, Crohn's disease and ulcerative colitis (N = 619) | `step_68_table_S2.R` |
| S3 | Sex specific result for the list of consensus independent signals (N = 619) | not in step 68 |
| S4 | Classical HLA alleles associated with Crohn's disease and ulcerative colitis: additive effects and departure from additivity | `step_68_table_S4.R` |
| S5 | List of variants in credible sets prioritised through fine mapping | not in step 68 |
| S6 | Stepwise conditional omnibus analysis of HLA amino acid positions in Crohn's disease and ulcerative colitis | `step_68_table_S6.R` |
| S7 | Joint haplotypes of the amino acid positions in the final HLA models for Crohn's disease and ulcerative colitis | `step_68_table_S7.R` |
| S8 | Candidate effector genes: supporting evidence, direction of effect, cell types and tissues, and drug target information | `step_68_table_S8.R` |
| S9 | Genes nominated via MR | `step_68_table_S9.R` |
| S10 | Association signals that may be driven by an exonic variant | `step_68_table_S10.R` |
| S11 | Pathway enrichment of candidate effector genes in IBD, Crohn's disease and ulcerative colitis | `step_68_table_S11.R` |
| S12 | Pathways enriched in Crohn's disease or ulcerative colitis: comparison of disease-specific genes | `step_68_table_S12.R` |
| S13 | Drug targets in clinical development for IBD and their support from this study | `step_68_table_S13.R` |
| S14 | Drugs targeting candidate effector genes in clinical trials for other diseases, and concordance with the direction of effect in IBD | `step_68_table_S14.R` |
| S15 | Known index variants | not in step 68 |
| S16 | Comparions between FM results and conditional analyses with COJO | not in step 68 |
| S17 | Sex specific result for the list of novel causal variants (PP > 0.5; N = 41) | not in step 68 |
| S18 | Lookup of 45 high PIP variants reported by Huang et al. 2017 | not in step 68 |

### Tables built here

| Table | Content | Source | Script | Output |
|-------|---------|--------|--------|--------|
| S1a | Cohorts, one row per genotyping batch: curated cohort / array / tier / pre-QC counts, QC, deduplication, European pre-imputation counts, analysed N | `s1_cohorts_curated.tsv` + QC files of steps 24-31 | `step_68_table_S1.R` (writes S1a and S1b) | `Table_S1a.tsv` |
| S1b | One row per array as analysed: 9 Tier 1 array groups + every Tier 2 summary-statistics dataset (UK Biobank / IBD-BioResource EUR and SAS; DAN-IBD, deCODE, FinnGen R10, and the 4 East Asian studies, added 2026-11-18): exclusions, cases / controls per phenotype, sex, variants, lambda GC. The job stops unless the totals equal the paper's (IBD 125,992 / 1,262,229; CD 59,734; UC 57,565; EAS 14,393 / 15,456; SAS 1,207 / 6,992) | `s1_array_groups_curated.tsv` + the same QC files | `step_68_table_S1.R` | `Table_S1b.tsv` |
| S2 | Independent association signals: joint (COJO) model, per-ancestry and multi-ancestry meta-analysis statistics, exonic variants in LD, allele frequencies | `..._join_conditinal_model.tsv.gz` (step 60) | `step_68_table_S2.R` | `Table_S2.tsv` |
| S4 | Classical HLA alleles, CD and UC stacked (column `phenotype`): marginal association (departure from additivity removed 2026-11-18; was S5 until 2026-11-18) | `European_<pheno>_4D_stepwise_round1.tsv.gz` and `..._4D_dominance_all_alleles.tsv.gz` (AF only) (HLA repo, README steps 7 and 7b) | `step_68_table_S4.R` | `Table_S4.tsv` |
| S6 | HLA amino acid omnibus stepwise conditional search, CD and UC stacked: one row per round x marker x background | `<pheno>_eur_selected_aa_all_rounds.txt` (`fine_mapping/condition/`; HLA repo README 2.1) | `step_68_table_S6.R` | `Table_S6.tsv` |
| S7 | Joint haplotypes of the final amino acid models, CD and UC: OR vs the reference haplotype, classical alleles named | `final_haplotype_results_table.tsv` (`fine_mapping/condition/own_list/`; HLA repo README 13b/13d) | `step_68_table_S7.R` | `Table_S7.tsv` |
| S8 | Candidate effector genes: supporting evidence, direction of effect, cell types and tissues, and drug target information. Contents: evidence (coloc, MR, exonic, OTAR), direction of effect, ligand-receptor and protein complexes, monogenic status, OTAR drugs, Gene GPS | `list_effector_genes_..._with_gps.tsv.gz` (step 58) | `step_68_table_S8.R` | `Table_S8.tsv` |
| S9 | Genes nominated via MR. Contents: genes prioritised by Mendelian randomisation (plasma pQTL -> IBD / CD / UC; deCODE and UKB-PPP): one row per gene x pQTL assay x phenotype, with reverse MR, IBD regions, link to an association signal (LD r2 > 0.6) and colocalisation of the same gene | `plots/paper_tables/Source_data_mr_genes.tsv` (`../other/source_data_mr_genes.R`, last section) | `step_68_table_S9.R` | `Table_S9.tsv` |
| S10 | Association signals that may be driven by an exonic variant: the S2 signals with a WES-validated exonic variant in LD, including the two assigned through fine-mapping (HGFAC, BTBD8) | same step 60 file as S2 | `step_68_table_S10.R` | `Table_S10.tsv` |
| S11 | Pathway enrichment of the candidate effector genes (MSigDB Hallmark + C2 canonical pathways), IBD / CD / UC stacked: core genes (main) and all genes (sensitivity) | `plots/pathways/gsea_enrichment_core_genes.txt.gz` (step 65, section 4.1) | `step_68_table_S11.R` | `Table_S11.tsv` |
| S12 | Pathways, CD vs UC: every pathway significant in CD or UC (S11, core genes), with a Fisher test of CD-only vs UC-only genes | `plots/pathways/gsea_cd_vs_uc_all_significant_pathways.txt.gz` (step 65, section 4.1) | `step_68_table_S12.R` | `Table_S12.tsv` |
| S13 | Drug targets in clinical development for IBD (Open Targets 26.03): drug-target pairs, highest clinical stage, drug name, support from the study (core gene) or through a protein complex | `ibd_drug_target_pairs_clinical_stage_otar_26.03.tsv.gz` (step 58, write added 2026-11-10) | `step_68_table_S13.R` | `Table_S13.tsv` |
| S14 | Drugs targeting core genes in trials for other diseases and never tested in IBD: mechanism of action vs the gene's direction of effect in IBD | `list_drugs_genes_pairs_noibd_clinical_trials.tsv.gz` (step 58) | `step_68_table_S14.R` | `Table_S14.tsv` |

To add a table: write `step_68_final_tables/step_68_table_<n>.R` (copy an existing one) and its
`data_dictionary_<n>.tsv`, add a row above and a section below, and add `<n>` to `tables` in Step 1.

## Step 0: set up the paths

Run this block in every new shell.

```bash
# singularity exec iibdgc_postprocess_10_singularity.sif

path_gwas="/path/to/ibdgwas/IIBDGC/"
scripts=~/git/IIBDGC_GWAS/scripts/other/step_68_final_tables
logs=${path_gwas}scripts/logs/step_68
mkdir -p ${logs}

```

## Step 1: submit one job per table

```bash
MEM=8000
tables=(S1 S2 S4 S6 S7 S8 S9 S10 S11 S12 S13 S14)   # or a subset, e.g. tables=(S8) to rebuild one table
# tables=(S2 S8 S9 S10 S11 S12 S13 S14)   # 2026-11-13 re-run subset; commented out 2026-11-18 (it overrode the line above)
tables=(S4 S6 S7)                           # 2026-11-18: S4 (was S5) dominance columns removed, S6/S7 paths moved off the park

for t in "${tables[@]}"
do
bsub -J"step_68_table_${t}" -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM]" -G your_hpc_group -q normal \
-o ${logs}/step_68_table_${t}.out \
-e ${logs}/step_68_table_${t}.err \
"Rscript ${scripts}/step_68_table_${t}.R"
done
```

LSF appends to existing logs, so a rerun adds to the end of each `.out` / `.err` file.

## Step 2: check the jobs

```bash
bjobs -J "step_68_table_*"

# one line per table: written, or the error that stopped it
for t in "${tables[@]}"
do
echo "== ${t}"
grep -h "^wrote " ${logs}/step_68_table_${t}.out | tail -1
grep -h -A20 "^Error" ${logs}/step_68_table_${t}.err | tail -21
done
```

Then read each `.out` once for the columns left out of the table and the table-specific checks
listed below, and record anything worth keeping in that table's section.

## Table S1: cohorts and genotyping batches

Script: `step_68_final_tables/step_68_table_S1.R`. Base: `step_68_final_tables/s1_cohorts_curated.tsv`, the cohort table
supplied by the user (2026-11-10), one row per genotyping batch: cohort, ancestry, data shared, array, array group,
tier, build, pre-QC variants and samples. Continuation rows (merged cells) get the cohort, ancestry and data shared of
the row above; **the Tier column is carried verbatim** (user: do not relabel tiers). Two curation columns:
`qc_study` (study name in the QC pipeline) and `subcohort_fam` (pre-QC .fam of the batch when one QC study holds
several batches: ANZIBDC 2012 / 2014, UKIBDGC GWAS3 / New Wave, Austria / SIBDCS / Kiel sub-cohorts, NIDDK CD / UC old
GWAS). The batch-to-file mapping was assigned 2026-11-10 by name and sample count; **check it in the log** (sub-cohort
.fam N vs curated pre-QC N, % found after QC). NIDDK UC 317 / 550 and the two Sweden IBD batches cannot be split:
`counts_shared_rows` = 2 marks rows that share counts.

Counts added per batch (QC study level for variants): after per-study QC (step 24); duplicates within the study and
across studies (steps 12.3 / 25: within-study KING > 0.354 and Dup/MZ, across studies KING > 0.45; hierarchy in `scripts/other/evaluate_relatedness_IIBDGC_step25.R`:
discordant phenotype -> all copies removed; else newer GWAS over older, good over bad array, cohort rules for CCFA /
McCauley / CEDARS and Kiel, then lower missingness); European post-QC pre-imputation samples and variants (step 27);
relatives across array groups (kinship > 0.177; step 28, kept on the higher-priority array: gsa > affymetrix6 >
humancoreexome > affymetrix500 > humanomni1 > quad610 > illumina550 > illumina370 > illuminaexome); other exclusions
(step 30: Finnish studies, Johns Hopkins samples, sex 0, no phenotype, incomplete covariates); analysed IBD cases,
controls, CD and UC cases (REGENIE inputs of step 31, `eur_all`). Per array group (`array_group_merged`, from the step
27 / 28 study lists): post-QC pre-imputation European samples and shared genotyped variants (the imputation input),
and analysed totals. Tier 2 rows: computed columns `NA`. 34 columns.

Curation applied 2026-11-10 (user: go ahead with the open suggestions): names Helmsley, Färkkilä, Japanese; ISO 3166
codes (IBDAustria AUT, IMIDC_Spain ESP, Slovenia SVN); Xavier_PRISM / Xavier_prism GSA ancestry European (FIN) and
ANZIBDC array OmniExpressExome-8-v1 (both from the user); builds written NCBI35 (hg17) ... GRCh38 (hg38); UKIBDGC data
shared = Genotypes, with GWAS3 (cases and controls) / New Wave (cases only) in `note`; `note` also records overlapping
batches (PRISM, Franchimont, Vermeire, SPARC in Lewis_spark). Tier 3 kept in the tier definition, marked as not used.

Second round (user, 2026-11-10): `duplicate_resolution` per batch, computed from the KING table
(`pre_imputation/QC/relatedness/iibdgc_merged_step25_plink.kin0`, required): where each cross-study duplicate was kept
("fully contained in X" when all of a batch's samples were kept in one other cohort), samples removed from all studies
(discordant phenotype), and the cohorts whose duplicates this batch kept; removals with no pair in the KING table are
reported separately (expected 0; total printed). No overlap matrix (user: state the method in the legend). Tier 3
dropped from the tier definition. New curated columns: `reference` (Tier 2: East Asian studies Liu, Liu, Gao et al.,
Nat Genet 2023, PMID 37156999 - user; UK Biobank Bycroft et al. 2018; FinnGen Kurki et al. 2023; none for DAN-IBD, deCODE and
IBD-BioResource - user: `NA`), `imputation_panel` (user: Tier 1 and UK Biobank TOPMed; deCODE and FinnGen sequencing
data; IBD-BioResource UK10K + 1000 Genomes and HRC merged; East Asian and DAN-IBD TOPMed (user, 2026-11-10)), Tier 2 case / control counts (`t2_*`, from
`scripts/tier_2_datasets`, written into the analysed columns: deCODE, FinnGen, Korean, Japanese, Shanghai; DAN-IBD, UK
Biobank and IBD-BioResource to give). FinnGen R10 added as a Tier 2 row (in the final meta-analysis, step 32, not in the
supplied table); Färkkilä (farkkila_gsa) removed (Finnish cohort excluded from the final analyses in step 30). 37 columns,
69 rows.

Third round (user, 2026-11-10): summary table of the analyses added as `step_68_final_tables/s1_array_groups_curated.tsv`
(per array group, European `eur_all`: step 30 exclusions - no phenotype, Finnish, duplicates, Johns Hopkins, relatives,
sex 0 -, analysed IBD / CD / UC cases and controls, females / males, REGENIE step 1 pruned and post-imputation variants,
lambda GC and lambda GC 1000; plus the UK Biobank and IBD-BioResource European rows). Its values become `array_*` columns
(Tier 1 by array group; UK Biobank / IBD-BioResource by cohort) and the expected values for the computed analysed counts:
the log prints computed vs expected per array group and **"analysed counts match the summary table in every array
group"** or the groups that differ. CD and UC controls are now separate columns (`n_cd_controls`, `n_uc_controls`, and
per array group): they differ from the IBD controls in illumina370 and affymetrix6. Tier 2 counts checked against the
paper's sample table (user): UK Biobank, IBD-BioResource, deCODE, FinnGen match; DAN-IBD added (3,433 / 1,628; CD 1,549;
UC 1,603); the East Asian meta-analysis (14,393 / 15,456) needs the fourth Liu et al. cohort, added as row `East Asian Immunochip (ICH1)` (user, 2026-11-10: Immunochip)
(2,735 / 3,724; CD 1,611; UC 1,124); East Asian rows named with the Liu et al. cohort codes (SHA1, KOR1, JPN1, ICH1); counts checked against its sample table (user, 2026-11-10): all match; Japanese pre-QC N 4,428 as supplied vs 4,416 analysed, ancestry East Asian (HKG,CHN,KOR,JPN): Hong Kong SAR, China, Korea, Japan (user). Expected Tier 1 totals (paper): IBD 62,501 /
40,060; CD 35,560 / 37,863; UC 25,132 / 39,248 (the summary table's groups add up to these exactly). 70 rows, 59 columns.

Split (user, 2026-11-10): **S1a** = one row per batch, columns up to `n_analysed` (26 columns; `array_group_merged` links
a batch to S1b); **S1b** = one row per array as analysed (13 rows: illumina370 ... illuminaexome, then UK Biobank and
IBD-BioResource, European and South Asian; 32 columns: post-QC pre-imputation samples / variants, step 30 exclusions,
analysed cases and controls for IBD / CD / UC, females / males, REGENIE step 1 and post-imputation variants, lambda GC
and lambda GC 1000). Per-batch case / control columns are no longer written (S1a stops at n_analysed); Tier 2 datasets
other than UK Biobank / IBD-BioResource keep their analysed N in S1a. One dictionary for both tables (user, 2026-11-10): `data_dictionary_S1.tsv`, entries labelled
"S1a:", "S1b:" or "S1a and S1b:", checked against the union of the two tables' columns and written as
`Table_S1_data_dictionary.tsv`; the S1b key column is `array_group_merged` (as in S1a), not `array` (in S1a that is the
genotyping chip). `data_dictionary_S1a.tsv` / `_S1b.tsv` are no longer used (left in place). Run with `tables=(S1)`.

**Legend draft (S1).**
> Cohorts and genotyping batches. Tier 1: individual-level genotypes, QC'd and imputed in this study (TOPMed reference
> panel); Tier 2: summary statistics only, with sample and variant counts as shared by each study after its own QC.
> Within cohorts, duplicates and monozygotic twins (KING kinship > 0.354) were removed: when copies had discordant
> phenotypes all were removed, otherwise the copy with lower missingness was kept. Across cohorts, duplicate pairs
> (kinship > 0.45) were resolved hierarchically: all copies removed if phenotypes were discordant; otherwise the copy from
> the more recent genotyping effort, then on the higher-quality array, then with lower missingness was kept
> (`duplicate_resolution` gives, per batch, where its duplicates were kept). Relatives (kinship > 0.177) across array
> groups were removed from the lower-priority array (GSA > Affymetrix 6.0 > HumanCoreExome > Affymetrix 500K > HumanOmni1
> > Quad610 > Illumina 550 > Illumina 370 > Illumina Exome); relatives within an array group were kept and accounted for
> by REGENIE. Finnish Tier 1 cohorts were excluded given their overlap with FinnGen. Batches were analysed by array group
> (`array_group_merged`); counts per array group are repeated on each of its rows.


Checks: every `qc_study` is in an array group; counts non-negative; curated `array_group` vs `array_group_merged`
(mismatches printed); analysed samples of S1 studies vs each array group (difference = studies not in S1, e.g.
`palotie_hus_gsa`); split studies: batches sum to the study. The job stops listing every missing input file.
`ccfa_gsa` (replaced by `lewis_sparc_gsa`) is expected to have no deduplicated / European files. Paths use the current
`path_gwas` (scratch124); the QC scripts wrote under scratch123. Mock-tested 2026-11-10.

## Table S2: independent association signals

Script: `step_68_final_tables/step_68_table_S2.R`. Source: the joint-model table of all
independent signals written by step 60 (`step_60_consolidate_table_with_all_independent_signals.R`).
One row per independent signal, sorted by MarkerName as in the source. 190 columns.

| Columns | Content |
|---------|---------|
| `MarkerName`, `updated_region` | signal and region |
| `bJ_*`, `bJ_se_*`, `pJ_*` | joint (COJO) model for IBD, CD, UC |
| `phenotype`, `previously_reported`, `chr`, `dbsnp154_eur_tier_1` | signal class (CD, UC, IBD_unsaturated, IBD_saturated; step 42), known (TRUE) or new (FALSE) signal, chromosome, rsID |
| `*_eur_tier_1`, `*_eur_tier_2`, `*_sas`, `*_eur_tier_2_eas_sas` | fixed-effect meta-analysis per dataset: position, alleles, BETA, SE, P, direction, heterogeneity, Neff ratio |
| `*_eur_tier_2_eas_sas_mrmega` | MR-MEGA multi-ancestry meta-analysis: association P, ancestry and residual heterogeneity |
| `exonic_variant_in_ld*` | exonic variants in LD with the signal |
| `A2FREQ*_sas_tier_2`, `A2FREQ*_eur_tier_2` | A2 frequency, all samples / cases / controls |
| `*_eas` | EAS (SiKJ) statistics, alleles harmonised to the joint table's A1/A2 in step 60 |

Checks printed in the log:

- Signals by `phenotype` x `previously_reported`, against the main text: 619 signals, 374 new;
  CD 121, UC 108, IBD unsaturated 285, IBD saturated 105.
- `previously_reported` comes from `class_signal_final_exome` (step 44: the step 41 signal class
  updated with exome results), using the known / new classes of Figure 1
  (`plot_figure_1.R`). New signals that tag a previously reported exonic variant
  (`new_signal_known_exonic_variant`, 6) count as previously reported: 245 known, 374 new.
  The job stops on any class not in either list.
- MarkerNames appearing more than once (with phenotype and region).
- EAS P-values equal to 0: `P-value_<pheno>_eas` is `10^-LOG10P` and underflows to 0 below
  ~1e-308 (step 60). The table does not include `LOG10P_<pheno>_eas`; if any count is non-zero,
  consider adding those columns.
- Names to confirm on the first run: `A2_cd_eur_tier_1` (every other allele column has no
  phenotype, so this may be `A2_eur_tier_1`) and the CD MR-MEGA columns
  `Position_/NEA_/EA_eur_tier_2_eas_sas_mrmega` (the IBD and UC ones carry the phenotype). If
  they are wrong the job stops and names the closest columns.

## Table S4: classical HLA alleles (was S5 until 2026-11-18)

Script: `step_68_final_tables/step_68_table_S4.R`. Sources, from the HLA repo
(`IIBDGC_GWAS_HLA_2026`, README steps 7 and 7b), in `${path_gwas}HLA/metaanalysis/`:
`European_<pheno>_4D_stepwise_round1.tsv.gz` (round 1 of `hla_independent_signals_stepwise.R`, i.e. the
unconditional scan plotted in Fig. 1e) and `European_<pheno>_4D_dominance_all_alleles.tsv.gz` (part A of
`hla_alleles_dominance.R`; read for `AF` only). European samples, four-digit HIBAG calls, MAF > 1%, per-array logistic regression and
fixed-effect meta-analysis. One row per phenotype and allele; CD and UC are stacked and can be filtered on
`phenotype`. Sorted by phenotype, gene, allele. 8 columns.

**2026-11-18:** the departure from additivity is no longer reported in the paper; its 10 columns (`N_ARRAYS_DOM`,
`N_HOM_*`, `BETA_DOM`, `SE_DOM`, `P_DOM`, `P_HET_DOM`, `P_DOM_BONF_SIG`) were removed from S4 (then S5) and its dictionary.
The dominance file is still read, for `AF` (all arrays, cases and controls; not a dominance result) and the
allele-set check.

| Columns | Content |
|---------|---------|
| `phenotype`, `gene`, `allele` | CD or UC; HLA gene; four-digit allele (e.g. `DRB1*01:03`) |
| `AF` | allele frequency, weighted over all arrays (cases and controls) |
| `BETA`, `SE`, `P`, `P_HET` | marginal (unconditional) association: log odds ratio per copy, its SE, P, Cochran's Q heterogeneity P across arrays (NA with one array) |

The dominance file's own `BETA_ADD` / `SE_ADD` / `P_ADD` are left out: they use only the arrays where D was
estimable. The additive effect reported is the marginal one, from all arrays.

Checks printed in the log:

- The two files hold the same alleles (the job stops and lists any difference) and no allele is duplicated.
- Every allele has an `AF` (the job stops otherwise). (The `P_DOM_BONF_SIG` check was removed with the dominance columns, 2026-11-18.)
- Counts against README step 7 / Result 7b: 115 alleles per phenotype; D tested for 101 (CD) and 98 (UC);
  below Bonferroni 5 (CD) and 17 (UC). Alleles per gene and phenotype are printed.

## Table S6: HLA amino acid omnibus stepwise search

Script: `step_68_final_tables/step_68_table_S6.R`. Source, from the HLA repo (`IIBDGC_GWAS_HLA_2026`,
`hla_fine_mapping_README.md` 2.1, `scripts/hla_selected_aa_summary_table_condition.sh`):
`${path_gwas}HLA/result/fine_mapping/condition/<pheno>_eur_selected_aa_all_rounds.txt`, the `--condition` search
(2026-11-18: moved from the park, deleted 2026-11-12; the clean re-run reproduced every round and its 2.1 tables are
cmp-identical to the park's, so the numbers are unchanged). European samples. One row per round x marker x background (from round 1 a
residue appears once per conditioned background); every round, including the last one that did not pass 1e-5
(`SELECTED = no`). CD and UC stacked (`phenotype`), source order. 30 columns, as in the source (README 2.1 column list)
except `PHENO` -> `phenotype` (CD / UC) and `ANC` upper case. The source's `-` in `REASON` (marker has a haplotype
row), `TIER` (round not selected) and `BACKGROUND` (round 0) is written `NA`.

Checks (the job stops otherwise): one position, one omnibus P and one `SELECTED` per round; `N_COND` = round;
`SELECTED` = omnibus P < 1e-5; `TIER` missing exactly when not selected; `REASON` missing exactly on haplotype rows.
Printed: one line per round, to compare with README 2.2 (CD rounds 0-9, 0-8 selected: DRB1 70, DQB1 37, DRB1 85,
DRB1 96, B 80, B 116, DRB1 37, DRB1 26, A 163; round 9 C 152 P 2.93e-05 not selected. UC rounds 0-8, 0-7 selected:
DRB1 11, DRB1 70, DQB1 57, DRB1 86, C 275, DRB1 47, A 74, B 114; round 8 C 163 P 8.56e-05 not selected), and rounds
whose haplotype rows are not `N_HAPLO - 1`.

## Table S7: joint haplotypes of the final amino acid models

Script: `step_68_final_tables/step_68_table_S7.R`. Source, from the HLA repo (README steps 13b / 13d,
`scripts/hla_haplotype_results_table.R`):
`${path_gwas}HLA/result/fine_mapping/condition/own_list/final_haplotype_results_table.tsv` (2026-11-18: moved from the
park's `own_list/`, copied there and cmp-verified 2026-11-12) (its `.footnote.txt`,
with the fit and the samples dropped by the haplotype MAF filter, is printed in the log: use it for the legend). One row
per phenotype and haplotype, reference first then by P, as in the source. 29 columns, as in the source except `PHENO`
-> `phenotype`; per-gene columns for A, C, B, DRB1, DQB1 (C empty for CD). Empty cells are written `NA`.

Checks (the job stops otherwise): one reference per phenotype with OR 1 and no BETA / SE / P / GW_SIG; `GW_SIG` follows
P < 5e-8; OR = exp(BETA); an allele named only for basis single / dominant / two / mostly; no gene outside the five.
Printed: haplotypes and GW-significant ones per phenotype (13d: CD 41 / 10, UC 50 / 18).

## Table S8: candidate effector genes: supporting evidence, direction of effect, cell types and tissues, and drug target information

Script: `step_68_final_tables/step_68_table_S8.R`. Source: the effector gene list written by
step 58 (`step_58_annotate_drug_targets_from_otar_26.03.R`), 671 genes x 68 columns, one row per
gene. 66 columns (61 before 2026-11-05, 65 before 2026-11-10).

| Columns | Step |
|---------|------|
| `list_genes`, `independent_index_variants`, `mr`, `exonic`, `coloc`, `coloc_rank1`, `otar_evidence*` | 53 |
| `coloc_signals`, `n_coloc_genes_signal`, `coloc_signal_type`, `coloc_sole_gene` (added 2026-11-05) | computed here from the coloc matrices (see notes) |
| `evidence_cell_types_tissues` (added 2026-11-10) | computed here from the coloc QTL datasets and MR (see notes) |
| `n_qtl_datasets_negative`, `n_qtl_datasets_positive`, `n_qtl_datasets_mixed` | computed here (see notes) |
| `direction_effect_mr`, `beta_mr` (renamed from `direction_effect_gsmr`, `beta_gsmr`), `direction_effect_colocalization` | 54 |
| `direction_effect_combined` (coloc + MR, as `direction_ibd` in step 58) | computed here |
| `ligand_gene`, `receptor_gene` | 55 |
| `protein_complex_gene` | 56 |
| `monogenic_ibd`, `monogenic_effect`, `monogenic_ibd_pid` | 57 |
| `targetId` ... `ibd_drugMechAction` (OTAR therapy groups, `TherapyGroupGeneList_OTAR.csv`) | 58 |
| `protein_complex_with_drug`, `protein_complex_drug` | 58 |
| `gps_<phecode>`, `gps_doe_<phecode>` (Gene GPS, 11 phecodes) | 58 |

Notes:

- `evidence_cell_types_tissues` (2026-11-10): the major cell types / tissues the QTL evidence comes from. Each QTL
  dataset the gene colocalises with (`Source_data_coloc_results_beta_wald.tsv.gz`) is mapped to one category: cell
  types for cell-type-resolved data (IBDverse clusters from `condition_name`, e.g. `dMean__T_3_ti_all` -> T cells;
  sorted / purified cells and LCLs from `tissue_label`), tissues for bulk data and IBDverse `unannotated` cells (by
  site: blood -> Blood, gut -> Intestine). pQTL datasets (Eldjarn 2023 Olink and SomaScan, Sun 2018) and MR (plasma
  pQTLs, deCODE and UKB, step 45) -> Blood plasma (user, 2026-11-10); Blood is bulk whole-blood eQTL and unannotated blood cells. Categories, in
  this order: T cells, NK cells, B cells (incl. plasma cells, plasmablasts, LCL), Myeloid cells (monocytes,
  macrophages, neutrophils, mast), Platelets, Haematopoietic progenitors, Epithelial cells, Mesenchymal cells,
  Fibroblasts (cultured), Blood, Blood plasma, Intestine, Oesophagus/stomach, Artery, Thyroid; `;`-separated, NA for genes with
  exonic evidence only. The job stops on a QTL dataset with no category. Tested 2026-11-10 on the current S8 and coloc
  table: 409 datasets (T 149, Myeloid 83, Epithelial 73, B 52, ...); all 640 coloc / MR genes get a category, 31 NA.
- `coloc_signals`, `n_coloc_genes_signal`, `coloc_sole_gene` (2026-11-05): `independent_index_variants`
  lists signals linked to the gene by any evidence, so the coloc signals come from the coloc matrices
  ((signal, gene) pairs pooled over ibd/cd/uc, final signals only, as step 53: 305 signals, 651 pairs,
  148 signals with one coloc gene). `coloc_signals` and `n_coloc_genes_signal` are `;`-separated in the
  same order; `coloc_signal_type` per signal = `sole` (one coloc gene), `tied` (all coloc genes share the
  top QTL dataset, so all rank 1: no choice) or `ranked` (rank 1 chosen by the score); `coloc_sole_gene` = 1 if the gene is the only coloc gene at >= 1 of its signals (rank 1
  by default, no ranking involved), 0 if only at multi-gene signals, NA if not a coloc gene. Why: about
  half of the `coloc_rank1` genes are sole coloc genes, and they carry most of the external support
  (burden, OTAR, pathways); within multi-gene signals no test supported rank 1 over the other coloc genes
  (tracker section E). The job stops if a coloc gene has no coloc pair (or the reverse), or if a sole
  coloc gene is not rank 1.
- The requested header had `protein_complex`, which is not a column of the step 58 table.
  Step 58 writes `protein_complex_all` (all CORUM complexes the gene is in) and
  `protein_complex_with_drug` (only complexes with a listed drug). `protein_complex_drug` is
  aligned position by position with `protein_complex_with_drug` (the i-th complex goes with the
  i-th drug entry), so the table uses that pair. Swap in `protein_complex_all` if the table
  should list every complex.
- Step 54's `negative` / `positive` count coloc **rows** (one QTL dataset gives several: IBD/CD/UC,
  GWAS index variants, QTL lead variants), so they are replaced by the number of QTL datasets
  per direction, from `plots/paper_tables/Source_data_coloc_results_beta_wald.tsv.gz` with the
  rule of step 54.1: one direction per (gene, QTL dataset) from the sign of `mean_wald_ratio`,
  `mixed` when that dataset's rows disagree. NA = no colocalisation. Totals over the effector
  genes: 2,334 negative, 2,855 positive, 104 mixed. The log checks these against step 54's row
  counts (a gene has positive rows iff it has a positive or mixed dataset; same for negative).
- `direction_effect_combined` is the sorted union of the coloc and MR directions, so
  `opposite;same` when they disagree. Step 58 gave opposite 300, opposite;same 79, same 261,
  NA 31; the log prints the table for comparison.
- The log prints any GPS phecodes in the source that are not among the 11 in the table.
- The job stops if a gene appears more than once.

## Table S9: genes nominated via MR

Added 2026-11-10 (user); old S10-S13 renumbered S11-S14 the same day; MR (first added as S10) and the exonic table (S9) swapped later the same day, so MR is now S9 and exonic S10 (scripts, dictionaries and the existing outputs
in `plots/paper_tables/` renamed, references inside them shifted; manuscript citations to be fixed by the user).

Script: `step_68_final_tables/step_68_table_S9.R`. Source: `plots/paper_tables/Source_data_mr_genes.tsv`, written by
`../other/source_data_mr_genes.R` (see the last section: rebuilds the step 45 MR selection from lustre). The table job
only reads the repo (the source data and Table S8), so it also runs locally; rerun `source_data_mr_genes.R` first if
the MR, the signals or S8 change. One row per MR result (gene x pQTL assay x phenotype), 26 columns: forward MR
(GSMR, >= 10 instruments, q < 0.05 per phenotype and dataset), reverse MR (q >= 0.05), IBD regions containing the gene,
link to an association signal (instrument in LD r2 > 0.6 with an index variant), colocalisation of the same gene
(QTL types, signals, direction, coloc rank 1 from S8) and `direction_concordance_mr_coloc` (1 / 0 / NA). Phenotype
upper case (as S11); `pqtl_source` deCODE / UKB-PPP. Sorted signal-linked first, then colocalising.

Checks (the job stops otherwise): one row per gene x assay x phenotype; signal-linked genes = S8 `mr == 1`;
colocalising genes are S8 coloc genes; MR direction = sign of beta; all q < 0.05 and reverse q >= 0.05.

**Run 2026-11-10 (locally):** 166 rows x 26 columns, 117 genes, 89 regions; UKB-PPP 117 / deCODE 49 results (IBD 65,
CD 48, UC 53); signal-linked 20 results / 18 genes / 14 signals; 14 colocalising genes (3 signal-linked: CD28, PDCD1,
TIMD4). MR vs coloc direction: agree for 8 genes (BCL2L11, CD28, CD200R1, CXCL5, ITGAV, RNASET2, SMAD3, TIMD4), PDCD1
UC agree / CD disagree, disagree for 4 (APOBR, GAL3ST2, KPNA1, OMD), IL1R2 coloc mixed. Dictionary: 1 cell
`[to confirm]` (UKB-PPP reference); legend details marked [to confirm] below.

**Legend draft (S9).**
> Genes prioritised by Mendelian randomisation (MR). Causal effects of plasma protein levels on IBD, CD and UC were
> estimated with GSMR, using as instruments independent (LD r² < 0.01) genome-wide pQTLs (cis and trans) from deCODE
> (SomaScan; Eldjarn et al. 2023) and the UK Biobank Pharma Proteomics Project (Olink) [reference to confirm], for
> proteins encoded by genes in IBD association regions [HEIDI-outlier filtering and GWAS summary statistics used: to
> confirm]. Proteins with at least 10 instruments were tested; q-values were computed per phenotype and pQTL dataset,
> and results with q < 0.05 in the forward direction and no evidence of reverse causation (reverse MR, disease on
> protein, q >= 0.05) are listed (one row per gene, pQTL assay and phenotype). `beta_mr` is the log odds ratio per
> standard deviation of protein level; `direction_effect_mr` is "same" when higher protein levels increase risk. A gene
> was linked to an association signal (Table S2) when at least one of its instruments was in strong LD (r² > 0.6,
> European ancestry) with the signal's index variant; because instruments include trans pQTLs, the linked signal can lie
> outside the gene's region. Colocalisation columns report whether the same gene colocalises with an association
> signal in any QTL dataset (Table S8), the QTL types, the signals, the direction of effect (Wald ratio of risk on the
> QTL) and its agreement with the MR direction.

## Table S10: association signals that may be driven by an exonic variant

Script: `step_68_final_tables/step_68_table_S10.R`. Source: the step 60 joint-model table (as S2). The signals with a
non-missing `exonic_variant_in_ld`; columns `MarkerName`, `phenotype`, `exonic_variant_in_ld`,
`exonic_variant_in_ld_gene_aac`. Tested on the current `Table_S2.tsv` (2026-11-10): 63 signals (CD 14, UC 7,
IBD unsaturated 22, IBD saturated 20).

Added 2026-11-13 (step_44 section 2): the two exome variants assigned through fine-mapping, i.e. in a SuSiE credible
set with no index variant at r2 >= 0.6, assigned to the index variant of the same region with the highest LD
(HGFAC:R509H, r2 0.49; BTBD8:V60I, r2 0.47). step_44 appends them to the `exonic_variant_in_ld*` columns, so they are
carried through as exonic evidence everywhere (step 53 exonic genes / S8, S2, burden, pathways, Figure 1); new column
`exonic_variant_in_ld_assignment` ("LD" / "fine_mapping_credible_set", aligned entry by entry) is shown in S10.
Expected: 65 signals (63 LD + 2), 71 exonic variants (69 LD + 2). Both signals are previously reported, so the known /
new counts do not change. The other credible-set overlaps are not shown: the exome study used the fine-mapping to
prioritise its variants, so they are not independent evidence. Needs step_44 and step 60 re-run first.

Printed: signals per phenotype and per `exonic_variant_in_ld_status` (not in the table), the signals with a missing
amino acid change or status (5 on 2026-11-10: MUC19, HLX, ZNF831, FAM118A, IFIH1 have no status; MUC19's change is
`MUC19:.`), rows whose `exonic_variant_in_ld` lead is not the signal's MarkerName, and rows with a different number of
exonic variants and amino acid changes.

Added 2026-11-18 (user): `exonic_variant_in_ld_status` is now shown in S10 = whether each coding variant was reported
as associated with IBD before this study (exome study's `variant_status`, aligned entry by entry with
`exonic_variant_in_ld`). The 5 variants with no status in the source are filled in the script's `status_fill` block
(keyed by exonic variant ID); the script stops if any exonic variant is left without a status. Prints the counts per
status, the number of signals with >= 1 novel variant and the novel variants. Tested 2026-11-18 on the current S2 with
mock fills: stops unfilled; filled, 71 variants = 54 reported + 17 others (12 novel + the 5 filled). No upstream
re-run needed (the source already holds the status).
Filled 2026-11-18 (user): MUC19 splice, HLX:A387G, ZNF831:S1513P, FAM118A:R239H novel; IFIH1:A946T reported.
Expected (superseded the same day): 71 variants = 55 reported + 16 novel; 13 signals with >= 1 novel variant (14 genes).
Updated 2026-11-18 (user): CPS1:T1406N and IL17REL:G70R are Novel_variant, and all missing statuses are now filled
in step 44 (status_fill), so S2 and S10 agree. Expected: 71 variants = 53 reported + 18 novel; 15 signals with >= 1
novel variant (16 genes). Step 44 also reclassifies IFIH1:A946T's signal as previously reported (S2: 246 known /
373 new) and labels CPS1, HLX, FAM118A signals new-exonic. Needs step 44 + step 60, then step 68 S2 and S10.

Added 2026-12-04 (user): seven amino acid changes corrected by hand in the script's `aac_fill` block (keyed by
exonic variant ID, replaced entry by entry; the script stops unless every key is found exactly once), all in one-letter
style (user): NOD2:L980Profs*2, FUT2:W154*, ARHGAP25:E254K, MST1:R651*, MST1:R703C (source "GENE:."; values from
manuscript/05_Supplementary_tables_review.xlsx, confirmed by the user), TSPO:T147A (source TSPO:TSPO:Thr147Ala) and
MFNG:R302C (source MFNG:MFNG:Arg302Cys). The other source "GENE:." entries (MUC19, PLEKHG5, IFIH1, ADAM17, ORC3,
ZNF655, CARD9) stay as they are, as in the xlsx (user). S2 is not changed. Tested locally on the current
Table_S10.tsv: 7 rows changed, no three-letter code left. Needs only a step 68 S10 re-run (tables=(S10)); log prints
"amino acid changes corrected from aac_fill (expected 7 rows)". Pre-edit copy:
scripts/deprecated/deprecated_step_68_table_S10_before_aac_fill_2026_12_04.R.

## Table S11: pathway enrichment

Script: `step_68_final_tables/step_68_table_S11.R`. Source: step 65 (`step_65_run_pathway_enrichement_gsea.R`, section
4.1), `~/git/IIBDGC_GWAS/plots/pathways/gsea_enrichment_core_genes.txt.gz`. Over-representation test
(`fgsea::fora`, hypergeometric, BH within phenotype) in 2,994 MSigDB Hallmark and C2 canonical pathways (BioCarta, KEGG,
PID, Reactome, WikiPathways; >= 2 genes in the background), background = protein-coding genes in the IBD regions
+/- 500 kb (10,138). Main analysis: core genes (exonic, MR or coloc rank 1); sensitivity: all candidate effector genes.
IBD = all genes, CD / UC = genes from IBD and CD (UC) signals. One row per phenotype and pathway, IBD / CD / UC stacked,
sorted by phenotype then `padj_core`. 19 columns, as in the source. The source's `CD_ONLY` / `UC_ONLY` rows (genes of
one disease only, used for the CD vs UC comparison; no significant pathway) are left out. Empty gene lists are written
`NA`.

Checks (the job stops otherwise): one row per phenotype and pathway, same pathways per phenotype; `padj_*` = BH of
`pval_*` within phenotype; `overlap_*` = number of genes in `overlap_genes_*`; novel genes within the overlap.
Printed: pathways and significant pathways per phenotype. Tested 2026-11-10 on the 2026-11-04 source: 8,982 rows;
core 367 / 308 / 295 genes, 109 / 85 / 98 significant; all 671 / 561 / 543 genes, 58 / 52 / 64 significant (IBD / CD / UC).

**Depends on an open decision** (tracker section E): if the core gene set is redefined (e.g. exonic + MR + sole coloc
gene) and step 65 rerun, rerun S11 too.

## Table S12: pathways, CD vs UC

Script: `step_68_final_tables/step_68_table_S12.R`. Source: step 65 (section 4.1, "CD vs UC across all pathways
significant"), `~/git/IIBDGC_GWAS/plots/pathways/gsea_cd_vs_uc_all_significant_pathways.txt.gz`. Every pathway
significant with the core genes (padj < 0.05, S11) in CD or UC, with its CD and UC enrichment and a direct contrast:
genes shared by CD and UC count equally in both, so a difference can only come from the CD-only and UC-only genes;
Fisher's exact test per pathway on (in pathway or not) x (CD-only or UC-only gene) within the background, BH across
these pathways; core genes (main) and all candidate effector genes (sensitivity). One row per pathway, sorted by
`fisher_p_core`. 25 columns, as in the source, reordered. Empty gene lists are written `NA`.

Checks (the job stops otherwise): one row per pathway; the pathways are exactly those significant in CD or UC in the S11
source; `significant_in` follows `padj_core_cd` / `padj_core_uc`; `fisher_fdr_*` = BH of `fisher_p_*`; gene counts match
the lists; `fisher_more_in` follows `fisher_or_core`. Tested 2026-11-10 on the 2026-11-04 source: 117 pathways (both 66,
CD 19, UC 32); Fisher P < 0.05 in 1 (REACTOME_LEISHMANIA_INFECTION, 0 CD-only vs 4 UC-only core genes, P 0.040), FDR
< 0.05 in none, with core or all genes. Same dependency as S11 on the core-gene-set decision.

## Table S13: drug targets in clinical development for IBD

Script: `step_68_final_tables/step_68_table_S13.R`. Source: step 58 (`step_58_annotate_drug_targets_from_otar_26.03.R`,
"Drug-target pairs with an IBD indication"), `final_tables/ibd_drug_target_pairs_clinical_stage_otar_26.03.tsv.gz`.
Step 58 built these pairs (`ibd_pairs`) for its phase 3/4 enrichment tests but did not write them; the write was added
2026-11-10 after the complex-support block, so **step 58 has to be rerun up to that block before S13 can run** (step 58
is interactive: run it from the top through `rm(pairs_out, cl)`; it also rewrites the S8 source with the same content).

Open Targets 26.03 clinical indications for IBD, Crohn's disease and ulcerative colitis (28 disease IDs); drugs mapped
to their parent compound; targets mapped to autosomal protein-coding genes (GENCODE v44). One row per drug-target pair,
highest clinical stage (1 phase 1, 2 phase 2, 3 phase 3, 4 approved). Pairs whose target is not an autosomal
protein-coding gene (incl. drugs without an annotated target) are not in the table, as in the step 58 tests; the old
table kept them with an empty target. Drug name from OTAR `drug_molecule` (new, user 2026-11-10). `study_support` =
target is a core gene (coloc rank 1, exonic or MR, as S8); `complex_support` = target is not a core gene but shares a
CORUM complex with one, `complex_core_genes` naming them. Sorted by stage (highest first), gene, drug name. 9 columns.

Checks (the job stops otherwise): one row per drug and target; `phase_3_4` = stage >= 3; `study_support` matches the
core genes of the current S8 source; direct and complex support exclusive; `complex_core_genes` present exactly when
`complex_support` = 1 and names core genes only. Printed: pairs without a drug name, stage counts, phase 3/4 x support
(expected from step 58: 321 pairs; stages 14 / 196 / 56 / 55; study support 34, of which 15 phase 3/4, vs 96 of 287;
complex support 87). Mock-tested 2026-11-10 (script and the step 58 write block).

## Table S14: drugs for core genes in trials for other diseases, not for IBD

Script: `step_68_final_tables/step_68_table_S14.R`. Source: step 58 ("Drugs targeting effector genes with direct
evidence, outside IBD"), `final_tables/list_drugs_genes_pairs_noibd_clinical_trials.tsv.gz` (already written by step 58).
Open Targets 26.03 clinical indications of drugs whose target is a core gene (coloc rank 1, exonic or MR), for
indications other than IBD / CD / UC, excluding every drug ever tested in IBD (S13). Mechanism of action matched on
(drug, target) and harmonised (activator / inhibitor / other); `direction_ibd` = the gene's direction of effect in IBD
(coloc Wald ratio and MR, as S8 `direction_effect_combined`); `drug_ibd_direction_concordance` = 1 for an activator of
a gene with direction opposite or an inhibitor of a gene with direction same, 0 for the reverse, NA otherwise. Drug name
added (user 2026-11-10). One row per drug, target and mechanism, sorted by gene, concordance (concordant first), drug.
8 columns; the source's `adverse_event`, `adverse_event_colitis`, `targetType` and `pair` are left out.

Checks (the job stops otherwise): targets are core genes of the current S8 source; `direction_ibd` matches the S8
source's coloc + MR direction; `mechanism_action_hm` follows `actionType`; concordance follows the rule; no drug of the
S13 source (checked once that file exists). Printed: pairs with more than one mechanism, rows without a drug name,
concordance counts (expected from step 58: 237 rows, 214 drugs, 44 genes; concordance 0 92 / 1 83 / NA 62; concordant
69 drugs, 19 genes). Mock-tested 2026-11-10.

## Source data: all genes prioritised by MR (added 2026-11-10)

Script: `../other/source_data_mr_genes.R` (not one of the `step_68_table_<n>.R` jobs, so it is not in `tables=(...)`;
submit it on its own). Rebuilds the step 45 MR result set read-only from the lustre MR files (forward GSMR with
N_instruments >= 10, q < 0.05, reverse MR q >= 0.05), adds the IBD regions containing each gene, the signal link
(MR instrument in LD r2 > 0.6 with a GWAS index variant, LD files of step 45) and colocalisation of the same gene
(Table S8 and `Source_data_coloc_results_beta_wald.tsv.gz`, so run it after S8). One row per gene x pQTL dataset x
phenotype; writes `plots/paper_tables/Source_data_mr_genes.tsv` (24 columns), the source of Table S9 (run S9 after
it). Mock-tested 2026-11-10.

Uses `path_gwas` from Step 0:

```bash
logs_mr=${path_gwas}scripts/logs/source_data_mr_genes
mkdir -p ${logs_mr}
MEM=4000
bsub -J"source_data_mr_genes" -M"$MEM" -R"select[mem>$MEM] rusage[mem=$MEM]" -G your_hpc_group -q normal \
-o ${logs_mr}/source_data_mr_genes.out \
-e ${logs_mr}/source_data_mr_genes.err \
"Rscript ~/git/IIBDGC_GWAS/scripts/other/source_data_mr_genes.R"

# check
bjobs -J "source_data_mr_genes"
grep -h "^wrote " ${logs_mr}/source_data_mr_genes.out | tail -1
grep -h -A20 "^Error" ${logs_mr}/source_data_mr_genes.err | tail -21
```

Checks (the job stops otherwise): genes linked to a signal = Table S8 `mr == 1` genes. Printed against step 45:
1904 forward results, 166 kept, 117 genes, 89 regions, 619 signals, 14 index variant - instrument pairs, 20 linked
results / 18 genes / 14 signals; MR genes that also colocalise; the CD28 / PDCD1 / TIMD4 rows with the MR direction
per phenotype.

**Run 2026-11-10 (output 19:41):** 166 rows x 24 columns; 117 genes (ukb 117 / decode 49 results; ibd 65 / uc 53 /
cd 48), all in >= 1 IBD region, 89 regions; 20 linked results / 18 genes / 14 signals; S8 check passed. 14 MR genes
also colocalise: CD28, PDCD1, TIMD4 (signal-linked, MR via trans instruments) and 11 not signal-linked (cis, same
region as the coloc signal): APOBR, BCL2L11, CD200R1, CXCL5, GAL3ST2, IL1R2, ITGAV, KPNA1, OMD, RNASET2, SMAD3.
PDCD1: MR CD beta -0.28 (q 1.4e-05, opposite, linked to CD signal chr2:62333197), UC beta 0.13 (q 0.039, same,
not signal-linked); coloc same.
