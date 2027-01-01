# Data dictionary

All tables are comma-separated text files. Rows of anonymous minima use only counts per family. Columns with recorded numbers use the restored lineage and serve for comparison.

## Common symbols

| Column | Meaning |
| --- | --- |
| `file`, `gene`, `strain` | recording, gene and strain as named in the deposit |
| `view` | definition of expression (see below) |
| `n` or `N`, `m` or `M` | founders and endpoints |
| `R` | founders that are positive or unresolved |
| `B` or `P` | positive endpoints |
| `A` | families with a positive endpoint |
| `H` | minimum number of gains for family sizes |
| `HA` | minimum for sizes and occupied families |
| `G` | minimum for families with cell states |
| `branches_H`, `branches_G` | sums of the minima within branches for sizes and for families with cell states |
| `T` | recorded gains |
| `L1`, `L2`, `L3` | minimum number of families from negative founders with at least one, two or three positives |
| `linked_families` or `families` | recorded number of families with gains |
| `mixed`, `mixed_min`, `linked_mixed` | mixed families in total, minimum number from negative founders, recorded number from negative founders |
| `U` | largest number of gains that the record allows |

Calls are 1 (positive), 0 (negative) and -1 (unresolved).

## atlas

Expression definitions of the protein reporters are `adjusted` (primary: mean depth-adjusted intensity over the interior frames of a cell, threshold 3.2), `raw`, `low` (2.4), `high` (4.0), `halves` (both halves of the lifetime agree), `three` (three frames around the landmark), `trail` (three frames up to the landmark) and `now` (landmark frame).

- `inputs/reporter_landmarks.csv.gz`: calls of every cell at the 100-cell (`side` x) and 450-cell (y) landmark. `founder` is the recorded founder. `inputs/series.csv`: the 291 series and their landmarks. `inputs/RNA_*`, `inputs/tissue_*`: cells and counts of the 265 genes from GSE126954. `index1`, `cell` and `gene` are row and column numbers of the deposited matrix, starting at 1.
- `results/profiles.csv`: minima under the primary definition. `results/definitions.csv`: all definitions. `results/branches.csv`: minima within branches. `results/family_map.csv`: counts and recorded founder of every family.
- `results/allowances.csv`: certified gains if every profile contains `founders` additional positive founders and a share `endpoint_rate` of falsely positive endpoints.
- `results/intestinal_screen.csv`: contrast between the nonintestinal soma and the intestine. `g_anon` is the minimum outside the intestine and `contrast` the lower bound on the difference between gain fractions. `results/tissue_*.csv`: RNA of the same compartments in matched strata. In `tissue_genes.csv`, `terminal` is the difference between the shares of positive endpoints, which uses no lineage information.
- `results/rna_*.csv`: comparison of gained and stably negative endpoints. `auc` is the value for the cognate transcript and `other` the mean over the other transcripts. `rna_summary.csv` gives means, 95% intervals (`bootlow`, `boothigh`) and the mean after reassigning transcripts (`permmean`). `rna_supported.csv` repeats the minima for positive endpoints with RNA support.
- `inputs/onsets.csv.gz`: for every gained endpoint, the earliest cell after the founder from which all cells on the path are positive (`onset`), and the same if one frame above the threshold is sufficient (`onset_frame`). `founder_frame` is 1 if the negative founder itself exceeds the threshold in at least one frame. `results/onsets.csv`: numbers of gained endpoints, onsets and families per series. `several` counts families with more than one gained endpoint, `several_onsets` those of them with more than one onset, `several_onsets_frame` the same if one frame is sufficient, and `several_onsets_founder` the same if a founder with one such frame also counts as a common onset.
- `results/founder_rna.csv`: cognate transcripts in negative founders under six rules. `share`, gained endpoints whose founder contains the transcript; `families_gaining` and `families_other`, share of founders with the transcript among families that gain the protein and among other families; `gene_mean_*`, the same averaged by gene with 95% intervals; `branch_*`, the mean difference between the two shares within lineage branches, the genes in which it is positive or negative, and its test. `results/founder_genes.csv`: the two shares for each of 55 genes.
- `results/design_*.csv`: power of labels to show that gains exceed 5% of the endpoints. The columns are explained in `atlas/design.py`.

## epic

The 260 files of the EPIC archive were reduced to 201 untreated promoter fusions with a strain that is not part of the protein atlas. Seven series without red fluorescence, one series without green fluorescence, 46 protein fusions and five files without a metadata page were set aside. Of the 201 series, 187 reach 300 named cells with complete paths and form the promoter panel (`cohort` promoter, `level` 300), and 179 reach 350 cells.

The signal of a cell is the median of the `local` intensity over the nine frames that end at the landmark, followed into its ancestors where necessary. The definitions are `primary` (above 2,000 units and above 10% of the largest signal of the series), `low` (1,500), `high` (2,500), `strong` (5,000), `fixed` (2,000 units without the relative threshold), `short` (three frames), `single` (one frame) and `blot`, `global` and `cross` (other intensity measures of the deposit).

- `epic_landmarks.csv.gz`: signals at both landmarks. `epic_coverage.csv`, `epic_metadata.csv`, `epic_roster.csv`: completeness, metadata and selection of the series.
- `epic_bounds.csv`: minima of every series and definition. `epic_families.csv.gz`: founder call `x`, size, positives and recorded gains of every family. `epic_domains.csv`: recorded gains by lineage. `epic_summary.csv`: sums over series. `HLH1_*.csv`: the three hlh-1 promoter series.

## transcriptome

- `results/genes.csv`: minima for 10,363 genes that are positive in a founder or an endpoint. The 7,220 genes with `R` and `P` above zero enter the article. `results/summary.csv`: sums under six rules. `results/reporters.csv` and `ladder.csv`: the same records for the reporter panels and the shares in Table 1.
- `results/processes.csv`: enrichment of biological processes. `K`, genes of the process in the background; `k`, in the group. `results/rankings.csv`: the same for groups of genes defined without the bounds. `results/range.csv`: certified share by the fraction of positive founders. `results/capture.csv`: certified share after random subsampling of endpoints. `results/activation.csv`: states in Figure 3A.

## estimators

- `couplings.npz`: LineageOT coupling between 94 founders and 360 endpoints under default settings. `results/reporters.csv`, `genes.csv`: estimates. The constrained two-state model is given the exact number of positive founders. `results/scores.csv`: `below` and `exceed` are the shares of profiles or genes in which an estimate lies more than half a cell below the certified minimum or above the recorded number, `mean_error` is the mean absolute difference from the recorded number.

## comparison

- `results/protein.csv`, `results/promoter.csv`: `Cplus`, related pairs of positive cells; `pair`, gains certified by an upper limit on this number; `joint`, by the exact number together with sizes and occupied families; `at_min_gain`, fewest mixed families from negative founders at the minimum number of gains; `at_min_mixed`, fewest gains at the minimum number of mixed families; `K`, 5% of the endpoints; `spec0`, `spec1` and `cap8`, error-free budgets for the recorded composition without and with one label substitution and for at most eight cells per family (-1, no number suffices; 0, already excluded). `frame` outside restricts the endpoints to the nonintestinal soma.
- `results/frontiers.csv`: fewest gains (`minimum`) at each number of mixed families from negative founders (`mixed`).
- `results/ABarapa*.csv`: HLH-2 minima with the ABarapa branch unresolved.

## organization and calibration

- `profiles.csv`, `totals.csv`: matched redistribution within profiles, branches or matched blocks. `observed`, recorded value; `mean`, `q025`, `q975`, 4,999 draws; `exact_mean`, analytic expectation. The metric `linked_mixed` counts mixed families from negative founders, `incompatible` profiles in which the two minima cannot occur together.
- `concentration.csv`: smallest shortfall (`deficit`) and smallest e-value (`evidence`) over all placements of the negative founders. `information` states what is known about the founders: their total number (`anonymous`), the number per branch (`branch`), per block (`counts`) or every link (`linked`). `passes` marks e-values of at least 3,200.
- `unlabeled.csv`: smallest e-values with and without the branch label of each family. `sensitivity.csv`: the same as `concentration.csv` for all expression definitions of selected profiles. `alr1_families.csv`: families of two ALR-1 strains.
- `calibration/results/concentration_null.csv`: simulated profiles above 20 and 3,200 when a share `coherence` of the gains is placed in entirely positive families.

## partial

`K` and `J` are the limits on gains and on mixed families from negative founders.

- `limits.csv`: all limits that satisfy both separate minima but are excluded by complete families. `empty`, `occupancy` and `pair` mark limits excluded by the grouped families, by the number of further occupied families and by the number of related pairs. `hlh2_limits.csv`: `q`, fewest gains within the limit on mixed families; `minimum_pairs`, required pairs; `pairs`, recorded pairs; `spec`, `cap8` and `spec1`, error-free budgets.
- `joint_designs.csv`: exact test with `k` labels at level 1/`den`. `joint_*`, required gains; `distinct_*`, number of distinct families; `hypergeom`, power of the counting bound. `pair_design.csv`: power of the test of sampled pairs. `hlh2_power.csv`: the same designs at 10 mixed families and two levels.

## tissue_checks

- `comparisons.csv`, `strata.csv`: RNA in the intestine (`int`) and in other cells (`other`), matched by batch and age. `panel_cpm` divides by the counts of the 265 genes instead of all genes. `cell_types.csv`, `somatic_genes.csv`, `type_stratum_counts.csv.gz`: comparison of the intestine with each of 33 somatic cell types.

## barcoding

- `clones.csv.gz`: annotated cells per clone, day and cell type. `population` is the starting population (LSK, Sca1 positive; LK, Sca1 negative; both, barcode found in both).
- `results/curves.csv`: minima if `R` clones already contained the cell type at day 2 (`sizes`, clone sizes; `families`, cell states within clones; `clones`, clones with new cells). `results/summary.csv`: the same at three times the observed share of positive clones (`day2_share`), the share among clones sequenced on both days (`both_share`), the share that would be required if no gain occurred (`required_share`), the decimal logarithm of the smallest e-value, and the day-6 cells in clones with a sequenced relative at day 2 (`relatives_positive`), of which `relatives_new` have no relative of the same type. `results/populations.csv`: the same minima within each starting population. `day2_clones` and `day2_positive` count the clones of the population sequenced at day 2 and those with the type, `R` is three times this share of the day-6 clones, rounded up (all clones for barcodes found in both populations), and `families` and `contributing` are the certified new cells and the clones that hold them.

## systems and lineage_trees

- `systems/cells.csv.gz`: `value` is the NANOG call of embryonic stem cells or the p53 intensity of HCT116 cells at the first (`side` x) and second (y) time point. `results/`: certified and recorded changes.
- `lineage_trees/traces.csv.gz`: depth-adjusted intensity of every cell and frame of six series. `hlh1_embryo.csv`: nuclear positions in the RW10112 embryo. `branch_traces.csv.gz`: depth-adjusted intensity (`adj`) by frame in the ABarpaa sublineage of the two SEM-2 series and the IRX-1 series. `hlh1_branches.csv.gz`: local reporter intensity (`local`) by frame in the C and D lineages of the RW10112 embryo.

## Molecular and multigene analyses

- `molecular1/cells.csv` contains one call per recording, rule, landmark and C-lineage cell. The `side` values x and y refer to founders and descendants. `muscle_branch` marks Cap or Cpp. The primary branch counts are in `branches.csv` and all rule-specific totals are in `sensitivity.csv`. `cascade_cells.csv` lists the call of every C founder (`side` x) and endpoint (y) for PAL-1 and the genes of the muscle and epidermal modules in three kinds of record (`layer` RNA, promoter or protein; `source`, atlas or recording). `group` is the module of the branch (muscle, Cap and Cpp; epidermal, Caa and Cpa), `founder_call` the call of the founder in the same record and `gain` marks positive endpoints of negative founders. `cascade_summary.csv` counts founders, positive founders, endpoints, positive endpoints and gains by module.
- `shared/summary.csv` reports totals across gene–endpoint pairs. `marginal` sums separate gene minima. `shared` uses one bijection for the gene panel. The suffix `_branch` requires equal branch labels. `linked` scores the mapped reference. All shares use the linked total for the same rule. `panels.csv` records ten nested partitions, `unique.csv` records 200 annotation subsamples, and `literal.csv` uses literal cell names. `relaxation.csv` allows each family to reuse a founder vector before imposing a bijection. `genes.csv` gives, for each gene, the linked gains, the single-gene minimum and the gains under the optimal shared assignment. `gene_summary.csv` gives their rank and linear agreement with the linked counts and the mean absolute difference (`error_*`) for the released order of the families (`order` 0) and 20 reordered copies.
- `shared/pal_hlh.csv` (workbook sheet `S3_pair`) reports the *pal-1* and *hlh-1* RNA panel without branch constraints. Each row uses one `rule` from `shared/summary.csv`. The prefixes `pal1_` and `hlh1_` identify the genes. The suffixes `positive_founders`, `positive_endpoints`, `minimum` and `linked` denote positive founder positions, positive descendant positions, the single-gene lower bound and the mapped reference count. `double_positive_founders` counts positions positive for both genes. `separate_sum` adds the two single-gene minima. `joint_minimum` uses one bijection for both genes. `increase` is the joint minimum minus the separate sum. `linked_total` sums the two linked counts. All gains are counted per gene and endpoint.
- `shared/pal_hlh_families.csv` (workbook sheet `S3_families`) lists the 94 reference families under each RNA rule. `founder_position` identifies the mapped founder. The `_founder` columns give its binary RNA calls. The `_positive_endpoints` columns count positive descendants within the family for each gene. Cells without an RNA call contribute zero to both counts. The analysis retains expression profiles and counts within each family while masking the link between the two lists.
- `molecular/common_cells.csv` gives the shared positions in three reporter series and the mapped RNA atlas. `common.csv` summarizes calls and linked and certified counts on this intersection.
- `molecular/profiles.csv` and `branches.csv` report protein gains in lineages with RNA evidence. `margins` uses separate founder counts. `paired` uses calls at the same named positions in different atlases. The prefix `branch_` restricts assignment within branches. `covered_gains` counts linked gains with an available founder RNA annotation and `linked` counts those with a positive founder RNA call. `summary.csv` contains six expression rules.
- `molecular/sisters.csv` gives eligible sister comparisons. The suffix `_gain` identifies the sister with positive descendants. `R` is the positive or unresolved founder count for the complete profile. The primary panel uses `R > 0`. `literal` requires both RNA annotations to equal the recorded founder names. `sister_genes.csv` and `sister_summary.csv` give gene-level and panel summaries, including exploratory subsets. `pairs` counts distinct gene and annotation-pair combinations. `perm_mean` is the mean after gene reassignment, `p_upper` the one-sided permutation probability and `low` and `high` the 95% gene bootstrap endpoints.
- `molecular/timing_families.csv` has one row per family that gains a reporter from a negative founder: `delay`, divisions from the founder to the earliest onset; `depth`, maximum number of divisions from the founder to a gained endpoint; `first`, 1 if the delay is one; `rna`, 1 if the cognate transcript is called at the founder. `timing_genes.csv` gives the mean delay and the share of first-division onsets per gene for families with and without founder RNA. `timing.csv` gives pooled and gene-averaged values for six RNA rules and two panels: `difference` with its 95% gene bootstrap interval (`low`, `high`), the genes in which onset is earlier or later with founder RNA, the Wilcoxon signed-rank probability `p`, and the same within lineage branches (`branch_*`) and among families of equal depth (`depth_*`).
- `organization/recurrence.csv` reports the overlap of ALR-1 families in two strains. `any` requires one or more positive descendants and `majority` requires more than half to be positive. `null_mean` and `p_upper` condition on branch and the two family sizes. The last two columns are the exact numerator and denominator of the individual tail probability. The supplement also reports the two-test Bonferroni correction.
- `organization/alr1_rna.csv` lists the shared ALR-1-negative founders that map to an RNA annotation, with the share of positive descendants in both strains, the annotation, its sequenced cells, the cells with *alr-1* RNA, the counts per million and the call under six rules. `alr1_rna_summary.csv` compares the founders of the recurrent families (`families` majority or any) with the other founders by one-sided Fisher exact tests, for founder positions (`p`), distinct annotations (`annotation_p`) and annotated endpoints (`endpoint_p`).
- `transcriptome/results/ephrin.csv` gives, for *vab-2* and *vab-1*, positive founders and endpoints, occupied families, linked families with gains and gains, the certified minima, the endpoints at which both, one or neither transcript is called, the number expected for independent calls, the odds ratio and the two-sided Fisher exact probability. The columns ending in `_annotations` repeat the comparison with each distinct RNA annotation counted once.
