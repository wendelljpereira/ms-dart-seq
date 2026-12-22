# Using the maintained MS-DArT-seq workflow

> [!WARNING]
> This post-publication revision is based on AI-assisted review. Treat the new code and results with caution. Tests used generated data only. Independent validation with the appropriate data, genome and metadata is essential before scientific use.

For the files available when the [article](https://doi.org/10.1371/journal.pone.0233800) was published, use [`b95089170a664c9a992655c8e546f441cbff1fdc`](https://github.com/wendelljpereira/ms-dart-seq/tree/b95089170a664c9a992655c8e546f441cbff1fdc). The [README](README.md) gives checkout instructions, a data link and the original software versions. The repository history identifies the publication snapshot. Reproducing the paper's numerical results would require a separate study-data run and comparison.

## Getting started

Run from a clean checkout on Linux. Keep each analysis in a separate directory, especially when switching versions. Old and revised workflows share some output names. Reusing a directory can mix incompatible files.

```sh
conda env create -f environment.yaml
conda activate ms-dart-seq
git rev-parse HEAD
snakemake --cores 4 --dry-run
snakemake --cores 4 --show-failed-logs
```

The last two commands require the inputs below. The [synthetic checks](#synthetic-checks) can run before staging any study files. Save the commit, configuration, input checksums and the result of `conda list --explicit` for each new analysis. The environment specifies compatible versions and can resolve to different patch releases over time.

### Required files

Edit [config.yaml](config.yaml) to point to matching files. The retained study design is BRASUZ1 adult leaves (`leaf.ad`), juvenile leaves (`leaf.juv`) and xylem (`wood`). It uses replicated MspI (`ms`) and HpaII (`hp`) libraries in each tissue. The published setup has 18 libraries. Keep numeric IDs quoted in YAML.

| Input | Format |
| --- | --- |
| `fastq` | Each ID corresponds to a single-end `<ID>.FASTQ` in the working directory. |
| `barcodes_files` | Whitespace-delimited rows with ID, barcode and head-crop length in bases. Each input ID must occur exactly once across the tables. |
| `adapters_file` | Trimmomatic adapter FASTA. |
| `reference_genome` | Reference FASTA. Use the matching E. grandis v2 assembly for this study. Sequence IDs end at the first whitespace. |
| `find_methylation_site_position_inputs_p2` | One FASTA containing records named `PstI` and `MspI` with the study motifs. |
| `names_correspondence` | Two-column CSV mapping each BAM path, basename or FASTQ ID to its unique sample label. The header is optional and must be `bam_name,sample_name` if present. |

For example, these are **invented** library IDs and labels.

```csv
bam_name,sample_name
mapping/001_combined.bam,g4_BRASUZ1_leaf.ad_ms.1
mapping/002_combined.bam,g4_BRASUZ1_leaf.ad_hp.1
```

The first three underscore-separated fields must contain `BRASUZ1` and one exact tissue name. The fourth starts with `ms` or `hp`. Include the replicate identifier to distinguish libraries. Check assignments against the original sample sheet. The workflow checks structure and uniqueness but cannot verify the biological identity of a library.

The default target builds both `methylated_sites/Brasuz1_methylatied_sites.bed` and `methylated_sites/Brasuz1_methylatied_sites_only_plus.bed`. The historical spelling is retained. Each called CpG appears on both strands in the first file. Count sites with the second file. Both files combine the tissues. Use the named columns of `edger_vs_deseq/edger_DEseq2_consensus_methylated_sites.tst` to recover tissue-specific calls. The adjacent `DM_fragments` table gives the underlying tags. A site name containing `|` joins multiple tag IDs.

### Additional targets

Run a named target with, for example, `snakemake --cores 4 ms_dart_seq_validation`. Multiple targets can be requested together.

| Target | Inputs and interpretation |
| --- | --- |
| `fastqc`, `fastqc_to_counts` | Reports for the two trimming paths under `fastqc_after_trimming/`. |
| `PCAs` | Three plots of shared tags, consensus tags and consensus tags in MspI libraries. Constant tags are omitted before scaling. |
| `reproducibility_plot` | MspI count distributions and Pearson correlations for depth-filtered or called fragments. Each panel uses its own significance tests. `images/reprodutibility/Brasuz_correlation_plot_pairs.tsv` gives the underlying pairs. |
| `ms_dart_seq_validation` | Adult-leaf WGBS BED described below. |
| `genomic_context`, `sampled_mspI_fisher_test` | E. grandis v2 GFF3 and matching TE BED. Use gene and exon features with the original v2 exon ID convention containing `.v2.0.`. |
| `fisher_test` | New [exploratory overlap analysis](#exploratory-overlap-analysis) using the GFF3 and TE BED. It requires no external gene-annotation service. |

Use consistent chromosome identifiers and assemblies in all files. TE BED column 4 must identify the element or family. Supply BED6 for the strand-specific distance rules. The workflow uses zero-based, half-open BED coordinates. GFF3 uses one-based inclusive positions.

## Changes that can affect results

* The default target now performs the analysis. Tools are selected by the active environment. The historical SLURM module names and machine-specific `cluster.yaml` are unnecessary for local execution. Snakemake limits threads using `--cores` and `available_cores`.
* The pooled and per-library mapping paths use the same reference and Bowtie2 index. The four successive passes use only previously unmapped reads. Multiple alignments, secondary and supplementary records are excluded. Per-library trimming retains the sliding-window quality filter. The pooled path keeps the historical trimming distinction.
* Only declared input libraries and current clusters are read. Mapping jobs have separate outputs. The reference also supplies the restriction sites, replacing the separate precomputed BED and installed genome package. Raw featureCounts columns retain the BAM paths. The corrected count table uses literal label lookup from the CSV.
* A cluster without PstI needs at least ten actual reads. Motif records do not contribute to read support. Multiple supported MspI endpoints are evaluated independently on each strand. Nested tags use consecutive extension counts and a residual for the shortest tag. Singleton clusters and clusters larger than four tags are retained when valid. Inconsistent intervals or negative corrected counts stop the run.
* BED `[start, end)` becomes SAF `[start + 1, end]`. This avoids including a read that ends at the left boundary. Minus-strand fragments include the matching restriction site. Ordering, counts, tag IDs and calls can change. Compare versions by chromosome, coordinates and strand. Numeric tag IDs may change.
* Both methods require a positive count in **every MspI library** across the tissues, followed by a per-tissue MspI mean of at least 3 by default. HpaII remains in the statistical comparison. The reviewed study code already filtered on MspI alone. A historical DESeq2 filename suggested a cutoff of 10. The supplied configuration used 3.
* The original configured positive contrast is retained. edgeR uses `exactTest` with HpaII as reference. DESeq2 compares MspI against HpaII. The configured thresholds are adjusted P value ≤ 0.05 and **log2** fold change ≥ 2 (a fourfold ratio). This implements the numerical scale in the original scripts. The article's shorter “fold change” wording should be interpreted with that distinction in mind.
* Output tables retain all tissue columns even when no tags pass. The two methods must agree on a fragment within the **same named tissue** before it is collapsed to a site. A low-information library or data that cannot support model fitting can still fail with a diagnostic. Do not interpret a failed fit as absence of methylation.

### WGBS validation

Supply the CpG BED named by `bissulfite_bb`, by default `zr1276_1_CpG_meth.bed`. Convert bigBed to BED beforehand if needed. Positions are one base, with a label such as `C'7/8(87.5%)` in column 4 and strand in column 6. The percentage in the input is retained for binning. Duplicate calls for one chromosome, position and strand are rejected.

The one-sided binomial test uses the study's 0.06 non-conversion probability. Benjamini–Hochberg (BH) adjustment covers the full input track before depth filtering. Both inner CCGG cytosines must match the expected positions and strands, with at least three reads **on each strand**. This revision follows the paper's Methods at FDR **≤ 0.01**. The original code used **< 0.01**, so the exact boundary can differ.

The detail table in `msdart_validation/` contains all sampled sites meeting the WGBS pairing and coverage requirements. The summary selects the named adult-leaf consensus sites among those covered. Fully methylated, hemi-methylated and unmethylated correspond to two, one and zero significant cytosines. The ten bins include 0 in the first bin and 100 in the last. The agreement denominator is the sum of all summary frequencies. Missing coverage contributes to neither numerator nor denominator. An empty summary has no estimable agreement rate. Old serialized workspaces and the undeclared `_msp_bigger_than_10.txt` file are no longer read.

### Genomic context and sampling

`sampled_mspI_fisher_test/fisher_tests.tsv` reports genomic sampling, shared sampling and methylation enrichment in genes. The first two comparisons use genomic MspI sites as background. The last uses the shared set before the depth cutoff. A single plus-strand inner cytosine represents each motif consistently. The publication script mixed full motifs and cytosine intervals. These choices can affect gene boundaries.

For the methylation comparison, the script now obtains ambiguous methylated sites from overlapping gene exons and exon–TE overlaps, records the unique IDs in `ambiguous_methylated_sites.txt` and excludes them once. The historical subtraction of 307 was specific to the paper. The output gives the four cell counts and both one-sided enrichment and two-sided Fisher p-values. A missing p-value indicates an empty margin.

## Exploratory overlap analysis

**This is a new analysis.** The old `fisher_test_brasuz1.R` contained fixed population sizes and fixed edgeR/DESeq2 contingency tables. Their provenance could not be recovered from the script. The new tests describe the active run and should not be cited as reproducing the historical statistics. They are separate from the genomic sampling test above.

Run `snakemake --cores 4 fisher_test`. For each tissue, each model writes `*_eligible.txt` containing the fragments with **both a finite adjusted p-value and a finite log2 fold change**. Passing the depth filter alone is insufficient. Missing statistics, including DESeq2 independent filtering, cannot become negative calls by default.

### Who is counted

Within a tissue a fragment is eligible when both models can evaluate it. It is called when both models pass the configured cutoffs on that same fragment. Each tissue first builds its eligible and called sets at the unit of interest. Each pairwise comparison uses the intersection of the two eligible sets. Thus, the appropriate background can differ between pairs and units.

| Unit | Eligible ID in a tissue | Positive call in that tissue |
| --- | --- | --- |
| Fragment | Tag with evaluable results in both models | Consensus tag |
| Site | Merged CpG reached by at least one eligible tag | At least one consensus tag at the site |
| Outside genes and TEs | Eligible site with no gene or TE overlap | Called site in that subset |
| Gene | GFF3 gene ID, falling back to Name, touched by an eligible site | At least one called site touches that gene |
| TE locus | BED chromosome, start, end, strand and name touched by an eligible site | At least one called site touches that locus |

All overlaps use the representative inner plus-strand cytosine. The TE strand is recorded as `.` for a BED without strand. Features are counted once per tissue, even when touched by several sites. Distinct loci with the same TE label remain separate. A unit such as a gene or site can be eligible through different tags in the two tissues. A shared gene call therefore does not imply a shared CpG.

These gene and TE tests describe **overlap**. A site can contribute to multiple annotated features, including both a gene and a TE. The genomic-context analysis above has its own mutually exclusive classifications. Inspect `site_features.tsv` for these relationships. Nearby sites and overlapping features may be dependent. Interpret the tests as exploratory associations.

### How to check the results

There are 15 tissue comparisons (three tissue pairs × five units), plus three within-tissue method comparisons. The latter use fragments evaluated by both methods and each method's own calls.

* `exploratory_fisher/tests.tsv` gives the comparison, total eligible IDs, cells, alternative, odds ratio, raw p-value, status and BH-adjusted p-value. Rows with no eligible IDs or a constant margin retain their counts and have `NA` inferential values.
* `exploratory_fisher/eligible_ids.tsv` has one row per eligible ID per comparison. Match on `comparison` and tabulate the two 0/1 call columns to recover every count.
* `exploratory_fisher/site_features.tsv` records the annotation links used to form feature sets. It includes the sampled sites before eligibility filtering.

| | Second called | Second uncalled |
| --- | --- | --- |
| First called | `both` | `first_only` |
| First uncalled | `second_only` | `neither` |

As in the earlier code, tissue overlap of fragments and outside-gene-and-TE sites uses a one-sided greater-odds test. The other comparisons are two-sided. BH adjustment covers all estimable comparisons together within this run. Fisher's exact test asks whether the calls are associated. It does not test equality of paired methylation rates or establish agreement with a biological ground truth.

## Synthetic checks

Run from the repository root after activating the environment. The tests create their own data in temporary directories. No study reads, annotations or remote services are needed.

```sh
python -m unittest discover -s tests
Rscript --vanilla tests/test_tables.R
Rscript --vanilla tests/test_models.R
Rscript --vanilla tests/test_wgbs.R
python tests/test_saf.py
python tests/test_context.py
python tests/test_fisher.py
python tests/test_workflow.py
```

The end-to-end test builds a reference and 18 synthetic libraries, checks 250 tags and every corrected count, runs both statistical methods and evaluates the BED, WGBS, PCA, reproducibility, context and Fisher outputs. It repeats the workflow, changes only the WGBS input and then forces an empty result by changing the count thresholds. Other tests cover reordered tissue columns, adjacent intervals, ambiguous annotations, missing coverage, empty tables and reconstruction of the exploratory comparisons.

The reviewed Linux environment used Python 3.12.16, Snakemake 9.27.2, Trimmomatic 0.39, Bowtie2 2.5.5, SAMtools 1.24, BEDTools 2.31.1, Subread 2.1.1, FastQC 0.12.1, R 4.5.3, edgeR 4.10.7 and DESeq2 1.50.2.

## Scope and limitations

* The maintained entry point is Snakemake. Some historical standalone script interfaces have changed. The older split-cluster and per-file R helpers are superseded by `find_unique_positions.py`. The sampling rule now obtains sites directly from the reference-derived BED.
* This revision targets the original replicated, positive-contrast group 4 study design. The historical no-replicate and reverse-contrast branches are outside this workflow. Those older scripts are available at the publication commit.
* The environment covers the commands above. Additional legacy targets for fragment distribution, chromosome plots, Venn diagrams, ALFA, BioMart, Blast2GO, organism-package generation, enrichment, gene-body methylation, TE classification and other supplementary tests require extra packages, inputs or services. Their complete scientific outputs remain unverified. Some depend on historical identifiers, categories, ordering or external endpoints. Inspect the scripts before use, particularly the optional package installation steps.
* Changes to supplementary code include declaring shared files, avoiding fixed workspace and scratch filenames, correcting the statistical input order and handling repeated tag and gene IDs. Re-check all downstream figures, totals and conclusions on the intended data before use.
