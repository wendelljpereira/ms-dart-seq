import math
import re

configfile: "config.yaml"

CORES = config["available_cores"]
if not isinstance(config["fastq"], list):
    raise ValueError("fastq must be a list of library IDs.")
if not isinstance(config["barcodes_files"], list) or not config["barcodes_files"]:
    raise ValueError("barcodes_files must list at least one barcode table.")
SAMPLES = [str(x) for x in config["fastq"]]
EDGE = config["edgeR_with_DArTCounts_params"]
DESEQ = config["DEseq2_with_DArTCounts_params"]

if type(CORES) is not int or CORES < 1:
    raise ValueError("available_cores must be a positive integer.")
if not SAMPLES or len(set(SAMPLES)) != len(SAMPLES) or "all_reads" in SAMPLES:
    raise ValueError("Use distinct sample IDs. 'all_reads' is reserved for pooled mapping.")
if not all(re.fullmatch(r"[a-zA-Z0-9_][a-zA-Z0-9_.]*", s) for s in SAMPLES):
    raise ValueError("Use letters, numbers, underscores and internal dots in sample IDs.")
for model in (EDGE, DESEQ):
    thresholds = (model["min_msp"], model["fdr"], model["log_fold_change"])
    finite = all(type(value) in (int, float) and math.isfinite(value) for value in thresholds)
    if not finite or model["min_msp"] < 0 or not 0 <= model["fdr"] <= 1:
        raise ValueError("Use finite model thresholds, min_msp >= 0 and 0 <= fdr <= 1.")

    if model["groups"] != ["4"] or model["subset_model"] != "intersect" or model["filter"] != "posit":
        raise ValueError("This study uses group 4, the common MspI intersection and the positive contrast.")
    if model["no_bio_rep"] != "FALSE" or model["number_of_tec_rep"] != 1 or model["sep_into"] != 3:
        raise ValueError("Use the replicated study design and the original four-field library labels.")
    if model["log_fold_change"] < 0:
        raise ValueError("The minimum positive log2 fold change must be nonnegative.")

TISSUES = config["tissues_g4"]
if (config["clones_names"] != ["BRASUZ1"] or config["enzymes"] != ["ms", "hp"]
        or sorted(TISSUES) != ["leaf.ad", "leaf.juv", "wood"]):
    raise ValueError("Expected BRASUZ1 adult leaves, juvenile leaves and wood, with ms and hp libraries.")
GROUPS = ["BRASUZ1_" + tissue for tissue in TISSUES]
SAMPLE_PATTERN = "|".join(map(re.escape, SAMPLES))
TRIM = "{sample}.without_barcodes_and_adapters.fq"
QC_TRIM = "{sample}.without_barc_and_adapt_plus_qc.fq"
MAPPING = config["mapping"]
INDEX = "mapping/bowtie2_index"
POOL_BAM = f"mapping/{config['combine_bam']}"
BAM = "mapping/{sample}_combined.bam"
READ_BED = f"bed_files/{config['bam_to_bed']['bed_name']}"
SITES, MSPI_SITES = [f"restriction_sites/{x}.bed" for x in config["find_methylation_site_position_outputs_p2"]]
CLUSTERS = f"sample_sites_generation/{config['sample_site_definition'][0]}"
WITH_PST, WITHOUT_PST, POSITIONS = config["find_unique_pos"]
TAG_BED = f"bed_files/{POSITIONS}"
SAF = f"bed_files/{config['featurecounts'][0]}"
RAW = f"counts/{config['featurecounts'][1]}.tst"
FIXED_BED = f"bed_files/{config['counts_correction'][0]}"
FIXED_COUNTS = f"counts/{config['counts_correction'][1]}"
POSITIVE = f"true_sites/{config['marks_with_msp_outputs'][0]}.txt"
FRAGMENTS, TARGETS, COUNTS = config["detemines_sampled_site_position"]
FRAGMENTS = f"position_of_the_sampled_sites/{FRAGMENTS}.bed"
TARGETS = f"position_of_the_sampled_sites/{TARGETS}"
MERGED = f"{TARGETS}_merged.bed"
INTERSECTION = config["intersect_marks_params"]["prefix"][0] + "_intersect_marks.txt"
EDGE_PREFIX = EDGE["prefix"] + "4"
DESEQ_PREFIX = DESEQ["prefix"] + "4"
CONSENSUS = [f"edger_vs_deseq/{x}" for x in config["edger_vs_deseq2_output"]]
FINAL = [f"methylated_sites/{x}" for x in config["make_bed_methylated_sites"]]
VALIDATION = config["ms_dart_seq_validation"]
CPG = f"bs_seq_files/{config['bs_binomial_test']}.bed"

wildcard_constraints:
    sample=SAMPLE_PATTERN


rule all:
    input:
        FINAL


# Read only the requested sample from the supplied barcode tables. Prefixing
# the comparison keeps IDs such as 001 and 1 distinct in awk.
TRIM_COMMAND = r"""
    exec 2> {log:q}
    crop=$(awk -v sample={wildcards.sample:q} '
        ("id" $1 == "id" sample) {{ n++; size=$3 }}
        END {{
            sub(/\r$/, "", size)
            if (n != 1 || size !~ /^[0-9]+$/) exit 1
            print size
        }}' {input.barcodes:q}) || {{
        echo "Expected one barcode length for {wildcards.sample}" >&2
        exit 1
    }}
    trimmomatic SE -threads {threads} {input.reads:q} {output:q} \
        ILLUMINACLIP:{input.adapters:q}:2:30:6 {params.quality} HEADCROP:"$crop" MINLEN:20
"""


rule barcode_removing:
    input:
        barcodes=config["barcodes_files"],
        adapters=config["adapters_file"],
        reads="{sample}.FASTQ"
    output:
        TRIM
    params:
        quality=""
    threads: CORES
    log: "logs/barcode_removing/{sample}.log"
    conda: "environment.yaml"
    shell: TRIM_COMMAND


rule trimmomatic_to_counts:
    input:
        barcodes=config["barcodes_files"],
        adapters=config["adapters_file"],
        reads="{sample}.FASTQ"
    output:
        QC_TRIM
    params:
        quality="SLIDINGWINDOW:5:25"
    threads: CORES
    log: "logs/trimmomatic_to_counts/{sample}.log"
    conda: "environment.yaml"
    shell: TRIM_COMMAND


rule fastqc:
    input:
        expand(TRIM, sample=SAMPLES)
    output:
        expand("fastqc_after_trimming/{sample}.without_barcodes_and_adapters_fastqc.{ext}",
               sample=SAMPLES, ext=["html", "zip"])
    log: "logs/fastqc.log"
    conda: "environment.yaml"
    shell:
        "exec 2> {log:q}; "
        "fastqc --outdir fastqc_after_trimming {input:q}"


rule fastqc_to_counts:
    input:
        expand(QC_TRIM, sample=SAMPLES)
    output:
        expand("fastqc_after_trimming/{sample}.without_barc_and_adapt_plus_qc_fastqc.{ext}",
               sample=SAMPLES, ext=["html", "zip"])
    log: "logs/fastqc_to_counts.log"
    conda: "environment.yaml"
    shell:
        "exec 2> {log:q}; "
        "fastqc --outdir fastqc_after_trimming {input:q}"


rule combine_samples:
    input:
        expand(TRIM, sample=SAMPLES)
    output:
        config["combine_samples"]
    log: "logs/combine_samples.log"
    conda: "environment.yaml"
    shell:
        "exec 2> {log:q}; "
        "cat {input:q} > {output:q}"


rule bowtie2_index:
    input:
        config["reference_genome"]
    output:
        directory(INDEX)
    threads: CORES
    log: "logs/bowtie2_index.log"
    conda: "environment.yaml"
    shell:
        "mkdir -p {output:q} && bowtie2-build -f --threads {threads} {input:q} {output:q}/ref > {log:q} 2>&1"


# Reuse the same index and scoring for the pool and every library. Each pass
# considers only reads that did not align at the preceding stringency.
ALIGN_COMMAND = r"""
    exec 2> {log:q}
    common=(-p {threads} -q -k 2 -N 0 -L 15 -i S,1,0.50 -R 3 --no-1mm-upfront
            --end-to-end --no-unal -x {input.index:q}/ref)
    penalties=(--mp 2 --np 10 --rdg 10 --rfg 10)
    bowtie2 "${{common[@]}}" --score-min L,0,0 \
        --un {output.fq[0]:q} -U {input.reads:q} -S {output.sam[0]:q}
    bowtie2 "${{common[@]}}" "${{penalties[@]}}" --score-min L,-2,0 \
        --un {output.fq[1]:q} -U {output.fq[0]:q} -S {output.sam[1]:q}
    bowtie2 "${{common[@]}}" "${{penalties[@]}}" --score-min L,-4,0 \
        --un {output.fq[2]:q} -U {output.fq[1]:q} -S {output.sam[2]:q}
    bowtie2 "${{common[@]}}" "${{penalties[@]}}" --score-min L,-6,0 \
        --un {output.fq[3]:q} -U {output.fq[2]:q} -S {output.sam[3]:q}
"""


rule mapping:
    input:
        index=INDEX,
        reads=config["combine_samples"]
    output:
        fq=expand("mapping/{name}.fq", name=MAPPING["fastq"]),
        sam=expand("mapping/{name}.sam", name=MAPPING["sam"])
    threads: CORES
    log: "logs/mapping.log"
    conda: "environment.yaml"
    shell: ALIGN_COMMAND


rule mapping_to_counts:
    input:
        index=INDEX,
        reads=QC_TRIM
    output:
        fq=expand("mapping/{{sample}}_{name}.fq", name=MAPPING["fastq"]),
        sam=expand("mapping/{{sample}}{suffix}.sam", suffix=MAPPING["sam_samples"])
    threads: CORES
    log: "logs/mapping_to_counts/{sample}.log"
    conda: "environment.yaml"
    shell: ALIGN_COMMAND


rule sort_unique_alignments:
    input:
        "mapping/{alignment}.sam"
    output:
        "mapping/{alignment}.single_map.bam"
    threads: CORES
    log: "logs/sort_unique_alignments/{alignment}.log"
    conda: "environment.yaml"
    shell:
        "exec 2> {log:q}; "
        "samtools view -u -F 0x904 -e '!exists([XS])' {input:q} | "
        "samtools sort -@ {threads} -o {output:q} -"


rule merge_bam:
    input:
        expand("mapping/{name}.single_map.bam", name=MAPPING["sam"])
    output:
        POOL_BAM
    threads: CORES
    log: "logs/merge_bam.log"
    conda: "environment.yaml"
    shell:
        "exec 2> {log:q}; "
        "samtools merge -@ {threads} -f {output:q} {input:q}"


rule merge_bam_to_counts:
    input:
        expand("mapping/{{sample}}{suffix}.single_map.bam", suffix=MAPPING["sam_samples"])
    output:
        BAM
    threads: CORES
    log: "logs/merge_bam_to_counts/{sample}.log"
    conda: "environment.yaml"
    shell:
        "exec 2> {log:q}; "
        "samtools merge -@ {threads} -f {output:q} {input:q}"


rule bam_to_bed:
    input:
        POOL_BAM
    output:
        READ_BED
    log: "logs/bam_to_bed.log"
    conda: "environment.yaml"
    shell:
        "exec 2> {log:q}; "
        r"""bedtools bamtobed -i {input:q} | awk 'BEGIN{{OFS="\t"}} {{$4="read_"$4; print}}' > {output:q}"""


# Use the mapping reference for both clustering and the downstream site lookup.
rule find_methylation_site_position_part2:
    input:
        reference=config["reference_genome"],
        enzymes=config["find_methylation_site_position_inputs_p2"][0],
        io="workflow_io.R"
    output:
        sites=SITES,
        mspi=MSPI_SITES
    log: "logs/restriction_sites.log"
    conda: "environment.yaml"
    script:
        "restriction_sites_search.R"


rule sample_site_definition:
    input:
        reads=READ_BED,
        sites=SITES
    output:
        CLUSTERS
    log: "logs/sample_site_definition.log"
    conda: "environment.yaml"
    shell:
        r"""
        exec 2> {log:q}
        # The two palindromes occur at the same coordinates on both strands.
        awk 'BEGIN{{OFS="\t"}} {{print; $6="-"; print}}' {input.sites:q} |
            LC_ALL=C sort -k1,1 -k2,2n -k3,3n - {input.reads:q} |
            bedtools cluster -d -1 -s -i - > {output:q}
        """


rule find_unique_pos:
    input:
        clusters=CLUSTERS,
        program="find_unique_positions.py"
    output:
        good=f"multiple_bed/{WITH_PST}",
        inferred=f"multiple_bed/{WITHOUT_PST}",
        bed=TAG_BED
    log: "logs/find_unique_pos.log"
    conda: "environment.yaml"
    shell:
        r"""
        exec 2> {log:q}
        python {input.program:q} {input.clusters:q} {output.good:q} {output.inferred:q}
        LC_ALL=C sort -k1,1 -k2,2n -k3,3n {output.good:q} {output.inferred:q} |
            bedtools cluster -d -1 -s -i - |
            LC_ALL=C sort -k1,1 -k2,2n -k3,3n |
            awk 'BEGIN{{OFS="\t"}} {{print $1,$2,$3,"MS-DArT_site_"NR,$5,$6,$8}}' > {output.bed:q}
        """


rule featureCounts_input:
    input:
        TAG_BED
    output:
        SAF
    log: "logs/featureCounts_input.log"
    conda: "environment.yaml"
    shell:
        r"""
        exec 2> {log:q}
        awk 'BEGIN{{OFS="\t"; print "GeneID","Chr","Start","End","Strand"}}
             {{print $4,$1,$2+1,$3,$6}}' {input:q} > {output:q}
        """


rule featureCounts:
    input:
        annotation=SAF,
        bams=expand(BAM, sample=SAMPLES)
    output:
        counts=RAW,
        summary=f"{RAW}.summary"
    threads: min(CORES, 16)
    log: "logs/featureCounts.log"
    conda: "environment.yaml"
    shell:
        r"""
        exec 2> {log:q}
        if [ "$(wc -l < {input.annotation:q})" -le 1 ]; then
            echo "No countable tags. Check read mapping, reference and restriction sites." >&2
            exit 1
        fi
        featureCounts -f -F SAF -s 1 -T {threads} -O -a {input.annotation:q} -o {output.counts:q} {input.bams:q}
        """


rule counts_correction:
    input:
        bed=TAG_BED,
        counts=RAW,
        labels=config["names_correspondence"],
        io="workflow_io.R"
    output:
        bed=FIXED_BED,
        counts=FIXED_COUNTS
    log: "logs/counts_correction.log"
    conda: "environment.yaml"
    script:
        "counts_correction.R"


rule marks_with_msp_bigger_than_0:
    input:
        counts=FIXED_COUNTS,
        io="workflow_io.R"
    output:
        POSITIVE
    log: "logs/marks_with_msp_bigger_than_0.log"
    conda: "environment.yaml"
    script:
        "marks_with_msp_bigger_than_0.R"


rule determines_sampled_site_position:
    input:
        bed=FIXED_BED,
        sites=SITES,
        counts=FIXED_COUNTS,
        io="workflow_io.R"
    output:
        fragments=FRAGMENTS,
        targets=f"{TARGETS}.bed",
        counts=f"{COUNTS}.csv"
    log: "logs/sampled_site_position.log"
    conda: "environment.yaml"
    script:
        "marks_closest_restriction_site_search.R"


rule detemines_sampled_site_position_part_2:
    input:
        f"{TARGETS}.bed"
    output:
        table=f"{TARGETS}_merged.tst",
        bed=MERGED
    log: "logs/detemines_sampled_site_position_part_2.log"
    conda: "environment.yaml"
    shell:
        r"""
        exec 2> {log:q}
        if [ -s {input:q} ]; then
            bedtools merge -d -1 -s -c 6,2,3,4 -o distinct,collapse,collapse,collapse \
                -delim '|' -i {input:q} > {output.table:q}
        else
            : > {output.table:q}
        fi
        awk 'BEGIN{{OFS="\t"}} {{print $1,$2,$3,$7,0,$4}}' {output.table:q} > {output.bed:q}
        """


rule intersect_marks:
    input:
        positive=POSITIVE,
        counts=f"{COUNTS}.csv",
        io="workflow_io.R"
    params:
        tissues=TISSUES
    output:
        intersection=INTERSECTION,
        tested="tested_sites_to_methylation.txt"
    log: "logs/intersect_marks.log"
    conda: "environment.yaml"
    script:
        "intersect_marks.R"


def model_parameters(model):
    return dict(tissues=TISSUES, min_msp=model["min_msp"], fdr=model["fdr"],
                log_fold_change=model["log_fold_change"])


MODEL_INPUTS = dict(intersection=INTERSECTION, counts=f"{COUNTS}.csv",
                    io="workflow_io.R", models="study_models.R")


rule edgeR_with_DArTCounts:
    input:
        **MODEL_INPUTS
    params:
        **model_parameters(EDGE)
    output:
        stats=f"{EDGE_PREFIX}_DE_stats.txt",
        marks=f"{EDGE_PREFIX}_DE_marks.txt",
        eligible=f"{EDGE_PREFIX}_eligible.txt",
        dispersions=f"{EDGE_PREFIX}_dispersions.txt",
        passed=expand("{group}_msp_bigger_than_threshold.txt", group=GROUPS)
    log: "logs/edgeR_with_DArTCounts.log"
    conda: "environment.yaml"
    script:
        "edgeR_with_DArTCounts.R"


rule DEseq2_with_DArTCounts:
    input:
        **MODEL_INPUTS
    params:
        **model_parameters(DESEQ)
    output:
        stats=f"{DESEQ_PREFIX}_DE_stats.txt",
        marks=f"{DESEQ_PREFIX}_DE_marks.txt",
        eligible=f"{DESEQ_PREFIX}_eligible.txt",
        passed=expand("DEseq2_results/{group}_msp_bigger_than_threshold.txt", group=GROUPS)
    log: "logs/DEseq2_with_DArTCounts.log"
    conda: "environment.yaml"
    script:
        "deseq2_with_DArTCounts.R"


rule edger_vs_deseq:
    input:
        edge=f"{EDGE_PREFIX}_DE_marks.txt",
        deseq=f"{DESEQ_PREFIX}_DE_marks.txt",
        sites=MERGED,
        io="workflow_io.R"
    output:
        fragments=CONSENSUS[0],
        sites=CONSENSUS[1],
        plot=f"images/{CONSENSUS[2]}"
    log: "logs/edger_vs_deseq.log"
    conda: "environment.yaml"
    script:
        "edger_vs_deseq2.R"


rule make_bed_methylated_sites:
    input:
        sites=MERGED,
        consensus=CONSENSUS[1],
        io="workflow_io.R"
    output:
        FINAL
    log: "logs/make_bed_methylated_sites.log"
    conda: "environment.yaml"
    script:
        "make_bed_methylated_sites.R"


rule bs_binomial_test:
    input:
        bed=config["bissulfite_bb"][0] + ".bed",
        io="workflow_io.R",
        functions="wgbs.R"
    output:
        CPG
    log: "logs/bs_binomial_test.log"
    conda: "environment.yaml"
    script:
        "binomial_teste.R"


rule recover_restriction_sites:
    input:
        sites=MERGED,
        io="workflow_io.R"
    output:
        VALIDATION[0] + ".bed"
    log: "logs/recover_restriction_sites.log"
    conda: "environment.yaml"
    script:
        "recover_the_restriction_site_of_each_dart_site.R"


rule ms_dart_seq_validation:
    input:
        sites=VALIDATION[0] + ".bed",
        cpg=CPG,
        consensus=CONSENSUS[1],
        io="workflow_io.R",
        functions="wgbs.R"
    output:
        details=f"msdart_validation/{VALIDATION[1]}.tst",
        summary=f"msdart_validation/{VALIDATION[2]}.tst"
    log: "logs/ms_dart_seq_validation.log"
    conda: "environment.yaml"
    script:
        "cpgs_validation.R"


rule PCAs:
    input:
        counts=f"{COUNTS}.csv",
        intersection=INTERSECTION,
        consensus=CONSENSUS[0],
        io="workflow_io.R"
    params:
        tissues=TISSUES
    output:
        expand("images/PCAs/{name}", name=config["outputs_pcas"])
    log: "logs/PCAs.log"
    conda: "environment.yaml"
    script:
        "pacs.R"


# Optional study analyses use the historical inputs and additional packages.
rule ALFA:
    input:
        "Egrandis_297_v2.0.gene_exons.gff3",
        "Egrandis_297_v2.0.softmasked_sizes.tst",
        expand("mapping/{fastq}_combined.bam", fastq=config["fastq"])
    output:
        "Egrandis_297_v2.0.gene_exons.gtf",
        "Egrandis_297_v2.0.gene_biotype.gtf",
        "plots_sample.Biotypes.svg",
        "plots_sample.Categories.svg"
    shell:
        """
        Rscript gff_to_gtf_biotype.R --out1 {output[0]} --out2 {output[1]} {input[0]}

        sed -i 's/UTR/utr/g' {output[1]}
        sed -i 's/mRNA/transcript/g' {output[1]}

        alfa -a {output[1]} -g Egrandis -p 7 --chr_len {input[1]}

        alfa -g ./Egrandis --bam mapping/916197_combined.bam Adult_leaves_rep1-mspI mapping/916199_combined.bam Adult_leaves_rep2-mspI mapping/916201_combined.bam Adult_leaves_rep3-mspI mapping/916198_combined.bam Juvenile_leaves_rep1-mspI mapping/916200_combined.bam Juvenile_leaves_rep2-mspI mapping/916202_combined.bam Juvenile_leaves_rep3-mspI mapping/916203_combined.bam Xylem_rep1-mspI mapping/916204_combined.bam Xylem_rep2-mspI mapping/916205_combined.bam Xylem_rep3-mspI mapping/915871_combined.bam Adult_leaves_rep1-pstII mapping/915800_combined.bam Adult_leaves_rep2-pstII mapping/915824_combined.bam Adult_leaves_rep3-pstII mapping/915882_combined.bam Juvenile_leaves_rep1-pstII mapping/915812_combined.bam Juvenile_leaves_rep2-pstII mapping/915836_combined.bam Juvenile_leaves_rep3-pstII mapping/915883_combined.bam Xylem_rep1-pstII mapping/915848_combined.bam Xylem_rep2-pstII mapping/915860_combined.bam Xylem_rep3-pstII --svg plots_samples -p 7
        """

rule fragments_analysis:
    input:
        expand("restriction_sites/{met_site_output}.bed", met_site_output=config["find_methylation_site_position_outputs_p2"])[0],
        expand("position_of_the_sampled_sites/{methylatio_site_output}.bed", methylatio_site_output=config["detemines_sampled_site_position"])[0]
    output:
        expand("in_silico_frags/{fragments_analysis_outptus}.bed", fragments_analysis_outptus=config["fragments_analysis_outptus"])[0],
        expand("in_silico_frags/{fragments_analysis_outptus}.txt", fragments_analysis_outptus=config["fragments_analysis_outptus"])[1],
        expand("images/in_silico_frags/{fragments_analysis_outptus}.svg", fragments_analysis_outptus=config["fragments_analysis_outptus"])[2]
    shell:
        "Rscript fragments_analysis.R --out1 {output[0]} --out2 {output[1]} --out3 {output[2]} {input[0]} {input[1]}"

rule distribution_of_the_selected_marks:
    input:
        expand("position_of_the_sampled_sites/{methylatio_site_output}_merged.bed", methylatio_site_output=config["detemines_sampled_site_position"])[1]
    output:
        expand("images/sites_distribution/{dist_graph}", dist_graph=config["dist_graph"])[0]
    shell:
        "Rscript marks_dist_chr_plot.R --out1 {output[0]} {input[0]}"

rule distribution_of_the_marks_in_intersection:
    input:
        expand("position_of_the_sampled_sites/{methylatio_site_output}_merged.bed", methylatio_site_output=config["detemines_sampled_site_position"])[1],
        expand("{intersect_params}_intersect_marks.txt", intersect_params=config["intersect_marks_params"]["prefix"])
    output:
        expand("images/sites_distribution/{dist_graph}", dist_graph=config["dist_graph"])[1]
    script:
        "intersect_marks_dist_chr_plot.R"

rule counts_larger_than_threshold:
    input:
        expand("{group}_msp_bigger_than_threshold.txt", group=GROUPS)
    output:
        config["counts_larger_than_threshold"]
    shell:
        "LC_ALL=C sort -u {input:q} > {output:q}"


PLOT_PREFIX = config["reproducibility_plot_name"][1]


rule reproducibility_plot:
    input:
        sampled=config["counts_larger_than_threshold"],
        counts=FIXED_COUNTS,
        hits=CONSENSUS[0],
        io="workflow_io.R"
    params:
        tissues=TISSUES,
        depth=EDGE["min_msp"]
    output:
        density="images/reprodutibility/" + config["reproducibility_plot_name"][0] + ".svg",
        panels=[PLOT_PREFIX + sites + suffix + ".svg"
                for suffix in ("", "_short_name")
                for sites in ("", "_sampled_sites", "_methylated_sites")],
        pairs=PLOT_PREFIX + "_pairs.tsv"
    log: "logs/reproducibility_plot.log"
    conda: "environment.yaml"
    script:
        "reproducibility.R"


CONTEXT_FILES = ["genomic_context_files/" + name for name in config["genomic_context_outputs"]]
CONTEXT_PARTS = ["p1_out1", "p1_out2", "p2_out1", "p2_out2", "p3_out1", "p3_out2",
                 "p3_out3", "p4_out1", "p4_out2", "p4_out3", "p4_out4"]
TISSUE_NAMES = ["BRASUZ1 Adult Leaf", "BRASUZ1 Juvenile Leaf", "BRASUZ1 Xylem"]
CATEGORIES = ["intergenic", "exons", "transposons_within_intergenic_regions",
              "transposons_within_intron_or_utr", "within_intron_utrs_of_genes"]


rule gene_features:
    input:
        config["genome_annotation_file"]
    output:
        genes=CONTEXT_FILES[0],
        exons="genomic_context_files/exons_features.gff3"
    conda: "environment.yaml"
    shell:
        r"""
        awk -F'\t' '$3 == "gene"' {input:q} | bedtools sort -i - > {output.genes:q}
        awk -F'\t' '$3 == "exon"' {input:q} > {output.exons:q}
        """


rule genomic_intersections:
    input:
        plus=FINAL[1],
        genes=CONTEXT_FILES[0],
        exons="genomic_context_files/exons_features.gff3",
        te=config["transposons_file"],
        scripts=["id_part1.R", "id_part2.R", "id_part3.R", "id_part4.R", "context_io.R"]
    output:
        intersections=CONTEXT_FILES[1:6],
        **{name: config[name] for name in CONTEXT_PARTS}
    log: "logs/genomic_intersections.log"
    conda: "environment.yaml"
    shell:
        r"""
        exec 2> {log:q}
        bedtools intersect -nonamecheck -wo -a {input.plus:q} -b {input.genes:q} > {output.intersections[0]:q}
        Rscript id_part1.R --out1 {output.p1_out1:q} --out2 {output.p1_out2:q} \
            {input.plus:q} {output.intersections[0]:q}
        bedtools intersect -nonamecheck -wo -a {output.p1_out2:q} -b {input.te:q} > {output.intersections[1]:q}
        Rscript id_part2.R --out1 {output.p2_out1:q} --out2 {output.p2_out2:q} \
            {output.p1_out2:q} {output.intersections[1]:q}
        bedtools intersect -nonamecheck -wo -a {output.p1_out1:q} -b {input.exons:q} > {output.intersections[2]:q}
        Rscript id_part3.R --out1 {output.p3_out1:q} --out2 {output.p3_out2:q} --out3 {output.p3_out3:q} \
            {output.p1_out1:q} {output.intersections[2]:q}
        bedtools intersect -nonamecheck -wo -a {output.p3_out1:q} -b {input.te:q} > {output.intersections[3]:q}
        bedtools intersect -nonamecheck -wo -a {output.p3_out3:q} -b {input.te:q} > {output.intersections[4]:q}
        Rscript id_part4.R --out1 {output.p4_out1:q} --out2 {output.p4_out2:q} \
            --out3 {output.p4_out3:q} --out4 {output.p4_out4:q} \
            {output.p3_out1:q} {output.intersections[3]:q} {output.p3_out3:q} {output.intersections[4]:q}
        """


rule genomic_context:
    input:
        consensus=CONSENSUS[1],
        io="workflow_io.R",
        context="context_io.R",
        **{name: config[name] for name in ("p2_out1", "p2_out2", "p3_out2",
                                          "p4_out1", "p4_out2", "p4_out3", "p4_out4")}
    output:
        charts=["images/genomic_context/" + config["genomic_context_outputs"][6]] +
               [f"images/genomic_context/{name}_Mehylated_sites_distribution.svg"
                for name in TISSUE_NAMES + ["intersection"]],
        tables=["Mehylated_sites_distribution_graph_table.tst"] +
               [f"{name}_Mehylated_sites_distribution_graph_table.tst"
                for name in TISSUE_NAMES + ["intersection"]],
        venn=[f"images/genomic_context/venn_plot_{name}_.svg" for name in CATEGORIES]
    log: "logs/genomic_context.log"
    conda: "environment.yaml"
    script:
        "id_pie_chart.R"


rule distance_to_genes:
    input:
        expand("{p2_out2}", p2_out2=config["p2_out2"]),
        expand("genomic_context_files/{genomic_context}", genomic_context=config["genomic_context_outputs"])[0]
    output:
        expand("distance_to_genes_and_TEs/{distance_to_genes_outputs}", distance_to_genes_outputs=config["distance_to_genes_outputs"])
    shell:
        "bedtools sort -i {input[0]:q} | "
        "bedtools closest -nonamecheck -s -D b -a - -b {input[1]:q} > {output[0]:q}"

rule distance_to_transposons:
    input:
        expand("{p2_out2}", p2_out2=config["p2_out2"]),
        expand("{transposons_file}", transposons_file=config["transposons_file"])
    output:
        expand("distance_to_genes_and_TEs/{distance_to_transposons_outputs}", distance_to_transposons_outputs=config["distance_to_transposons_outputs"])
    shell:
        "bedtools sort -i {input[0]:q} | "
        "bedtools closest -nonamecheck -s -D b -a - -b {input[1]:q} > {output[0]:q}"

rule restriction_sites_distance_to_genes_and_TEs:
    input:
        expand("restriction_sites/{met_site_output}.bed", met_site_output=config["find_methylation_site_position_outputs_p2"])[1],
        config["transposons_file"],
        expand("genomic_context_files/{genomic_context}", genomic_context=config["genomic_context_outputs"])[0]
    output:
        expand("distance_to_genes_and_TEs/{mspI_dist}.tst", mspI_dist=config["restriction_sites_distance_to_genes_and_TEs"])[0],
        expand("distance_to_genes_and_TEs/{mspI_dist}.tst", mspI_dist=config["restriction_sites_distance_to_genes_and_TEs"])[1]
    shell:
        "bedtools sort -i {input[0]:q} | "
        "bedtools closest -nonamecheck -s -D b -a - -b {input[1]:q} > {output[0]:q}; "
        "bedtools sort -i {input[0]:q} | "
        "bedtools closest -nonamecheck -s -D b -a - -b {input[2]:q} > {output[1]:q}"

rule distance_graphs_g4:
    input:
        expand("distance_to_genes_and_TEs/{distance_to_genes_outputs}", distance_to_genes_outputs=config["distance_to_genes_outputs"])[0],
        expand("distance_to_genes_and_TEs/{distance_to_transposons_outputs}", distance_to_transposons_outputs=config["distance_to_transposons_outputs"]),
        expand("edger_vs_deseq/{edger_vs_deseq2}", edger_vs_deseq2=config["edger_vs_deseq2_output"])[1],
        expand("distance_to_genes_and_TEs/{mspI_dist}.tst", mspI_dist=config["restriction_sites_distance_to_genes_and_TEs"])[1],
        expand("distance_to_genes_and_TEs/{mspI_dist}.tst", mspI_dist=config["restriction_sites_distance_to_genes_and_TEs"])[0]
    output:
        expand("images/distance_to_genes_and_TEs/{plots_distance}.svg", plots_distance=config["distance_to_genes_and_transposon_outputs"])
    script:
        "distance_to_genes_or_transposon.R"

rule transposons_plots:
    input:
        expand("genomic_context_files/{genomic_context}", genomic_context=config["genomic_context_outputs"])[2],
        expand("genomic_context_files/{genomic_context}", genomic_context=config["genomic_context_outputs"])[5],
        expand("edger_vs_deseq/{edger_vs_deseq2}", edger_vs_deseq2=config["edger_vs_deseq2_output"])[1],
        expand("{transposons_file}", transposons_file=config["transposons_file"])
    params:
        use_intersections=expand("{use_intersections}", use_intersections=config["transposons_plots_params"]["use_intersections"]),
    output:
        expand("genomic_context_files/{transposons_for_sample}", transposons_for_sample=config["transposons_plots"]["transposons_for_sample"]),
        expand("images/transposons_plots/{transposons_venn}", transposons_venn=config["transposons_plots"]["transposons_venn"]),
        expand("genomic_context_files/{transposons_table}", transposons_table=config["transposons_plots"]["transposons_table"]),
        expand("images/transposons_plots/{transposon_bar_plot}", transposon_bar_plot=config["transposons_plots"]["transposon_bar_plot"])
    script:
        "transposons_plots.R"

rule venn_plots:
    input:
        expand("edger_vs_deseq/{edger_vs_deseq2}", edger_vs_deseq2=config["edger_vs_deseq2_output"])[1],
        expand("{p2_out2}", p2_out2=config["p2_out2"]),
        expand("{p2_out1}", p2_out1=config["p2_out1"]),
        expand("{p4_out3}", p4_out3=config["p4_out3"]),
        expand("{p4_out1}", p4_out1=config["p4_out1"]),
        expand("{p4_out4}", p4_out4=config["p4_out4"]),
    params:
        tissues=config["venn_plots_params"]["tissues"],
        clone_name=config["venn_plots_params"]["clone_name"],
        save_ids=config["venn_plots_params"]["save_ids"]
    output:
        expand("{outputs_venn}", outputs_venn=config["venn_plots"]["outputs"])[0],
        expand("{outputs_venn}", outputs_venn=config["venn_plots"]["outputs"])[1],
        expand("images/venn_plots/{outputs_venn}_marks.svg", outputs_venn=config["venn_plots"]["outputs"])[2],
        expand("images/venn_plots/{outputs_venn}_marks.svg", outputs_venn=config["venn_plots"]["outputs"])[3],
        expand("images/venn_plots/{outputs_venn}_marks.svg", outputs_venn=config["venn_plots"]["outputs"])[4],
        expand("images/venn_plots/{outputs_venn}_marks.svg",        outputs_venn=config["venn_plots"]["outputs"])[5],
        expand("venn_files/{outputs_venn}_marks.txt", outputs_venn=config["venn_plots"]["outputs"])[6:16],
        expand("venn_files/{outputs_venn}_marks_in_g.txt", outputs_venn=config["venn_plots"]["outputs"])[6:16]
    script:
        "venn_diag_dartcounts.R"

rule BioMart:
    input:
        expand("{genome}", genome=config["genome_annotation_file"])
    params:
        annotation_file_rda=expand("{annotation_file_rda}", annotation_file_rda=config["biomart_params"]["annotation_file_rda"]),
        its_in_listMarts=expand("{its_in_listMarts}", its_in_listMarts=config["biomart_params"]["its_in_listMarts"]),
        biomart_name=expand("{biomart_name}", biomart_name=config["biomart_params"]["biomart_name"]),
        biomart_dataset=expand("{biomart_dataset}", biomart_dataset=config["biomart_params"]["biomart_dataset"]),
        biomart_host=expand("{biomart_host}", biomart_host=config["biomart_params"]["biomart_host"]),
        biomart_vschema=expand("{biomart_vschema}", biomart_vschema=config["biomart_params"]["biomart_vschema"]),
        c_name=expand("{c_name}", c_name=config["biomart_params"]["c_name"])
    output:
        expand("annotation/biomart/{biomart_output}", biomart_output=config["biomart_output"])
    script:
        "BioMart.R"

FISHER_FILES = ["sampled_mspI_fisher_test/" + name for name in config["sampled_mspI_fisher_test_output"]]


rule mspi_gene_overlaps:
    input:
        genome=MSPI_SITES,
        genes=CONTEXT_FILES[0],
        sampled=MERGED
    output:
        genome=FISHER_FILES[0],
        genomic_genes=FISHER_FILES[1],
        sampled_genes=FISHER_FILES[2]
    log: "logs/mspi_gene_overlaps.log"
    conda: "environment.yaml"
    shell:
        r"""
        exec 2> {log:q}
        # Use the same representative CpG base as the genomic context rule.
        awk 'BEGIN{{OFS="\t"}} {{$2+=1; $3=$2+1; print}}' {input.genome:q} > {output.genome:q}
        bedtools intersect -nonamecheck -wo -a {output.genome:q} -b {input.genes:q} > {output.genomic_genes:q}
        awk '$6 == "+"' {input.sampled:q} |
            bedtools intersect -nonamecheck -wo -a - -b {input.genes:q} > {output.sampled_genes:q}
        """


rule sampled_mspI_fisher_test:
    input:
        genome=FISHER_FILES[0],
        genomic_genes=FISHER_FILES[1],
        sampled_genes=FISHER_FILES[2],
        sampled=MERGED,
        tested="tested_sites_to_methylation.txt",
        methylated=FINAL[1],
        overlapping_genes=config["p3_out2"],
        overlapping_tes=config["p4_out2"],
        io="workflow_io.R",
        context="context_io.R"
    output:
        names=FISHER_FILES[3],
        tests="sampled_mspI_fisher_test/fisher_tests.tsv",
        excluded="sampled_mspI_fisher_test/ambiguous_methylated_sites.txt"
    log: "logs/sampled_mspI_fisher_test.log"
    conda: "environment.yaml"
    script:
        "sampled_mspI_fisher_test_part2.R"


rule distance_methylated_sites_to_genes:
    input:
        expand("position_of_the_sampled_sites/{methylatio_site_output}_merged.bed", methylatio_site_output=config["detemines_sampled_site_position"])[1],
        expand("genomic_context_files/{genomic_context}", genomic_context=config["genomic_context_outputs"])[0],
    output:
        expand("annotation/{annotation_table_output}", annotation_table_output=config["make_annotation_table"]["annotation_table_output"])[0]
    shell:
        "closestBed -nonamecheck -s -D b -a {input[0]} -b {input[1]} > {output[0]}"

rule make_annotation_table:
    input:
        expand("{annotation_table_inputs}", annotation_table_inputs=config["make_annotation_table"]["annotation_table_inputs"]),
        expand("annotation/biomart/{biomart_output}", biomart_output=config["biomart_output"]),
        expand("annotation/{annotation_table_output}", annotation_table_output=config["make_annotation_table"]["annotation_table_output"])[0]
    output:
        expand("annotation/biomart_blast2go/{annotation_table_output}", annotation_table_output=config["make_annotation_table"]["annotation_table_output"])[2],
        expand("annotation/biomart_blast2go/{annotation_table_output}", annotation_table_output=config["make_annotation_table"]["annotation_table_output"])[1]
    script:
        "combine_annotations.R"

rule install_org_db_package:
    input:
        expand("annotation/biomart_blast2go/{annotation_table_output}", annotation_table_output=config["make_annotation_table"]["annotation_table_output"])[2]
    output:
        directory("org.Egrandis.eg.db")
    script:
        "makeOrgPackage.R"

rule annotation_search:
    input:
        expand("edger_vs_deseq/{edger_vs_deseq2}", edger_vs_deseq2=config["edger_vs_deseq2_output"])[1],
        expand("{p4_out1}", p4_out1=config["p4_out1"])[0],
        expand("{p4_out4}", p4_out4=config["p4_out4"])[0],
        expand("annotation/biomart_blast2go/{annotation_table_output}", annotation_table_output=config["make_annotation_table"]["annotation_table_output"])[1],
        config["genome_annotation_file"],
        universe=config["enrichment_params"]["universe_subset"] if config["enrichment_params"]["change_universe"] == "TRUE" else []
    params:
        sufix_g4=config["annotation_search_params"]["sufix_g4"],
        list_by=config["annotation_search_params"]["list_by"],
        query_is=config["annotation_search_params"]["query_is"],
        query_is_file=config["annotation_search_params"]["query_is_file"],
        isoform_name=config["annotation_search_params"]["isoform_name"],
        groups=config["annotation_search_params"]["groups"],
        OrgDb_package_name=config["enrichment_params"]["OrgDb_package_name"],
        col_gene_name=config["enrichment_params"]["col_gene_name"],
        pAdjustMethod=config["enrichment_params"]["pAdjustMethod"],
        change_universe=config["enrichment_params"]["change_universe"],
        universe_subset=config["enrichment_params"]["universe_subset"],
        pvalueCutoff=config["enrichment_params"]["pvalueCutoff"],
        qvalue=config["enrichment_params"]["qvalue"],
        sim_cutoff=config["enrichment_params"]["sim_cutoff"],
        number_of_terms_by_plot=config["enrichment_params"]["number_of_terms_by_plot"],
        plot_by=config["enrichment_params"]["plot_by"]
    output:
        expand("annotation/sample_annot/{annotation_search_outputs}", annotation_search_outputs=config["annotation_search_outputs"]),
        expand("images/cluster_profiler/{annotation_search_outputs_enrich}.svg", annotation_search_outputs_enrich=config["annotation_search_enrichment_outputs"])
    script:
        "annotation_search.R"

rule venn_plots_genes:
    input:
        expand("annotation/sample_annot/{annotation_search_outputs}", annotation_search_outputs=config["annotation_search_outputs"])[0]
    params:
        tissues=config["venn_plots_params"]["tissues"],
        clone_name=config["venn_plots_params"]["clone_name"],
        save_ids=config["venn_plots_params"]["save_ids"]
    output:
        expand("images/gene_plots/{outputs_venn}_genes.svg", outputs_venn=config["venn_plots"]["outputs"])[2],
        expand("venn_files/{outputs_venn}_genes.tst", outputs_venn=config["venn_plots"]["outputs"])[6:16]
    script:
        "venn_diag_dartcounts_genes.R"

rule annotation_search_venn_sub:
    input:
        expand("annotation/biomart_blast2go/{annotation_table_output}", annotation_table_output=config["make_annotation_table"]["annotation_table_output"])[1],
        subsets=expand("venn_files/{outputs_venn}_genes.tst", outputs_venn=config["venn_plots"]["outputs"])[6:16],
        genome=config["genome_annotation_file"],
        universe=config["enrichment_params"]["universe_subset"] if config["enrichment_params"]["change_universe"] == "TRUE" else []
    params:
        sufix_g4=config["annotation_search_params"]["sufix_g4"],
        list_by=config["annotation_search_params"]["list_by"],
        query_is=config["annotation_search_params"]["query_is"],
        query_is_file=config["annotation_search_params"]["query_is_file"],
        isoform_name=config["annotation_search_params"]["isoform_name"],
        groups=config["annotation_search_params"]["groups"],
        OrgDb_package_name=config["enrichment_params"]["OrgDb_package_name"],
        col_gene_name=config["enrichment_params"]["col_gene_name"],
        pAdjustMethod=config["enrichment_params"]["pAdjustMethod"],
        change_universe=config["enrichment_params"]["change_universe"],
        universe_subset=config["enrichment_params"]["universe_subset"],
        pvalueCutoff=config["enrichment_params"]["pvalueCutoff"],
        qvalue=config["enrichment_params"]["qvalue"],
        sim_cutoff=config["enrichment_params"]["sim_cutoff"],
        number_of_terms_by_plot=config["enrichment_params"]["number_of_terms_by_plot"],
        plot_by=config["enrichment_params"]["plot_by"]
    output:
        expand("venn_files/{annotation_venn_outputs}", annotation_venn_outputs=config["annotation_venn_outputs"])
    script:
        "annotation_search_venn.R"

rule statistical_tests:
    input:
        "E_grandis_chr_sizes.bed",
        "position_of_the_sampled_sites/msdartseq_methylation_sites_of_sequenced_fragments_merged.bed",
        "sites_on_the_intersection/MS-DArT_intersect_marks.txt",
        "edger_vs_deseq/edger_DEseq2_consensus_methylated_sites.tst",
        "genomic_context_files/gene_features_sorted.gff3",
        "annotation/sample_annot/group4_methylated_genes_per_sample.tst",
        "genomic_context_files/group4_intersect_DE_transposons.txt",
        config["transposons_file"],
        expand("genomic_context_files/{name}", name=config["transposons_plots"]["transposons_table"])[0],
        "BRASUZ1 Adult Leaf_Mehylated_sites_distribution_graph_table.tst",
        "BRASUZ1 Juvenile Leaf_Mehylated_sites_distribution_graph_table.tst",
        "BRASUZ1 Xylem_Mehylated_sites_distribution_graph_table.tst",
        "distance_to_genes_and_TEs/distance_to_genes_features.txt",
        "distance_to_genes_and_TEs/distance_to_transposons_features.txt",
        "distance_to_genes_and_TEs/mspI_distance_to_genes_features.tst",
        "distance_to_genes_and_TEs/mspI_distance_to_transposons_features.tst",
        scripts=["statistical_tests.R", "context_io.R"]
    output:
        "genome_windows_1Mb.bed",
        "genome_windows_500kb.bed",
        "genome_windows_250kb.bed",
        "genome_windows_100kb.bed",
        "counts_of_genome_windows_1Mb.tst",
        "counts_of_genome_windows_500kb.tst",
        "counts_of_genome_windows_250kb.tst",
        "counts_of_genome_windows_100kb.tst",
        "images/association_plots/association_plot_TEs_with_genome.svg",
        "images/association_plots/association_plot_genomic_context.svg",
        "images/association_plots/association_plot_mspI_vicinity_genes.svg",
        "images/association_plots/association_plot_mspI_vicinity_tes.svg",
        plus=temp("genomic_context_files/tested_plus_for_statistics.bed")
    shell:
       """
        bedtools makewindows -w 1000000 -b {input[0]} > {output[0]}
        bedtools makewindows -w 500000 -b {input[0]} > {output[1]}
        bedtools makewindows -w 250000 -b {input[0]} > {output[2]}
        bedtools makewindows -w 100000 -b {input[0]} > {output[3]}

        awk '$6 == "+"' {input[1]:q} > {output.plus:q}

        bedtools coverage -counts -a {output[0]} -b {output.plus:q} > {output[4]}
        bedtools coverage -counts -a {output[1]} -b {output.plus:q} > {output[5]}
        bedtools coverage -counts -a {output[2]} -b {output.plus:q} > {output[6]}
        bedtools coverage -counts -a {output[3]} -b {output.plus:q} > {output[7]}

        Rscript statistical_tests.R --out1 {output[8]} --out2 {output[9]} --out3 {output[10]} --out4 {output[11]} {output[4]} {output[5]} {output[6]} {output[7]} {input[2]} {output.plus:q} {input[3]} {input[4]} {input[5]} {input[6]} {input[7]} {input[8]:q} {input[9]:q} {input[10]:q} {input[11]:q} {input[12]:q} {input[13]:q} {input[14]:q} {input[15]:q}
        """

rule sampled_te_overlaps:
    input:
        sampled=MERGED,
        te=config["transposons_file"]
    output:
        "exploratory_fisher/sample_te_overlaps.bed"
    log: "logs/sampled_te_overlaps.log"
    conda: "environment.yaml"
    shell:
        r"""
        exec 2> {log:q}
        awk '$6 == "+"' {input.sampled:q} |
            bedtools intersect -nonamecheck -wo -a - -b {input.te:q} > {output:q}
        """


# Exploratory overlap tests. The sampling/genic enrichment test above has
# a separate hypothesis and a different population.
rule fisher_test:
    input:
        edge=f"{EDGE_PREFIX}_DE_marks.txt",
        edge_eligible=f"{EDGE_PREFIX}_eligible.txt",
        deseq=f"{DESEQ_PREFIX}_DE_marks.txt",
        deseq_eligible=f"{DESEQ_PREFIX}_eligible.txt",
        sites=MERGED,
        genes=FISHER_FILES[2],
        tes="exploratory_fisher/sample_te_overlaps.bed",
        io="workflow_io.R",
        context="context_io.R"
    params:
        groups=GROUPS
    output:
        tests="exploratory_fisher/tests.tsv",
        members="exploratory_fisher/eligible_ids.tsv",
        features="exploratory_fisher/site_features.tsv"
    log: "logs/fisher_test.log"
    conda: "environment.yaml"
    script:
        "fisher_test_brasuz1.R"


#Check the methylations in genes with GbM accordingly with the classification generated with the Brasuz1 v.1.0 Niederhuth et al., 2016 (https://doi.org/10.1186/s13059-016-1059-0)
rule genes_with_GBM:
    input:
        expand("sampled_mspI_fisher_test/{sampled_mspI_fisher_test_output}", sampled_mspI_fisher_test_output=config["sampled_mspI_fisher_test_output"])[3],
        expand("{gbm_list}", gbm_list=config["genes_with_GBM"]["gbm_list"]),
        expand("sampled_mspI_fisher_test/{sampled_mspI_fisher_test_output}", sampled_mspI_fisher_test_output=config["sampled_mspI_fisher_test_output"])[2],
        expand("{intersect_params}_intersect_marks.txt", intersect_params=config["intersect_marks_params"]["prefix"]),
        expand("position_of_the_sampled_sites/{methylatio_site_output}_merged.bed", methylatio_site_output=config["detemines_sampled_site_position"])[1],
        expand("annotation/sample_annot/{annotation_search_outputs}", annotation_search_outputs=config["annotation_search_outputs"])[1:4]
    shell:
        "echo genes_with_GBM;"
        "Rscript genes_with_GBM.R {input[0]} {input[1]} {input[2]} {input[3]} {input[4]} {input[5]} {input[6]} {input[7]}"
