"""Exercise the real workflow on generated data only, in an isolated directory."""

import csv
import math
from pathlib import Path
import random
import shutil
import statistics
import subprocess
import tempfile

import yaml


ROOT = Path(__file__).resolve().parents[1]
TISSUES = ["leaf.ad", "leaf.juv", "wood"]
LABELS = [f"g4_BRASUZ1_{tissue}_{enzyme}.{rep}" for rep in (1, 2, 3)
          for tissue in TISSUES for enzyme in ("ms", "hp")]
LIBRARIES = ["001", "1", *[f"sample_{i}" for i in range(2, len(LABELS))]]
GROUPS = [f"BRASUZ1_{t}" for t in TISSUES]
SUMMARY = Path("msdart_validation/ms_dartseq_meth_sites_Bsseq_validation_table.tst")
DETAILS = Path("msdart_validation/methy_info_of_all_msdart_sites.tst")
WGBS = Path("zr1276_1_CpG_meth.bed")
TARGETS = ("all", "ms_dart_seq_validation", "PCAs", "reproducibility_plot",
           "genomic_context", "sampled_mspI_fisher_test", "fisher_test")
COMPLEMENT = str.maketrans("ACGT", "TGCA")
FINAL = Path("methylated_sites/Brasuz1_methylatied_sites.bed")
PLUS = Path("methylated_sites/Brasuz1_methylatied_sites_only_plus.bed")
FIXED = Path("counts/msdartseq_counts_fixed.tst")
BED = Path("bed_files/msdartseq_positions_fixed.bed")
SENTINELS = ["mapping/stale.sam", "mapping/old_mm0.single_map.bam", "multiple_bed/17",
             "multiple_bed/good_clusters/old", "other_qc.fq", "tempfile", "tmp.bam", "temp/keep",
             "rename.sh", "cpgs_validation_methy_info_CpG_raw.rda", "fragments.Rda"]


def generate(work):
    for pattern in ("*.R", "*.py", "Snakefile", "environment.yaml"):
        for path in ROOT.glob(pattern):
            shutil.copyfile(path, work / path.name)
    config = yaml.safe_load((ROOT / "config.yaml").read_text())
    config.update(available_cores=2, fastq=LIBRARIES, reference_genome="different.fa",
                  barcodes_files=["codes.txt"], adapters_file="adapters.fa",
                  find_methylation_site_position_inputs_p2=["enzymes.fa"])
    with (work / config["names_correspondence"]).open("w") as out:
        for name, label in reversed(list(zip(LIBRARIES, LABELS))):
            out.write(f"mapping/{name}_combined.bam,{label}\n")
    (work / "config.yaml").write_text(yaml.safe_dump(config, sort_keys=False))
    (work / "codes.txt").write_text("\n".join(f"{name} ACGT 4" for name in LIBRARIES))
    (work / "adapters.fa").write_text(">adapter\n" + "A" * 36 + "\n")
    (work / "enzymes.fa").write_text(">MspI\nCCGG\n>PstI\nCTGCAG\n")
    for stale in SENTINELS:
        (work / stale).parent.mkdir(exist_ok=True, parents=True)
        (work / stale).write_text("unrelated\n")

    rng = random.Random(1407)
    expected = {}
    reads = {name: [] for name in LIBRARIES}
    sequence = ""
    strong = set()
    wgbs = []
    for i in range(240):
        n_tags = 5 if i in (2, 3) else 2 if i in (4, 5) else 1
        # Test both strands with and without a reference PstI anchor.
        anchor = "GACTTA" if i in (4, 5) else "CTGCAG"
        while True:
            forward = anchor + "".join(
                "".join(rng.choices("ACGT", k=42)) + "CCGG" for _ in range(n_tags)
            )
            if forward.count("CCGG") == n_tags and forward.count("CTGCAG") == int(anchor == "CTGCAG"):
                break
        reverse = i % 2
        pos = len(sequence)
        sequence += (forward.translate(COMPLEMENT)[::-1] if reverse else forward) + "N" * 40
        for tag in range(n_tags):
            fragment = forward[:6 + (tag + 1) * 46]
            start = pos + len(forward) - len(fragment) if reverse else pos
            end = start + len(fragment)
            key = (start, end, "-" if reverse else "+")
            mean = rng.randint(18, 60)
            counts = []
            if i < 20:
                strong.add(start + 1 if reverse else end - 3)
            plus = start + 1 if reverse else end - 3
            for strand, pos_c in (("+", plus), ("-", plus + 1)):
                # All tags have two WGBS calls. Backgrounds have no methylated reads.
                success = 8 if i < 20 and (i % 2 == 0 or strand == "+") else 0
                label = f"C'{success}/8({100 * success // 8}%)"
                wgbs.append(f"001\t{pos_c}\t{pos_c + 1}\t{label}\t0\t{strand}\t{pos_c}\t{pos_c + 1}\t0\n")
            for name, label in zip(LIBRARIES, LABELS):
                group = TISSUES.index(label.split("_")[2])
                hp = "_hp." in label
                level = 1 if i // 20 == group and hp else mean
                count = max(1, round(rng.gammavariate(15, level / 15)))
                if i == 60 and not hp:
                    count = 0 if name == "001" else 70  # one missing MspI library
                if i in (61, 62):
                    count = 80 if hp else i - 59  # MspI means 2 and 3
                if i == 63 and hp:
                    count = 0  # HpaII absence may be a true signal
                counts.append(count)
                for copy in range(count):
                    read = "ACGT" + fragment
                    if copy == 0 and i in (6, 7, 8):
                        # Exactly one read per sample needs each later mapping pass.
                        end_change = 20 + i - 5
                        read = read[:20] + read[20:end_change].translate(COMPLEMENT) + read[end_change:]
                    quality = "!" + "I" * (len(read) - 1)
                    reads[name].append(f"@{name}_{i}_{tag}_{copy}\n{read}\n+\n{quality}\n")
            expected[key] = counts
    (work / WGBS).write_text("".join(wgbs))
    # Cover all seven study contexts and multiple features at one site.
    gff, te = [], []
    for i, (start, end, strand) in enumerate(expected):
        site = start + 1 if strand == "-" else end - 3
        kind = i % 7
        if kind < 5:
            for j in range(2 if kind == 3 else 1):
                gene = f"Eucgr.A{2 * i + j:05d}"
                gff.append(f"001\ttest\tgene\t{site}\t{site + 4}\t.\t+\t.\tID={gene};Name={gene}\n")
                if kind in (0, 2, 3):
                    gff.append(f"001\ttest\texon\t{site}\t{site + 4}\t.\t+\t.\tID={gene}.v2.0.exon.1\n")
        if kind in (2, 4, 5):
            te.append(f"001\t{site}\t{site + 4}\tTE{i}\t0\t+\n")
    (work / config["genome_annotation_file"]).write_text("".join(gff))
    (work / config["transposons_file"]).write_text("".join(te))
    decoy = "CTGCAG" + "".join(rng.choices("ACGT", k=42)) + "CCGG"
    sequence += (decoy + "N" * 40) * 2
    (work / "different.fa").write_text(">001 synthetic chromosome\n" + sequence + "\n")
    for name, records in reads.items():
        # This read maps to two places and must not become a reported tag.
        records.append(f"@ambiguous_{name}\nACGT{decoy}\n+\n!" + "I" * (len(decoy) + 3) + "\n")
        (work / f"{name}.FASTQ").write_text("".join(records))
    return expected, strong


def run(work, *args):
    subprocess.run(["snakemake", "--cores", "4", "--show-failed-logs", *args],
                   cwd=work, check=True)


def verify(work, expected, strong):
    def table(path):
        with (work / path).open() as handle:
            return list(csv.reader(handle, delimiter="\t"))

    header, *counts = table(FIXED)
    assert header == ["Geneid"] + LABELS
    by_id = {row[0]: list(map(int, row[1:])) for row in counts}
    for mismatches in (1, 2, 3):
        path = work / f"mapping/001_mm{mismatches}.single_map.bam"
        assert int(subprocess.check_output(["samtools", "view", "-c", path])) == 1
    positions = table(BED)
    assert len(counts) == len(positions) == len(expected)
    for chrom, start, end, name, score, strand in positions:
        assert (chrom, score) == ("001", "0")
        assert by_id[name] == expected[(int(start), int(end), strand)]
    intersection = table("sites_on_the_intersection/MS-DArT_intersect_marks.txt")
    assert intersection[0] == GROUPS
    common = {tag for tag, row in by_id.items() if min(row[::2]) > 0}
    assert len(common) == len(expected) - 1
    assert all(set(ids) == common for ids in zip(*intersection[1:]))
    assert set((work / "tested_sites_to_methylation.txt").read_text().splitlines()) == common
    for i, group in enumerate(GROUPS):
        passed = {tag for tag in common if sum(by_id[tag][i * 2::6]) >= 9}
        for folder in (Path("."), Path("DEseq2_results")):
            path = work / folder / f"{group}_msp_bigger_than_threshold.txt"
            assert set(path.read_text().splitlines()) == passed

    both, plus = table(FINAL), table(PLUS)
    assert plus == [row for row in both if row[5] == "+"]
    assert len(both) == 2 * len(plus) > 0
    called = {int(row[1]) for row in plus}
    possible = {start + 1 if strand == "-" else end - 3 for start, end, strand in expected}
    assert called <= possible
    assert {int(row[1]) for row in both if row[5] == "-"} == {p + 1 for p in called}
    assert len(called & strong) >= len(strong) // 2
    assert all(int(row[2]) == int(row[1]) + 1 for row in both)
    assert len(table(DETAILS)) == len(expected) + 1
    consensus = table("edger_vs_deseq/edger_DEseq2_consensus_methylated_sites.tst")
    assert consensus[0] == GROUPS
    adult = {row[0] for row in consensus[1:]} - {"NA"}
    status = {row[0]: row[7] for row in table(DETAILS)[1:]}
    summary = table(SUMMARY)
    assert sum(int(row[2]) for row in summary[1:]) == len(adult)
    for kind in ("Full-methylated", "Hemi-methylated", "Unmethylated"):
        total = sum(int(row[2]) for row in summary[1:] if row[0] == kind)
        assert total == sum(status[site] == kind for site in adult)
        if kind != "Unmethylated":
            assert total > 0
    assert len(list((work / "images/PCAs").glob("*.svg"))) == 3
    assert len(table("sampled_mspI_fisher_test/fisher_tests.tsv")) == 4
    tests = table("exploratory_fisher/tests.tsv")
    assert len(tests) == 19
    for row in tests[1:]:
        assert int(row[5]) == sum(map(int, row[6:10])) > 0
    for method, prefix in (("edgeR", "edger"), ("DEseq2", "deseq")):
        folder = f"{method}_results/{prefix}_group4"
        eligible = table(f"{folder}_eligible.txt")
        called = table(f"{folder}_DE_marks.txt")
        assert eligible[0] == called[0] == GROUPS
        for i in range(3):
            permitted = {row[i] for row in eligible[1:]} - {"NA"}
            assert ({row[i] for row in called[1:]} - {"NA"}) <= permitted <= common
    # Recompute every Pearson coefficient directly from the input libraries.
    folder = "images/reprodutibility"
    assert len(list((work / folder).glob("*.svg"))) == 7
    matrix = table("edger_vs_deseq/edger_DEseq2_consensus_DM_fragments.tst")
    selected = {tag for row in matrix[1:] for tag in row} - {"NA"}
    tested = (work / "all_samples_msp_bigger_than_threshold.txt").read_text().splitlines()
    pairs = table(f"{folder}/Brasuz_correlation_plot_pairs.tsv")
    assert len(pairs) == 1 + 4 * math.comb(9, 2)
    for selection, enzyme, first, second, n, coefficient, p in pairs[1:]:
        assert all(f"_{enzyme}." in label for label in (first, second))
        tags = tested if selection == "Sampled" else sorted(selected)
        assert int(n) == len(tags)
        a = [by_id[tag][LABELS.index(first)] for tag in tags]
        b = [by_id[tag][LABELS.index(second)] for tag in tags]
        assert math.isclose(float(coefficient), statistics.correlation(a, b), abs_tol=1e-12)
        assert 0 <= float(p) <= 1
    for path in SENTINELS:
        assert (work / path).read_text() == "unrelated\n"


def main():
    with tempfile.TemporaryDirectory(prefix="ms-dart-seq-") as tmp:
        work = Path(tmp)
        expected, strong = generate(work)
        run(work, *TARGETS)
        verify(work, expected, strong)
        outputs = {path: (work / path).read_bytes() for path in
                   (BED, FIXED, FINAL, PLUS, DETAILS, SUMMARY, "exploratory_fisher/tests.tsv",
                    "exploratory_fisher/eligible_ids.tsv", "sampled_mspI_fisher_test/fisher_tests.tsv")}
        run(work, "--forceall", *TARGETS)
        verify(work, expected, strong)
        for path, first in outputs.items():
            assert first == (work / path).read_bytes(), path
        # Ensure only a changed WGBS input is needed to update the result.
        original = (work / WGBS).read_text()
        (work / WGBS).write_text(original.replace("8/8(100%)", "0/8(0%)"))
        run(work, "ms_dart_seq_validation")
        assert "Full-methylated" not in (work / DETAILS).read_text()
        assert "Hemi-methylated" not in (work / SUMMARY).read_text()
        assert (work / SUMMARY).read_bytes() != outputs[SUMMARY]
        # A changed threshold must invalidate both models and clear earlier hits.
        config = yaml.safe_load((work / "config.yaml").read_text())
        for method in ("edgeR", "DEseq2"):
            config[f"{method}_with_DArTCounts_params"]["min_msp"] = 10**6
        (work / "config.yaml").write_text(yaml.safe_dump(config, sort_keys=False))
        run(work, *TARGETS)
        assert (work / FINAL).read_bytes() == (work / PLUS).read_bytes() == b""
        for method in ("edgeR", "DEseq2"):
            prefix = config[f"{method}_with_DArTCounts_params"]["prefix"]
            assert (work / f"{prefix}4_DE_marks.txt").read_text() == "\t".join(GROUPS) + "\n"
        assert len((work / SUMMARY).read_text().splitlines()) == 1
        assert len((work / "exploratory_fisher/eligible_ids.tsv").read_text().splitlines()) == 1
        assert (work / "exploratory_fisher/tests.tsv").read_text().count("\tempty\t") == 18
        print("Synthetic workflow, repeat run and changed-threshold tests passed.")


if __name__ == "__main__":
    main()
