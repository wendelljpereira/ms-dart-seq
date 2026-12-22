"""Exercise the BRASUZ1 context and sampling rules on generated records only."""

import csv
from pathlib import Path
import shutil
import subprocess
import tempfile


ROOT = Path(__file__).resolve().parents[1]
PREFIX = "position_of_the_sampled_sites/msdartseq_methylation_sites_of_sequenced_fragments"
PLUS = "methylated_sites/Brasuz1_methylatied_sites_only_plus.bed"
GENOME = "restriction_sites/mspI_sites.bed"
CALLS = "edger_vs_deseq/edger_DEseq2_consensus_methylated_sites.tst"
FOLDER = Path("sampled_mspI_fisher_test")


def write(path, rows):
    path.parent.mkdir(exist_ok=True, parents=True)
    with path.open("w") as handle:
        csv.writer(handle, delimiter="\t", lineterminator="\n").writerows(rows)


def generate(work):
    for pattern in ("*.R", "Snakefile", "*.yaml"):
        for path in ROOT.glob(pattern):
            shutil.copyfile(path, work / path.name)
    ids = ["tag1|tag11", *[f"tag{i}" for i in range(2, 11)]]
    genome = [["Chr01", i * 20, i * 20 + 4, "MspI", 0, "+"] for i in range(1, 13)]
    write(work / GENOME, genome)
    sampled = [["Chr01", i * 20 + j, i * 20 + j + 1, tag, 0, strand]
               for i, tag in enumerate(ids, 1) for j, strand in ((1, "+"), (2, "-"))]
    write(work / (PREFIX + "_merged.bed"), sampled)
    write(work / PLUS, sampled[:14:2])
    write(work / "tested_sites_to_methylation.txt", [[f"tag{i}"] for i in range(1, 10)])
    # Tissue columns deliberately reordered. One site per classification.
    write(work / CALLS, [["BRASUZ1_wood", "BRASUZ1_leaf.juv", "BRASUZ1_leaf.ad"],
                         [ids[0], ids[0], ids[0]], [ids[1], ids[2], ids[3]],
                         [ids[4], ids[5], ids[6]]])
    genes = []
    for i in (1, 2, 3, 4, 5, 8, 11):
        for j in range(2 if i in (1, 4) else 1):
            # Two isoforms of one gene at site 1, two genes at site 4.
            locus = f"Eucgr.A{i + (j * 100 if i == 4 else 0):05d}"
            if i != 1 or not j:
                genes.append(["Chr01", "test", "gene", i * 20, i * 20 + 8,
                              ".", "+", ".", f"Name={locus};ID={locus}.v2.0"])
            if i in (1, 3, 4):
                genes.append(["Chr01", "test", "exon", i * 20, i * 20 + 6,
                              ".", "+", ".", f"Parent={locus};ID={locus}.{j + 1}.v2.0.exon.1"])
    genes.append(["Chr01", "test", "mRNA", 120, 128, ".", "+", ".", "ID=contains_gene"])
    write(work / "Egrandis_297_v2.0.gene_exons.gff3", genes)
    write(work / "Egrandis_297_v2.0_transposons.bed",
          [["Chr01", i * 20, i * 20 + 6, f"TE{i}", 0, "+"] for i in (3, 5, 6)])
    for name in (".RData", "docopt.rda", "marks_sorted.bed", "restriction_sites/tmp.bed"):
        (work / name).write_text("unrelated\n")


def run(work, *targets):
    subprocess.run(["snakemake", "--cores", "3", "--show-failed-logs", *targets,
                    "--allowed-rules", "gene_features", "genomic_intersections",
                    "genomic_context", "mspi_gene_overlaps", "sampled_mspI_fisher_test",
                    "distance_to_genes", "distance_to_transposons",
                    "restriction_sites_distance_to_genes_and_TEs"], cwd=work, check=True)


def check(work, plots=True):
    tests = work / FOLDER / "fisher_tests.tsv"
    with tests.open() as handle:
        rows = list(csv.reader(handle, delimiter="\t"))
    assert [row[:5] for row in rows[1:]] == [
        ["sampled", "6", "4", "1", "1"],
        ["shared", "6", "3", "1", "2"],
        ["methylated", "3", "2", "1", "1"],
    ], rows
    assert all(0 <= float(p) <= 1 for row in rows[1:] for p in row[5:])
    assert set((work / FOLDER / "ambiguous_methylated_sites.txt").read_text().split()) == {"tag3", "tag4"}
    assert len((work / FOLDER / "names_of_genes_with_sites_mspI_sequenced.txt").read_text().split()) == 7
    if plots:
        with (work / "Mehylated_sites_distribution_graph_table.tst").open() as handle:
            results = list(csv.DictReader(handle, delimiter="\t"))
        assert [int(row["count"]) for row in results] == [2, 2, 1, 2] + [1] * 7
        assert len(list((work / "images/genomic_context").glob("*.svg"))) == 10
    for name in (".RData", "docopt.rda", "marks_sorted.bed", "restriction_sites/tmp.bed"):
        assert (work / name).read_text() == "unrelated\n"


def main():
    with tempfile.TemporaryDirectory(prefix="ms-dart-context-") as tmp:
        work = Path(tmp)
        generate(work)
        reference = (work / GENOME).read_bytes()
        run(work, "sampled_mspI_fisher_test", "genomic_context", "distance_to_genes",
            "distance_to_transposons", "restriction_sites_distance_to_genes_and_TEs")
        check(work)
        assert reference == (work / GENOME).read_bytes()
        (work / PLUS).write_text("")
        (work / CALLS).write_text("BRASUZ1_wood\tBRASUZ1_leaf.juv\tBRASUZ1_leaf.ad\n")
        run(work, "sampled_mspI_fisher_test", "genomic_context")
        assert not (work / FOLDER / "ambiguous_methylated_sites.txt").read_bytes()
        with (work / FOLDER / "fisher_tests.tsv").open() as handle:
            assert list(csv.reader(handle, delimiter="\t"))[-1] == ["methylated", "0", "0", "6", "3", "NA", "NA"]
        print("Synthetic genomic context and Fisher tests passed.")


if __name__ == "__main__":
    main()
