"""Test the exploratory populations independently of statistical model fitting."""

import csv
import math
from pathlib import Path
import subprocess
import tempfile

from test_context import generate, write


ADULT = "BRASUZ1_leaf.ad"
JUVENILE = "BRASUZ1_leaf.juv"
WOOD = "BRASUZ1_wood"
EDGE = "edgeR_results/edger_group4"
DESEQ = "DEseq2_results/deseq_group4"
OUTPUT = Path("exploratory_fisher")


def columns(work, path, groups):
    order = [WOOD, ADULT, JUVENILE] if path.startswith(EDGE) else [JUVENILE, WOOD, ADULT]
    rows = [[f"tag{n}" for n in sorted(groups[g])] for g in order]
    width = max(map(len, rows))
    write(work / path, [order, *zip(*(row + ["NA"] * (width - len(row)) for row in rows))])


def run(work, fail=False):
    result = subprocess.run(["snakemake", "--cores", "2", "--show-failed-logs", "fisher_test",
                             "--allowed-rules", "gene_features", "mspi_gene_overlaps",
                             "sampled_te_overlaps", "fisher_test"], cwd=work,
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if fail:
        assert result.returncode and "ineligible call" in result.stdout, result.stdout
    elif result.returncode:
        raise AssertionError(result.stdout)


def read(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def main():
    with tempfile.TemporaryDirectory(prefix="ms-dart-fisher-") as d:
        work = Path(d)
        generate(work)
        # tag9 is absent from one method's eligible set in adult leaves.
        # tag1 and tag11 are two independent fragments pointing to one site.
        edge = {ADULT: set(range(1, 10)) | {11}, JUVENILE: set(range(2, 10)) | {11},
                WOOD: set(range(1, 10))}
        deseq = {**edge, ADULT: edge[ADULT] - {9}}
        edge_hits = {ADULT: {1, 4, 7, 5, 9}, JUVENILE: {11, 3, 6, 4}, WOOD: {1, 2, 5}}
        de_hits = {ADULT: {1, 4, 7, 3}, JUVENILE: {11, 3, 6, 2}, WOOD: {1, 2, 5}}
        for prefix, eligible, hits in ((EDGE, edge, edge_hits), (DESEQ, deseq, de_hits)):
            columns(work, prefix + "_eligible.txt", eligible)
            columns(work, prefix + "_DE_marks.txt", hits)
        te = work / "Egrandis_297_v2.0_transposons.bed"
        # Same family label on distinct loci. Duplicate a BED record as well.
        write(te, [["Chr01", n * 20, n * 20 + 6, "repeat", 0, "+"] for n in (3, 3, 5, 6)])
        run(work)
        tests = read(work / OUTPUT / "tests.tsv")
        ids = read(work / OUTPUT / "eligible_ids.tsv")
        assert len(tests) == 18
        cells = ["both", "first_only", "second_only", "neither"]

        def result(unit, first=ADULT, second=JUVENILE):
            return next(row for row in tests if (row["unit"], row["first"], row["second"])
                        == (unit, first, second))

        def counts(row):
            return [int(row[k]) for k in cells]

        for row in tests:
            members = [m for m in ids if m["comparison"] == row["comparison"]]
            assert len(members) == int(row["n_eligible"]) == len({m["id"] for m in members})
            assert counts(row) == [sum((m["first_called"], m["second_called"]) == pair
                                       for m in members) for pair in
                                   [("1", "1"), ("1", "0"), ("0", "1"), ("0", "0")]]
            if row["status"] == "ok":
                assert 0 <= float(row["p_value"]) <= float(row["BH"]) + 1e-14 <= 1 + 1e-14
            else:
                assert row["p_value"] == row["BH"] == "NA"

        assert counts(result("fragment")) == [0, 2, 3, 3]
        assert counts(result("site")) == [1, 2, 2, 3]
        site_weights = [math.comb(3, k) * math.comb(5, 3 - k) for k in range(4)]
        site_p = sum(w for w in site_weights if w <= site_weights[1]) / sum(site_weights)
        assert math.isclose(float(result("site")["p_value"]), site_p)
        assert float(result("fragment")["p_value"]) == 1
        assert counts(result("gene")) == [1, 2, 1, 3]
        assert counts(result("TE_locus")) == [0, 0, 2, 1]
        assert counts(result("outside_gene_and_TE")) == [0, 1, 0, 0]
        assert result("outside_gene_and_TE")["status"] == "constant_margin"
        method = result("fragment", "edgeR_" + ADULT, "DESeq2_" + ADULT)
        assert counts(method) == [3, 1, 1, 4]
        # Two-sided Fisher by enumerating all tables at the observed margins.
        weights = [math.comb(4, k) * math.comb(5, 4 - k) for k in range(5)]
        p = sum(w for w in weights if w <= weights[3]) / sum(weights)
        assert math.isclose(float(method["p_value"]), p)
        estimable = sorted((row for row in tests if row["status"] == "ok"),
                           key=lambda row: float(row["p_value"]))
        minimum = 1.0
        for rank in range(len(estimable), 0, -1):
            row = estimable[rank - 1]
            minimum = min(minimum, float(row["p_value"]) * len(estimable) / rank)
            assert math.isclose(float(row["BH"]), minimum)
        assert not any(m["id"] == "tag9" and m["comparison"] == method["comparison"] for m in ids)
        assert len([x for x in read(work / OUTPUT / "site_features.tsv") if x["type"] == "TE_locus"]) == 3

        # An inconsistent call must fail instead of entering an eligibility table.
        columns(work, DESEQ + "_DE_marks.txt", {**de_hits, ADULT: {9}})
        run(work, fail=True)
        for prefix in (EDGE, DESEQ):
            for suffix in ("_eligible.txt", "_DE_marks.txt"):
                columns(work, prefix + suffix, {ADULT: set(), JUVENILE: set(), WOOD: set()})
        run(work)
        assert all(row["status"] == "empty" and row["BH"] == "NA"
                   for row in read(work / OUTPUT / "tests.tsv"))
        assert not read(work / OUTPUT / "eligible_ids.tsv")
        print("Synthetic exploratory Fisher tests passed.")


if __name__ == "__main__":
    main()
