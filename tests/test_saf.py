"""Check the effective BED/SAF boundaries with real alignments and featureCounts."""

import csv
from pathlib import Path
import shutil
import subprocess
import tempfile

import yaml


ROOT = Path(__file__).resolve().parents[1]


def main():
    with tempfile.TemporaryDirectory(prefix="ms-dart-boundary-") as tmp:
        work = Path(tmp)
        for name in ("Snakefile", "environment.yaml"):
            shutil.copyfile(ROOT / name, work / name)
        config = yaml.safe_load((ROOT / "config.yaml").read_text())
        config["fastq"] = ["bounds"]
        (work / "config.yaml").write_text(yaml.safe_dump(config))
        (work / "bed_files").mkdir()
        (work / "mapping").mkdir()
        (work / "bed_files/msdartseq_positions.bed").write_text(
            "chr1\t10\t20\ta\t1\t+\t1\nchr1\t20\t30\tb\t2\t+\t2\nchr1\t30\t40\tc\t3\t+\t3\n")
        sam = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:200\n"
        for i in range(2):
            sam += f"r{i}\t0\tchr1\t{1 + 10 * i}\t42\t10M\t*\t0\t0\tGTATTCTACC\tIIIIIIIIII\n"
        subprocess.run(["samtools", "view", "-b", "-o", "mapping/bounds_combined.bam", "-"],
                       input=sam, text=True, cwd=work, check=True)
        subprocess.run(["snakemake", "--cores", "1", "--show-failed-logs", "featureCounts",
                        "--allowed-rules", "featureCounts_input", "featureCounts"], cwd=work, check=True)
        with (work / "counts/msdartseq_counts.tst").open() as handle:
            counts = csv.reader((line for line in handle if not line.startswith("#")), delimiter="\t")
            assert next(counts)[0] == "Geneid"
            assert [(row[0], *map(int, (row[2], row[3], row[6]))) for row in counts] == [
                ("a", 11, 20, 1), ("b", 21, 30, 0), ("c", 31, 40, 0)]
        print("Synthetic BED to SAF boundary test passed.")


if __name__ == "__main__":
    main()
