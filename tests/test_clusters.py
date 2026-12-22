"""Run from the project root with python -m unittest discover -s tests."""

import io
import unittest

from find_unique_positions import infer_intervals, process


class ClusterTests(unittest.TestCase):
    def test_inferred_anchors_do_not_reuse_the_previous_cluster(self):
        records = []
        # Both strands, multiple distal MspI sites, no MspI at the anchor.
        for cluster, strand, spans in [
            (1, "+", [(10, 44), (10, 74)]),
            (2, "+", [(110, 144), (110, 174)]),
            (3, "-", [(220, 284), (250, 284)]),
        ]:
            for i, (start, end) in enumerate(spans * 5):
                records.append(("chr", start, end, f"r{i}", 1, strand, cluster))
            for start, end in spans:
                left = end - 4 if strand == "+" else start
                records.append(("chr", left, left + 4, "MspI", 0, strand, cluster))
        source = io.StringIO("".join("\t".join(map(str, row)) + "\n" for row in records))
        good, inferred = io.StringIO(), io.StringIO()
        process(source, good, inferred)
        self.assertEqual(good.getvalue(), "")
        observed = [row.split("\t") for row in inferred.getvalue().splitlines()]
        self.assertEqual([(int(r[1]), int(r[2]), r[4], r[5]) for r in observed], [
            (10, 44, "1", "+"), (10, 74, "1", "+"), (44, 74, "1_diff_frag", "+"),
            (110, 144, "2", "+"), (110, 174, "2", "+"), (144, 174, "2_diff_frag", "+"),
            (250, 284, "3", "-"), (220, 284, "3", "-"), (220, 250, "3_diff_frag", "-"),
        ])

    def test_require_actual_read_support(self):
        self.assertEqual(infer_intervals([], [(0, 6)], [(3, 7)]), [])
        self.assertEqual(infer_intervals([(5, 40)] * 9, [], [(36, 40)]), [])
        self.assertEqual(infer_intervals([(5, 40)] * 10, [], [(5, 9), (36, 40)]),
                         [(5, 40, False)])
        # The boundary tolerance is four bases at PstI and three at MspI.
        self.assertEqual(infer_intervals([(4, 31)], [(0, 6)], [(30, 34)]),
                         [(0, 34, False)])
        self.assertEqual(infer_intervals([(5, 31)], [(0, 6)], [(30, 34)]),
                         [(5, 31, False)])
        self.assertEqual(infer_intervals([(0, 30)], [(0, 6)], [(30, 34)]),
                         [(0, 30, False)])

    def test_longer_read_beyond_supported_motif(self):
        self.assertEqual(infer_intervals([(0, 34), (0, 60)], [(0, 6)], [(30, 34)]),
                         [(0, 34, False), (0, 60, False), (34, 60, True)])


if __name__ == "__main__":
    unittest.main()
