import unittest

from dna_analyzer.paired import validate_pairs


class PairedFastqTests(unittest.TestCase):
    def test_matches_slash_illumina_and_unmarked_identifiers(self):
        forward = "@a/1\nAC\n+\nII\n@b 1:N:0:0\nG\n+\nI\n@c\nT\n+\nI\n"
        reverse = "@a/2\nN\n+\n!\n@b 2:N:0:0\nAA\n+\nII\n@c\nCC\n+\nII\n"
        self.assertEqual(validate_pairs(forward, reverse),
                         {"pairs": 3, "r1_bases": 4, "r2_bases": 5})

    def test_rejects_order_markers_lengths_and_invalid_records(self):
        forward = "@a/1\nAC\n+\nII\n@b/1\nAC\n+\nII\n"
        cases = {
            "identifiers differ": "@b/2\nAC\n+\nII\n@a/2\nAC\n+\nII\n",
            "expected mate /2": "@a/1\nAC\n+\nII\n",
            "expected mate 2": "@a 1:N:0:0\nAC\n+\nII\n",
            "Pair 2: R2 ended": "@a/2\nAC\n+\nII\n",
            "Phred": "@a/2\nAC\n+\nI\n",
        }
        for message, reverse in cases.items():
            with self.subTest(message=message), self.assertRaisesRegex(ValueError, message):
                validate_pairs(forward, reverse)
