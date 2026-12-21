"""Independent combinatorial and CLI tests."""
from itertools import permutations
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

from hamming7 import code_mask, normalized_codes, perfect_cosets, validate_centers


def reference_fano_codes():
    """Brute force all 7! relabelings of the incidence triples, not syndromes."""
    plane = (
        (0, 1, 2), (0, 3, 4), (1, 3, 5), (2, 3, 6),
        (0, 5, 6), (1, 4, 6), (2, 4, 5),
    )
    codes = set()
    for label in permutations(range(7)):
        lines = {sum(1 << label[p] for p in triple) for triple in plane}
        codes.add((0, *sorted(lines | {127 ^ line for line in lines}), 127))
    return codes


class CatalogueTests(unittest.TestCase):
    def test_normalized_matches_independent_fano_enumeration(self):
        ours = normalized_codes()
        ref = reference_fano_codes()
        self.assertEqual(len(ref), 30)
        self.assertEqual(len(ours), 30)
        self.assertEqual(set(ours), ref)
        self.assertEqual(len({code_mask(code) for code in ours}), 30)

    def test_cosets_match_all_fano_translates(self):
        ref = {
            tuple(sorted(shift ^ word for word in code))
            for code in reference_fano_codes()
            for shift in range(128)
        }
        ours = perfect_cosets()
        self.assertEqual(len(ours), 240)
        self.assertEqual(len({code_mask(code) for code in ours}), 240)
        self.assertEqual(set(ours), ref)

    def test_all_240_independent_exact_cover_counts(self):
        for code in perfect_cosets():
            self.assertEqual(len(set(code)), 16)
            # The reference counts XOR population distance, not generated balls.
            self.assertEqual(
                [sum(bin(x ^ y).count("1") <= 1 for y in code) for x in range(128)],
                [1] * 128,
            )
            report = validate_centers(code)
            self.assertTrue(report.ok)
            self.assertEqual((report.uncovered_words, report.overcovered_words), ((), ()))

    def test_sparse_duplicate_and_malformed_cases(self):
        ref = normalized_codes()[0]
        report = validate_centers(ref + (ref[0],))
        self.assertFalse(report.ok)
        self.assertEqual(report.duplicate_centers, (ref[0],))
        self.assertEqual(len(report.overcovered_words), 8)
        self.assertEqual({count for _, count in report.overcovered_words}, {2})
        miss = validate_centers(ref[1:])
        self.assertEqual(len(miss.uncovered_words), 8)
        self.assertEqual(len(validate_centers([]).uncovered_words), 128)
        for bad in (True, 3.0, "3", None, -1, 128):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                validate_centers([bad])

    def test_mask_bit_numbering(self):
        self.assertEqual(code_mask((0, 5, 127)), 1 | (1 << 5) | (1 << 127))


class CliTests(unittest.TestCase):
    def invoke(self, *args, input=None):
        entry = Path(__file__).with_name("hamming7.py")
        return subprocess.run(
            [sys.executable, "-B", str(entry), *args],
            input=input, text=True, capture_output=True, check=False, timeout=20,
        )

    def test_catalogue_cli_both_representations(self):
        roster = self.invoke("catalogue", "--normalized")
        self.assertEqual(roster.returncode, 0)
        body = json.loads(roster.stdout)
        self.assertEqual(body["count"], 30)
        self.assertTrue(body["normalized"])
        self.assertEqual(tuple(map(tuple, body["centers"])), normalized_codes())
        masks = self.invoke("catalogue", "--format", "masks")
        self.assertEqual(masks.returncode, 0)
        body = json.loads(masks.stdout)
        self.assertEqual(body["count"], 240)
        self.assertFalse(body["normalized"])
        self.assertEqual(
            body["masks"], [f"{code_mask(code):032x}" for code in perfect_cosets()],
        )

    def test_validate_stdin_and_file(self):
        data = json.dumps(normalized_codes()[0])
        good = self.invoke("validate", input=data)
        self.assertEqual(good.returncode, 0)
        self.assertTrue(json.loads(good.stdout)["ok"])
        empty = self.invoke("validate", input="[]")
        self.assertEqual(empty.returncode, 1)
        self.assertEqual(len(json.loads(empty.stdout)["uncovered_words"]), 128)
        bad = self.invoke("validate", input="[true]")
        self.assertEqual(bad.returncode, 2)
        self.assertIn("expected an integer", bad.stderr)
        invalid = self.invoke("validate", input="{")
        self.assertEqual(invalid.returncode, 2)
        with tempfile.TemporaryDirectory() as temp:
            f = Path(temp) / "centers.json"
            f.write_text(data, encoding="utf-8")
            good = self.invoke("validate", str(f))
            self.assertEqual(good.returncode, 0)


if __name__ == "__main__":
    unittest.main()
