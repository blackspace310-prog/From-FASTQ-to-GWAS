import csv
import tempfile
import unittest
from pathlib import Path

from scripts.prepare_phenotypes import convert_phenotypes


class PreparePhenotypesTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.root = Path(self.temp.name)
        self.manifest = self.root / "samples.tsv"
        self.input = self.root / "phenotypes.tsv"
        self.output = self.root / "out" / "phenotypes.tsv"
        self.traits = self.root / "out" / "traits.txt"
        self.manifest.write_text(
            "sample_id\tfastq_1_url\tfastq_2_url\n"
            "RUN1\thttps://a\t https://b\n"
            "RUN2\thttps://c\thttps://d\n",
            encoding="utf-8",
        )

    def tearDown(self):
        self.temp.cleanup()

    def write_phenotypes(self, rows):
        with self.input.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t")
            writer.writerow(["sample_id", "trait", "value"])
            writer.writerows(rows)

    def test_writes_wide_numeric_table_with_missing_values(self):
        self.write_phenotypes(
            [("RUN1", "growth", "0.8"), ("RUN2", "growth", "1.1"),
             ("RUN1", "ethanol", "2")]
        )
        count, traits = convert_phenotypes(
            str(self.input), str(self.output), str(self.manifest), str(self.traits)
        )
        self.assertEqual(count, 2)
        self.assertEqual(traits, ["ethanol", "growth"])
        with self.output.open(encoding="utf-8") as handle:
            rows = list(csv.reader(handle, delimiter="\t"))
        self.assertEqual(rows[0], ["#FID", "IID", "ethanol", "growth"])
        self.assertEqual(rows[1], ["0", "RUN1", "2.0", "0.8"])
        self.assertEqual(rows[2], ["0", "RUN2", "NA", "1.1"])

    def test_rejects_unmatched_sample(self):
        self.write_phenotypes([("UNKNOWN", "growth", "0.8")])
        with self.assertRaisesRegex(ValueError, "Unknown sample_id"):
            convert_phenotypes(
                str(self.input), str(self.output), str(self.manifest), str(self.traits)
            )

    def test_rejects_duplicate_sample_trait(self):
        self.write_phenotypes(
            [("RUN1", "growth", "0.8"), ("RUN1", "growth", "0.9")]
        )
        with self.assertRaisesRegex(ValueError, "Duplicate"):
            convert_phenotypes(
                str(self.input), str(self.output), str(self.manifest), str(self.traits)
            )


if __name__ == "__main__":
    unittest.main()
