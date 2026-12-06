import csv
import os
import tempfile
import unittest

from scripts.download_sra_mirror import select_runs, sra_mirror_url


class DownloadSraMirrorTests(unittest.TestCase):
    def write_manifest(self, rows):
        temporary = tempfile.NamedTemporaryFile(
            mode="w", newline="", encoding="utf-8", delete=False
        )
        self.addCleanup(os.unlink, temporary.name)
        writer = csv.DictWriter(
            temporary, fieldnames=["sample_id", "run_accession"], delimiter="\t"
        )
        writer.writeheader()
        writer.writerows(rows)
        temporary.close()
        return temporary.name

    def test_selects_one_run_per_sample_in_sample_order(self):
        manifest = self.write_manifest(
            [
                {"sample_id": "S2", "run_accession": "ERR3"},
                {"sample_id": "S1", "run_accession": "ERR2"},
                {"sample_id": "S1", "run_accession": "ERR1"},
            ]
        )
        self.assertEqual(select_runs(manifest, 2), ["ERR1", "ERR3"])

    def test_rejects_duplicate_run_accessions(self):
        manifest = self.write_manifest(
            [
                {"sample_id": "S1", "run_accession": "ERR1"},
                {"sample_id": "S2", "run_accession": "ERR1"},
            ]
        )
        with self.assertRaisesRegex(ValueError, "Duplicate run accession"):
            select_runs(manifest, 10)

    def test_mirror_url_requires_supported_accession(self):
        self.assertEqual(
            sra_mirror_url("ERR123"),
            "https://sra-pub-run-odp.s3.amazonaws.com/sra/ERR123/ERR123",
        )
        with self.assertRaisesRegex(ValueError, "Unsupported"):
            sra_mirror_url("../ERR123")


if __name__ == "__main__":
    unittest.main()
