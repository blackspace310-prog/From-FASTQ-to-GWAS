import csv
import gzip
import tempfile
import unittest
from pathlib import Path

from scripts.prepare_fastq_gwas import prepare_fastq_phenotypes


class PrepareFastqGwasTests(unittest.TestCase):
    def test_requires_and_validates_an_explicit_crosswalk(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            mapping = root / "mapping.tsv"
            mapping.write_text(
                "canonical_id\tphenotype_id\trun_accession\tpublished_vcf_id\n"
                "SAMEA1\tAAA\tERR1\tAAA\n"
                "SAMEA2\tAAB\tERR2\tAAB\n"
                "SAMEA3\tAAC\tERR3\tAAC\n",
                encoding="utf-8",
            )
            samples = root / "vcf_samples.txt"
            samples.write_text("SAMEA1\nSAMEA2\nSAMEA3\n", encoding="utf-8")
            manifest = root / "manifest.tsv"
            manifest.write_text(
                "sample_id\trun_accession\n"
                "SAMEA1\tERR1\nSAMEA2\tERR2\nSAMEA3\tERR3\n",
                encoding="utf-8",
            )
            fam = root / "published.fam"
            fam.write_text(
                "AAA AAA 0 0 0 -9\nAAB AAB 0 0 0 -9\nAAC AAC 0 0 0 -9\n",
                encoding="utf-8",
            )
            phenotypes = root / "phenotypes.tsv.gz"
            with gzip.open(phenotypes, "wt", encoding="utf-8", newline="") as handle:
                writer = csv.writer(handle, delimiter="\t")
                writer.writerow(["", "YPDCAFEIN40"])
                writer.writerow(["AAA", "0.5"])
                writer.writerow(["AAB", "0.4"])
                writer.writerow(["AAC", "0.6"])

            count = prepare_fastq_phenotypes(
                str(mapping), str(samples), str(manifest), str(fam),
                str(phenotypes), "YPDCAFEIN40",
                str(root / "out/phenotypes.tsv"), str(root / "out/mapping.tsv"),
            )

            self.assertEqual(count, 3)
            self.assertIn("SAMEA1\tSAMEA1\t0.5", (root / "out/phenotypes.tsv").read_text())

    def test_rejects_unverified_run_to_sample_links(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            mapping = root / "mapping.tsv"
            mapping.write_text(
                "canonical_id\tphenotype_id\trun_accession\tpublished_vcf_id\n"
                "SAMEA1\tAAA\tERR1\tAAA\n"
                "SAMEA2\tAAB\tERR2\tAAB\n"
                "SAMEA3\tAAC\tERR3\tAAC\n",
                encoding="utf-8",
            )
            samples = root / "vcf_samples.txt"
            samples.write_text("SAMEA1\nSAMEA2\nSAMEA3\n", encoding="utf-8")
            manifest = root / "manifest.tsv"
            manifest.write_text(
                "sample_id\trun_accession\n"
                "SAMEA2\tERR1\nSAMEA2\tERR2\nSAMEA3\tERR3\n",
                encoding="utf-8",
            )
            fam = root / "published.fam"
            fam.write_text(
                "AAA AAA 0 0 0 -9\nAAB AAB 0 0 0 -9\nAAC AAC 0 0 0 -9\n",
                encoding="utf-8",
            )
            phenotypes = root / "phenotypes.tsv.gz"
            with gzip.open(phenotypes, "wt", encoding="utf-8", newline="") as handle:
                handle.write("\tYPDCAFEIN40\nAAA\t0.5\n")

            with self.assertRaisesRegex(ValueError, "belongs to"):
                prepare_fastq_phenotypes(
                    str(mapping), str(samples), str(manifest), str(fam),
                    str(phenotypes), "YPDCAFEIN40",
                    str(root / "phenotypes.tsv"), str(root / "audit.tsv"),
                )


if __name__ == "__main__":
    unittest.main()
