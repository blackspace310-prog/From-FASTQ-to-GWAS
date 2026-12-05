import csv
import gzip
import tarfile
import tempfile
import unittest
from pathlib import Path

from scripts.prepare_published_data import extract_genotypes, prepare_inputs


class PreparePublishedDataTests(unittest.TestCase):
    def test_extracts_only_expected_plink_files(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            archive_path = root / "matrix.tar.gz"
            with tarfile.open(archive_path, "w:gz") as archive:
                for name, content in (
                    ("nested/1011GWAS_matrix.bed", b"bed"),
                    ("nested/1011GWAS_matrix.bim", b"bim"),
                    ("nested/1011GWAS_matrix.fam", b"F1 I1 0 0 0 -9\n"),
                    ("../../outside.txt", b"ignored"),
                ):
                    source = root / name.replace("/", "_").replace("..", "safe")
                    source.write_bytes(content)
                    archive.add(source, arcname=name)
            fam_path = extract_genotypes(str(archive_path), str(root / "out"))
            self.assertEqual(fam_path.read_text(), "F1 I1 0 0 0 -9\n")
            self.assertEqual((root / "out/1011GWAS_matrix.bed").read_bytes(), b"bed")
            self.assertFalse((root / "outside.txt").exists())

    def test_joins_by_id_and_reports_unmatched_samples(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            fam = root / "samples.fam"
            fam.write_text("F1 A 0 0 0 -9\nF2 B 0 0 0 -9\n")
            matrix = root / "phenotypes.tsv.gz"
            with gzip.open(matrix, "wt", encoding="utf-8", newline="") as handle:
                writer = csv.writer(handle, delimiter="\t")
                writer.writerow(["", "YPDCAFEIN40"])
                writer.writerow(["A", "0.5"])
                writer.writerow(["extra", "0.8"])
            outputs = [root / name for name in
                       ("phenotypes.tsv", "mapping.tsv", "matched.tsv", "excluded.tsv")]

            matched, excluded = prepare_inputs(
                str(fam), str(matrix), "YPDCAFEIN40", *(str(path) for path in outputs)
            )

            self.assertEqual((matched, excluded), (1, 2))
            with outputs[0].open(encoding="utf-8", newline="") as handle:
                phenotype_rows = list(csv.reader(handle, delimiter="\t"))
            self.assertEqual(phenotype_rows[1], ["F1", "A", "0.5"])
            with outputs[1].open(encoding="utf-8", newline="") as handle:
                mapping_rows = list(csv.reader(handle, delimiter="\t"))
            self.assertEqual(mapping_rows[1], ["A", "A", "", "A"])
            with outputs[3].open(encoding="utf-8", newline="") as handle:
                excluded_rows = list(csv.reader(handle, delimiter="\t"))
            self.assertEqual(excluded_rows[1], ["B", "phenotype_missing_or_unmatched"])
            self.assertEqual(excluded_rows[2], ["extra", "genotype_missing"])

    def test_duplicate_fam_ids_fail(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            fam = root / "samples.fam"
            fam.write_text("F1 A 0 0 0 -9\nF1 A 0 0 0 -9\n")
            with self.assertRaisesRegex(ValueError, "Duplicate"):
                prepare_inputs(
                    str(fam), str(root / "missing.gz"), "trait",
                    *(str(root / name) for name in
                      ("phenotypes.tsv", "mapping.tsv", "matched.tsv", "excluded.tsv")),
                )


if __name__ == "__main__":
    unittest.main()
