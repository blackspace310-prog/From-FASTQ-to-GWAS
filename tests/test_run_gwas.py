import csv
import tempfile
import unittest
from pathlib import Path

from scripts.run_gwas import normalize_results


class RunGwasTests(unittest.TestCase):
    def test_builds_coordinate_id_from_nucleotide_alleles(self):
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "association.tsv"
            path.write_text(
                "#CHROM\tPOS\tID\tREF\tALT\tA1\tOBS_CT\tBETA\tSE\tP\n"
                "1\t42\trs42\tA\tG\tG\t100\t0.25\t0.1\t0.01\n",
                encoding="utf-8",
            )

            normalize_results(str(path))

            with path.open(encoding="utf-8", newline="") as handle:
                reader = csv.DictReader(handle, delimiter="\t")
                row = next(reader)
            self.assertEqual(row["CHROM"], "1")
            self.assertEqual(row["SNP_ID"], "1:42:A:G")
            self.assertEqual(row["ID_TYPE"], "coordinate_ref_alt")
            self.assertEqual(row["PLINK_ID"], "rs42")
            self.assertEqual(row["PLINK_REF"], "A")
            self.assertEqual(row["PLINK_ALT"], "G")
            self.assertEqual(row["REF"], "A")
            self.assertEqual(row["ALT"], "G")
            self.assertEqual(row["Effect_allele"], "G")
            self.assertEqual(row["N"], "100")

    def test_does_not_interpret_numeric_allele_codes_as_nucleotides(self):
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "association.tsv"
            path.write_text(
                "#CHROM\tPOS\tID\tREF\tALT\tA1\tOBS_CT\tBETA\tSE\tP\n"
                "3\t66729\trs7195\t2\t1\t1\t968\t-0.08\t0.01\t0.001\n",
                encoding="utf-8",
            )

            normalize_results(str(path))

            with path.open(encoding="utf-8", newline="") as handle:
                row = next(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual(row["SNP_ID"], "3:66729:rs7195")
            self.assertEqual(row["ID_TYPE"], "coordinate_plink_id")
            self.assertEqual(row["PLINK_REF"], "2")
            self.assertEqual(row["PLINK_ALT"], "1")
            self.assertEqual(row["REF"], "")
            self.assertEqual(row["ALT"], "")


if __name__ == "__main__":
    unittest.main()
