import tempfile
import unittest
from pathlib import Path

from scripts.prepare_reference import ROMAN_CHROMOSOMES, filter_reference


class PrepareReferenceTests(unittest.TestCase):
    def test_selects_and_renames_only_all_sixteen_nuclear_chromosomes(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            fasta = root / "source.fa"
            gff = root / "source.gff"
            out_fasta = root / "out" / "nuclear.fa"
            out_gff = root / "out" / "nuclear.gff3"

            records = [
                f">NC_{index:06d}.1 Saccharomyces cerevisiae chromosome {roman}\nACGT\n"
                for index, roman in enumerate(ROMAN_CHROMOSOMES, start=1)
            ]
            records.append(">NC_999999.1 Saccharomyces cerevisiae mitochondrion\nTTAA\n")
            fasta.write_text("".join(records), encoding="utf-8")
            gff.write_text(
                "##gff-version 3\n"
                + "".join(
                    f"NC_{index:06d}.1\ttest\tgene\t1\t4\t.\t+\t.\tID=g{index}\n"
                    for index in range(1, 17)
                )
                + "NC_999999.1\ttest\tgene\t1\t4\t.\t+\t.\tID=mt\n",
                encoding="utf-8",
            )

            count = filter_reference(
                str(fasta), str(gff), str(out_fasta), str(out_gff)
            )

            self.assertEqual(count, 16)
            headers = [
                line.strip()
                for line in out_fasta.read_text(encoding="utf-8").splitlines()
                if line.startswith(">")
            ]
            self.assertEqual(headers, [f">{number}" for number in range(1, 17)])
            annotations = out_gff.read_text(encoding="utf-8").splitlines()[1:]
            self.assertEqual([line.split("\t")[0] for line in annotations], [
                str(number) for number in range(1, 17)
            ])


if __name__ == "__main__":
    unittest.main()
