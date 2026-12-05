import unittest

from scripts.fetch_manifest import paired_fastq_urls


class FetchManifestTests(unittest.TestCase):
    def test_converts_ena_ftp_links_to_https(self):
        first, second = paired_fastq_urls(
            "ftp.sra.ebi.ac.uk/vol1/one.fastq.gz;"
            "ftp.sra.ebi.ac.uk/vol1/two.fastq.gz"
        )
        self.assertEqual(first, "https://ftp.sra.ebi.ac.uk/vol1/one.fastq.gz")
        self.assertEqual(second, "https://ftp.sra.ebi.ac.uk/vol1/two.fastq.gz")

    def test_rejects_single_end_run(self):
        with self.assertRaisesRegex(ValueError, "paired FASTQ"):
            paired_fastq_urls("ftp.sra.ebi.ac.uk/one.fastq.gz")


if __name__ == "__main__":
    unittest.main()
