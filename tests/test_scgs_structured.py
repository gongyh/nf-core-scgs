import json
import sys
import tempfile
import unittest
from pathlib import Path

import pyarrow.parquet as pq
from jsonschema import Draft202012Validator

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "bin"))
from scgs_structured import ExportError, export_results, read_json  # noqa: E402


class StructuredOutputTest(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.output = Path(temporary.name) / "results"
        self.output.mkdir()
        self.contract = read_json(ROOT / "pipeline.contract.json")
        self.index = []

    def publish(self, path, contents, destination=None, **metadata):
        published = self.output / path
        published.parent.mkdir(parents=True, exist_ok=True)
        published.write_text(contents)
        self.index.append({"destination": destination or str(Path(path).parent), "files": str(published), **metadata})

    def export(self):
        index_path = self.output / self.contract["published_index"]
        index_path.parent.mkdir(parents=True, exist_ok=True)
        index_path.write_text(json.dumps(self.index))
        return read_json(export_results(self.output, self.contract, ROOT))

    def table(self, manifest, name):
        return pq.read_table(self.output / manifest["tables"][name]["path"])

    def test_exports_typed_values_from_legacy_and_tagged_outputs(self):
        self.publish("fastqc/S1.html", "")
        self.index[-1]["files"] = [{"id": "S1", "single_end": False}, "runs/results/fastqc/S1.html"]
        self.publish("fcs_adaptor/cleaned.fasta", ">c1 info\nACTG\n", artifact_id="cleaned_joint_assembly")
        self.publish("coverage_depth/S1.depth", "c1\t0\nc2\t2.5\n")
        self.publish("coverage_depth/merged.depth", "c1\t8\n")
        self.publish(
            "CheckM2/Checkm2_results.txt",
            "Name\tCompleteness\tContamination\nc1\tNA\t0.0\n",
            artifact_id="checkm2_report",
        )
        self.publish(
            "taxbin/bins.tsv",
            "sample\tbin\testimator\tstatus\tcontigs\tbases\tcompleteness\tcontamination\n"
            "S1\tb1\tEukCC\tno_estimate\t1\t4\t\t\n",
        )
        catalog = read_json(ROOT / self.contract["structured_tables"])
        labels = catalog["tables"]["contig_4mer_frequencies"]["columns"][-1]["labels"]
        self.publish("kmer/merged_k4.csv", ",".join(["contig_id", *labels]) + "\nc1,1" + ",0" * 255 + "\n")
        self.publish("pipeline_info/software_versions.yml", "Workflow:\n  tool: '1.0'\n", artifact_id="software_versions")
        bins = self.output / "binning/das_tool/das_tool_bins"
        bins.mkdir(parents=True)
        self.index.append({"destination": "binning/das_tool", "files": str(bins), "artifact_id": "consensus_bins"})

        manifest = self.export()
        schema = read_json(self.output / "structured/manifest.schema.json")
        Draft202012Validator(schema).validate(manifest)
        self.assertEqual(self.table(manifest, "samples").to_pylist(), [{"sample_id": "S1", "single_end": False}])
        self.assertEqual(self.table(manifest, "assembly_contigs")["length_bp"].to_pylist(), [4])
        self.assertEqual(self.table(manifest, "contig_coverage")["depth_sum"].to_pylist(), [0.0, 2.5])
        self.assertEqual(self.table(manifest, "checkm2_quality")["completeness_pct"].to_pylist(), [None])
        self.assertEqual(self.table(manifest, "checkm2_quality")["contamination_pct"].to_pylist(), [0.0])
        self.assertEqual(self.table(manifest, "taxbin_quality")["status"].to_pylist(), ["no_estimate"])
        self.assertEqual(self.table(manifest, "software_versions")["version"].to_pylist(), ["1.0"])
        self.assertEqual(manifest["tables"]["bin_membership"]["row_count"], 0)
        kmer = self.table(manifest, "contig_4mer_frequencies")
        self.assertEqual(kmer.schema.field("frequencies").type.list_size, 256)
        self.assertEqual(kmer["frequencies"].to_pylist()[0], [1.0] + [0.0] * 255)
        self.assertEqual(kmer.schema.metadata[b"scgs.schema_version"], b"1.0.0")

    def test_exports_imported_assembly_without_fastqc(self):
        self.publish(
            "fcs_adaptor/isolate/imported/isolate.ctg1000.fasta",
            ">chromosome_1\nACTG\n",
            artifact_id="cleaned_imported_assembly",
            sample_id="isolate",
        )
        manifest = self.export()
        self.assertEqual(self.table(manifest, "samples").to_pylist(), [{"sample_id": "isolate", "single_end": None}])
        contigs = self.table(manifest, "assembly_contigs")
        self.assertEqual(contigs["sample_id"].to_pylist(), ["isolate"])
        self.assertEqual(contigs["contig_id"].to_pylist(), ["chromosome_1"])

    def test_inventory_retains_database_directory_and_marks_tables_skipped(self):
        database = self.output / "checkm2_db"
        database.mkdir()
        self.index.append({"destination": ".", "files": str(database), "artifact_id": "database_checkm2"})
        manifest = self.export()
        self.assertEqual(manifest["artifacts"][0]["kind"], "directory")
        self.assertTrue(all(table["state"] == "skipped" for table in manifest["tables"].values()))

    def test_malformed_source_does_not_publish_partial_export(self):
        self.publish("coverage_depth/S1.depth", "c1\tnot-a-number\n")
        with self.assertRaises(ExportError):
            self.export()
        self.assertFalse((self.output / "structured").exists())
        self.assertFalse(list(self.output.glob(".structured-*")))


if __name__ == "__main__":
    unittest.main()
