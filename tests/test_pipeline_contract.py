import importlib.util
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "bin"))
spec = importlib.util.spec_from_file_location("scgs_contract", ROOT / "bin/scgs_contract.py")
cli = importlib.util.module_from_spec(spec)
spec.loader.exec_module(cli)


class PipelineContractTest(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.directory = Path(self.temp.name)
        self.contract = cli.read_json(ROOT / "pipeline.contract.json")
        for filename in ("sample_R1.fastq.gz", "sample_R2.fastq.gz", "contigs.fasta"):
            (self.directory / filename).touch()

    def validate(self, entrypoint, params):
        request = self.directory / "request.json"
        request.write_text(json.dumps({"contract_version": "1.0.0", "entrypoint": entrypoint, "params": params}))
        return cli.validate_request(request, self.contract)

    def test_all_entrypoints_have_valid_requests(self):
        reads = {"reads": "*_R{1,2}.fastq.gz"}
        requests = {
            "scgs.sc": reads,
            "scgs.bulk": reads,
            "scgs.mc": {**reads, "quickbin": True},
            "minimeta": {**reads, "ass": False, "fasta": "contigs.fasta"},
            "prepare_databases": {"databases": ["checkm2", "gtdb"]},
        }
        self.assertEqual(requests.keys(), self.contract["entrypoints"].keys())
        for entrypoint, params in requests.items():
            with self.subTest(entrypoint=entrypoint):
                _, resolved, _, _ = self.validate(entrypoint, params)
                if "reads" in resolved:
                    self.assertEqual(resolved["reads"], str(self.directory / reads["reads"]))

    def test_minimeta_checks_fasta_before_launch(self):
        with self.assertRaises(cli.ContractError) as raised:
            self.validate("minimeta", {"reads": "*_R{1,2}.fastq.gz", "ass": False})
        self.assertEqual(raised.exception.detail["code"], "FASTA_REQUIRED")
        self.assertEqual(raised.exception.detail["field"], "/params/fasta")

    def test_bulk_import_uses_dedicated_artifact_and_rejects_mixed_inputs(self):
        sheet = self.directory / "assemblies.csv"
        sheet.write_text("sample,assembly\nisolate,contigs.fasta\n")
        _, params, _, _ = self.validate("scgs.bulk", {"assemblies": sheet.name})
        self.assertEqual(params, {"assemblies": str(sheet)})
        rules = self.contract["entrypoints"]["scgs.bulk"]["artifacts"]
        self.assertTrue(cli.artifact_condition(rules["cleaned_imported_assembly"], params))
        self.assertFalse(cli.artifact_condition(rules["cleaned_spades_assembly"], params))

        with self.assertRaises(cli.ContractError) as raised:
            self.validate("scgs.bulk", {"assemblies": sheet.name, "reads": "*_R{1,2}.fastq.gz"})
        self.assertEqual(raised.exception.detail["code"], "INVALID_REQUEST")

    def test_paired_reads_require_both_mates(self):
        (self.directory / "sample_R2.fastq.gz").unlink()
        with self.assertRaises(cli.ContractError) as raised:
            self.validate("scgs.sc", {"reads": "*_R{1,2}.fastq.gz"})
        self.assertEqual(raised.exception.detail["code"], "READS_NOT_PAIRED")

    def test_checkm2_database_requires_named_directory_member_or_dmnd_file(self):
        database_dir = self.directory / "checkm2_db"
        database_dir.mkdir()
        default_database = database_dir / "uniref100.KO.1.dmnd"
        default_database.touch()
        custom_database = database_dir / "custom.dmnd"
        custom_database.touch()
        nested_dir = self.directory / "nested_db"
        nested_dir.mkdir()
        (nested_dir / "other.dmnd").touch()
        (self.directory / "database.txt").touch()
        reads = {"reads": "*_R{1,2}.fastq.gz", "quickbin": True}

        for value, expected in ((database_dir, default_database), (custom_database, custom_database)):
            with self.subTest(value=value):
                _, resolved, _, _ = self.validate("scgs.mc", {**reads, "checkm2_db": str(value)})
                self.assertEqual(resolved["checkm2_db"], str(expected))

        for value in (nested_dir, self.directory / "database.txt", self.directory / "missing.dmnd"):
            with self.subTest(value=value), self.assertRaises(cli.ContractError) as raised:
                self.validate("scgs.mc", {**reads, "checkm2_db": str(value)})
            self.assertEqual(raised.exception.detail["code"], "INPUT_UNREADABLE")
            self.assertEqual(raised.exception.detail["field"], "/params/checkm2_db")

    def test_result_uses_published_index_and_skips_disabled_outputs(self):
        request, params, revision, dirty = self.validate("scgs.sc", {"reads": "*_R{1,2}.fastq.gz", "ass": False})
        run_dir = self.directory / "run"

        def fake_nextflow(command, cwd, stdout, stderr):
            self.assertEqual(cli.read_json(cwd / "run.json")["state"], "running")
            self.assertIn("-params-file", command)
            output = cwd / "results"
            index = output / self.contract["published_index"]
            index.parent.mkdir(parents=True)
            report = output / "MultiQC" / "test.html"
            report.parent.mkdir()
            report.touch()
            index.write_text(json.dumps([{"artifact_id": "multiqc_report", "files": str(report)}]))
            return subprocess.CompletedProcess(command, 0)

        with patch.object(cli.subprocess, "run", side_effect=fake_nextflow):
            result, code = cli.run_pipeline(run_dir, request, params, revision, dirty, self.contract)

        self.assertEqual(code, 0)
        self.assertEqual(result, cli.read_json(run_dir / "run.json"))
        self.assertEqual(result["state"], "succeeded")
        self.assertEqual(result["artifacts"]["cleaned_spades_assembly"]["state"], "skipped")
        self.assertEqual(result["artifacts"]["multiqc_report"]["files"][0]["path"], "results/MultiQC/test.html")

    def test_missing_required_artifact_fails_successful_nextflow_exit(self):
        request, params, revision, dirty = self.validate("prepare_databases", {"databases": ["checkm2"]})
        run_dir = self.directory / "run"

        def fake_nextflow(command, cwd, stdout, stderr):
            index = cwd / "results" / self.contract["published_index"]
            index.parent.mkdir(parents=True)
            index.write_text("[]")
            return subprocess.CompletedProcess(command, 0)

        with patch.object(cli.subprocess, "run", side_effect=fake_nextflow):
            result, code = cli.run_pipeline(run_dir, request, params, revision, dirty, self.contract)

        self.assertEqual(code, 1)
        self.assertEqual(result["state"], "failed")
        self.assertEqual(result["error"]["code"], "REQUIRED_ARTIFACT_MISSING")
        self.assertEqual(result["artifacts"]["database_checkm2"]["state"], "missing")


if __name__ == "__main__":
    unittest.main()
