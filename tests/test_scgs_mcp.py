import asyncio
import os
import sys
import tempfile
import textwrap
import unittest
from pathlib import Path

from mcp import ClientSession, StdioServerParameters
from mcp.client.stdio import stdio_client

ROOT = Path(__file__).resolve().parents[1]


class MCPServerTest(unittest.IsolatedAsyncioTestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.directory = Path(temporary.name)
        self.runs = self.directory / "runs"
        self.release = self.directory / "release"
        for mate in (1, 2):
            (self.directory / f"sample_R{mate}.fastq.gz").touch()
        executable = self.directory / "nextflow"
        executable.write_text(
            f"#!{sys.executable}\n"
            + textwrap.dedent(
                """\
                import json
                import os
                import sys
                import time
                from pathlib import Path

                params = json.loads(Path(sys.argv[sys.argv.index("-params-file") + 1]).read_text())
                if params["mode"] == "bulk":
                    sys.exit(7)
                deadline = time.monotonic() + 30
                while not Path(os.environ["SCGS_TEST_RELEASE"]).exists():
                    if time.monotonic() > deadline:
                        sys.exit(8)
                    time.sleep(0.05)
                output = Path(params["outdir"])
                report = output / "MultiQC" / "report.html"
                assembly = output / "fcs_adaptor" / "assembly.fasta"
                index = output / "pipeline_info" / "published.json"
                for path in (report, assembly, index):
                    path.parent.mkdir(parents=True, exist_ok=True)
                report.touch()
                assembly.write_text(">c1\\nAAAA\\n>c2\\nTT\\n")
                index.write_text(json.dumps([
                    {"artifact_id": "multiqc_report", "destination": "MultiQC", "files": str(report)},
                    {
                        "artifact_id": "cleaned_spades_assembly", "destination": "fcs_adaptor",
                        "files": str(assembly), "sample_id": "sample",
                    },
                ]))
                """
            )
        )
        executable.chmod(0o755)
        self.server = StdioServerParameters(
            command=sys.executable,
            args=[
                str(ROOT / "bin/scgs_mcp.py"),
                "--input-dir",
                str(self.directory),
                "--runs-dir",
                str(self.runs),
            ],
            env={"PATH": str(self.directory) + os.pathsep + os.environ["PATH"], "SCGS_TEST_RELEASE": str(self.release)},
        )
        self.request = {
            "contract_version": "1.0.0",
            "entrypoint": "scgs.sc",
            "structured_output": True,
            "params": {"reads": "*_R{1,2}.fastq.gz"},
        }

    async def call(self, session, name, **arguments):
        result = await session.call_tool(name, arguments)
        self.assertFalse(result.isError, result.content)
        return result.structuredContent

    async def wait_status(self, session, run_id, states):
        async with asyncio.timeout(30):
            while True:
                result = await self.call(session, "get_run_status", run_id=run_id)
                if result["state"] in states:
                    return result
                await asyncio.sleep(0.05)

    async def test_discover_submit_reconnect_and_query(self):
        async with stdio_client(self.server) as (read, write), ClientSession(read, write) as session:
            await session.initialize()
            tools = await session.list_tools()
            self.assertEqual(
                {tool.name for tool in tools.tools},
                {"describe_pipeline", "validate_request", "submit_run", "get_run_status", "get_results", "query_table", "get_provenance", "verify_provenance"},
            )
            contract = await self.call(session, "describe_pipeline")
            self.assertIn("scgs.bulk", contract["entrypoints"])
            self.assertIn("structured_tables", contract["schemas"])
            validated = await self.call(session, "validate_request", request=self.request)
            self.assertTrue(validated["valid"])
            invalid = await self.call(session, "validate_request", request={**self.request, "params": {}})
            self.assertFalse(invalid["valid"])
            rejected = await session.call_tool("submit_run", {"request": {**self.request, "params": {}}})
            self.assertTrue(rejected.isError)
            submitted = await self.call(session, "submit_run", request=self.request)
            run_id = submitted["run_id"]
            self.assertEqual(submitted["state"], "submitted")
            running = await self.wait_status(session, run_id, {"running", "failed"})
            self.assertEqual(running["state"], "running")

        # The MCP client and server have exited. Release the detached worker and reconnect.
        self.release.touch()
        async with stdio_client(self.server) as (read, write), ClientSession(read, write) as session:
            await session.initialize()
            status = await self.wait_status(session, run_id, {"succeeded", "failed"})
            self.assertEqual(status["state"], "succeeded", status)
            results = await self.call(session, "get_results", run_id=run_id)
            self.assertEqual(results["manifest"]["run_id"], run_id)
            provenance = await self.call(session, "get_provenance", run_id=run_id)
            self.assertEqual(provenance["execution"]["run_id"], run_id)
            self.assertEqual(provenance["execution"]["state"], "succeeded")
            verified = await self.call(session, "verify_provenance", run_id=run_id)
            self.assertTrue(verified["verified"], verified)
            (self.directory / "sample_R1.fastq.gz").write_text("changed")
            verified = await self.call(session, "verify_provenance", run_id=run_id)
            self.assertFalse(verified["verified"])
            self.assertEqual(verified["counts"]["mismatch"], 1)
            self.assertEqual(results["artifacts"]["cleaned_spades_assembly"]["state"], "available")
            first = await self.call(
                session, "query_table", run_id=run_id, table="assembly_contigs", columns=["contig_id"], limit=1
            )
            self.assertEqual(first["rows"], [{"contig_id": "c1"}])
            self.assertEqual(first["next_offset"], 1)
            second = await self.call(
                session, "query_table", run_id=run_id, table="assembly_contigs", offset=first["next_offset"]
            )
            self.assertEqual(second["rows"][0]["length_bp"], 2)
            self.assertIsNone(second["next_offset"])
            skipped = await self.call(session, "query_table", run_id=run_id, table="checkm2_quality")
            self.assertEqual(skipped["state"], "skipped")
            for arguments in (
                {"table": "assembly_contigs", "columns": ["missing"]},
                {"table": "assembly_contigs", "limit": 1001},
                {"table": "missing"},
            ):
                result = await session.call_tool("query_table", {"run_id": run_id, **arguments})
                self.assertTrue(result.isError)

    async def test_failure_and_invalid_run_id(self):
        async with stdio_client(self.server) as (read, write), ClientSession(read, write) as session:
            await session.initialize()
            result = await session.call_tool("get_run_status", {"run_id": "../outside"})
            self.assertTrue(result.isError)
            submitted = await self.call(session, "submit_run", request={**self.request, "entrypoint": "scgs.bulk"})
            status = await self.wait_status(session, submitted["run_id"], {"succeeded", "failed"})
            self.assertEqual(status["state"], "failed")
            self.assertEqual(status["error"]["code"], "NEXTFLOW_FAILED")
            self.assertEqual(status["exit_code"], 7)


if __name__ == "__main__":
    unittest.main()
