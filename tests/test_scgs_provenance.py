import json
import sys
import tempfile
import unittest
from pathlib import Path

from jsonschema import Draft202012Validator

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'bin'))
import scgs_provenance as provenance


class ProvenanceTest(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.output = self.root / 'results'
        self.schema = provenance.read_json(provenance.SCHEMA)

    def metadata(self, entrypoint, params):
        return {'entrypoint': entrypoint, 'run_id': 'test-run', 'started_at': provenance.now(),
                'launch_dir': str(self.root), 'parameters': params, 'pipeline_dirty': False,
                'revision': 'a' * 40, 'pipeline_version': '2.2.2'}

    def publish(self, paths):
        provenance.write_json(self.output / 'pipeline_info/published.json', [
            {'destination': '.', 'files': str(path)} for path in paths])

    def test_imported_assembly_and_output_checksums(self):
        assembly = self.root / 'genome.fa'
        assembly.write_text('>contig\nACGT\n')
        sheet = self.root / 'assemblies.csv'
        sheet.write_text('sample,assembly\nisolate,genome.fa\n')
        meta = self.metadata('scgs.bulk', {'assemblies': str(sheet)})
        provenance.initial_record(meta, self.output)
        report = self.output / 'assembly.fa'
        report.write_text('>contig\nACGT\n')
        self.publish([report])
        result = provenance.finish_record(self.output, {'state': 'succeeded', 'finished_at': provenance.now()})
        Draft202012Validator(self.schema).validate(result)
        self.assertEqual({item['path'] for item in result['inputs']}, {str(sheet), str(assembly)})
        self.assertEqual(next(item for item in result['inputs'] if item['path'] == str(assembly))['sample_id'], 'isolate')
        self.assertTrue(provenance.verify(result, self.output)['verified'])
        report.write_text('modified')
        self.assertEqual(provenance.verify(result, self.output)['counts']['mismatch'], 1)

    def test_prepared_database_manifest_can_be_reused_and_verified(self):
        provenance.initial_record(self.metadata('prepare_databases', {}), self.output)
        db = self.output / 'gtdb_db'
        nested = db / 'release232'
        nested.mkdir(parents=True)
        member = nested / 'reference.fa'
        member.write_text('reference')
        self.publish([db])
        result = provenance.finish_record(self.output, {'state': 'succeeded', 'finished_at': provenance.now()})
        self.assertEqual(result['databases'][0]['release'], 'r232')
        self.assertTrue((db / provenance.DB_MANIFEST).is_file())
        reference = provenance.database_manifest(nested, 'gtdb')
        self.assertEqual(reference['manifest_root'], str(db))
        self.assertEqual(reference['files'][0]['path'], 'release232/reference.fa')
        self.assertTrue(provenance.verify(result, self.output)['verified'])
        (nested / 'unexpected.txt').touch()
        self.assertEqual(provenance.verify(result, self.output)['counts']['unexpected'], 1)
        member.unlink()
        self.assertEqual(provenance.verify(result, self.output)['counts']['mismatch'], 1)

    def test_remote_input_is_explicitly_unavailable(self):
        result = provenance.initial_record(self.metadata('scgs.sc', {'reads': 's3://bucket/*_R{1,2}.fq.gz'}), self.output)
        self.assertIsNone(result['inputs'][0]['sha256'])
        self.assertFalse(provenance.verify(result, self.output)['verified'])


if __name__ == '__main__':
    unittest.main()
