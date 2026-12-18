#!/usr/bin/env python3
"""Capture and verify SCGS run and database provenance on the launch host."""

import argparse
import csv
import glob
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path
from urllib.parse import unquote, urlparse

ROOT = Path(__file__).resolve().parents[1]
PROVENANCE = Path('pipeline_info/provenance.json')
SCHEMA = ROOT / 'assets/contracts/provenance.schema.json'
DB_MANIFEST = 'database.manifest.json'
DB_PARAMS = {'gtdb', 'pgap_dir', 'DNABERTS_dir', 'kofam_profile', 'kofam_kolist', 'helixer_modle_file'}
FILE_PARAMS = {
    'fasta', 'gff', 'vcf', 'graph_vcf', 'assemblies', 'input', 'host_ref', 'ref', 'refs_fna',
    'prokka_proteins', 'pgap_organisms', 'fcs_gx_taxids', 'coreGenesFile', 'multiqc_config',
    'bulk_abundance', 'uniprot_taxids',
}
DB_SOURCES = {
    'gtdb': ('r232', 'https://data.gtdb.ecogenomic.org/releases/release232/232.0/auxillary_files/gtdbtk_package/full_package/gtdbtk_r232_data.tar.gz'),
    'metabuli': ('GTDB r226', 'https://opendata.mmseqs.org/metabuli/gtdb226.tar.gz'),
    'kraken2': ('20260226', 'https://genome-idx.s3.amazonaws.com/kraken/k2_pluspf_20260226.tar.gz'),
    'kraken1': ('20171019', 'https://ccb.jhu.edu/software/kraken/dl/minikraken_20171019_8GB.tgz'),
    'eukcc': ('1.2', 'http://ftp.ebi.ac.uk/pub/databases/metagenomics/eukcc/eukcc2_db_ver_1.2.tar.gz'),
    'mdmcleaner': (None, 'https://zenodo.org/records/5698995/files/MDMcleanerDB.tar.bz2'),
    'dnaberts': ('v1.2', 'https://github.com/gongyh/dcvbin/releases/download/v1.2/DNABERT-S.tar.gz'),
    'pgap': (None, 'https://ncbi-pgap.s3.amazonaws.com/input_data'),
    'fcs_gx': (None, 'https://ftp.ncbi.nlm.nih.gov/genomes/TOOLS/FCS/database/latest/all.manifest'),
    'kofam': (None, 'https://www.genome.jp/ftp/db/kofam/'),
    'blob': (None, 'ftp://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz'),
    'checkm2': (None, 'checkm2 database --download'),
    'eggnog': (None, 'download_eggnog_data.py'),
    'bakta': (None, 'bakta_db download'),
    'genomad': (None, 'genomad download-database'),
    'nt': (None, 'update_blastdb.pl --decompress nt'),
    'core_nt': (None, 'update_blastdb.pl --decompress core_nt'),
    'krona': (None, 'ktUpdateTaxonomy.sh'),
}


def now():
    return datetime.now(timezone.utc).isoformat(timespec='seconds')


def read_json(path):
    return json.loads(path.read_text(encoding='utf-8'))


def write_json(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(f'.{path.name}.{os.getpid()}.tmp')
    temporary.write_text(json.dumps(value, indent=2, sort_keys=True) + '\n', encoding='utf-8')
    temporary.replace(path)


def local_path(value, base):
    value = str(value)
    if value.startswith('file://'):
        value = unquote(urlparse(value).path)
    if '://' in value:
        return None
    return Path(os.path.abspath(base / value))


def command(args, cwd=None):
    try:
        return subprocess.check_output(args, cwd=cwd, stderr=subprocess.DEVNULL, text=True, timeout=30).strip()
    except (OSError, subprocess.SubprocessError):
        return None


def identity(path, label=None):
    record = {'path': str(label if label is not None else path)}
    try:
        if not path.is_file():
            raise OSError('Not a readable regular file')
        before = path.stat()
        digest = hashlib.sha256()
        with path.open('rb') as stream:
            for chunk in iter(lambda: stream.read(1024 * 1024), b''):
                digest.update(chunk)
        after = path.stat()
        if (before.st_size, before.st_mtime_ns) != (after.st_size, after.st_mtime_ns):
            raise OSError('File changed while calculating SHA-256')
        record.update(size_bytes=after.st_size, sha256=digest.hexdigest(), mtime_ns=after.st_mtime_ns)
    except OSError as error:
        record.update(sha256=None, reason=str(error))
    return record


def tree_files(root):
    for directory, dirs, files in os.walk(root):
        dirs.sort()
        for name in sorted(files):
            path = Path(directory) / name
            if name != DB_MANIFEST:
                yield path
        # Directory symlinks are explicitly recorded as unavailable rather than silently omitted.
        for name in dirs[:]:
            path = Path(directory) / name
            if path.is_symlink():
                dirs.remove(name)
                yield path


def database_manifest(path, name, prepared=False, stub=False):
    root = path if path.is_dir() else path.parent
    manifest_path = root / DB_MANIFEST if path.is_dir() else path.with_name(path.name + '.manifest.json')
    if not prepared:
        candidates = [manifest_path] + [parent / DB_MANIFEST for parent in path.parents if parent.name.endswith('_db')]
        for candidate in candidates:
            if not candidate.is_file():
                continue
            try:
                manifest = read_json(candidate)
                if manifest.get('schema_version') == '1.0.0' and isinstance(manifest.get('files'), list):
                    return {
                        **manifest, 'path': str(path), 'manifest_root': str(candidate.parent),
                        'manifest': identity(candidate),
                    }
            except (OSError, ValueError):
                continue
    release, source = DB_SOURCES.get(name, (None, None)) if prepared else (None, None)
    evidence = {}
    for candidate in (
        'VERSION', 'version.txt', 'version.json', 'DB_versions.txt', 'metadata/metadata.txt',
        'db/version.json', 'db-light/version.json', 'all.manifest',
    ):
        metadata = root / candidate
        if metadata.is_file() and metadata.stat().st_size <= 1024 * 1024:
            try:
                evidence[candidate] = metadata.read_text(encoding='utf-8').strip()
            except (OSError, UnicodeError):
                pass
    if evidence.get('VERSION'):
        release = evidence['VERSION']
    if not release and name == 'gtdb':
        candidates = [root, *root.glob('release*')]
        for candidate in candidates:
            if re.fullmatch(r'release\d+', candidate.name) and (candidate / 'metadata').is_dir():
                release = candidate.name.replace('release', 'r', 1)
                break
    if not release:
        for candidate in ('version.json', 'db/version.json', 'db-light/version.json'):
            if candidate in evidence:
                try:
                    version = json.loads(evidence[candidate])
                    if isinstance(version, dict) and 'major' in version:
                        release = f"{version['major']}.{version.get('minor', 0)}"
                        break
                except ValueError:
                    pass
    files = [identity(member, member.relative_to(root).as_posix()) for member in (tree_files(path) if path.is_dir() else [path])]
    result = {
        'schema_version': '1.0.0', 'name': name, 'release': release, 'source': source,
        'captured_at': now(), 'stub': stub, 'version_evidence': evidence, 'files': files,
        'kind': 'directory' if path.is_dir() else 'file',
    }
    if prepared:
        write_json(manifest_path, result)
        result['manifest'] = identity(manifest_path)
        result['manifest_root'] = str(root)
    return {**result, 'path': str(path)}


def expand(value, base):
    path = local_path(value, base)
    if path is None:
        return [str(value)]
    expression = str(path)
    match = re.search(r'\{([^{}]+)\}', expression)
    if match:
        paths = []
        for alternative in match.group(1).split(','):
            paths.extend(expand(expression[:match.start()] + alternative + expression[match.end():], base))
        return paths
    return sorted(glob.glob(expression, recursive=True)) or [expression]


def capture_inputs(params, launch, entrypoint, previous=None):
    inputs, databases = [], []
    previous = previous or {}
    previous_inputs = {item['path']: item for item in previous.get('inputs', [])}
    previous_databases = {item['path']: item for item in previous.get('databases', [])}

    def add(value, parameter, sample=None, base=launch):
        for expanded in expand(value, base):
            path = local_path(expanded, base)
            if path is not None and path.is_dir():
                for member in tree_files(path):
                    inputs.append({**identity(member), 'parameter': parameter})
                continue
            if path is None:
                record = {'path': expanded, 'sha256': None, 'reason': 'Remote input'}
            else:
                old = previous_inputs.get(str(path), {})
                stat = path.stat() if path.is_file() else None
                if stat and old.get('sha256') and (old.get('size_bytes'), old.get('mtime_ns')) == (stat.st_size, stat.st_mtime_ns):
                    record = dict(old)
                else:
                    record = identity(path)
            record['parameter'] = parameter
            if sample is not None:
                record['sample_id'] = str(sample)
            inputs.append(record)

    if entrypoint != 'prepare_databases' and not params.get('assemblies'):
        if params.get('readPaths'):
            for sample, reads in params['readPaths']:
                for read in reads:
                    add(read, 'reads', sample)
        else:
            add(params.get('reads') or 'data/*{1,2}.fastq.gz', 'reads')
    for key, value in params.items():
        if not isinstance(value, str) or not value or value.lower() in {'false', 'null'}:
            continue
        if key.endswith('_db') or key in DB_PARAMS:
            path = local_path(value, launch)
            if path is not None and path.exists():
                name = key.removesuffix('_db')
                database = previous_databases.get(str(path)) or database_manifest(path, name)
                databases.append({**database, 'parameter': key})
            else:
                databases.append({'parameter': key, 'path': value, 'reason': 'Database unavailable on launch host'})
        elif key in FILE_PARAMS:
            add(value, key)
    genomes = params.get('genomes') or {}
    if isinstance(genomes, dict) and params.get('genome') in genomes:
        selected = genomes[params['genome']]
        if isinstance(selected, dict):
            for key, value in selected.items():
                if isinstance(value, str) and ('/' in value or '://' in value):
                    add(value, f'genome.{key}')
    if params.get('assemblies'):
        sheet = local_path(params['assemblies'], launch)
        if sheet is not None and sheet.is_file():
            with sheet.open(newline='', encoding='utf-8') as stream:
                for row in csv.DictReader(stream):
                    if row.get('assembly'):
                        add(row['assembly'], 'assemblies', row.get('sample'), sheet.parent)
    return inputs, databases


def initial_record(metadata, output=None):
    launch = Path(metadata['launch_dir'])
    params = metadata['parameters']
    previous = {}
    snapshot = launch / 'provenance-start.json'
    if output is not None and snapshot.is_file():
        previous = read_json(snapshot)
        metadata['run_id'] = previous['execution']['run_id']
    inputs, databases = capture_inputs(params, launch, metadata['entrypoint'], previous)
    for config in metadata.get('config_files', []):
        path = local_path(config, launch)
        if path is not None:
            inputs.append({**identity(path), 'parameter': 'nextflow_config'})
    project = Path(metadata.get('project_dir', ROOT))
    revision = metadata.get('revision')
    dirty = metadata.get('pipeline_dirty')
    if 'pipeline_dirty' not in metadata:
        revision = command(['git', 'rev-parse', 'HEAD'], project) or revision
        status = command(['git', 'status', '--porcelain', '--untracked-files=normal'], project)
        dirty = bool(status) if status is not None else None
    record = {
        'schema_version': '1.0.0',
        'pipeline': {
            'name': 'gongyh/nf-core-scgs',
            'version': metadata.get('pipeline_version'), 'revision': revision, 'dirty': dirty,
        },
        'execution': {
            **{k: v for k, v in metadata.items() if k not in {'parameters', 'revision', 'pipeline_version'}},
            'state': 'running',
        },
        'parameters': params, 'inputs': inputs, 'databases': databases, 'outputs': [], 'software': {}, 'lineage': {},
    }
    if output is not None:
        write_json(output / PROVENANCE, record)
        shutil.copyfile(SCHEMA, output / PROVENANCE.with_name('provenance.schema.json'))
    return record


def software_inventory(output, execution):
    trace = output / 'pipeline_info/execution_trace.txt'
    images = set()
    if trace.is_file():
        with trace.open(newline='', encoding='utf-8') as stream:
            for row in csv.DictReader(stream, delimiter='\t'):
                if row.get('container') not in (None, '', '-'):
                    images.add(row['container'])
    containers = []
    engine = execution.get('container_engine')
    for image in sorted(images):
        record = {'reference': image, 'digest': None}
        if '@sha256:' in image:
            record.update(digest=image.split('@', 1)[1], evidence='pinned_reference')
        elif engine in {'docker', 'podman'}:
            inspected = command([engine, 'image', 'inspect', image])
            if inspected:
                try:
                    data = json.loads(inspected)[0]
                    digests = data.get('RepoDigests') or []
                    record.update(image_id=data.get('Id'), repo_digests=digests, evidence='local_image_inspection')
                    if len(digests) == 1 and '@sha256:' in digests[0]:
                        record['digest'] = digests[0].split('@', 1)[1]
                except (ValueError, IndexError, TypeError):
                    pass
        elif Path(image).is_file():
            record.update(digest=identity(Path(image))['sha256'], evidence='local_image_sha256')
        containers.append(record)
    versions = sorted((output / 'pipeline_info').glob('*versions*.yml'))
    conda = set()
    lineage_root = output / 'pipeline_info/lineage'
    if lineage_root.is_dir():
        for path in lineage_root.glob('*/.data.json'):
            try:
                data = read_json(path)
                spec = data.get('spec', {})
                if spec.get('sessionId') != execution.get('session_id'):
                    continue
                if data.get('kind') == 'TaskRun' and spec.get('conda'):
                    conda.add(spec['conda'])
                elif data.get('kind') == 'WorkflowRun':
                    execution['lineage_id'] = 'lid://' + path.parent.name
                    config = spec.get('config', {})
                    execution['executor'] = config.get('process', {}).get('executor') or config.get('executor', {}).get('name') or 'local'
            except (OSError, ValueError):
                continue
    environments = []
    for environment in sorted(conda):
        path = local_path(environment, Path('/'))
        packages = []
        if path is not None:
            for metadata in sorted((path / 'conda-meta').glob('*.json')):
                try:
                    data = read_json(metadata)
                    packages.append({key: data.get(key) for key in ('name', 'version', 'build', 'channel', 'sha256', 'url')})
                except (OSError, ValueError):
                    continue
        environments.append({'environment': environment, 'packages': packages})
    return {'versions': [path.relative_to(output).as_posix() for path in versions], 'containers': containers,
            'conda_environments': environments}


def finish_record(output, metadata):
    path = output / PROVENANCE
    record = read_json(path) if path.is_file() else initial_record(metadata, output)
    for key, value in metadata.items():
        if key not in {'parameters', 'sample_inputs', 'pipeline_version', 'revision'}:
            record['execution'][key] = value
    if 'parameters' in metadata:
        record['parameters'] = metadata['parameters']
    for sample, paths in metadata.get('sample_inputs', {}).items():
        for uri in paths:
            resolved = local_path(uri, Path(record['execution']['launch_dir']))
            name = str(resolved) if resolved is not None else uri
            matching = [item for item in record['inputs'] if item['path'] == name]
            for item in matching:
                item['sample_id'] = sample
            if not matching:
                record['inputs'].append({
                    'path': name, 'parameter': 'sample_input', 'sample_id': sample,
                    'sha256': None, 'reason': 'Input not resolved by launch snapshot',
                })
    published = published_paths(output, record['execution'].get('started_at'))
    if record['execution']['entrypoint'] == 'prepare_databases':
        prepared = []
        existing = {db['path']: db for db in record['databases'] if 'parameter' not in db}
        for directory in sorted(output.glob('*_db')):
            if not any(path == directory or path.is_relative_to(directory) for path in published):
                continue
            if directory.is_dir():
                name = directory.name.removesuffix('_db')
                prepared.append(existing.get(str(directory)) or database_manifest(
                    directory, name, prepared=True, stub=record['execution'].get('stub', False)))
        record['databases'] = prepared
    database_roots = [Path(db['path']) for db in record['databases'] if 'parameter' not in db]
    previous = {item['path']: item for item in record['outputs']}
    excluded = {PROVENANCE.as_posix(), PROVENANCE.with_name('provenance.schema.json').as_posix()}
    started = datetime.fromisoformat(record['execution']['started_at']).timestamp()
    outputs = []
    for directory, dirs, files in os.walk(output):
        dirs[:] = sorted(name for name in dirs if Path(directory) / name not in database_roots and name != 'lineage')
        for name in sorted(files):
            file = Path(directory) / name
            relative = file.relative_to(output).as_posix()
            if relative in excluded or name.startswith('.provenance.'):
                continue
            old = previous.get(relative, {})
            try:
                stat = file.stat()
            except OSError:
                continue
            if stat.st_mtime < started and not any(file == path or file.is_relative_to(path) for path in published):
                continue
            if old.get('sha256') and (old.get('size_bytes'), old.get('mtime_ns')) == (stat.st_size, stat.st_mtime_ns):
                outputs.append(old)
            else:
                outputs.append(identity(file, relative))
    record['outputs'] = outputs
    record['software'] = software_inventory(output, record['execution'])
    links = {
        'nextflow_store': 'pipeline_info/lineage', 'ro_crate': 'ro-crate-metadata.json',
        'trace': 'pipeline_info/execution_trace.txt', 'published_index': 'pipeline_info/published.json',
        'structured_manifest': 'structured/manifest.json',
    }
    record['lineage'] = {key: value for key, value in links.items() if (output / value).exists()}
    write_json(path, record)
    return record


def published_paths(output, started_at):
    index = output / 'pipeline_info/published.json'
    if not index.is_file() or index.stat().st_mtime < datetime.fromisoformat(started_at).timestamp():
        return set()

    def paths(value):
        if isinstance(value, str):
            candidate = Path(value)
            candidates = [output / candidate]
            if not candidate.is_absolute() and output.name in candidate.parts:
                position = candidate.parts.index(output.name)
                candidates.append(output.joinpath(*candidate.parts[position + 1:]))
            for member in candidates:
                resolved = member.resolve()
                if resolved.is_relative_to(output) and resolved.exists():
                    yield resolved
                    break
        elif isinstance(value, list):
            for member in value:
                yield from paths(member)
        elif isinstance(value, dict):
            for member in value.values():
                yield from paths(member)

    try:
        rows = read_json(index)
    except (OSError, ValueError):
        return set()
    if not isinstance(rows, list):
        return set()
    return {path for row in rows if isinstance(row, dict) for path in paths(row.get('files'))}


def verify(record, output):
    checks = []

    def check(expected, path, category):
        if not expected.get('sha256') or path is None:
            checks.append({'category': category, 'path': expected['path'], 'state': 'unavailable'})
            return
        actual = identity(path)
        state = 'match' if actual['sha256'] == expected['sha256'] else 'mismatch'
        checks.append({
            'category': category, 'path': expected['path'], 'state': state,
            'expected_sha256': expected['sha256'], 'actual_sha256': actual['sha256'],
        })

    for item in record['inputs']:
        check(item, local_path(item['path'], Path('/')), 'input')
    for item in record['outputs']:
        path = (output / item['path']).resolve()
        check(item, path if path.is_relative_to(output.resolve()) else None, 'output')
    for database in record['databases']:
        path = local_path(database['path'], Path('/'))
        if path is None or 'files' not in database:
            checks.append({'category': 'database', 'path': database['path'], 'state': 'unavailable'})
            continue
        root = Path(database['manifest_root']) if database.get('manifest_root') else (
            path if database.get('kind') == 'directory' else path.parent)
        for member in database['files']:
            candidate = root / member['path']
            check(member, candidate if not Path(member['path']).is_absolute() and '..' not in Path(member['path']).parts else None, 'database')
        if database.get('manifest'):
            check(database['manifest'], Path(database['manifest']['path']), 'database_manifest')
        if database.get('kind') == 'directory':
            expected = {member['path'] for member in database['files']}
            actual = {member.relative_to(root).as_posix() for member in tree_files(root)}
            for extra in sorted(actual - expected):
                checks.append({'category': 'database', 'path': str(root / extra), 'state': 'unexpected'})
    counts = {state: sum(check['state'] == state for check in checks) for state in ('match', 'mismatch', 'unavailable', 'unexpected')}
    return {'verified': bool(checks) and counts['match'] == len(checks), 'counts': counts, 'checks': checks}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('phase', choices=['start', 'finish'])
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    metadata = json.load(sys.stdin)
    if args.phase == 'start':
        initial_record(metadata, args.output.resolve())
    else:
        finish_record(args.output.resolve(), metadata)


if __name__ == '__main__':
    main()
