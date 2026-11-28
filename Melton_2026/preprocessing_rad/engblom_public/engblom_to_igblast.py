#!/usr/bin/env python3
"""Author MiXCR export -> tagged FASTA -> IgBLAST -> tagged bcr_tcr.tsv.gz.

One self-contained Python script; it does not import the earlier pipeline scripts.
The exact author tables and the validated human reference snapshot are defaults.

Default: reuse completed IgBLAST annotations; do not run IgBLAST:
  python3 engblom_to_igblast.py --submit

Optional fresh IgBLAST execution requires an explicit flag:
  python3 engblom_to_igblast.py --run-igblast --submit

Both modes create Tonsil.tagged.fasta and bcr_tcr.tsv.gz. A FASTA record is:
  >TON_LR_a000000001_t0 spot_barcode=ATTAATACTACGCGGG umi=CGGCCGGCGATA
  <complete saved MiXCR target sequence>

The first whitespace-delimited token is the stable query ID. Tags are copied
unchanged from the authors' complete-description join: observed, strand-oriented
16-nt barcode and 12-nt UMI, without correction, collapsing or section suffixes.
All targets are retained, including partial and nonproductive reads. The source
is the complete author alignment export, not the incomplete binary .vdjca export.
References are the validated 19-Nov-2026 snapshot, not an automatic live download.
Python 3.6+; external tools: IgBLAST 1.22.0, pigz and Slurm.
"""
import argparse
from collections import Counter
import csv
from datetime import datetime, timezone
import gzip
import hashlib
import io
import json
import os
from pathlib import Path
import shlex
import shutil
import socket
import sqlite3
import subprocess
import sys
import tempfile

PROJECT = Path(os.environ['ANALYSIS_ROOT'], 'preprocessing_rad/engblom_public')
ALIGNMENT_TABLE = Path(os.environ['ANALYSIS_ROOT'], 'raw_data/engblom_tonsil/vdj/Tonsil_all_alignment_customized_hit_des.tsv.gz')
TAG_TABLE = Path(os.environ['ANALYSIS_ROOT'], 'raw_data/engblom_tonsil/vdj/Tonsil-descrsR1-ST-Barcode.tsv.gz')
ALIGNMENT_SHA = '4a77c0bf00c109dd3d492032c1cf9f3b4d8e2c6858dce0a1164c73f6a3853d8b'
TAG_SHA = 'e7d713bbda89062863164cde22f915e48cfdda3242916b6eae764f9716dde2ba'
ORIGINAL_FASTA_SHA = 'c66f42d43e863ea9f3387204d2543001a29741d498dbaf1f6ee8de102da898e1'
REFERENCE_SHA = '80e63d73ff28d3346cd468584725cb8833c4f72d3efb3c5bec31f87aea5379e9'
EXPECTED = {'bcr': 554798, 'tcr': 111902}
ALPHABET = frozenset('ACGTRYSWKMBDHVN')
EXTRA = ['source_read_ids', 'source_description', 'source_alignment_row',
         'source_target_index', 'author_chains', 'author_v_call', 'author_d_call',
         'author_j_call', 'author_c_call', 'query_family', 'annotation_status']
META = EXTRA[:9] + ['query_family', 'spot_barcode', 'umi']


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def sha(path):
    digest = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(8 * 1024 * 1024), b''):
            digest.update(block)
    return digest.hexdigest()


def save(path, value):
    Path(path).write_text(json.dumps(value, indent=2, sort_keys=True) + '\n')


def priority(pid=0):
    require(os.getpriority(os.PRIO_PROCESS, pid) == 0, 'NI=0 is required')


def runtime(cpus):
    priority()
    require(int(os.environ.get('SLURM_CPUS_PER_TASK', '0')) >= cpus,
            'Requested threads exceed the CPU allocation')
    node = os.environ['SLURMD_NODENAME']
    hardware = subprocess.check_output(['scontrol', 'show', 'node', node],
                                       universal_newlines=True)
    return {'job_id': os.environ['SLURM_JOB_ID'], 'host': socket.gethostname(),
            'niceness': 0, 'cpus': cpus, 'hardware': hardware,
            'account': os.environ.get('SLURM_JOB_ACCOUNT'),
            'qos': os.environ.get('SLURM_JOB_QOS')}


def slurm_options():
    options = []
    if os.environ.get('SLURM_ACCOUNT'):
        options.append('--account=' + os.environ['SLURM_ACCOUNT'])
    if os.environ.get('SLURM_PARTITION'):
        options.append('--partition=' + os.environ['SLURM_PARTITION'])
    return options


def submit(args):
    priority()
    command = [sys.executable, str(Path(__file__).resolve())]
    command.extend(value for value in sys.argv[1:] if value != '--submit')
    log = PROJECT / 'igblast/logs/unified_%j.log'
    log.parent.mkdir(parents=True, exist_ok=True)
    allocation = ['sbatch', '--parsable', '--job-name=engblom_unified',
                  *slurm_options(), '--ntasks=1',
                  '--cpus-per-task=' + str(args.cpus), '--mem=8G',
                  '--time=' + ('00:30:00' if args.reuse_existing else '04:00:00'),
                  '--output=' + str(log),
                  '--chdir=' + str(PROJECT), '--wrap',
                  'exec ' + ' '.join(shlex.quote(value) for value in command)]
    job = subprocess.check_output(allocation, universal_newlines=True).strip()
    print(json.dumps({'job_id': job, 'log': str(log), 'command': command}, indent=2))


def prepare(args, stage, db):
    require(sha(args.alignment_table) == ALIGNMENT_SHA, 'Alignment table checksum differs')
    require(sha(args.tag_table) == TAG_SHA, 'Author tag-table checksum differs')
    tags = {}
    with gzip.open(str(args.tag_table), 'rt', newline='') as stream:
        reader = csv.DictReader(stream, delimiter='\t')
        require(reader.fieldnames == ['descrsR1', 'st_barcode', 'st_umi'],
                'Unexpected tag-table schema')
        for row in reader:
            require(None not in row and None not in row.values(), 'Malformed tag row')
            key = row['descrsR1']
            pair = (row['st_barcode'], row['st_umi'])
            require(key and key not in tags, 'Duplicate/empty full-description tag key')
            require(len(pair[0]) == 16 and len(pair[1]) == 12
                    and set(''.join(pair)) <= set('ACGT'), 'Invalid author tags')
            tags[key] = pair
    db.execute('CREATE TABLE reads (sequence_id TEXT PRIMARY KEY, sequence_sha256 TEXT, '
               + ', '.join(name + ' TEXT NOT NULL' for name in META) + ')')
    insert = 'INSERT INTO reads VALUES (' + ','.join('?' for _ in range(2 + len(META))) + ')'
    counts, used, batch, tasks, handles = Counter(), set(), [], [], {}
    original_hash = hashlib.sha256()

    def query_handle(family):
        if family not in handles:
            number = sum(task['family'] == family for task in tasks)
            path = stage / 'queries' / ('%s_%03d.fasta' % (family, number))
            path.parent.mkdir(exist_ok=True)
            task = {'family': family, 'number': number, 'records': 0, 'query': str(path)}
            tasks.append(task)
            handles[family] = (path.open('w'), task)
        return handles[family]

    with gzip.open(str(args.alignment_table), 'rt', newline='') as stream, \
            (stage / 'Tonsil.tagged.fasta').open('w') as fasta:
        reader = csv.DictReader(stream, delimiter='\t')
        required = {'readId', 'descrsR1', 'targetSequences', 'numberOfTargets', 'chains',
                    'bestVHit', 'bestDHit', 'bestJHit', 'bestCHit'}
        require(required <= set(reader.fieldnames), 'Missing alignment-table columns')
        for alignment_row, row in enumerate(reader, 1):
            require(None not in row and None not in row.values(), 'Malformed alignment row')
            description = row['descrsR1']
            require(description in tags, 'No exact complete-description barcode/UMI match')
            barcode, umi = tags[description]
            used.add(description)
            sequences = row['targetSequences'].split(',')
            require(len(sequences) == int(row['numberOfTargets']) > 0,
                    'Declared target count differs')
            require(row['chains'].startswith(('IG', 'TR')), 'Unrecognized author chain family')
            family = 'bcr' if row['chains'].startswith('IG') else 'tcr'
            for target_index, sequence in enumerate(sequences):
                sequence = sequence.upper()
                require(sequence and set(sequence) <= ALPHABET, 'Invalid saved target sequence')
                rid = 'TON_LR_a%09d_t%d' % (alignment_row, target_index)
                header = '>%s spot_barcode=%s umi=%s\n' % (rid, barcode, umi)
                fasta.write(header + sequence + '\n')
                original_hash.update(('>' + rid + '\n' + sequence + '\n').encode('ascii'))
                values = [row['readId'], description, str(alignment_row), str(target_index),
                          row['chains'], row['bestVHit'], row['bestDHit'], row['bestJHit'],
                          row['bestCHit'], family, barcode, umi]
                batch.append([rid, hashlib.sha256(sequence.encode('ascii')).hexdigest()] + values)
                counts[family] += 1
                if not args.reuse_existing:
                    handle, task = query_handle(family)
                    handle.write(header + sequence + '\n')
                    task['records'] += 1
                    if task['records'] == 25000:
                        handle.close()
                        del handles[family]
                if len(batch) == 2000:
                    db.executemany(insert, batch)
                    batch = []
                if sum(counts.values()) % 100000 == 0:
                    print('Prepared targets:', sum(counts.values()), flush=True)
    for handle, task in handles.values():
        handle.close()
    if batch:
        db.executemany(insert, batch)
    db.commit()
    require(dict(counts) == EXPECTED, 'Expected BCR/TCR counts differ')
    require(len(used) == len(tags) == sum(EXPECTED.values()), 'Read/tag coverage differs')
    require(original_hash.hexdigest() == ORIGINAL_FASTA_SHA,
            'Sequences/IDs differ from the original validated FASTA')
    return sorted(tasks, key=lambda task: (task['family'], task['number']))


def check_references(args):
    manifest_path = args.references / 'manifest.json'
    require(sha(manifest_path) == REFERENCE_SHA, 'Reference snapshot manifest changed')
    manifest = json.loads(manifest_path.read_text())
    for name, digest in manifest['sha256'].items():
        require(sha(args.references / name) == digest, 'Reference file changed: ' + name)
    return manifest


def fasta_records(path):
    with Path(path).open() as stream:
        while True:
            header = stream.readline().rstrip('\n')
            if not header:
                return
            require(header.startswith('>'), 'Expected two-line FASTA record')
            sequence = stream.readline().rstrip('\n')
            require(sequence and set(sequence) <= ALPHABET, 'Invalid FASTA sequence')
            yield header[1:], sequence


def run_igblast(args, stage, tasks):
    sources = []
    for task in tasks:
        family = task['family']
        group = 'IG' if family == 'bcr' else 'TR'
        stem = stage / ('%s_%03d' % (family, task['number']))
        native = Path(str(stem) + '.native.tsv')
        command = [str(args.references / 'bin/igblastn'), '-query', task['query'],
                   '-out', str(native), '-outfmt', '19', '-organism', 'human',
                   '-ig_seqtype', 'Ig' if group == 'IG' else 'TCR',
                   '-domain_system', 'imgt',
                   '-germline_db_V', str(args.references / (group + '_V')),
                   '-germline_db_D', str(args.references / (group + '_D')),
                   '-germline_db_J', str(args.references / (group + '_J')),
                   '-auxiliary_data', str(args.references / 'human_gl.aux'),
                   '-c_region_db', str(args.references / (group + '_C')),
                   '-num_alignments_V', '3', '-num_alignments_D', '3',
                   '-num_alignments_J', '3', '-num_alignments_C', '2',
                   '-strand', 'both', '-num_clonotype', '0', '-num_threads', str(args.cpus)]
        env = os.environ.copy()
        env.update(IGDATA=str(args.references), OMP_NUM_THREADS='1')
        with Path(str(stem) + '.stderr.log').open('w') as log:
            process = subprocess.Popen(command, env=env, stdout=log, stderr=log)
            priority(process.pid)
            require(process.wait() == 0, 'IgBLAST failed; see ' + str(stem) + '.stderr.log')
        task = dict(task, path=str(native), command=command)
        sources.append(task)
        print('IgBLAST completed:', native.name, flush=True)
    save(stage / 'igblast_commands.json', sources)
    return sources


def existing_sources():
    summary = json.loads((PROJECT / 'igblast/summary.json').read_text())
    require(summary['input']['source_sha256'] == ORIGINAL_FASTA_SHA,
            'Completed IgBLAST used different query sequences')
    sources = []
    for family in ('bcr', 'tcr'):
        result = summary['results'][family]
        sources.append({'family': family, 'path': result['path'],
                        'sha256': result['sha256'], 'records': EXPECTED[family]})
    return sources


def combine(args, stage, db, sources):
    fields, writer, counts, seen = None, None, Counter(), set()
    output = stage / 'bcr_tcr.tsv.gz'
    command = ['pigz', '-n', '-6', '-p', str(max(1, args.cpus - 1)), '-c']
    with output.open('wb') as compressed:
        process = subprocess.Popen(command, stdin=subprocess.PIPE, stdout=compressed)
        priority(process.pid)
        text = io.TextIOWrapper(process.stdin, encoding='utf-8', newline='')

        def emit(row, family, sequences=None):
            rid = row['sequence_id'].split()[0]
            require(rid not in seen, 'Duplicate IgBLAST query ID: ' + rid)
            meta = db.execute('SELECT * FROM reads WHERE sequence_id=?', (rid,)).fetchone()
            require(meta is not None and meta['query_family'] == family,
                    'Unrecognized/misrouted IgBLAST query ID: ' + rid)
            if sequences is not None:
                require(rid in sequences, 'IgBLAST ID is not in its query chunk')
                row['sequence_id'] = rid
                if not row.get('sequence'):
                    row['sequence'] = sequences[rid]
                row.update({name: meta[name] for name in EXTRA[:10]})
                row['annotation_status'] = ('vj' if row.get('v_call') and row.get('j_call')
                                            else 'v_only' if row.get('v_call')
                                            else 'j_only' if row.get('j_call') else 'no_v_or_j')
            else:
                require(all(row[name] == meta[name] for name in EXTRA[:10]),
                        'Existing annotation provenance differs: ' + rid)
            row.update(spot_barcode=meta['spot_barcode'], umi=meta['umi'])
            writer.writerow(row)
            counts[family] += 1
            seen.add(rid)

        try:
            for source in sources:
                digest = hashlib.sha256()
                with Path(source['path']).open('rb') as stream:
                    def lines():
                        for line in stream:
                            digest.update(line)
                            yield line.decode('utf-8')
                    reader = csv.DictReader(lines(), delimiter='\t')
                    require({'sequence_id', 'sequence', 'productive', 'v_call', 'j_call'}
                            <= set(reader.fieldnames), 'Unexpected IgBLAST schema')
                    native_fields = reader.fieldnames
                    schema = native_fields + ([] if args.reuse_existing else EXTRA) + ['spot_barcode', 'umi']
                    require(len(schema) == len(set(schema)) == 124, 'Expected 124 unique columns')
                    if fields is None:
                        fields = schema
                        writer = csv.DictWriter(text, fieldnames=fields, delimiter='\t', lineterminator='\n')
                        writer.writeheader()
                    require(schema == fields, 'Inconsistent IgBLAST output schema')
                    sequences = (None if args.reuse_existing else
                                 {header.split()[0]: sequence for header, sequence in fasta_records(source['query'])})
                    before = counts[source['family']]
                    for row in reader:
                        require(None not in row and None not in row.values(), 'Malformed AIRR row')
                        emit(row, source['family'], sequences)
                    if sequences is not None:
                        for rid in sequences:
                            if rid not in seen:
                                emit({'sequence_id': rid, 'sequence': sequences[rid]}, source['family'], sequences)
                    require(counts[source['family']] - before == source['records'], 'Lost IgBLAST queries')
                if args.reuse_existing:
                    require(digest.hexdigest() == source['sha256'], 'Completed IgBLAST file changed')
        finally:
            text.close()
        require(process.wait() == 0, 'pigz failed')
    require(dict(counts) == EXPECTED and len(seen) == sum(EXPECTED.values()), 'Combined counts differ')
    return fields


def validate(stage, db, fields, reuse):
    fasta_count, canonical = 0, hashlib.sha256()
    for header, sequence in fasta_records(stage / 'Tonsil.tagged.fasta'):
        parts = header.split()
        require(len(parts) == 3, 'Unexpected tagged FASTA header')
        rid = parts[0]
        meta = db.execute('SELECT * FROM reads WHERE sequence_id=?', (rid,)).fetchone()
        require(meta is not None, 'Unknown FASTA query ID')
        require(parts[1:] == ['spot_barcode=' + meta['spot_barcode'], 'umi=' + meta['umi']],
                'FASTA barcode/UMI mismatch')
        require(hashlib.sha256(sequence.encode('ascii')).hexdigest() == meta['sequence_sha256'],
                'FASTA sequence changed')
        canonical.update(('>' + rid + '\n' + sequence + '\n').encode('ascii'))
        fasta_count += 1
    require(fasta_count == sum(EXPECTED.values()) and canonical.hexdigest() == ORIGINAL_FASTA_SHA,
            'Written FASTA differs from original sequences/IDs')
    digest, rows, counts = hashlib.sha256(), 0, Counter()
    with gzip.open(str(stage / 'bcr_tcr.tsv.gz'), 'rb') as stream:
        def lines():
            for line in stream:
                digest.update(line)
                yield line.decode('utf-8')
        reader = csv.DictReader(lines(), delimiter='\t')
        require(reader.fieldnames == fields, 'Written gzip schema differs')
        for row in reader:
            require(None not in row and None not in row.values(), 'Malformed written TSV')
            require(len(row['spot_barcode']) == 16 and len(row['umi']) == 12,
                    'Missing written barcode/UMI')
            counts[row['query_family']] += 1
            rows += 1
    require(rows == fasta_count and dict(counts) == EXPECTED, 'Written gzip row counts differ')
    if reuse:
        previous = json.loads((PROJECT / 'bcr_tcr.tsv.gz.verified.json').read_text())
        require(digest.hexdigest() == previous['uncompressed_sha256'],
                'Reused annotation/tag values differ from the validated combined table')
    return {'rows': rows, 'columns': len(fields), 'rows_by_query_family': dict(counts),
            'uncompressed_sha256': digest.hexdigest(), 'fasta_records': fasta_count,
            'original_sequence_and_id_stream_sha256': canonical.hexdigest(),
            'all_original_sequences_and_ids_unchanged': True,
            'verification': 'Full tagged FASTA sequence/ID/tag checks; complete gzip CRC/read, schema and counts; '
                            'unique annotation IDs and exact read-description joins; '
                            + ('byte-identical annotated TSV stream to the existing verified output.' if reuse
                               else 'all input queries retained, including no-hit queries.')}


def main():
    csv.field_size_limit(2**31 - 1)
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--alignment-table', type=Path, default=ALIGNMENT_TABLE)
    parser.add_argument('--tag-table', type=Path, default=TAG_TABLE)
    parser.add_argument('--references', type=Path, default=PROJECT / 'igblast/reference')
    parser.add_argument('--output-dir', type=Path, default=PROJECT / 'unified')
    parser.add_argument('--copy-to', type=Path, help='Also copy final FASTA, TSV, receipt and this script here')
    parser.add_argument('--cpus', type=int, default=4)
    annotation = parser.add_mutually_exclusive_group()
    annotation.add_argument('--reuse-existing', dest='reuse_existing', action='store_true', default=True,
                            help='Verify/reuse completed annotations; this is the default and does not run IgBLAST')
    annotation.add_argument('--run-igblast', dest='reuse_existing', action='store_false',
                            help='Explicit opt-in: run IgBLAST again instead of reusing completed annotations')
    parser.add_argument('--submit', action='store_true', help='Submit this same script to a verified CPU-only Slurm partition')
    args = parser.parse_args()
    require(args.cpus > 0, 'CPU count must be positive')
    if args.submit:
        submit(args)
        return
    run = runtime(args.cpus)
    output = args.output_dir.resolve()
    require(not output.exists(), 'Output directory already exists; choose another --output-dir')
    if args.copy_to:
        require(not args.copy_to.exists(), 'Copy destination already exists; choose another --copy-to')
    stage = output.with_name(output.name + '.part.' + run['job_id'])
    stage.mkdir(parents=True)
    # SQLite's many small reads belong on node-local storage, not shared network storage.
    metadata_temp = tempfile.TemporaryDirectory(prefix='engblom_metadata_',
                                                dir=os.environ.get('TMPDIR') or '/tmp')
    metadata_path = Path(metadata_temp.name) / 'read_metadata.sqlite'
    db = sqlite3.connect(str(metadata_path))
    db.row_factory = sqlite3.Row
    db.execute('PRAGMA journal_mode=OFF')
    db.execute('PRAGMA synchronous=OFF')
    db.execute('PRAGMA cache_size=-262144')
    reference = check_references(args)
    tasks = prepare(args, stage, db)
    print('Tagged FASTA complete; preparing annotated TSV', flush=True)
    sources = existing_sources() if args.reuse_existing else run_igblast(args, stage, tasks)
    fields = combine(args, stage, db, sources)
    report = validate(stage, db, fields, args.reuse_existing)
    db.close()
    shutil.copyfile(str(metadata_path), str(stage / 'read_metadata.sqlite'))
    metadata_temp.cleanup()
    report.update(status='PASS', completed_utc=datetime.now(timezone.utc).isoformat(),
                  mode='reuse_verified_annotations' if args.reuse_existing else 'fresh_igblast',
                  runtime=run, alignment_table=str(args.alignment_table), tag_table=str(args.tag_table),
                  input_sha256={'alignment_table': ALIGNMENT_SHA, 'tag_table': TAG_SHA},
                  reference_manifest=str(args.references / 'manifest.json'),
                  reference_manifest_sha256=REFERENCE_SHA,
                  igblast_version=reference['igblast_version'], vdj_release=reference['vdj_release'],
                  constant_release=reference['constant_release'],
                  output=str(output / 'bcr_tcr.tsv.gz'), fasta=str(output / 'Tonsil.tagged.fasta'),
                  compressed_sha256=sha(stage / 'bcr_tcr.tsv.gz'),
                  compressed_bytes=(stage / 'bcr_tcr.tsv.gz').stat().st_size,
                  fasta_sha256=sha(stage / 'Tonsil.tagged.fasta'), script_sha256=sha(Path(__file__)),
                  barcode_semantics='Author observed strand-oriented 16-nt sequence; retain library from source_description to distinguish sections.',
                  umi_semantics='Author observed strand-oriented 12-nt sequence; no correction or collapsing.',
                  query_selection='All author targets; no productivity, length, quality or on-tissue filtering.')
    save(stage / 'bcr_tcr.tsv.gz.verified.json', report)
    shutil.copyfile(str(Path(__file__).resolve()), str(stage / Path(__file__).name))
    stage.rename(output)
    if args.copy_to:
        destination = args.copy_to.resolve()
        temporary = destination.with_name(destination.name + '.part.' + run['job_id'])
        temporary.mkdir(parents=True)
        for name in ('Tonsil.tagged.fasta', 'bcr_tcr.tsv.gz', Path(__file__).name):
            shutil.copyfile(str(output / name), str(temporary / name))
            require(sha(output / name) == sha(temporary / name), 'Copy checksum differs: ' + name)
        copied = dict(report, output=str(destination / 'bcr_tcr.tsv.gz'),
                      fasta=str(destination / 'Tonsil.tagged.fasta'),
                      copied_from=str(output), copy_sha256_verified=True)
        save(temporary / 'bcr_tcr.tsv.gz.verified.json', copied)
        temporary.rename(destination)
    print(json.dumps({key: report[key] for key in ('status', 'mode', 'fasta', 'output', 'rows', 'columns', 'compressed_sha256')}, indent=2), flush=True)


if __name__ == '__main__':
    main()
