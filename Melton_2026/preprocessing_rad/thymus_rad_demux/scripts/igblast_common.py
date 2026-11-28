#!/usr/bin/env python3
"""Shared durable file formats and validation for raw-read IgBLAST."""
import csv
import gzip
import hashlib
import io
import json
import os
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

RECORD_FIELDS = ['sequence_id', 'original_read_id', 'original_header', 'source_fastq',
                 'source_file_index', 'source_record_index', 'query_record_index', 'input_sequence_length',
                 'parent_read_id', 'cell_barcode', 'umi', 'rad_CB', 'rad_CR', 'rad_UB', 'rad_UR',
                 'rad_TS', 'rad_concatemer']
EXTRA_FIELDS = ['sample_id', *RECORD_FIELDS[1:]]
REQUIRED_FIELDS = {'sequence_id', 'sequence', 'locus', 'v_call', 'd_call', 'j_call',
                   'productive', 'complete_vdj', 'junction_aa', 'c_call'}
COUNT_KEYS = ['output_records', 'with_v_call', 'with_v_and_j_calls', 'with_junction_aa',
              'productive', 'complete_vdj', 'complete_productive', 'with_c_call',
              'with_vj_and_c', 'complete_productive_with_c']
COMPLEMENT = str.maketrans('ACGTRYSWKMBDHVN', 'TGCAYRSWMKVHDBN')

def query_id(sample, index):
    return f'{sample}:query{index:012d}'

def utc():
    return datetime.now(timezone.utc).isoformat()

def atomic_json(path, data):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + f'.tmp.{os.getpid()}')
    with temporary.open('w') as handle:
        json.dump(data, handle, indent=2)
        handle.write('\n')
        handle.flush()
        os.fsync(handle.fileno())
    temporary.replace(path)

def digest(path):
    value = hashlib.sha256()
    with Path(path).open('rb') as handle:
        for block in iter(lambda: handle.read(4 * 1024 * 1024), b''):
            value.update(block)
    return value.hexdigest()

def read_json(path):
    return json.loads(Path(path).read_text())

def excluded(root, sample):
    """Fail conditions are permanently outside this run's authorized scope."""
    if sample.lower().endswith('__fail'):
        return True
    marker = Path(root) / 'status/excluded_groups.json'
    if not marker.exists():
        return False
    configuration = read_json(marker)
    groups = configuration.get('groups', [])
    assert isinstance(groups, list) and all(isinstance(value, str) for value in groups)
    return sample in groups

def require_included(root, sample):
    if excluded(root, sample):
        raise PermissionError(f'Sample excluded by Pass-only scope: {sample}')

def chunk_stem(root, task):
    return Path(root) / 'igblast' / task['sample_id'] / task['receptor'] / 'chunks' / f"chunk_{task['chunk']['chunk_index']:05d}"

def completed(root, task):
    stem = chunk_stem(root, task)
    marker = Path(str(stem) + '.COMPLETE')
    if not marker.exists():
        return False
    metadata = read_json(str(stem) + '.json')
    assert marker.read_text().strip() == 'PASS'
    assert metadata['validation'] == 'PASS'
    assert metadata['input_sha256'] == task['chunk']['fasta_sha256']
    assert metadata['counts']['output_records'] == task['chunk']['records']
    assert Path(str(stem) + '.airr.tsv.gz').is_file()
    return True

def fasta_queries(path):
    opener = gzip.open if str(path).endswith('.gz') else open
    queries = {}
    sha = hashlib.sha256()
    with opener(path, 'rb') as handle:
        while True:
            header = handle.readline()
            if not header:
                break
            sequence = handle.readline()
            assert header.startswith(b'>') and sequence and sequence.endswith(b'\n')
            name = header[1:].rstrip(b'\r\n').decode('ascii')
            assert name not in queries, name
            queries[name] = sequence.rstrip(b'\r\n').decode('ascii').upper()
            sha.update(header)
            sha.update(sequence)
    return queries, sha.hexdigest()

def count_row(row):
    c = bool(row['c_call'])
    productive = row['productive'] == 'T'
    complete = row['complete_vdj'] == 'T'
    vj = bool(row['v_call'] and row['j_call'])
    return dict(zip(COUNT_KEYS, [1, bool(row['v_call']), vj, bool(row['junction_aa']),
                               productive, complete, productive and complete, c,
                               vj and c, productive and complete and c]))

def validate_airr(path, queries, receptor):
    opener = gzip.open if str(path).endswith('.gz') else open
    counts = Counter({key: 0 for key in COUNT_KEYS})
    loci = Counter()
    seen = set()
    with opener(path, 'rt', newline='') as handle:
        reader = csv.DictReader(handle, delimiter='\t')
        assert REQUIRED_FIELDS <= set(reader.fieldnames or [])
        fields = reader.fieldnames
        for row in reader:
            assert None not in row and None not in row.values(), 'Malformed AIRR row'
            name = row['sequence_id']
            assert name in queries and name not in seen, name
            seen.add(name)
            original = queries[name]
            assert row['sequence'].upper() in (original, original.translate(COMPLEMENT)[::-1]), f'Query sequence changed: {name}'
            locus = row['locus']
            assert not locus or locus in (['IGH', 'IGK', 'IGL'] if receptor == 'bcr' else ['TRA', 'TRB', 'TRD', 'TRG']), locus
            if locus:
                loci[locus] += 1
            counts.update(count_row(row))
    assert seen == queries.keys(), f'IgBLAST rows {len(seen)} differ from queries {len(queries)}'
    return fields, dict(counts), dict(loci)

def deterministic_gzip(path):
    """Return a binary gzip stream whose bytes are reproducible across restarts."""
    return gzip.GzipFile(filename='', mode='wb', fileobj=Path(path).open('wb'), compresslevel=1, mtime=0)
