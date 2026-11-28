#!/usr/bin/env python3
"""Merge AIRR chunks, validate exact query linkage, and restore input RAD metadata."""
import argparse
import csv
import fcntl
import gzip
import io
import os
import socket
import subprocess
import time
from collections import Counter
from pathlib import Path
from igblast_common import atomic_json, chunk_stem, COMPLEMENT, completed, COUNT_KEYS, count_row, digest, EXTRA_FIELDS, fasta_queries, query_id, read_json, require_included, REQUIRED_FIELDS, utc

def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, required=True)
    parser.add_argument('--sample', required=True)
    parser.add_argument('--receptor', choices=['bcr', 'tcr'], required=True)
    parser.add_argument('--threads', type=int, default=2)
    return parser.parse_args()

def main(args):
    require_included(args.root, args.sample)
    assert args.threads > 0
    source = args.root / 'igblast' / args.sample / 'raw_chunks'
    assert (source / 'PREPARED').read_text().strip() == 'PASS', source
    preparation = read_json(source / 'preparation.json')
    chunks = read_json(source / 'chunks.json')
    output = args.root / 'igblast' / args.sample / args.receptor
    require_included(args.root, args.sample)
    output.mkdir(parents=True, exist_ok=True)
    lock = (output / 'merge.lock').open('a')
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    final = output / f'{args.sample}.{args.receptor}.raw.airr.tsv.gz'
    if (output / 'COMPLETE').exists():
        summary = read_json(output / 'summary.json')
        assert summary['validation'] == 'PASS' and summary['airr_sha256'] == digest(final)
        assert summary['counts']['output_records'] == preparation['input_records']
        print(f'Already merged: {args.sample} {args.receptor}', flush=True)
        return
    for chunk in chunks:
        assert completed(args.root, dict(sample_id=args.sample, receptor=args.receptor, chunk=chunk)), f'Incomplete chunk {chunk["chunk_index"]}'
    started = time.monotonic()
    temporary = final.with_name(final.name + f'.tmp.{os.getpid()}')
    counts = Counter({key: 0 for key in COUNT_KEYS})
    expected_counts = Counter({key: 0 for key in COUNT_KEYS})
    loci = Counter()
    file_counts = Counter()
    query_record_index = 0
    header = None
    original_ids_within_chunk_duplicates = 0
    status_counts = Counter()
    expected_status_counts = Counter()
    barcode_counts = {}
    barcode_loci = Counter()
    require_included(args.root, args.sample)
    compressed = temporary.open('wb')
    compressor = subprocess.Popen(['/usr/bin/pigz', '-1', '-c', '-p', str(args.threads)], stdin=subprocess.PIPE, stdout=compressed)
    stream = io.TextIOWrapper(compressor.stdin, encoding='utf-8', newline='')
    writer = csv.writer(stream, delimiter='\t', lineterminator='\n')
    try:
        for index, chunk in enumerate(chunks):
            require_included(args.root, args.sample)
            assert chunk['chunk_index'] == index, 'Chunk index gap'
            task = dict(sample_id=args.sample, receptor=args.receptor, chunk=chunk)
            stem = chunk_stem(args.root, task)
            metadata = read_json(str(stem) + '.json')
            native = Path(str(stem) + '.airr.tsv.gz')
            assert digest(native) == metadata['airr_sha256']
            assert digest(chunk['records_metadata']) == chunk['records_metadata_sha256']
            queries, query_sha = fasta_queries(chunk['fasta'])
            assert query_sha == chunk['fasta_sha256'] and len(queries) == chunk['records']
            with gzip.open(chunk['records_metadata'], 'rt', newline='') as handle:
                records_list = list(csv.DictReader(handle, delimiter='\t'))
            assert len(records_list) == chunk['records']
            records = {row['sequence_id']: row for row in records_list}
            assert len(records) == len(records_list) and records.keys() == queries.keys()
            original_ids_within_chunk_duplicates += len(records_list) - len({row['original_read_id'] for row in records_list})
            for record in records_list:
                query_record_index += 1
                assert int(record['query_record_index']) == query_record_index
                assert record['sequence_id'] == query_id(args.sample, query_record_index)
            expected_counts.update(metadata['counts'])
            expected_status_counts.update(metadata['raw_annotation_status_counts'])
            chunk_counts = Counter({key: 0 for key in COUNT_KEYS})
            with gzip.open(native, 'rt', newline='') as handle:
                reader = csv.DictReader(handle, delimiter='\t')
                if header is None:
                    header = reader.fieldnames
                    assert not set(header) & set(EXTRA_FIELDS)
                    writer.writerow([*header, *EXTRA_FIELDS])
                assert reader.fieldnames == header
                for row in reader:
                    assert None not in row and None not in row.values()
                    name = row['sequence_id']
                    record = records.pop(name)
                    original = queries.pop(name)
                    assert row['sequence'].upper() in (original, original.translate(COMPLEMENT)[::-1]), name
                    assert int(record['input_sequence_length']) == len(original)
                    values = count_row(row)
                    counts.update(values)
                    chunk_counts.update(values)
                    status_counts[row['raw_annotation_status']] += 1
                    barcode = record['cell_barcode']
                    if barcode:
                        barcode_counts.setdefault(barcode, Counter({key: 0 for key in COUNT_KEYS})).update(values)
                    if row['locus']:
                        loci[row['locus']] += 1
                        if barcode and values['with_v_and_j_calls']:
                            barcode_loci[(barcode, row['locus'])] += 1
                    file_counts[record['source_fastq']] += 1
                    writer.writerow([row[key] for key in header] + [args.sample] + [record[key] for key in EXTRA_FIELDS[1:]])
            assert not records and not queries
            assert chunk_counts == Counter(metadata['counts'])
            print(f'Merged {args.sample} {args.receptor} chunk {chunk["chunk_index"]}: {counts["output_records"]:,} records', flush=True)
        if header is None:
            writer.writerow(['sequence_id', 'sequence', *sorted(REQUIRED_FIELDS - {'sequence_id', 'sequence'}),
                             'raw_annotation_status', 'raw_annotation_reason', *EXTRA_FIELDS])
        stream.close()
        assert compressor.wait() == 0
        compressed.close()
        assert counts == expected_counts
        assert status_counts == expected_status_counts
        assert counts['output_records'] == preparation['input_records'] == query_record_index
        expected_file_counts = {entry['source_fastq']: entry['records'] for entry in preparation['files']}
        assert {path: file_counts[path] for path in expected_file_counts} == expected_file_counts
        require_included(args.root, args.sample)
        temporary.replace(final)
        locus_names = ['IGH', 'IGK', 'IGL'] if args.receptor == 'bcr' else ['TRA', 'TRB', 'TRD', 'TRG']
        if barcode_counts:
            require_included(args.root, args.sample)
            with gzip.open(output / 'per_barcode_summary.tsv.gz', 'wt', compresslevel=1, newline='') as handle:
                barcode_writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
                barcode_writer.writerow(['cell_barcode', *COUNT_KEYS, *[locus + '_vj_records' for locus in locus_names]])
                for barcode, values in sorted(barcode_counts.items()):
                    barcode_writer.writerow([barcode, *[values[key] for key in COUNT_KEYS], *[barcode_loci[(barcode, locus)] for locus in locus_names]])
            assert sum(values['output_records'] for values in barcode_counts.values()) == preparation['input_records']
        summary = dict(sample_id=args.sample, receptor=args.receptor, validation='PASS',
                       input_type=preparation['input_type'], chunks=len(chunks), counts=dict(counts), loci=dict(loci),
                       source_file_records=dict(file_counts), airr_file=str(final), airr_sha256=digest(final),
                       raw_annotation_status_counts=dict(status_counts), barcodes_with_records=len(barcode_counts),
                       all_input_ids_and_sequences_preserved=True, all_original_headers_and_source_records_restored=True,
                       query_ids_unique_by_deterministic_record_index=True, original_id_duplicates_preserved=True,
                       duplicate_original_ids_within_chunks=original_ids_within_chunk_duplicates,
                       completed_utc=utc(), elapsed_seconds=time.monotonic() - started,
                       execution_host=socket.getfqdn(), slurm_job_id=os.environ.get('SLURM_JOB_ID'),
                       script_sha256=digest(__file__))
        require_included(args.root, args.sample)
        atomic_json(output / 'summary.json', summary)
        require_included(args.root, args.sample)
        (output / 'COMPLETE').write_text('PASS\n')
        print(f'PASS {args.sample} {args.receptor}: {counts["output_records"]:,} records', flush=True)
    finally:
        if not stream.closed:
            stream.close()
        if compressor.poll() is None:
            compressor.terminate()
            compressor.wait()
        if not compressed.closed:
            compressed.close()

if __name__ == '__main__':
    main(parse_args())
