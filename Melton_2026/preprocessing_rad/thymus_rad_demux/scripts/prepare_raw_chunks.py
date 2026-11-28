#!/usr/bin/env python3
"""Publish reproducible pre-assembly FASTQ chunks and BCR/TCR tasks."""
import argparse
import csv
import fcntl
import gzip
import hashlib
import io
import json
import os
import re
import subprocess
import time
from pathlib import Path
from igblast_common import atomic_json, deterministic_gzip, digest, excluded, query_id, read_json, RECORD_FIELDS, require_included, utc

def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, required=True)
    parser.add_argument('--sample', required=True)
    parser.add_argument('--fastq', action='append', default=[])
    parser.add_argument('--inputs-json', type=Path)
    parser.add_argument('--chunk-records', type=int, default=100000)
    parser.add_argument('--decompress-threads', type=int, default=2)
    parser.add_argument('--emit-fastq', action='store_true')
    parser.add_argument('--input-type', choices=['rad-demultiplexed', 'original'], default='rad-demultiplexed')
    parser.add_argument('--expected-records', type=int)
    return parser.parse_args()

def main(args):
    require_included(args.root, args.sample)
    assert re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]*', args.sample), args.sample
    assert args.chunk_records > 0 and args.decompress_threads > 0
    inputs = [*args.fastq]
    if args.inputs_json:
        loaded = read_json(args.inputs_json)
        assert isinstance(loaded, list) and all(isinstance(value, str) for value in loaded)
        inputs += loaded
    assert inputs and len(set(inputs)) == len(inputs), 'Provide distinct input FASTQs'
    sources = [Path(value).absolute() for value in inputs]
    snapshots = [{'path': str(path), 'size_bytes': path.stat().st_size,
                  'mtime_ns': path.stat().st_mtime_ns} for path in sources]
    output = args.root / 'igblast' / args.sample / 'raw_chunks'
    require_included(args.root, args.sample)
    output.mkdir(parents=True, exist_ok=True)
    lock = (output / 'prepare.lock').open('a')
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    signature = {'sample_id': args.sample, 'sources': snapshots, 'chunk_size': args.chunk_records,
                 'emit_fastq': args.emit_fastq, 'input_type': args.input_type,
                 'expected_records': args.expected_records}
    if (output / 'PREPARED').exists():
        saved = read_json(output / 'preparation.json')
        assert saved['signature'] == signature and saved['validation'] == 'PASS'
        for chunk in read_json(output / 'chunks.json'):
            assert digest(chunk['fasta']) == chunk['fasta_gzip_sha256']
            assert digest(chunk['records_metadata']) == chunk['records_metadata_sha256']
        print(json.dumps({'sample_id': args.sample, 'status': 'ALREADY_PREPARED'}), flush=True)
        return
    started = time.monotonic()
    manifest, file_counts = [], []
    state = dict(signature=signature, started_utc=utc(), status='PREPARING',
                 script_sha256=digest(__file__), execution_host=os.uname().nodename)
    require_included(args.root, args.sample)
    atomic_json(output / 'preparation.json', state)
    chunk = None
    total_records = total_bases = 0

    def open_chunk():
        require_included(args.root, args.sample)
        index = len(manifest)
        stem = output / f'chunk_{index:05d}'
        temporary = str(stem) + f'.tmp.{os.getpid()}'
        fa_temp, meta_temp = Path(temporary + '.fasta.gz'), Path(temporary + '.records.tsv.gz')
        fasta = deterministic_gzip(fa_temp)
        meta = io.TextIOWrapper(deterministic_gzip(meta_temp), encoding='utf-8', newline='')
        writer = csv.writer(meta, delimiter='\t', lineterminator='\n')
        writer.writerow(RECORD_FIELDS)
        return dict(index=index, stem=stem, fa_temp=fa_temp, meta_temp=meta_temp, fasta=fasta,
                    meta=meta, writer=writer, fa_hash=hashlib.sha256(), id_hash=hashlib.sha256(),
                    records=0, bases=0, fastq=deterministic_gzip(temporary + '.fastq.gz') if args.emit_fastq else None,
                    fq_temp=Path(temporary + '.fastq.gz'))

    def publish(item):
        require_included(args.root, args.sample)
        item['fasta'].close()
        item['meta'].close()
        if item['fastq']:
            item['fastq'].close()
        fa_path = Path(str(item['stem']) + '.fasta.gz')
        metadata_path = Path(str(item['stem']) + '.records.tsv.gz')
        record = dict(sample_id=args.sample, chunk_index=item['index'], records=item['records'],
                      input_type=args.input_type,
                      bases=item['bases'], fasta=str(fa_path), records_metadata=str(metadata_path),
                      fasta_sha256=item['fa_hash'].hexdigest(), ordered_ids_sha256=item['id_hash'].hexdigest(),
                      fasta_gzip_sha256=digest(item['fa_temp']), records_metadata_sha256=digest(item['meta_temp']))
        old_manifest = output / f"chunk_{item['index']:05d}.json"
        if old_manifest.exists():
            assert read_json(old_manifest) == record or args.emit_fastq, 'Input chunk content or source changed'
        for temporary, final, expected in [(item['fa_temp'], fa_path, record['fasta_gzip_sha256']),
                                             (item['meta_temp'], metadata_path, record['records_metadata_sha256'])]:
            require_included(args.root, args.sample)
            if final.exists():
                assert digest(final) == expected, f'Published chunk changed: {final}'
                temporary.unlink()
            else:
                temporary.replace(final)
        if args.emit_fastq:
            require_included(args.root, args.sample)
            fq_path = Path(str(item['stem']) + '.fastq.gz')
            fq_sha = digest(item['fq_temp'])
            if fq_path.exists():
                assert digest(fq_path) == fq_sha
                item['fq_temp'].unlink()
            else:
                item['fq_temp'].replace(fq_path)
            record.update(fastq=str(fq_path), fastq_gzip_sha256=fq_sha)
        if old_manifest.exists():
            assert read_json(old_manifest) == record
        else:
            require_included(args.root, args.sample)
            atomic_json(old_manifest, record)
        manifest.append(record)
        for receptor in ('bcr', 'tcr'):
            require_included(args.root, args.sample)
            task = dict(sample_id=args.sample, receptor=receptor, chunk=record, organism='human', input_type=args.input_type)
            ready = args.root / 'igblast/tasks/ready' / f"{args.sample}__chunk_{item['index']:05d}__{receptor}.json"
            if ready.exists():
                assert read_json(ready) == task
            else:
                atomic_json(ready, task)
        require_included(args.root, args.sample)
        atomic_json(output / 'chunks.json', manifest)
        print(json.dumps({'sample_id': args.sample, 'published_chunk': item['index'],
                          'records': item['records'], 'total_records': total_records}), flush=True)

    try:
        for file_index, source in enumerate(sources):
            command = ['/usr/bin/pigz', '-dc', '-p', str(args.decompress_threads), str(source)] if str(source).endswith('.gz') else ['cat', str(source)]
            reader = subprocess.Popen(command, stdout=subprocess.PIPE)
            source_hash = hashlib.sha256()
            file_records = file_bases = 0
            try:
                while True:
                    header = reader.stdout.readline()
                    if not header:
                        break
                    sequence_line = reader.stdout.readline()
                    plus = reader.stdout.readline()
                    quality_line = reader.stdout.readline()
                    seq = sequence_line.rstrip(b'\r\n')
                    quality = quality_line.rstrip(b'\r\n')
                    assert header.startswith(b'@') and plus.startswith(b'+') and seq and len(seq) == len(quality), f'Malformed FASTQ at {source}:{file_records + 1}'
                    assert set(seq.upper()) <= set(b'ACGTRYSWKMBDHVN'), f'Unsupported sequence alphabet at {source}:{file_records + 1}'
                    raw = header + sequence_line + plus + quality_line
                    source_hash.update(raw)
                    if chunk is None:
                        chunk = open_chunk()
                    total_records += 1
                    file_records += 1
                    total_bases += len(seq)
                    file_bases += len(seq)
                    name = query_id(args.sample, total_records)
                    original_header = header[1:].rstrip(b'\r\n').decode('utf-8')
                    original_id = original_header.split(None, 1)[0]
                    tags = dict(re.findall(r'(?:^|\s)([A-Za-z][A-Za-z0-9]):[AifZHB]:([^\s]+)', original_header))
                    pipe_tags = dict(re.findall(r'\|(barcode|umi):([^|\s]+)', original_header))
                    barcode = tags.get('CB', pipe_tags.get('barcode', ''))
                    umi = tags.get('UB', pipe_tags.get('umi', ''))
                    if args.input_type == 'rad-demultiplexed':
                        assert barcode and umi, f'RAD barcode/UMI tags absent: {original_header}'
                    parent_id = re.sub(r'(?:/seg\d+)?-[FR](?:-CT)?$', '', original_id)
                    payload = b'>' + name.encode('ascii') + b'\n' + seq + b'\n'
                    chunk['fasta'].write(payload)
                    chunk['fa_hash'].update(payload)
                    chunk['id_hash'].update(name.encode('ascii') + b'\n')
                    chunk['writer'].writerow([name, original_id, original_header, str(source), file_index,
                                             file_records, total_records, len(seq), parent_id, barcode, umi,
                                             tags.get('CB', ''), tags.get('CR', ''), tags.get('UB', ''),
                                             tags.get('UR', ''), tags.get('TS', ''),
                                             'T' if original_id.endswith('-CT') else 'F'])
                    if chunk['fastq']:
                        chunk['fastq'].write(raw)
                    chunk['records'] += 1
                    chunk['bases'] += len(seq)
                    if chunk['records'] == args.chunk_records:
                        publish(chunk)
                        chunk = None
                reader.stdout.close()
                assert reader.wait() == 0, f'FASTQ decompression failed: {source}'
            finally:
                if reader.poll() is None:
                    reader.terminate()
                    reader.wait()
            assert source.stat().st_size == snapshots[file_index]['size_bytes'] and source.stat().st_mtime_ns == snapshots[file_index]['mtime_ns'], f'Source changed: {source}'
            file_counts.append(dict(source_fastq=str(source), source_file_index=file_index,
                                    records=file_records, bases=file_bases, decompressed_fastq_sha256=source_hash.hexdigest()))
        if chunk is not None:
            publish(chunk)
            chunk = None
        assert args.expected_records is None or total_records == args.expected_records, f'FASTQ records {total_records} differ from expected RAD output {args.expected_records}'
        require_included(args.root, args.sample)
        state.update(status='COMPLETE', validation='PASS', completed_utc=utc(),
                     input_type='RAD_demultiplexed_FASTQ_before_assembly' if args.input_type == 'rad-demultiplexed' else 'original_FASTQ',
                     elapsed_seconds=time.monotonic() - started, input_records=total_records,
                     input_bases=total_bases, chunks=len(manifest), files=file_counts,
                     collision_policy='Every emitted input FASTQ record receives a unique deterministic query ID; original IDs and complete headers are preserved without deduplication.')
        atomic_json(output / 'chunks.json', manifest)
        atomic_json(output / 'preparation.json', state)
        require_included(args.root, args.sample)
        (output / 'PREPARED').write_text('PASS\n')
        print(json.dumps(state), flush=True)
    except BaseException as error:
        if excluded(args.root, args.sample):
            raise
        state.update(status='FAILED', validation='FAILED', error=repr(error), input_records=total_records,
                     published_chunks=len(manifest), updated_utc=utc())
        atomic_json(output / 'preparation.json', state)
        raise
    finally:
        if chunk:
            for name in ('fasta', 'meta', 'fastq'):
                if chunk[name] is not None:
                    chunk[name].close()

if __name__ == '__main__':
    main(parse_args())
