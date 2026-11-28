#!/usr/bin/env python3
"""Combine completed RAD groups per library by copying their gzip members."""
import argparse
import fcntl
import hashlib
import json
import os
import uuid
from collections import defaultdict
from pathlib import Path
from rad_worker import atomic_json, demux_counts, prepared_count, read_json, safe_name, under_root, utc


def merge_library(root, library, groups):
    library = safe_name(library)
    output = root / 'rad/merged' / library
    output.mkdir(parents=True, exist_ok=True)
    with (output / 'merge.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        inputs = []
        missing = []
        for group in groups:
            directory = under_root(group['output_directory'], root)
            marker = directory / 'COMPLETE.json'
            if not marker.exists():
                missing.append(group['sample'])
                continue
            saved = read_json(marker)
            if saved.get('validation') != 'PASS' or saved['signature']['group'] != group:
                raise ValueError(f'RAD group completion does not match current manifest: {marker}')
            counts = demux_counts(saved['demux_log'])
            if counts != saved['counts']:
                raise ValueError(f'RAD group summary changed: {saved["demux_log"]}')
            expected = prepared_count(root, group['sample'])
            if expected is not None and expected != counts['records_serialized']:
                raise ValueError(f'RAD/preparation count mismatch for {group["sample"]}: '
                                 f'{counts["records_serialized"]} != {expected}')
            if saved.get('independently_counted_raw_records') != counts['total_reads']:
                raise ValueError(f'Independent original FASTQ count mismatch for {group["sample"]}')
            path = under_root(saved['fastq'], root)
            stat = path.stat()
            if stat.st_size != saved['fastq_size_bytes'] or stat.st_mtime_ns != saved['fastq_mtime_ns']:
                raise ValueError(f'Completed RAD gzip changed: {path}')
            inputs.append(dict(sample=group['sample'], batch=group.get('batch'), quality=group.get('quality'),
                               fastq=str(path), fastq_sha256=saved['fastq_sha256'],
                               fastq_size_bytes=stat.st_size, fastq_mtime_ns=stat.st_mtime_ns,
                               demux_log=saved['demux_log'], counts=counts, prepared_input_records=expected,
                               input_count_validation='MATCH' if expected is not None else 'PENDING_RAW_PREPARATION'))
        if missing:
            print(json.dumps(dict(library=library, status='INCOMPLETE', missing_groups=missing)), flush=True)
            return None
        signature = dict(library=library, inputs=inputs)
        target = output / (library + '.rad.fq.gz')
        marker = output / 'COMPLETE.json'
        existing = read_json(marker) if marker.exists() else None
        if existing and existing.get('validation') == 'PASS' and existing.get('signature') == signature:
            stat = target.stat()
            if stat.st_size != existing['size_bytes'] or stat.st_mtime_ns != existing['mtime_ns']:
                raise ValueError(f'Completed merged output changed: {target}')
            print(json.dumps(dict(library=library, status='ALREADY_COMPLETE')), flush=True)
            return existing
        temporary = output / (target.name + '.tmp.' + uuid.uuid4().hex)
        merged_hash = hashlib.sha256()
        started = utc()
        try:
            with temporary.open('wb') as destination:
                for item in inputs:
                    member_hash = hashlib.sha256()
                    with Path(item['fastq']).open('rb') as source:
                        if source.read(3) != b'\x1f\x8b\x08':
                            raise ValueError(f'Invalid gzip header: {item["fastq"]}')
                        source.seek(0)
                        for block in iter(lambda: source.read(4 * 1024 * 1024), b''):
                            destination.write(block)
                            member_hash.update(block)
                            merged_hash.update(block)
                    if member_hash.hexdigest() != item['fastq_sha256']:
                        raise ValueError(f'Completed RAD gzip checksum mismatch: {item["fastq"]}')
                destination.flush()
                os.fsync(destination.fileno())
            if temporary.stat().st_size != sum(item['fastq_size_bytes'] for item in inputs):
                raise ValueError('Concatenated gzip size mismatch')
            temporary.replace(target)
        finally:
            temporary.unlink(missing_ok=True)
        totals = {key: sum(item['counts'][key] for item in inputs) for key in
                  ('total_reads', 'reads_passing_filter', 'reads_demultiplexed',
                   'records_serialized', 'chunks_processed')}
        pending = [item['sample'] for item in inputs if item['prepared_input_records'] is None]
        stat = target.stat()
        result = dict(library=library, validation='PASS', signature=signature,
                      started_utc=started, finished_utc=utc(), fastq=str(target),
                      sha256=merged_hash.hexdigest(), size_bytes=stat.st_size, mtime_ns=stat.st_mtime_ns,
                      method='byte concatenation of original gzip members; no recompression',
                      counts=totals, input_count_validation='MATCH' if not pending else 'PENDING_RAW_PREPARATION',
                      pending_preparation_groups=pending, groups=len(inputs))
        atomic_json(marker, result)
        print(json.dumps(dict(library=library, status='COMPLETE', counts=totals)), flush=True)
        return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, required=True)
    args = parser.parse_args()
    root = args.root.resolve(strict=True)
    grouped = defaultdict(list)
    for group in read_json(root / 'manifests/samples.json'):
        grouped[group['library']].append(group)
    results = {library: merge_library(root, library, groups) for library, groups in grouped.items()}
    completed = [value for value in results.values() if value is not None]
    summary = dict(finished_utc=utc(), status='COMPLETE' if len(completed) == len(results) else 'INCOMPLETE',
                   libraries=results,
                   total_input_reads=sum(value['counts']['total_reads'] for value in completed),
                   total_serialized_records=sum(value['counts']['records_serialized'] for value in completed))
    atomic_json(root / 'rad/merged/summary.json', summary)
    return 0 if summary['status'] == 'COMPLETE' else 2


if __name__ == '__main__':
    raise SystemExit(main())
