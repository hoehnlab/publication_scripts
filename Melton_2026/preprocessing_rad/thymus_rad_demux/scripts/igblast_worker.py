#!/usr/bin/env python3
"""Claim one durable pre-assembly IgBLAST task across shared CPU pools."""
import argparse
import csv
import fcntl
import gzip
import hashlib
import json
import os
import shutil
import signal
import socket
import subprocess
import sys
import tempfile
import time
import traceback
from collections import Counter
from pathlib import Path
from igblast_common import atomic_json, chunk_stem, COMPLEMENT, completed, digest, excluded, fasta_queries, read_json, require_included, REQUIRED_FIELDS, utc, validate_airr

CONTROL_ID = '__RAD_IGBLAST_REFERENCE_CONTROL__'

def control_sequence(reference, prefix):
    parts = []
    for region in ('V', 'D', 'J', 'C'):
        sequence = []
        with (reference / f'{prefix}_{region}').open() as handle:
            assert next(handle).startswith('>')
            for line in handle:
                if line.startswith('>'):
                    break
                sequence.append(line.strip())
        parts.append(''.join(sequence).upper())
    return ''.join(parts)

def normalize_native(native, queries, control, retry, metadata):
    """Keep native rows; label only zero-ACGT omissions as unannotated records."""
    rows = {}
    with native.open(newline='') as handle:
        reader = csv.DictReader(handle, delimiter='\t')
        fields = reader.fieldnames
        assert REQUIRED_FIELDS <= set(fields or []), 'Native AIRR header absent or incomplete'
        control_row = None
        for row in reader:
            assert None not in row and None not in row.values()
            name = row['sequence_id']
            if name == CONTROL_ID:
                assert control_row is None
                assert row['sequence'].upper() in (control, control.translate(COMPLEMENT)[::-1])
                assert row['v_call'], 'Reference control did not produce a V call'
                control_row = row
            else:
                assert name in queries and name not in rows, name
                rows[name] = row
        assert control_row is not None, 'Runtime reference control missing from IgBLAST output'
    missing = queries.keys() - rows.keys()
    missing_searchable = [name for name in missing if set(queries[name]) & set('ACGT')]
    assert len(missing_searchable) <= 100, f'{len(missing_searchable)} searchable queries missing native rows; investigate IgBLAST stderr'
    retried = []
    for name in missing_searchable:
        retry_rows, retry_fields = retry(name, queries[name])
        assert retry_fields == fields, f'IgBLAST retry header differs for {name}'
        assert name in retry_rows, f'Searchable query absent after isolated native retry: {name}'
        rows[name] = retry_rows[name]
        retried.append(name)
    metadata.update(runtime_control_query_id=CONTROL_ID, runtime_control_sequence_sha256=hashlib.sha256(control.encode()).hexdigest(),
                    runtime_control_sequence_length=len(control), runtime_control_native_v_call=control_row['v_call'],
                    runtime_control_excluded_from_output=True, searchable_missing_query_retries=retried,
                    native_output_sha256_before_status_addition=digest(native))
    temporary = native.with_suffix('.normalized.tsv')
    statuses = Counter()
    with temporary.open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=[*fields, 'raw_annotation_status', 'raw_annotation_reason'], delimiter='\t', lineterminator='\n')
        writer.writeheader()
        for name, sequence in queries.items():
            has_acgt = bool(set(sequence) & set('ACGT'))
            if name in rows:
                row = rows[name]
                status = 'native_hit' if any(row.get(field) for field in ('v_call', 'd_call', 'j_call', 'c_call')) else 'native_no_hit'
                reason = '' if has_acgt else 'Sequence has zero unambiguous A/C/G/T bases; IgBLAST returned a native no-hit row.'
            else:
                assert not has_acgt, f'Searchable query missing native output: {name}'
                row = dict.fromkeys(fields, '')
                row.update(sequence_id=name, sequence=sequence)
                status = 'unannotated_zero_acgt'
                reason = 'Submitted to IgBLAST; native output omitted this zero-ACGT query. Calls are blank and this row is not a native IgBLAST annotation.'
            row.update(raw_annotation_status=status, raw_annotation_reason=reason)
            statuses[status] += 1
            writer.writerow(row)
    temporary.replace(native)
    metadata['raw_annotation_status_counts'] = dict(statuses)
    metadata['zero_acgt_queries'] = sum(not (set(sequence) & set('ACGT')) for sequence in queries.values())

def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, required=True)
    parser.add_argument('--threads', type=int, default=4)
    parser.add_argument('--worker-id', default=f'{socket.gethostname()}-{os.getpid()}')
    parser.add_argument('--max-tasks', type=int, default=0)
    parser.add_argument('--once', action='store_true', help='Return immediately after one claim or if no task is claimable')
    parser.add_argument('--idle-exit-seconds', type=float, default=120)
    parser.add_argument('--retry-failed', action='store_true')
    return parser.parse_args()

def local_scratch():
    configured = os.environ.get('SLURM_TMPDIR') or os.environ.get('TMPDIR')
    if configured:
        base = Path(configured)
    elif Path(os.environ.get('TMPDIR', '/tmp')).is_dir():
        base = Path(os.environ.get('TMPDIR', '/tmp'))
    else:
        base = Path(os.environ.get('TMPDIR', '/tmp')) / f'rad_igblast-{os.getuid()}'
    target = base / 'rad_igblast' / socket.gethostname()
    target.mkdir(parents=True, exist_ok=True)
    return target

def stage_reference(root):
    source = root / 'software/igblast_reference'
    manifest_sha = digest(source / 'manifest.json')
    target = local_scratch() / f'igblast_reference-{manifest_sha[:20]}'
    lock_path = target.with_name(target.name + '.lock')
    with lock_path.open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        if not (target / 'CACHE_VALIDATED.json').exists():
            temporary = target.with_name(target.name + f'.tmp.{os.getpid()}')
            if temporary.exists():
                shutil.rmtree(temporary)
            shutil.copytree(source, temporary)
            manifest = read_json(temporary / 'manifest.json')
            assert digest(temporary / 'manifest.json') == manifest_sha
            for relative, expected in manifest['artifact_sha256'].items():
                assert digest(temporary / relative) == expected, f'Reference mismatch: {relative}'
            atomic_json(temporary / 'CACHE_VALIDATED.json', dict(source=str(source), manifest_sha256=manifest_sha,
                        host=socket.getfqdn(), checked_artifacts=len(manifest['artifact_sha256']), validated_utc=utc()))
            if target.exists():
                shutil.rmtree(target)
            temporary.replace(target)
        saved = read_json(target / 'CACHE_VALIDATED.json')
        assert saved['manifest_sha256'] == manifest_sha and saved['host'] == socket.getfqdn()
    return target, manifest_sha

def run_task(args, task, reference, reference_sha):
    require_included(args.root, task['sample_id'])
    started = time.monotonic()
    chunk = task['chunk']
    stem = chunk_stem(args.root, task)
    require_included(args.root, task['sample_id'])
    stem.parent.mkdir(parents=True, exist_ok=True)
    metadata = dict(sample_id=task['sample_id'], receptor=task['receptor'], chunk_index=chunk['chunk_index'],
                    input_type='RAD_demultiplexed_FASTQ_before_assembly' if task.get('input_type', 'rad-demultiplexed') == 'rad-demultiplexed' else 'original_FASTQ',
                    input_records=chunk['records'], input_sha256=chunk['fasta_sha256'], worker_id=args.worker_id,
                    threads=args.threads, started_utc=utc(), execution_host=socket.getfqdn(),
                    slurm_job_id=os.environ.get('SLURM_JOB_ID'), slurm_cpus_per_task=os.environ.get('SLURM_CPUS_PER_TASK'),
                    reference_manifest_sha256=reference_sha, reference_runtime_path=str(reference),
                    igblast_version=read_json(reference / 'manifest.json')['igblast_version'],
                    script_sha256=digest(__file__), validation='RUNNING')
    require_included(args.root, task['sample_id'])
    atomic_json(str(stem) + '.json', metadata)
    process = None
    try:
        with tempfile.TemporaryDirectory(prefix='igblast-query-', dir=local_scratch()) as temporary:
            scratch = Path(temporary)
            query = scratch / 'query.fasta'
            assert digest(chunk['fasta']) == chunk['fasta_gzip_sha256']
            with gzip.open(chunk['fasta'], 'rb') as source, query.open('wb') as output:
                shutil.copyfileobj(source, output, length=4 * 1024 * 1024)
            queries, input_sha = fasta_queries(query)
            assert input_sha == chunk['fasta_sha256'] and len(queries) == chunk['records']
            prefix = 'IG' if task['receptor'] == 'bcr' else 'TR'
            control = control_sequence(reference, prefix)
            assert CONTROL_ID not in queries
            runtime_query = scratch / 'runtime_query_with_control.fasta'
            with runtime_query.open('wb') as output, query.open('rb') as source:
                output.write(f'>{CONTROL_ID}\n{control}\n'.encode())
                shutil.copyfileobj(source, output, length=4 * 1024 * 1024)
            native = scratch / 'result.airr.tsv'
            command = [str(reference / 'bin/igblastn'), '-query', str(runtime_query), '-out', str(native),
                       '-organism', task.get('organism', 'human'), '-domain_system', 'imgt',
                       '-ig_seqtype', 'Ig' if task['receptor'] == 'bcr' else 'TCR',
                       '-germline_db_V', str(reference / (prefix + '_V')),
                       '-germline_db_D', str(reference / (prefix + '_D')),
                       '-germline_db_J', str(reference / (prefix + '_J')),
                       '-auxiliary_data', str(reference / 'human_gl.aux'),
                       '-c_region_db', str(reference / (prefix + '_C')), '-num_alignments_C', '2',
                       '-strand', 'both', '-outfmt', '19', '-num_clonotype', '0', '-num_threads', str(args.threads)]
            metadata.update(command=command, environment={'IGDATA': str(reference)},
                            runtime_query_sha256=digest(runtime_query), runtime_input_records=len(queries) + 1)
            atomic_json(str(stem) + '.json', metadata)
            env = dict(os.environ, IGDATA=str(reference), OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1',
                       MKL_NUM_THREADS='1', NUMEXPR_NUM_THREADS='1', CUDA_VISIBLE_DEVICES='')
            with Path(str(stem) + '.stdout.log').open('w') as stdout, Path(str(stem) + '.stderr.log').open('w') as stderr:
                process = subprocess.Popen(['/usr/bin/time', '-v', '-o', str(stem) + '.time.txt', *command],
                                           env=env, cwd=scratch, stdout=stdout, stderr=stderr, start_new_session=True)
                code = process.wait()
                assert code == 0, f'IgBLAST exited {code}; see {stem}.stderr.log'
            def retry_missing(name, sequence):
                retry_query = scratch / 'retry.fasta'
                retry_query.write_text(f'>{CONTROL_ID}\n{control}\n>{name}\n{sequence}\n')
                retry_output = scratch / 'retry.airr.tsv'
                retry_command = list(command)
                retry_command[retry_command.index('-query') + 1] = str(retry_query)
                retry_command[retry_command.index('-out') + 1] = str(retry_output)
                metadata.setdefault('retry_commands', []).append(dict(sequence_id=name, command=retry_command))
                with Path(str(stem) + '.stderr.log').open('a') as stderr:
                    result = subprocess.run(retry_command, env=env, cwd=scratch, stdout=subprocess.DEVNULL, stderr=stderr, check=True)
                with retry_output.open(newline='') as handle:
                    reader = csv.DictReader(handle, delimiter='\t')
                    retry_fields = reader.fieldnames
                    values = list(reader)
                retry_rows = {row['sequence_id']: row for row in values}
                assert len(retry_rows) == len(values) and retry_rows.keys() == {CONTROL_ID, name}, f'Isolated retry failed: {name}'
                assert retry_rows[CONTROL_ID]['v_call']
                return retry_rows, retry_fields
            normalize_native(native, queries, control, retry_missing, metadata)
            fields, counts, loci = validate_airr(native, queries, task['receptor'])
            temporary_airr = Path(str(stem) + f'.airr.tsv.gz.tmp.{os.getpid()}')
            require_included(args.root, task['sample_id'])
            with temporary_airr.open('wb') as output:
                subprocess.run(['/usr/bin/pigz', '-1', '-c', '-p', str(args.threads), str(native)], stdout=output, check=True)
            output_sha = digest(temporary_airr)
            require_included(args.root, task['sample_id'])
            temporary_airr.replace(Path(str(stem) + '.airr.tsv.gz'))
            metadata.update(validation='PASS', counts=counts, loci=loci, airr_fields=fields,
                            airr_sha256=output_sha, completed_utc=utc(), elapsed_seconds=time.monotonic() - started,
                            all_query_ids_preserved=True, all_query_sequences_preserved=True)
            require_included(args.root, task['sample_id'])
            atomic_json(str(stem) + '.json', metadata)
            require_included(args.root, task['sample_id'])
            Path(str(stem) + '.COMPLETE').write_text('PASS\n')
            Path(str(stem) + '.FAILED').unlink(missing_ok=True)
            print(json.dumps({'action': 'complete', 'sample_id': task['sample_id'], 'receptor': task['receptor'],
                              'chunk_index': chunk['chunk_index'], 'records': chunk['records']}), flush=True)
            return True
    except BaseException as error:
        if process is not None and process.poll() is None:
            try:
                os.killpg(process.pid, signal.SIGTERM)
                process.wait(timeout=10)
            except (ProcessLookupError, subprocess.TimeoutExpired):
                try:
                    os.killpg(process.pid, signal.SIGKILL)
                except ProcessLookupError:
                    pass
                process.wait()
        if excluded(args.root, task['sample_id']):
            print(json.dumps({'action': 'excluded', 'sample_id': task['sample_id']}), flush=True)
            return False
        interrupted = isinstance(error, (KeyboardInterrupt, InterruptedError, SystemExit))
        metadata.update(validation='INTERRUPTED' if interrupted else 'FAILED', error=repr(error),
                        elapsed_seconds=time.monotonic() - started, updated_utc=utc(), traceback=traceback.format_exc())
        atomic_json(str(stem) + '.json', metadata)
        if interrupted:
            raise
        Path(str(stem) + '.FAILED').write_text(repr(error) + '\n')
        print(json.dumps({'action': 'failed', 'sample_id': task['sample_id'], 'receptor': task['receptor'],
                          'chunk_index': chunk['chunk_index'], 'error': repr(error)}), flush=True)
        return False

def main(args):
    assert args.threads > 0 and args.max_tasks >= 0 and args.idle_exit_seconds >= 0
    if args.max_tasks == 1:
        args.once = True
    allocation = os.environ.get('SLURM_CPUS_PER_TASK')
    assert not allocation or args.threads <= int(allocation), 'Threads exceed Slurm CPU allocation'
    reference = reference_sha = None
    failures = attempts = 0
    idle_since = time.monotonic()
    if args.once and not args.max_tasks:
        args.max_tasks = 1
    while True:
        available = sorted((args.root / 'igblast/tasks/ready').glob('*.json'))
        if available:
            offset = int(hashlib.sha256(args.worker_id.encode()).hexdigest()[:8], 16) % len(available)
            available = available[offset:] + available[:offset]
        claimed = False
        incomplete = failed = 0
        for task_path in available:
            try:
                task = read_json(task_path)
            except FileNotFoundError:
                continue
            if excluded(args.root, task['sample_id']):
                continue
            if completed(args.root, task):
                continue
            incomplete += 1
            stem = chunk_stem(args.root, task)
            if excluded(args.root, task['sample_id']):
                continue
            stem.parent.mkdir(parents=True, exist_ok=True)
            failed_marker = Path(str(stem) + '.FAILED')
            if failed_marker.exists() and not args.retry_failed:
                failed += 1
                continue
            with Path(str(stem) + '.lock').open('a') as lock:
                try:
                    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
                except BlockingIOError:
                    continue
                if excluded(args.root, task['sample_id']) or completed(args.root, task) or (failed_marker.exists() and not args.retry_failed):
                    continue
                claimed = True
                attempts += 1
                idle_since = time.monotonic()
                if reference is None:
                    reference, reference_sha = stage_reference(args.root)
                print(json.dumps({'action': 'start', 'task': str(task_path), 'worker_id': args.worker_id}), flush=True)
                failures += not run_task(args, task, reference, reference_sha)
            if args.max_tasks and attempts >= args.max_tasks:
                return 1 if failures else 0
            break
        if claimed:
            continue
        if args.once:
            return 1 if failures else 0
        prepared = (args.root / 'igblast/PREPARATION_COMPLETE').exists()
        if prepared and incomplete == 0:
            return 1 if failures else 0
        if prepared and time.monotonic() - idle_since >= args.idle_exit_seconds:
            return 1 if failures or failed else 0
        if (args.root / 'igblast/STOP_WORKERS').exists():
            return 0
        time.sleep(2)

def interrupt(signum, frame):
    raise InterruptedError(f'Worker interrupted by signal {signum}')

if __name__ == '__main__':
    signal.signal(signal.SIGTERM, interrupt)
    signal.signal(signal.SIGINT, interrupt)
    try:
        sys.exit(main(parse_args()))
    except InterruptedError as error:
        print(str(error), file=sys.stderr, flush=True)
        sys.exit(143)
