#!/usr/bin/env python3
"""Claim and run one frozen RAD demultiplexing group, or a separate pilot."""
import argparse
import fcntl
import gzip
import hashlib
import json
import os
import re
import shutil
import signal
import socket
import subprocess
import time
import traceback
import uuid
from datetime import datetime, timezone
from pathlib import Path


def utc():
    return datetime.now(timezone.utc).isoformat()


def read_json(path):
    return json.loads(Path(path).read_text())


def atomic_json(path, value):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + f'.tmp.{os.getpid()}.{uuid.uuid4().hex}')
    with temporary.open('w') as stream:
        json.dump(value, stream, indent=2)
        stream.write('\n')
        stream.flush()
        os.fsync(stream.fileno())
    temporary.replace(path)


def digest(path):
    value = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(4 * 1024 * 1024), b''):
            value.update(block)
    return value.hexdigest()


def safe_name(value):
    if not isinstance(value, str) or not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]*', value):
        raise ValueError(f'Unsafe sample/library name: {value!r}')
    return value


def excluded_group(root, group):
    """Fail closed: only ONT pass groups outside the exclusion list may run."""
    if group.get('quality') != 'pass' or str(group.get('sample', '')).endswith('__fail'):
        return True
    path = root / 'status/excluded_groups.json'
    if path.exists():
        try:
            excluded = read_json(path)
            groups = excluded['groups'] if isinstance(excluded, dict) else excluded
            if not isinstance(groups, list):
                return True
            names = [item.get('sample') if isinstance(item, dict) else item for item in groups]
            if group.get('sample') in names:
                return True
        except (OSError, ValueError, KeyError, TypeError):
            return True
    return False


def skip_excluded(root, group):
    if not excluded_group(root, group):
        return False
    print(json.dumps(dict(sample=group.get('sample'), status='EXCLUDED')), flush=True)
    return True


def under_root(path, root):
    path = Path(path).resolve()
    if not path.is_relative_to(root):
        raise ValueError(f'Output outside run root: {path}')
    return path


def demux_counts(path):
    values = {}
    for line in Path(path).read_text().splitlines():
        if '=' in line:
            key, value = line.split('=', 1)
            values[key] = value
    if values.get('status') != 'success':
        raise ValueError(f'RAD success summary missing: {path}')
    counts = {key: int(values[key]) for key in
              ('total_reads', 'reads_passing_filter', 'reads_demultiplexed',
               'records_serialized', 'chunks_processed')}
    if any(value < 0 for value in counts.values()):
        raise ValueError(f'Negative RAD count: {path}')
    if not counts['reads_demultiplexed'] <= counts['reads_passing_filter'] <= counts['total_reads']:
        raise ValueError(f'Inconsistent RAD read counts: {path}')
    return counts


def prepared_count(root, sample):
    directory = root / 'igblast' / sample / 'raw_chunks'
    chunks = directory / 'chunks.json'
    if not chunks.exists() or not (directory / 'PREPARED').exists():
        return None
    records = read_json(chunks)
    if not isinstance(records, list) or any(item.get('sample_id') != sample for item in records):
        raise ValueError(f'Unexpected raw chunk manifest: {chunks}')
    return sum(int(item['records']) for item in records)


def input_signature(group, binary):
    paths = read_json(group['inputs_json'])
    if not isinstance(paths, list) or not paths or len(set(paths)) != len(paths):
        raise ValueError('inputs_json must contain distinct original FASTQ paths')
    sources = []
    for value in paths:
        path = Path(value).resolve(strict=True)
        stat = path.stat()
        sources.append(dict(path=str(path), size_bytes=stat.st_size, mtime_ns=stat.st_mtime_ns))
    input_dir = Path(group['input_directory']).resolve(strict=True)
    if not input_dir.is_dir():
        raise ValueError(f'Input directory is not a directory: {input_dir}')
    streamed = [str(path.resolve(strict=True)) for path in input_dir.iterdir()
                if path.name.endswith(('.fastq', '.fq', '.fastq.gz', '.fq.gz'))]
    if sorted(streamed) != sorted(item['path'] for item in sources):
        raise ValueError('RAD input directory differs from complete original FASTQ inventory')
    layout = Path(group['layout']).resolve(strict=True)
    companion = layout.with_name(layout.name[:-len('_layout.csv')] + '_position_map.csv') \
        if layout.name.endswith('_layout.csv') else None
    signature = dict(group=group, sources=sources, layout_sha256=digest(layout),
                     binary_sha256=digest(binary))
    if companion and companion.exists():
        signature['position_map_sha256'] = digest(companion)
    if group.get('custom_whitelist'):
        signature['custom_whitelist_sha256'] = digest(group['custom_whitelist'])
    return signature


def staged_gzip(root, sample, sources):
    """Copy original gzip members to local compute storage without recompression."""
    cache = Path(os.environ.get('TMPDIR', '/tmp')) / 'rad_igblast' / hashlib.sha256(str(root).encode()).hexdigest()[:12]
    cache.mkdir(parents=True, exist_ok=True)
    target = cache / (sample + '.fastq.gz')
    metadata = cache / (sample + '.json')
    if metadata.exists() and target.exists():
        saved = read_json(metadata)
        stat = target.stat()
        if saved.get('sources') == sources and stat.st_size == saved['size_bytes'] \
                and stat.st_mtime_ns == saved['mtime_ns']:
            return target, metadata, saved
    required = sum(source['size_bytes'] for source in sources)
    if shutil.disk_usage(cache).free < required + 10 * 1024 ** 3:
        raise OSError(f'Insufficient node-local scratch for {required} staging bytes plus10GiB reserve')
    temporary = cache / (target.name + '.tmp.' + uuid.uuid4().hex)
    value = hashlib.sha256()
    try:
        with temporary.open('wb') as destination:
            for source in sources:
                with Path(source['path']).open('rb') as original:
                    if original.read(3) != b'\x1f\x8b\x08':
                        raise ValueError(f'Original input is not gzip: {source["path"]}')
                    original.seek(0)
                    for block in iter(lambda: original.read(4 * 1024 * 1024), b''):
                        destination.write(block)
                        value.update(block)
                stat = Path(source['path']).stat()
                if stat.st_size != source['size_bytes'] or stat.st_mtime_ns != source['mtime_ns']:
                    raise ValueError(f'Original FASTQ changed during staging: {source["path"]}')
            destination.flush()
            os.fsync(destination.fileno())
        if temporary.stat().st_size != required:
            raise ValueError('Concatenated original gzip byte count mismatch')
        temporary.replace(target)
        stat = target.stat()
        saved = dict(sources=sources, size_bytes=stat.st_size, mtime_ns=stat.st_mtime_ns,
                     compressed_sha256=value.hexdigest(), host=socket.getfqdn(), staged_utc=utc(),
                     method='original gzip member concatenation without recompression')
        atomic_json(metadata, saved)
        return target, metadata, saved
    finally:
        temporary.unlink(missing_ok=True)


def raw_fastq_count(path, metadata, staging):
    """Count and CRC-validate the single-line original FASTQ gzip stream."""
    if 'raw_records' in staging:
        return staging['raw_records']
    lines = 0
    last = b''
    with gzip.open(path, 'rb') as stream:
        for block in iter(lambda: stream.read(16 * 1024 * 1024), b''):
            lines += block.count(b'\n')
            last = block[-1:]
    if lines % 4 or last != b'\n':
        raise ValueError(f'Original FASTQ is not a complete four-line record stream: {path}')
    staging['raw_records'] = lines // 4
    staging['raw_count_validation'] = 'gzip CRCs and complete four-line FASTQ newline count'
    staging['raw_counted_utc'] = utc()
    atomic_json(metadata, staging)
    return staging['raw_records']


def valid_complete(output, signature):
    marker = output / 'COMPLETE.json'
    if not marker.exists():
        return False
    saved = read_json(marker)
    if saved.get('validation') != 'PASS' or saved.get('signature') != signature:
        raise ValueError(f'Existing completion belongs to different inputs/configuration: {marker}')
    fastq = Path(saved['fastq'])
    stat = fastq.stat()
    if stat.st_size != saved['fastq_size_bytes'] or stat.st_mtime_ns != saved['fastq_mtime_ns']:
        raise ValueError(f'Completed RAD output changed: {fastq}')
    if demux_counts(saved['demux_log']) != saved['counts']:
        raise ValueError(f'Completed RAD summary changed: {saved["demux_log"]}')
    return True


def run_group(root, group, cores, pilot_limit=None):
    if skip_excluded(root, group):
        return 'EXCLUDED'
    sample = safe_name(group['sample'])
    binary = root / 'software/rad-dev/build/rad'
    output = under_root(root / 'rad/pilots' / sample if pilot_limit is not None
                        else group['output_directory'], root)
    output.mkdir(parents=True, exist_ok=True)
    lock_dir = root / 'rad/locks'
    lock_dir.mkdir(parents=True, exist_ok=True)
    lock_name = hashlib.sha256(str(output).encode()).hexdigest() + '.lock'
    with (lock_dir / lock_name).open('a') as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            return 'BUSY'
        if skip_excluded(root, group):
            return 'EXCLUDED'
        if pilot_limit is None and (output / 'FAILED.json').exists():
            return 'FAILED'
        try:
            signature = input_signature(group, binary)
        except Exception as error:
            if skip_excluded(root, group):
                return 'EXCLUDED'
            atomic_json(output / 'FAILED.json', dict(sample=sample, validation='FAIL',
                        failed_utc=utc(), error=f'{type(error).__name__}: {error}'))
            (output / 'run.log').write_text(traceback.format_exc())
            raise
        if pilot_limit is not None:
            signature['pilot_max_reads'] = pilot_limit
            marker = output / 'PILOT_COMPLETE.json'
            if marker.exists():
                saved = read_json(marker)
                if saved.get('signature') == signature and saved.get('validation') == 'PASS':
                    return 'COMPLETE'
                raise ValueError(f'Pilot configuration changed; preserve or move existing pilot: {output}')
        elif valid_complete(output, signature):
            return 'COMPLETE'
        attempt = output / '.attempts' / (utc().replace(':', '-') + '.' + uuid.uuid4().hex[:12])
        attempt.mkdir(parents=True)
        threads = max(1, cores - 1)
        command = [str(binary), 'demux', '-l', str(group['layout']), '-q',
                   '__STAGED_ORIGINAL_GZIP__', '-k', group.get('global_kit', '10x_Vis_V1'),
                   '-o', sample, '-d', str(attempt), '--threads', str(threads),
                   '--chunk-size', '5000']
        if group.get('custom_whitelist'):
            command += ['--custom-whitelist', str(group['custom_whitelist'])]
        if pilot_limit is not None:
            command += ['--max-reads', str(pilot_limit)]
        environment = dict(os.environ)
        environment.update(RAD_NO_PIGZ='1', OMP_NUM_THREADS=str(threads),
                           OMP_THREAD_LIMIT=str(threads), OMP_MAX_ACTIVE_LEVELS='1',
                           OMP_DYNAMIC='FALSE', OMP_WAIT_POLICY='PASSIVE',
                           OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1', NUMEXPR_NUM_THREADS='1')
        state = dict(sample=sample, library=group['library'], mode='pilot' if pilot_limit else 'full',
                     command=command, signature=signature, cores=cores, rad_threads=threads,
                     host=socket.getfqdn(), pid=os.getpid(), started_utc=utc(), attempt_directory=str(attempt))
        atomic_json(output / 'RUNNING.json', state)
        print(json.dumps(dict(sample=sample, status='RUNNING', mode=state['mode'])), flush=True)
        started = time.monotonic()
        child = None
        try:
            if skip_excluded(root, group):
                return 'EXCLUDED'
            print(json.dumps(dict(sample=sample, status='STAGING_ORIGINAL_GZIP')), flush=True)
            stage_sources = signature['sources'][:1] if pilot_limit is not None else signature['sources']
            stage_sample = sample + '.pilot' if pilot_limit is not None else sample
            staged, stage_metadata, staging = staged_gzip(root, stage_sample, stage_sources)
            expected_raw = None if pilot_limit is not None else raw_fastq_count(staged, stage_metadata, staging)
            command[command.index('__STAGED_ORIGINAL_GZIP__')] = str(staged)
            state.update(command=command, staging=dict(staging, path=str(staged)),
                         independently_counted_raw_records=expected_raw)
            if pilot_limit is not None:
                state['pilot_source_subset'] = [source['path'] for source in stage_sources]
            if skip_excluded(root, group):
                return 'EXCLUDED'
            atomic_json(output / 'RUNNING.json', state)
            with (attempt / 'run.log').open('w') as log:
                log.write(json.dumps(state) + '\n')
                log.flush()
                child = subprocess.Popen(command, stdout=log, stderr=subprocess.STDOUT,
                                         env=environment, start_new_session=True)
                returncode = child.wait()
            if returncode:
                if returncode < 0:
                    raise InterruptedError(f'RAD terminated by signal {-returncode}')
                raise RuntimeError(f'RAD exited with status {returncode}')
            demux_log = attempt / (sample + '_demux.log')
            counts = demux_counts(demux_log)
            expected = prepared_count(root, sample)
            if pilot_limit is not None and counts['total_reads'] != pilot_limit:
                raise ValueError(f'Pilot processed {counts["total_reads"]} reads; expected {pilot_limit}')
            if pilot_limit is None and counts['total_reads'] != expected_raw:
                raise ValueError(f'RAD input count {counts["total_reads"]} differs from original FASTQ count {expected_raw}')
            if pilot_limit is None and expected is not None and counts['records_serialized'] != expected:
                raise ValueError(f'RAD output count {counts["records_serialized"]} differs from IgBLAST preparation count {expected}')
            current_signature = input_signature(group, binary)
            if pilot_limit is not None:
                current_signature['pilot_max_reads'] = pilot_limit
            if current_signature != signature:
                raise ValueError('Original inputs or frozen RAD configuration changed during run')
            fastq = attempt / (sample + '.fq.gz')
            with fastq.open('rb') as stream:
                if stream.read(3) != b'\x1f\x8b\x08':
                    raise ValueError(f'RAD output is not gzip: {fastq}')
            fastq_sha256 = digest(fastq)
            if skip_excluded(root, group):
                return 'EXCLUDED'
            for path in attempt.iterdir():
                if path.is_file():
                    path.replace(output / path.name)
            fastq = output / fastq.name
            stat = fastq.stat()
            result = dict(state, validation='PASS', finished_utc=utc(),
                          elapsed_seconds=time.monotonic() - started, counts=counts,
                          fastq=str(fastq), fastq_sha256=fastq_sha256,
                          fastq_size_bytes=stat.st_size, fastq_mtime_ns=stat.st_mtime_ns,
                          demux_log=str(output / demux_log.name),
                          prepared_input_records=expected,
                          raw_input_count_validation='PILOT_CAP' if pilot_limit is not None else 'MATCH',
                          input_count_validation='PILOT_CAP' if pilot_limit is not None else
                          ('MATCH' if expected is not None else 'PENDING_RAW_PREPARATION'))
            atomic_json(output / ('PILOT_COMPLETE.json' if pilot_limit is not None else 'COMPLETE.json'), result)
            (output / 'FAILED.json').unlink(missing_ok=True)
            (output / 'INTERRUPTED.json').unlink(missing_ok=True)
            (output / 'RUNNING.json').unlink(missing_ok=True)
            attempt.rmdir()
            if pilot_limit is None:
                staged.unlink(missing_ok=True)
                stage_metadata.unlink(missing_ok=True)
            print(json.dumps(dict(sample=sample, status='COMPLETE', counts=counts)), flush=True)
            return 'RAN'
        except BaseException as error:
            if child is not None and child.poll() is None:
                try:
                    os.killpg(child.pid, signal.SIGTERM)
                except ProcessLookupError:
                    pass
                try:
                    child.wait(timeout=15)
                except subprocess.TimeoutExpired:
                    os.killpg(child.pid, signal.SIGKILL)
                    child.wait()
            if skip_excluded(root, group):
                return 'EXCLUDED'
            with (attempt / 'run.log').open('a') as log:
                log.write('\n' + traceback.format_exc())
            shutil.copy2(attempt / 'run.log', output / 'run.log')
            interrupted = isinstance(error, (InterruptedError, KeyboardInterrupt))
            atomic_json(output / ('INTERRUPTED.json' if interrupted else 'FAILED.json'),
                        dict(state, validation='INTERRUPTED' if interrupted else 'FAIL',
                        failed_utc=utc(), elapsed_seconds=time.monotonic() - started,
                        error=f'{type(error).__name__}: {error}'))
            (output / 'RUNNING.json').unlink(missing_ok=True)
            raise


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, required=True)
    parser.add_argument('--cores', type=int, default=4)
    parser.add_argument('--once', action='store_true')
    parser.add_argument('--pilot', metavar='SAMPLE')
    parser.add_argument('--max-input-bytes', type=int, default=0,
                        help='Optional upper bound for short supplemental local work; zero allows all groups')
    parser.add_argument('--max-reads', type=int, default=1000,
                        help='Pilot cap only; full tasks always process every original input')
    parser.add_argument('--idle-seconds', type=float, default=15)
    args = parser.parse_args()
    if args.cores < 2 or args.max_reads < 1 or args.idle_seconds <= 0:
        parser.error('cores must be >=2; max-reads and idle-seconds must be positive')
    root = args.root.resolve(strict=True)

    def interrupted(signum, frame):
        raise InterruptedError(f'Worker received signal {signum}')
    signal.signal(signal.SIGTERM, interrupted)
    signal.signal(signal.SIGINT, interrupted)
    while True:
        groups = read_json(root / 'manifests/samples.json')
        if not isinstance(groups, list):
            raise ValueError('samples.json must contain a list')
        if args.max_input_bytes:
            groups = [group for group in groups if group['compressed_bytes'] <= args.max_input_bytes]
        if args.pilot:
            groups = [group for group in groups if group['sample'] == args.pilot]
            if len(groups) != 1:
                raise ValueError(f'Expected one pilot group {args.pilot}; found {len(groups)}')
        busy = failed = False
        for group in groups:
            status = run_group(root, group, args.cores,
                               args.max_reads if args.pilot else None)
            busy |= status == 'BUSY'
            failed |= status == 'FAILED'
            if status == 'RAN' and (args.once or args.pilot):
                return 0
        if args.once or args.pilot or not busy:
            print(json.dumps(dict(status='FAILED' if failed else ('BUSY' if busy else 'DRAINED'))), flush=True)
            return 1 if failed else 0
        time.sleep(args.idle_seconds)


if __name__ == '__main__':
    raise SystemExit(main())
