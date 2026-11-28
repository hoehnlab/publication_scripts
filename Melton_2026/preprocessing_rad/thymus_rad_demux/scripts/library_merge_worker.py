#!/usr/bin/env python3
"""Claim and concatenate complete Pass AIRR groups into library/receptor outputs."""
import argparse
import fcntl
import gzip
import hashlib
import json
import os
from pathlib import Path
import re
import signal
import subprocess
import time
import traceback
from igblast_common import atomic_json, excluded, read_json, utc


class Interrupted(Exception):
    pass


class Excluded(Exception):
    pass


def stop(signum, frame):
    raise Interrupted('Signal or worker deadline: ' + str(signum))


def checked_digest(path):
    checksum = hashlib.sha256()
    with Path(path).open('rb') as handle:
        for block in iter(lambda: handle.read(4 * 1024 * 1024), b''):
            checksum.update(block)
    return checksum.hexdigest()


def catalog(root):
    samples = read_json(root / 'manifests/samples.json')
    assert isinstance(samples, list), 'Sample manifest is not a list'
    seen = set()
    for sample in samples:
        for key in ('sample', 'library'):
            assert re.fullmatch(r'[A-Za-z0-9_.-]+', sample[key]), 'Unsafe manifest identifier'
        assert sample['sample'] not in seen, 'Duplicate sample manifest entry'
        seen.add(sample['sample'])
    return samples


def require_scope(root, library, groups):
    fresh = [group for group in catalog(root) if group['library'] == library]
    if not fresh or [(g['sample'], g.get('quality')) for g in fresh] != [(g['sample'], g.get('quality')) for g in groups]:
        raise Excluded('Library scope changed: ' + library)
    for group in fresh:
        if group.get('quality') != 'pass' or excluded(root, group['sample']):
            raise Excluded('Group outside Pass-only scope: ' + group['sample'])
    if library in ('KH01', 'KH02'):
        assert len(fresh) == 3, 'Principal library requires exactly three Pass groups'


def paths(root, library, receptor):
    principal = library in ('KH01', 'KH02')
    folder = root / 'final' if principal else root / 'igblast/merged' / library
    final = folder / (f'{library}_{receptor.upper()}.airr.tsv.gz' if principal else f'{library}.{receptor}.raw.airr.tsv.gz')
    marker = root / 'status/final_outputs' / f'{library}_{receptor.upper()}.COMPLETE.json' if principal else folder / f'{receptor}.COMPLETE.json'
    failure = root / 'status/library_merge_failures' / f'{library}_{receptor}.json'
    return final, marker, failure


def ready(root, groups, receptor):
    return all((root / 'igblast' / group['sample'] / receptor / 'COMPLETE').exists() and
               (root / 'igblast' / group['sample'] / receptor / 'summary.json').exists() and
               (root / 'rad' / group['sample'] / 'COMPLETE.json').exists() for group in groups)


def sources(root, library, groups, receptor):
    require_scope(root, library, groups)
    summaries = []
    for group in groups:
        sample = group['sample']
        directory = root / 'igblast' / sample / receptor
        assert (directory / 'COMPLETE').read_text().strip() == 'PASS', 'Invalid group COMPLETE'
        summary = read_json(directory / 'summary.json')
        rad = read_json(root / 'rad' / sample / 'COMPLETE.json')
        assert summary['validation'] == rad['validation'] == 'PASS'
        assert summary['sample_id'] == sample and summary['receptor'] == receptor
        count = summary['counts']['output_records']
        assert isinstance(count, int) and count >= 0
        assert count == rad['counts']['records_serialized'], 'Group AIRR count differs from serialized RAD records'
        assert Path(summary['airr_file']).is_file()
        assert re.fullmatch(r'[0-9a-f]{64}', summary['airr_sha256'])
        summaries.append(summary)
    return summaries


class HashingInput:
    def __init__(self, handle):
        self.handle = handle
        self.sha256 = hashlib.sha256()

    def read(self, size=-1):
        block = self.handle.read(size)
        self.sha256.update(block)
        return block


def terminate(compressor):
    if compressor is not None and compressor.poll() is None:
        try:
            os.killpg(compressor.pid, signal.SIGTERM)
        except ProcessLookupError:
            return
        try:
            compressor.wait(timeout=5)
        except subprocess.TimeoutExpired:
            os.killpg(compressor.pid, signal.SIGKILL)
            compressor.wait()


def merge(root, library, groups, receptor, cores):
    require_scope(root, library, groups)
    summaries = sources(root, library, groups, receptor)
    expected = sum(summary['counts']['output_records'] for summary in summaries)
    final, marker, failure = paths(root, library, receptor)
    if marker.exists():
        saved = read_json(marker)
        assert saved['validation'] == 'PASS' and saved['library'] == library and saved['receptor'] == receptor
        assert saved['groups'] == [group['sample'] for group in groups]
        assert saved['records'] == expected and Path(saved['airr_file']) == final
        assert saved['sha256'] == checked_digest(final), 'Existing library checksum mismatch'
        for summary in summaries:
            assert checked_digest(summary['airr_file']) == summary['airr_sha256'], 'Source checksum mismatch'
        require_scope(root, library, groups)
        print(f'Already complete: {library} {receptor} ({expected:,} rows)', flush=True)
        return
    selected = [summary for summary in summaries if summary['counts']['output_records']] or summaries[:1]
    require_scope(root, library, groups)
    final.parent.mkdir(parents=True, exist_ok=True)
    temporary = final.with_name(final.name + f'.tmp.{os.getpid()}.{time.time_ns()}')
    compressor = None
    try:
        with temporary.open('wb') as compressed:
            compressor = subprocess.Popen(['/usr/bin/pigz', '-1', '-c', '-p', str(cores - 1)],
                                          stdin=subprocess.PIPE, stdout=compressed, start_new_session=True)
            header = None
            copied = 0
            for summary in selected:
                require_scope(root, library, groups)
                source_rows = 0
                tail = b''
                with Path(summary['airr_file']).open('rb') as raw:
                    hashed = HashingInput(raw)
                    with gzip.GzipFile(fileobj=hashed, mode='rb') as source:
                        current_header = source.readline()
                        assert current_header and current_header.endswith(b'\n'), 'Missing or unterminated AIRR header'
                        if header is None:
                            header = current_header
                            compressor.stdin.write(header)
                        assert current_header == header, 'AIRR header mismatch across groups'
                        for block in iter(lambda: source.read(4 * 1024 * 1024), b''):
                            source_rows += block.count(b'\n')
                            tail = block[-1:]
                            compressor.stdin.write(block)
                    assert hashed.sha256.hexdigest() == summary['airr_sha256'], 'Source checksum mismatch'
                assert not tail or tail == b'\n', 'Unterminated AIRR row'
                # Group writers use one newline per row; quoted tabs are retained byte-for-byte.
                assert source_rows == summary['counts']['output_records'], 'AIRR newline row count mismatch'
                copied += source_rows
                print(f'Copied {library} {receptor}: {summary["sample_id"]} {source_rows:,} rows', flush=True)
            for summary in summaries:
                if summary not in selected:
                    assert checked_digest(summary['airr_file']) == summary['airr_sha256'], 'Empty source checksum mismatch'
            assert copied == expected, 'Combined AIRR row count differs from serialized RAD records'
            compressor.stdin.close()
            assert compressor.wait() == 0, 'pigz failed'
            compressed.flush()
            os.fsync(compressed.fileno())
        checksum = checked_digest(temporary)
        require_scope(root, library, groups)
        # Re-read the source completion metadata before publishing.
        assert sources(root, library, groups, receptor) == summaries, 'Source completion metadata changed during copy'
        temporary.replace(final)
        result = dict(library=library, receptor=receptor, airr_file=str(final),
                      groups=[group['sample'] for group in groups], records=expected,
                      sha256=checksum, validation='PASS', completed_utc=utc())
        require_scope(root, library, groups)
        atomic_json(marker, result)
        print(f'PASS {library} {receptor}: {expected:,} rows', flush=True)
    finally:
        terminate(compressor)
        if compressor is not None and compressor.stdin is not None and not compressor.stdin.closed:
            try:
                compressor.stdin.close()
            except BrokenPipeError:
                pass
        temporary.unlink(missing_ok=True)


def claim(root, library, groups, receptor, cores):
    require_scope(root, library, groups)
    directory = root / 'status/library_merge_locks' / f'{library}_{receptor}'
    directory.mkdir(parents=True, exist_ok=True)
    with (directory / 'library_worker.lock').open('a') as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            return False
        require_scope(root, library, groups)
        if not ready(root, groups, receptor):
            return False
        try:
            merge(root, library, groups, receptor, cores)
        except (Interrupted, Excluded):
            raise
        except Exception as error:
            require_scope(root, library, groups)
            atomic_json(paths(root, library, receptor)[2], dict(library=library, receptor=receptor,
                        validation='FAILED', failed_utc=utc(), error=str(error), traceback=traceback.format_exc()))
            print(f'FAILED {library} {receptor}: {error}', flush=True)
            return True
    return True


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, required=True)
    parser.add_argument('--cores', type=int, default=4)
    parser.add_argument('--max-seconds', type=float, default=3500)
    parser.add_argument('--once', action='store_true')
    args = parser.parse_args()
    assert args.cores >= 2 and args.max_seconds > 0
    root = args.root.resolve()
    signal.signal(signal.SIGTERM, stop)
    signal.signal(signal.SIGINT, stop)
    signal.signal(signal.SIGALRM, stop)
    signal.setitimer(signal.ITIMER_REAL, args.max_seconds)
    checked = set()
    try:
        while True:
            samples = catalog(root)
            pairs = []
            all_groups_complete = True
            for library in sorted({group['library'] for group in samples}):
                groups = [group for group in samples if group['library'] == library]
                try:
                    require_scope(root, library, groups)
                except Excluded as error:
                    print(str(error), flush=True)
                    continue
                for receptor in ('bcr', 'tcr'):
                    pair = (library, receptor)
                    pair_ready = ready(root, groups, receptor)
                    all_groups_complete &= pair_ready
                    final, marker, failure = paths(root, library, receptor)
                    if pair_ready and not failure.exists() and pair not in checked:
                        pairs.append((marker.exists(), library, groups, receptor))
            claimed = False
            # Unpublished outputs precede completed-marker checksum revalidation.
            for _, library, groups, receptor in sorted(pairs, key=lambda pair: (pair[0], pair[1], pair[3])):
                try:
                    claimed = claim(root, library, groups, receptor, args.cores)
                except Excluded as error:
                    print(str(error), flush=True)
                    continue
                if claimed:
                    checked.add((library, receptor))
                    if args.once:
                        return 0
                    break
            if not claimed:
                if args.once or all_groups_complete:
                    return 0
                time.sleep(10)
    except Interrupted as error:
        print(f'Library merge interrupted; unfinished work remains retryable: {error}', flush=True)
        return 0
    finally:
        signal.setitimer(signal.ITIMER_REAL, 0)


if __name__ == '__main__':
    raise SystemExit(main())
