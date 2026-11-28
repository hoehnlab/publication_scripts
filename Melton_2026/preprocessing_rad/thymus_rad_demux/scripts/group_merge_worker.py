#!/usr/bin/env python3
"""Claim independent ready group merges and run the validated merger."""
import argparse
import fcntl
import os
from pathlib import Path
import signal
import socket
import subprocess
import sys
import time
from igblast_common import atomic_json, completed, digest, excluded, read_json, require_included, utc

DEFAULT_ROOT = os.path.join(os.environ['ANALYSIS_ROOT'], 'preprocessing_rad/thymus_rad_demux')


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, default=Path(DEFAULT_ROOT))
    parser.add_argument('--cores', type=int, default=4)
    parser.add_argument('--compression-threads', type=int, default=2)
    parser.add_argument('--max-seconds', type=float, default=3500)
    parser.add_argument('--poll-seconds', type=float, default=10)
    parser.add_argument('--worker-id')
    parser.add_argument('--once', action='store_true')
    args = parser.parse_args()
    if args.cores < 2 or not 1 <= args.compression_threads < args.cores:
        parser.error('Reserve one CPU for Python; compression threads must be between 1 and cores-1')
    if args.max_seconds <= 0 or args.poll_seconds <= 0:
        parser.error('max-seconds and poll-seconds must be positive')
    return args


def probe_merge_lock(folder):
    """The existing merger owns this lock; only probe, never hold it for the child."""
    with (folder / 'merge.lock').open('a') as handle:
        try:
            fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            return False
        fcntl.flock(handle, fcntl.LOCK_UN)
        return True


def group_ready(root, name, receptor, chunks):
    require_included(root, name)
    folder = root / 'igblast' / name / receptor
    return (not (folder / 'COMPLETE').exists()
            and not (folder / 'GROUP_MERGE_FAILED.json').exists()
            and all(completed(root, dict(sample_id=name, receptor=receptor, chunk=chunk)) for chunk in chunks))


def claim_group(root):
    """Return a held claim, or a snapshot explaining why none is available."""
    samples = [s for s in read_json(root / 'manifests/samples.json')
               if s.get('quality') == 'pass' and not excluded(root, s['sample'])]
    snapshot = dict(groups=len(samples) * 2, complete=0, failed=[], locked=[], all_annotations_complete=bool(samples))
    for sample in samples:
        name = sample['sample']
        require_included(root, name)
        preparation = root / 'igblast' / name / 'raw_chunks'
        if not (preparation / 'PREPARED').exists():
            snapshot['all_annotations_complete'] = False
            continue
        assert (preparation / 'PREPARED').read_text().strip() == 'PASS'
        chunks = read_json(preparation / 'chunks.json')
        for receptor in ('bcr', 'tcr'):
            folder = root / 'igblast' / name / receptor
            key = name + ':' + receptor
            if (folder / 'COMPLETE').exists():
                assert (folder / 'COMPLETE').read_text().strip() == 'PASS'
                snapshot['complete'] += 1
                continue
            if (folder / 'GROUP_MERGE_FAILED.json').exists():
                snapshot['failed'].append(key)
                continue
            if not group_ready(root, name, receptor, chunks):
                snapshot['all_annotations_complete'] = False
                continue
            require_included(root, name)
            folder.mkdir(parents=True, exist_ok=True)
            handle = (folder / 'group_worker.lock').open('a')
            try:
                fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
            except BlockingIOError:
                handle.close()
                snapshot['locked'].append(key)
                continue
            try:
                require_included(root, name)
                if not group_ready(root, name, receptor, chunks):
                    handle.close()
                    continue
                if not probe_merge_lock(folder):
                    handle.close()
                    snapshot['locked'].append(key)
                    continue
                return (name, receptor, handle), snapshot
            except BaseException:
                handle.close()
                raise
    return None, snapshot


def stop_child(child):
    if child.poll() is not None:
        return
    try:
        os.killpg(child.pid, signal.SIGTERM)
    except ProcessLookupError:
        return
    try:
        child.wait(timeout=10)
    except subprocess.TimeoutExpired:
        try:
            os.killpg(child.pid, signal.SIGKILL)
        except ProcessLookupError:
            pass
        child.wait()


def main(args):
    root = args.root.resolve()
    host = socket.getfqdn()
    worker_id = args.worker_id or f"{os.environ.get('SLURM_JOB_ID', host)}_{os.environ.get('SLURM_ARRAY_TASK_ID', 'local')}_{os.getpid()}"
    assert worker_id and all(c.isalnum() or c in '._-' for c in worker_id), 'Unsafe worker id'
    status_file = root / 'status/group_merge_workers' / (worker_id + '.json')
    started = time.monotonic()
    deadline = started + args.max_seconds
    stopping = []
    child = None
    state = dict(worker_id=worker_id, execution_host=host, pid=os.getpid(),
                 slurm_job_id=os.environ.get('SLURM_JOB_ID'), slurm_array_job_id=os.environ.get('SLURM_ARRAY_JOB_ID'),
                 slurm_array_task_id=os.environ.get('SLURM_ARRAY_TASK_ID'), slurm_cpus_per_task=os.environ.get('SLURM_CPUS_PER_TASK'),
                 cores=args.cores, compression_threads=args.compression_threads, max_seconds=args.max_seconds,
                 started_utc=utc(), script_sha256=digest(__file__), completed_groups=0, failed_groups=0)

    def publish(stage, **values):
        state.update(state=stage, updated_utc=utc(), elapsed_seconds=time.monotonic() - started, **values)
        atomic_json(status_file, state)

    def on_signal(signum, frame):
        stopping.append(signum)
        if child and child.poll() is None:
            try:
                os.killpg(child.pid, signal.SIGTERM)
            except ProcessLookupError:
                pass

    signal.signal(signal.SIGTERM, on_signal)
    signal.signal(signal.SIGINT, on_signal)
    publish('STARTING')
    try:
        while not stopping and time.monotonic() < deadline:
            claim, snapshot = claim_group(root)
            if claim is None:
                publish('IDLE', snapshot=snapshot, active_group=None)
                if snapshot['complete'] == snapshot['groups']:
                    publish('COMPLETE', exit_reason='All Pass group merges complete')
                    return 0
                if snapshot['all_annotations_complete']:
                    if snapshot['failed']:
                        publish('FAILED', exit_reason='Remaining group merges have failure markers')
                        return 1
                    if snapshot['locked']:
                        publish('COMPLETE', exit_reason='All remaining ready group merges claimed by other workers')
                        return 0
                if args.once:
                    publish('COMPLETE', exit_reason='No unlocked eligible group')
                    return 0
                until = min(deadline, time.monotonic() + args.poll_seconds)
                while not stopping and time.monotonic() < until:
                    time.sleep(min(0.5, max(0, until - time.monotonic())))
                continue
            name, receptor, handle = claim
            folder = root / 'igblast' / name / receptor
            attempt_id = f'{worker_id}_{time.time_ns()}'
            audit_file = root / 'status/group_merge_audits' / (attempt_id + '.json')
            log_file = root / 'logs' / f'group_merge_{name}_{receptor}_{attempt_id}.log'
            command = [sys.executable, str(root / 'scripts/igblast_merge.py'), '--root', str(root),
                       '--sample', name, '--receptor', receptor, '--threads', str(args.compression_threads)]
            audit = dict(worker_id=worker_id, execution_host=host, slurm_job_id=os.environ.get('SLURM_JOB_ID'),
                         sample_id=name, receptor=receptor, command=command, started_utc=utc(), log=str(log_file), state='RUNNING')
            try:
                require_included(root, name)
                # A final probe avoids overlapping with a legacy controller merger.
                if not probe_merge_lock(folder):
                    continue
                atomic_json(audit_file, audit)
                log_file.parent.mkdir(parents=True, exist_ok=True)
                with log_file.open('a') as log:
                    child = subprocess.Popen(command, stdout=log, stderr=subprocess.STDOUT,
                                             start_new_session=True,
                                             env=dict(os.environ, OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1',
                                                      NUMEXPR_NUM_THREADS='1', PYTHONUNBUFFERED='1'))
                    publish('MERGING', active_group=name + ':' + receptor, child_pid=child.pid, log=str(log_file))
                    interrupted = False
                    while child.poll() is None:
                        if stopping or time.monotonic() >= deadline or excluded(root, name):
                            interrupted = True
                            stop_child(child)
                            break
                        publish('MERGING')
                        time.sleep(1)
                    code = child.wait()
                child = None
                interrupted = interrupted or bool(stopping) or time.monotonic() >= deadline or excluded(root, name) or code < 0
                audit.update(exit_code=code, finished_utc=utc())
                if interrupted:
                    audit['state'] = 'INTERRUPTED_RESUMABLE'
                elif code:
                    # A legacy merger may claim merge.lock after our probe.
                    with log_file.open('rb') as log:
                        log.seek(max(0, log_file.stat().st_size - 8192))
                        lock_race = b'BlockingIOError: [Errno 11]' in log.read()
                    if lock_race or not probe_merge_lock(folder):
                        audit['state'] = 'LOCK_CONTENTION_RESUMABLE'
                    else:
                        audit['state'] = 'FAILED'
                        require_included(root, name)
                        atomic_json(folder / 'GROUP_MERGE_FAILED.json', audit)
                        state['failed_groups'] += 1
                else:
                    require_included(root, name)
                    assert (folder / 'COMPLETE').read_text().strip() == 'PASS'
                    summary = read_json(folder / 'summary.json')
                    assert summary['validation'] == 'PASS' and summary['all_input_ids_and_sequences_preserved']
                    audit.update(state='COMPLETE', output_records=summary['counts']['output_records'],
                                 summary=str(folder / 'summary.json'), airr_sha256=summary['airr_sha256'])
                    state['completed_groups'] += 1
                atomic_json(audit_file, audit)
                publish('IDLE', active_group=None, child_pid=None)
            finally:
                if child is not None:
                    stop_child(child)
                    child = None
                handle.close()
            if audit['state'] == 'INTERRUPTED_RESUMABLE':
                publish('INTERRUPTED_RESUMABLE', active_group=None,
                        exit_reason='Signal' if stopping else 'Lifetime or child interruption',
                        signal=stopping[-1] if stopping else None)
                return 128 + stopping[-1] if stopping else 0
            if args.once:
                publish('COMPLETE' if not state['failed_groups'] else 'FAILED', exit_reason='One group attempt finished')
                return 1 if state['failed_groups'] else 0
        publish('INTERRUPTED_RESUMABLE', active_group=None, exit_reason='Signal' if stopping else 'Lifetime reached', signal=stopping[-1] if stopping else None)
        return 128 + stopping[-1] if stopping else 0
    except BaseException as error:
        publish('FAILED', error=repr(error))
        raise
    finally:
        if child is not None:
            stop_child(child)


if __name__ == '__main__':
    sys.exit(main(parse_args()))
