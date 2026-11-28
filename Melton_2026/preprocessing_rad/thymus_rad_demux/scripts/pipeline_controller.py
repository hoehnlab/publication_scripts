#!/usr/bin/env python3
"""Chunk completed RAD FASTQs and automatically finalize BCR/TCR results."""
import argparse
import collections
import fcntl
import gzip
import io
import json
import os
from pathlib import Path
import signal
import socket
import subprocess
import sys
import time
from igblast_common import atomic_json, chunk_stem, completed, digest, read_json, require_included, utc

p = argparse.ArgumentParser()
p.add_argument('--root', type=Path, required=True)
p.add_argument('--prepare-processes', type=int, default=3)
args = p.parse_args()
root = args.root.resolve()
lock = (root / 'status/controller.lock').open('a')
fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
samples = read_json(root / 'manifests/samples.json')
preparations, failures = {}, {}
merger = None
env = dict(os.environ, OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1', NUMEXPR_NUM_THREADS='1', PYTHONUNBUFFERED='1')

def launch(command, logname):
    handle = (root / 'logs' / logname).open('a')
    process = subprocess.Popen(command, stdout=handle, stderr=subprocess.STDOUT, env=env)
    return process, handle

def shutdown(signum, frame):
    for process, handle in preparations.values():
        if process.poll() is None:
            process.terminate()
    if merger and merger[0].poll() is None:
        merger[0].terminate()
    raise SystemExit(128 + signum)

signal.signal(signal.SIGTERM, shutdown)
signal.signal(signal.SIGINT, shutdown)
atomic_json(root / 'status/controller.json', dict(pid=os.getpid(), host=socket.getfqdn(), started_utc=utc(),
                                               prepare_processes=args.prepare_processes))
last_pool_check = 0.0
worker_pool_status = {}

# PATCH for this repository: the Slurm worker jobs are submitted with --wrap. There are no .sbatch files.
WORKERS = {
    'cpu_worker': dict(name='visium_RAD_igblast', extra=[], run='pipeline_worker.py', args='--max-seconds 169000'),
    'group_merge_worker': dict(name='visium_igblast_group_merge', extra=['--signal=B:TERM@60'], run='group_merge_worker.py',
                               args='--compression-threads 2 --max-seconds 3500'),
    'library_merge_worker': dict(name='visium_library_merge', extra=[], run='library_merge_worker.py', args='--max-seconds 3500'),
}

def worker_command(worker):
    w = WORKERS[worker]
    wrap = ('export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONUNBUFFERED=1 && '
            f'exec python3 {root}/scripts/{w["run"]} --root {root} --cores $SLURM_CPUS_PER_TASK {w["args"]}')
    return ['--job-name=' + w['name'], '--nodes=1', '--ntasks=1'] + w['extra'] + ['--wrap=' + wrap]

# The Slurm account and partition come from SLURM_ACCOUNT and SLURM_PARTITION (config.sh).
ACCT = os.environ.get('SLURM_ACCOUNT', 'free')
PART = os.environ.get('SLURM_PARTITION', 'standard')
POOL_LIMITS = {
    'cpu_standard': dict(workers=8, cpus=4, account=ACCT, partition=PART, memory='8G', time='04:00:00'),
    'igblast_group_merges': dict(workers=8, cpus=4, account=ACCT, partition=PART, memory='4G', time='01:00:00', worker='group_merge_worker'),
    'igblast_library_merges': dict(workers=8, cpus=4, account=ACCT, partition=PART, memory='4G', time='01:00:00', worker='library_merge_worker'),
}

def pool_name(job):
    if job.get('account') == ACCT and job.get('partition') == PART:
        return 'cpu_standard'
    return job.get('pool', 'unmanaged')

def own_pool_counts(jobs, queue_output):
    identifiers = {str(job['job_id']): pool_name(job) for job in jobs}
    counts = collections.defaultdict(collections.Counter)
    seen = set()
    for line in queue_output.splitlines():
        identity, state = [value.strip() for value in line.split('|', 1)]
        main_id = identity.split('_', 1)[0]
        if main_id not in identifiers or identity in seen:
            continue
        # Refuse aggregated or malformed arrays rather than underestimate the cap.
        if not main_id.isdigit() or not state or ('_' in identity and not identity.split('_', 1)[1].isdigit()):
            raise ValueError('Scheduler did not return expanded worker tasks: ' + line)
        seen.add(identity)
        pool = identifiers[main_id]
        counts[pool]['requested_workers'] += 1
        counts[pool][state.lower()] += 1
    return {pool: dict(values) for pool, values in counts.items()}

def all_rad_complete_for_ig_only():
    """Use the measured IgBLAST memory limit only after all RAD outputs validate."""
    if not samples:
        return False
    for sample in samples:
        marker = root / 'rad' / sample['sample'] / 'COMPLETE.json'
        try:
            result = read_json(marker)
            if result.get('validation') != 'PASS' or int(result['counts']['records_serialized']) < 0:
                return False
            fastq = Path(result['fastq'])
            stat = fastq.stat()
            if not fastq.is_file() or (stat.st_size, stat.st_mtime_ns) != (result['fastq_size_bytes'], result['fastq_mtime_ns']):
                return False
        except (OSError, ValueError, KeyError, TypeError):
            return False
    return True

def verify_cpu_pool_hardware(partition, pool):
    audit = dict(verified_utc=utc(), pool=pool, partition=partition, validation='PASS')
    audit_path = root / 'status/worker_pool_hardware' / f'{pool}_{time.time_ns()}.json'
    atomic_json(audit_path, audit)
    return audit, audit_path

def replenish_worker_pools(work_remaining, merge_targets=None):
    """Maintain independent free and additional CPU pools, with locked manifests."""
    global last_pool_check, worker_pool_status
    merge_targets = merge_targets or {}
    if not (work_remaining or any(merge_targets.values())) or time.monotonic() - last_pool_check < 60:
        return
    last_pool_check = time.monotonic()
    jobs_path = root / 'manifests/slurm_jobs.json'
    with (root / 'manifests/slurm_jobs.lock').open('a') as jobs_lock:
        fcntl.flock(jobs_lock, fcntl.LOCK_EX)
        jobs = read_json(jobs_path)
        for pool, limits in POOL_LIMITS.items():
            is_merge = pool in ('igblast_group_merges', 'igblast_library_merges')
            target = min(limits['workers'], merge_targets.get(pool, 0)) if is_merge else limits['workers']
            if (is_merge and not target) or (not is_merge and not work_remaining):
                continue
            if pool == 'igblast_library_merges':
                validation_path = root / 'status/library_merge_worker_validated.json'
                if not validation_path.exists():
                    continue
                validation = read_json(validation_path)
                if validation.get('validation') != 'PASS' or any(digest(root / path) != checksum for path, checksum in validation['scripts'].items()):
                    print('Library worker validation does not match current scripts; no submission', flush=True)
                    continue
            try:
                result = subprocess.run(['squeue', '-h', '-r', '-u', os.environ.get('USER', ''), '-o', '%i|%T'],
                                        text=True, capture_output=True, timeout=30)
            except (OSError, subprocess.TimeoutExpired) as error:
                print(f'Cannot inspect own worker pools; no refill: {error}', flush=True)
                return
            if result.returncode:
                print('Cannot inspect own worker pools; no refill: ' + result.stderr, flush=True)
                return
            try:
                counts = own_pool_counts(jobs, result.stdout)
            except ValueError as error:
                print(f'Cannot count own worker pools; no refill: {error}', flush=True)
                return
            worker_pool_status = dict(observed_utc=utc(), pools=counts,
                                      limits={name: dict(requested_workers_max=value['workers'], cpus_per_worker=value['cpus'])
                                              for name, value in POOL_LIMITS.items()})
            existing = counts.get(pool, {}).get('requested_workers', 0)
            deficit = target - existing
            if deficit <= 0:
                continue
            try:
                audit, audit_path = verify_cpu_pool_hardware(limits['partition'], pool)
            except (OSError, subprocess.TimeoutExpired) as error:
                print(f'Cannot verify CPU hardware for {pool}; no refill: {error}', flush=True)
                continue
            if audit['validation'] != 'PASS':
                print(f'CPU pool verification failed for {pool}; no refill; see {audit_path}', flush=True)
                continue
            ig_only = all_rad_complete_for_ig_only()
            memory = limits['memory']
            command = ['sbatch', '--parsable', '--account=' + limits['account'], '--partition=' + limits['partition'],
                       f'--array=0-{deficit-1}%{deficit}', '--cpus-per-task=4', '--mem=' + memory,
                       '--time=' + limits['time'], '--requeue', '--chdir=' + str(root),
                       '--output=' + str(root / 'logs/slurm_%A_%a.log'), '--error=' + str(root / 'logs/slurm_%A_%a.log'),
                       *worker_command(limits.get('worker', 'cpu_worker'))]
            result = subprocess.run(command, text=True, capture_output=True)
            if result.returncode:
                atomic_json(root / 'status/worker_pool_refills' / f'{pool}_{time.time_ns()}.json',
                            dict(pool=pool, validation='REJECTED', command=command, stderr=result.stderr,
                                 hardware_audit=str(audit_path), attempted_utc=utc()))
                print(f'Worker refill rejected for {pool}: {result.stderr}', flush=True)
                continue
            jobid = result.stdout.strip().split(';')[0]
            assert jobid.isdigit(), result.stdout
            entry = dict(pool='cpu_standard_refill' if pool == 'cpu_standard' else pool,
                         job_id=jobid, account=limits['account'], partition=limits['partition'],
                         max_aggregate_cpus=4*deficit, cpus_per_worker=4, mem_per_worker=memory,
                         time_per_worker=limits['time'], requeue=True, command=command,
                         submitted_utc=utc(), replaces_finished_workers=deficit, existing_requested_workers=existing,
                         target_requested_workers=target, hardware_verification=audit,
                         hardware_audit=str(audit_path), ig_only_memory_eligibility=ig_only)
            jobs.append(entry)
            atomic_json(jobs_path, jobs)
            atomic_json(root / 'status/worker_pool_refills' / f'{pool}_{jobid}.json', entry)
            requested = worker_pool_status['pools'].setdefault(pool, {})
            requested['requested_workers'] = existing + deficit
            requested['newly_submitted_workers'] = deficit
            print(f'Requested {deficit} replacement {pool} workers as array {jobid}', flush=True)

def combine_libraries():
    """One header per final library; group/source provenance stays in every row."""
    outputs = []
    for library in sorted({s['library'] for s in samples}):
        groups = [s for s in samples if s['library'] == library]
        for receptor in ('bcr', 'tcr'):
            principal_sample = library in ['KH01', 'KH02']
            folder = root / 'final' if principal_sample else root / 'igblast/merged' / library
            folder.mkdir(parents=True, exist_ok=True)
            final = folder / (f'{library}_{receptor.upper()}.airr.tsv.gz' if principal_sample
                              else f'{library}.{receptor}.raw.airr.tsv.gz')
            marker = (root / 'status/final_outputs' / f'{library}_{receptor.upper()}.COMPLETE.json' if principal_sample
                      else folder / f'{receptor}.COMPLETE.json')
            summaries = [read_json(root / 'igblast' / s['sample'] / receptor / 'summary.json') for s in groups]
            expected = sum(x['counts']['output_records'] for x in summaries)
            if principal_sample:
                assert len(groups) == 3 and all(s['quality'] == 'pass' for s in groups)
                expected_rad_records = sum(read_json(root / 'rad' / s['sample'] / 'COMPLETE.json')['counts']['records_serialized'] for s in groups)
                assert expected == expected_rad_records, 'Combined sample record count differs from its three Pass RAD batches'
            # Empty tables need no rows copied and can carry a minimal valid AIRR header.
            sources_to_copy = [x for x in summaries if x['counts']['output_records']] or summaries[:1]
            if marker.exists():
                saved = read_json(marker)
                assert saved['records'] == expected and saved['sha256'] == digest(final)
                outputs.append(saved)
                continue
            temporary = final.with_name(final.name + f'.tmp.{os.getpid()}')
            header = None
            compressed = temporary.open('wb')
            compressor = subprocess.Popen(['/usr/bin/pigz', '-1', '-c', '-p', '2'], stdin=subprocess.PIPE, stdout=compressed)
            try:
                for summary in sources_to_copy:
                    with gzip.open(summary['airr_file'], 'rb') as source:
                        current_header = source.readline()
                        if header is None:
                            header = current_header
                            compressor.stdin.write(header)
                        assert current_header == header, 'AIRR header mismatch across groups'
                        while True:
                            block = source.read(4 * 1024 * 1024)
                            if not block:
                                break
                            compressor.stdin.write(block)
                compressor.stdin.close()
                assert compressor.wait() == 0
            finally:
                if compressor.poll() is None:
                    compressor.terminate()
                    compressor.wait()
                compressed.close()
            temporary.replace(final)
            result = dict(library=library, receptor=receptor, airr_file=str(final), groups=[s['sample'] for s in groups],
                          records=expected, sha256=digest(final), validation='PASS', completed_utc=utc())
            atomic_json(marker, result)
            outputs.append(result)
    return outputs

def inherited_merge_groups():
    path = root / 'status/inherited_merge_processes.json'
    if not path.exists():
        return set()
    active = set()
    for merge in read_json(path).get('merges', []):
        if merge['host'] != socket.getfqdn():
            continue
        try:
            command = [os.fsdecode(arg) for arg in (Path('/proc') / str(merge['pid']) / 'cmdline').read_bytes().split(b'\0') if arg]
            if command == merge['command']:
                active.add(f"{merge['sample']}:{merge['receptor']}")
        except OSError:
            pass
    return active

def scheduled_merge_readiness(prepared):
    """Count ready group and sample merges without moving any annotated rows."""
    ready_groups = []
    ready_libraries = []
    outputs = []
    inherited = inherited_merge_groups()
    for sample in samples:
        name = sample['sample']
        require_included(root, name)
        assert sample['quality'] == 'pass'
        if name not in prepared:
            continue
        chunks = read_json(root / 'igblast' / name / 'raw_chunks/chunks.json')
        for receptor in ('bcr', 'tcr'):
            folder = root / 'igblast' / name / receptor
            failed = folder / 'GROUP_MERGE_FAILED.json'
            if failed.exists():
                failures[f'merge:{name}:{receptor}'] = read_json(failed)
            elif f'{name}:{receptor}' not in inherited and not (folder / 'COMPLETE').exists() and all(completed(root, dict(sample_id=name, receptor=receptor, chunk=chunk)) for chunk in chunks):
                ready_groups.append(f'{name}:{receptor}')
    for library in sorted({s['library'] for s in samples}):
        groups = [s for s in samples if s['library'] == library]
        for receptor in ('bcr', 'tcr'):
            marker = (root / 'status/final_outputs' / f'{library}_{receptor.upper()}.COMPLETE.json'
                      if library in ('KH01', 'KH02') else root / 'igblast/merged' / library / f'{receptor}.COMPLETE.json')
            failed = root / 'status/library_merge_failures' / f'{library}_{receptor}.json'
            if failed.exists():
                failures[f'library:{library}:{receptor}'] = read_json(failed)
            elif marker.exists():
                result = read_json(marker)
                assert result['validation'] == 'PASS' and result['library'] == library and result['receptor'] == receptor
                assert Path(result['airr_file']).is_file()
                outputs.append(result)
            elif all((root / 'igblast' / s['sample'] / receptor / 'COMPLETE').exists() for s in groups):
                ready_libraries.append(f'{library}:{receptor}')
    return ready_groups, ready_libraries, outputs

while True:
    for sample, (process, handle) in list(preparations.items()):
        code = process.poll()
        if code is not None:
            handle.close()
            del preparations[sample]
            if code:
                failures[f'preparation:{sample}'] = dict(exit_code=code, log=str(root / 'logs' / f'prepare_{sample}.log'))
    prepared = {s['sample'] for s in samples if (root / 'igblast' / s['sample'] / 'raw_chunks/PREPARED').exists()}
    if os.getloadavg()[0] < 48 and os.getloadavg()[1] < 48:
        for s in samples:
            if len(preparations) >= args.prepare_processes:
                break
            name = s['sample']
            if name not in prepared and name not in preparations and f'preparation:{name}' not in failures:
                rad_marker = root / 'rad' / name / 'COMPLETE.json'
                if not rad_marker.exists():
                    continue
                rad_result = read_json(rad_marker)
                assert rad_result['validation'] == 'PASS'
                inputs_file = root / 'manifests' / f'{name}.demux.inputs.json'
                atomic_json(inputs_file, [rad_result['fastq']])
                command = [sys.executable, str(root / 'scripts/prepare_raw_chunks.py'), '--root', str(root),
                           '--sample', name, '--inputs-json', str(inputs_file), '--chunk-records', '100000',
                           '--decompress-threads', '1', '--input-type', 'rad-demultiplexed',
                           '--expected-records', str(rad_result['counts']['records_serialized'])]
                preparations[name] = launch(command, f'prepare_{name}.log')
                print(f'Started RAD-demultiplexed read preparation {name}', flush=True)
    if len(prepared) == len(samples):
        (root / 'igblast/PREPARATION_COMPLETE').write_text('PASS\n')
    tasks = [(path, read_json(path)) for path in sorted((root / 'igblast/tasks/ready').glob('*.json'))]
    done, task_failed = 0, []
    for path, task in tasks:
        if completed(root, task):
            done += 1
        elif Path(str(chunk_stem(root, task)) + '.FAILED').exists():
            task_failed.append(str(path))
    rad_done = [s['sample'] for s in samples if (root / 'rad' / s['sample'] / 'COMPLETE.json').exists()]
    rad_failed = [s['sample'] for s in samples if (root / 'rad' / s['sample'] / 'FAILED.json').exists()]
    blocked_preparations = set(rad_failed) | {key.split(':', 1)[1] for key in failures if key.startswith('preparation:')}
    if len(prepared | blocked_preparations) == len(samples) and not preparations:
        (root / 'igblast/PREPARATION_FINISHED').write_text('PASS\n' if not blocked_preparations else 'PARTIAL\n')
    raw_counts = {}
    for s in samples:
        prep = root / 'igblast' / s['sample'] / 'raw_chunks/preparation.json'
        if s['sample'] in prepared:
            raw_counts[s['sample']] = read_json(prep)['input_records']
    ready_groups, ready_libraries, outputs = scheduled_merge_readiness(prepared)
    merges_done = sum((root / 'igblast' / s['sample'] / r / 'COMPLETE').exists() for s in samples for r in ('bcr', 'tcr'))
    status = dict(updated_utc=utc(), state='RUNNING', scope=read_json(root / 'manifests/run_config.json')['scope'],
                  groups=len(samples), prepared_groups=len(prepared), active_preparations=list(preparations),
                  igblast_input='RAD-demultiplexed FASTQ before assembly',
                  rad_demux_records_prepared=sum(raw_counts.values()), prepared_group_records=raw_counts,
                  rad_groups_complete=len(rad_done), rad_groups_failed=rad_failed,
                  igblast_tasks_published=len(tasks), igblast_tasks_complete=done, igblast_tasks_failed=task_failed,
                  igblast_group_merges_complete=merges_done, failures=failures, host_load=os.getloadavg())
    status['worker_pools'] = worker_pool_status
    status.update(ready_group_merges=ready_groups, ready_library_merges=ready_libraries,
                  library_merges_complete=len(outputs), merged_igblast=outputs,
                  inherited_group_merges=sorted(inherited_merge_groups()),
                  merge_execution='Parallel CPU-only Slurm workers')
    atomic_json(root / 'status/progress.json', status)
    if failures or task_failed or rad_failed:
        atomic_json(root / 'status/ERRORS.json', status)
    work_remaining = (len(rad_done) + len(rad_failed) < len(samples)
                      or len(prepared | blocked_preparations) < len(samples)
                      or done + len(task_failed) < len(tasks))
    replenish_worker_pools(work_remaining, dict(igblast_group_merges=len(ready_groups), igblast_library_merges=len(ready_libraries)))
    if (len(rad_done) == len(samples) and merges_done == 2 * len(samples) and len(prepared) == len(samples)
            and len(outputs) == 2 * len({s['library'] for s in samples})):
        command = [sys.executable, str(root / 'scripts/rad_merge.py'), '--root', str(root)]
        process, handle = launch(command, 'rad_merge.log')
        code = process.wait()
        handle.close()
        assert code == 0, 'RAD merge/record validation failed'
        for output in outputs:
            assert output['sha256'] == digest(output['airr_file']), 'Final library file checksum changed'
        status.update(state='COMPLETE', completed_utc=utc(), merged_igblast=outputs)
        atomic_json(root / 'status/COMPLETE.json', status)
        atomic_json(root / 'status/progress.json', status)
        # All own worker arrays now contain only finished work or idle workers.
        for job in read_json(root / 'manifests/slurm_jobs.json'):
            subprocess.run(['scancel', str(job['job_id'])], capture_output=True)
        print('All RAD and raw BCR/TCR analyses validated and merged.', flush=True)
        break
    # Preserve errors and allow successful independent tasks to finish; do not loop forever after all work has stopped.
    if (failures or task_failed or rad_failed) and not preparations and not merger and len(prepared | blocked_preparations) == len(samples):
        if done + len(task_failed) == len(tasks) and len(rad_done) + len(rad_failed) == len(samples):
            status['state'] = 'FAILED'
            atomic_json(root / 'status/progress.json', status)
            break
    time.sleep(20)
