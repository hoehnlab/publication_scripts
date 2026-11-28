#!/usr/bin/env python3
"""A bounded worker shared by CPU-only Slurm arrays and short local pilots."""
import argparse
import json
import os
from pathlib import Path
import signal
import socket
import subprocess
import sys
import time
from igblast_common import completed, chunk_stem

p = argparse.ArgumentParser()
p.add_argument('--root', type=Path, required=True)
p.add_argument('--cores', type=int, default=4)
p.add_argument('--max-tasks', type=int, default=0)
p.add_argument('--max-seconds', type=int, default=0)
p.add_argument('--shared-host', action='store_true')
p.add_argument('--small-rad-max-bytes', type=int, default=0)
args = p.parse_args()
root = args.root.resolve()
worker_id = f'{socket.gethostname().split(".")[0]}_{os.environ.get("SLURM_JOB_ID", "local")}_{os.getpid()}'
env = os.environ.copy()
env.update(OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1', NUMEXPR_NUM_THREADS='1', OMP_WAIT_POLICY='PASSIVE', PYTHONUNBUFFERED='1')
started = time.monotonic()
count = 0
halt = False
child = None

def stop(signum, frame):
    global halt
    halt = True
    if child and child.poll() is None:
        child.send_signal(signum)

signal.signal(signal.SIGTERM, stop)
signal.signal(signal.SIGINT, stop)

def run(command):
    global child, halt
    remaining = args.max_seconds - (time.monotonic() - started) if args.max_seconds else None
    if remaining is not None and remaining <= 0:
        halt = True
        return 143
    child = subprocess.Popen(command, env=env)
    try:
        rc = child.wait(timeout=remaining)
    except subprocess.TimeoutExpired:
        halt = True
        child.send_signal(signal.SIGTERM)
        try:
            rc = child.wait(timeout=20)
        except subprocess.TimeoutExpired:
            child.kill()
            rc = child.wait()
    child = None
    if rc:
        print(f'{worker_id}: child failed rc={rc}: {command}', flush=True)
        # Other work can still succeed; precise task failure markers retain evidence.
    return rc

while not halt:
    if args.max_tasks and count >= args.max_tasks:
        break
    if args.max_seconds and time.monotonic() - started >= args.max_seconds:
        break
    if (root / 'status/COMPLETE.json').exists():
        break
    if args.shared_host and (os.getloadavg()[0] > 48 or os.getloadavg()[1] > 48):
        time.sleep(10)
        continue
    samples = json.loads((root / 'manifests/samples.json').read_text())
    rad_remaining = [s for s in samples if not (root / 'rad' / s['sample'] / 'COMPLETE.json').exists()
                     and not (root / 'rad' / s['sample'] / 'FAILED.json').exists()]
    if args.small_rad_max_bytes:
        rad_remaining = [s for s in rad_remaining if s['compressed_bytes'] <= args.small_rad_max_bytes]
    if rad_remaining:
        command = [sys.executable, str(root / 'scripts/rad_worker.py'), '--root', str(root), '--cores', str(args.cores), '--once']
        if args.small_rad_max_bytes:
            command += ['--max-input-bytes', str(args.small_rad_max_bytes)]
        rc = run(command)
        if halt or (args.max_seconds and time.monotonic() - started >= args.max_seconds):
            break
        # Also consume igBLAST tasks while RAD tasks are locked by other workers.
    ready = list((root / 'igblast/tasks/ready').glob('*.json'))
    unfinished = False
    for task_path in ready:
        task = json.loads(task_path.read_text())
        # Task naming is durable; complete filenames match ready task identity.
        if not completed(root, task) and not Path(str(chunk_stem(root, task)) + '.FAILED').exists():
            unfinished = True
            break
    if unfinished:
        run([sys.executable, str(root / 'scripts/igblast_worker.py'), '--root', str(root), '--threads', str(args.cores),
             '--worker-id', worker_id, '--once', '--max-tasks', '1'])
        count += 1
        time.sleep(1)
    elif ((root / 'igblast/PREPARATION_COMPLETE').exists() or (root / 'igblast/PREPARATION_FINISHED').exists()) and not rad_remaining:
        break
    else:
        time.sleep(5)
print(f'{worker_id}: stopped after {count} igBLAST tasks; elapsed {time.monotonic()-started:.1f}s', flush=True)
