#!/usr/bin/env python3
"""Write the Engblom tonsil FASTA with barcode/UMI headers. No IgBLAST calls.

Exact tag columns: descrsR1 (join key), st_barcode, st_umi.
Sequence column: targetSequences in the authors' complete alignment export.

Run on a verified CPU-only scheduled node with normal priority:
  python3 tagged_fasta.py --submit
Or run the same command without --submit inside an existing CPU-only allocation.

FASTA header example:
  >TON_LR_a000000001_t0 spot_barcode=ATTAATACTACGCGGG umi=CGGCCGGCGATA

Tags are the authors' observed strand-oriented 16/12-nt sequences; no correction,
section suffix, UMI collapsing, productivity filtering or read filtering.
"""
import argparse
from collections import Counter
import csv
import gzip
import hashlib
import json
import os
from pathlib import Path
import shlex
import subprocess
import sys

PROJECT = Path(os.environ['ANALYSIS_ROOT'], 'preprocessing_rad/engblom_public')
ALIGNMENTS = Path(os.environ['ANALYSIS_ROOT'], 'raw_data/engblom_tonsil/vdj/Tonsil_all_alignment_customized_hit_des.tsv.gz')
TAGS = Path(os.environ['ANALYSIS_ROOT'], 'raw_data/engblom_tonsil/vdj/Tonsil-descrsR1-ST-Barcode.tsv.gz')
EXPECTED_INPUT_SHA = {
    'alignments': '4a77c0bf00c109dd3d492032c1cf9f3b4d8e2c6858dce0a1164c73f6a3853d8b',
    'tags': 'e7d713bbda89062863164cde22f915e48cfdda3242916b6eae764f9716dde2ba',
}
ORIGINAL_FASTA_SHA = 'c66f42d43e863ea9f3387204d2543001a29741d498dbaf1f6ee8de102da898e1'


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def sha(path):
    digest = hashlib.sha256()
    with path.open('rb') as stream:
        for block in iter(lambda: stream.read(8 * 1024 * 1024), b''):
            digest.update(block)
    return digest.hexdigest()


def slurm_options():
    options = []
    if os.environ.get('SLURM_ACCOUNT'):
        options.append('--account=' + os.environ['SLURM_ACCOUNT'])
    if os.environ.get('SLURM_PARTITION'):
        options.append('--partition=' + os.environ['SLURM_PARTITION'])
    return options


def main():
    csv.field_size_limit(2**31 - 1)
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--alignments', type=Path, default=ALIGNMENTS)
    parser.add_argument('--tags', type=Path, default=TAGS)
    parser.add_argument('--output', type=Path, default=PROJECT / 'fasta/Tonsil.tagged.fasta')
    parser.add_argument('--submit', action='store_true')
    args = parser.parse_args()
    require(os.getpriority(os.PRIO_PROCESS, 0) == 0, 'Normal process priority NI=0 required')
    if args.submit:
        command = [sys.executable, str(Path(__file__).resolve())]
        command.extend(value for value in sys.argv[1:] if value != '--submit')
        job = subprocess.check_output(
            ['sbatch', '--parsable', '--job-name=engblom_tagged_fasta',
             *slurm_options(), '--ntasks=1',
             '--cpus-per-task=1', '--mem=2G', '--time=00:10:00',
             '--chdir=' + str(PROJECT),
             '--output=' + str(PROJECT / 'igblast/logs/tagged_fasta_%j.log'),
             '--wrap', 'exec ' + ' '.join(shlex.quote(value) for value in command)],
            universal_newlines=True).strip()
        print('Submitted FASTA-only job:', job)
        return
    require(not args.output.exists(), 'Output already exists; choose another --output')
    input_sha = {'alignments': sha(args.alignments), 'tags': sha(args.tags)}
    require(input_sha == EXPECTED_INPUT_SHA, 'Inputs differ from the validated author tables')
    tags = {}
    with gzip.open(str(args.tags), 'rt', newline='') as stream:
        reader = csv.DictReader(stream, delimiter='\t')
        require(reader.fieldnames == ['descrsR1', 'st_barcode', 'st_umi'], 'Unexpected tag columns')
        for row in reader:
            require(None not in row and None not in row.values(), 'Malformed tag row')
            key = row['descrsR1']
            pair = (row['st_barcode'], row['st_umi'])
            require(key and key not in tags, 'Duplicate/empty full-description join key')
            require(len(pair[0]) == 16 and len(pair[1]) == 12
                    and set(''.join(pair)) <= set('ACGT'), 'Invalid barcode/UMI')
            tags[key] = pair
    args.output.parent.mkdir(parents=True, exist_ok=True)
    temporary = args.output.with_name(args.output.name + '.part.' + os.environ['SLURM_JOB_ID'])
    require(not temporary.exists(), 'Staging file already exists')
    canonical_hash, tagged_hash, counts, used = hashlib.sha256(), hashlib.sha256(), Counter(), set()
    with gzip.open(str(args.alignments), 'rt', newline='') as source, temporary.open('wb') as fasta:
        reader = csv.DictReader(source, delimiter='\t')
        required = {'descrsR1', 'targetSequences', 'numberOfTargets', 'chains'}
        require(required <= set(reader.fieldnames), 'Missing alignment-table columns')
        for alignment_row, row in enumerate(reader, 1):
            require(None not in row and None not in row.values(), 'Malformed alignment row')
            description = row['descrsR1']
            require(description in tags, 'Missing exact read-description match')
            barcode, umi = tags[description]
            used.add(description)
            sequences = row['targetSequences'].split(',')
            require(len(sequences) == int(row['numberOfTargets']) > 0, 'Target count differs')
            require(row['chains'].startswith(('IG', 'TR')), 'Unrecognized author chain family')
            family = 'bcr' if row['chains'].startswith('IG') else 'tcr'
            for target_index, sequence in enumerate(sequences):
                sequence = sequence.upper()
                require(sequence and set(sequence) <= set('ACGTRYSWKMBDHVN'), 'Invalid target sequence')
                identifier = 'TON_LR_a%09d_t%d' % (alignment_row, target_index)
                record = ('>%s spot_barcode=%s umi=%s\n%s\n' %
                          (identifier, barcode, umi, sequence)).encode('ascii')
                fasta.write(record)
                tagged_hash.update(record)
                canonical_hash.update(('>' + identifier + '\n' + sequence + '\n').encode('ascii'))
                counts[family] += 1
    require(dict(counts) == {'bcr': 554798, 'tcr': 111902}, 'Read counts differ')
    require(len(used) == len(tags) == sum(counts.values()), 'Read/tag coverage differs')
    require(canonical_hash.hexdigest() == ORIGINAL_FASTA_SHA, 'Original sequences/IDs changed')
    require(sha(temporary) == tagged_hash.hexdigest(), 'Written FASTA checksum differs')
    temporary.replace(args.output)
    receipt = {'status': 'PASS', 'output': str(args.output.resolve()), 'records': sum(counts.values()),
               'records_by_family': dict(counts), 'sha256': tagged_hash.hexdigest(),
               'original_sequence_and_id_stream_sha256': canonical_hash.hexdigest(),
               'alignment_table': str(args.alignments), 'tag_table': str(args.tags),
               'input_sha256': input_sha, 'script_sha256': sha(Path(__file__)),
               'job_id': os.environ['SLURM_JOB_ID'], 'niceness': 0,
               'tag_columns': ['descrsR1', 'st_barcode', 'st_umi'],
               'join': 'Exact full descrsR1, including library and original read description',
               'tags': 'Observed author 16-nt barcode and 12-nt UMI, unchanged',
               'igblast_executed': False}
    Path(str(args.output) + '.verified.json').write_text(json.dumps(receipt, indent=2) + '\n')
    print(json.dumps(receipt, indent=2))


if __name__ == '__main__':
    main()
