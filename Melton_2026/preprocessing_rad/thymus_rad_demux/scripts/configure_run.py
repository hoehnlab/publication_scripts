#!/usr/bin/env python3
"""Freeze selected raw inputs without copying or changing source reads."""
import argparse
import collections
import json
import pathlib

p = argparse.ArgumentParser()
p.add_argument('--root', type=pathlib.Path, required=True)
p.add_argument('--scope', choices=['pass', 'assigned-pass'], default='pass')
args = p.parse_args()
root = args.root.resolve()
inventory = json.loads((root / 'manifests/inputs_inventory.json').read_text())
groups = collections.defaultdict(list)
for record in inventory['records']:
    if record['data_kind'] != 'nanopore_rage':
        continue
    if record['quality_category'] != 'pass':
        continue
    if args.scope == 'assigned-pass' and record['nanopore_barcode'] not in ['barcode12', 'barcode14']:
        continue
    library = {'barcode12': 'KH01', 'barcode14': 'KH02', 'unclassified': 'unclassified_pool'}.get(record['nanopore_barcode'], 'unexpected_barcodes_pool')
    batch = record['batch'].removeprefix('KH_Rage-Pool1_')
    groups[(library, batch, record['quality_category'])].append(record)

layout = root / 'software/visium_umi12_read_layout.csv'
layout.parent.mkdir(parents=True, exist_ok=True)
layout.write_text('Read Layout,,,,,\nid,seq,expected_length,type,class,whitelist\nforw_primer,CTACACGACGCTCTTCCGATCT,,static,,\nbarcode,,16,variable,barcode,10x_Vis_V1\numi,,12,variable,umi,\npoly_t,,,static,poly_t,\nread,,,variable,read,\nrev_primer,ACTCTGCGTTGATACCACTGCTT,,static,,\n')
samples = []
for (library, batch, quality), records in sorted(groups.items()):
    sample = f'{library}__{batch}__{quality}'
    inputs_json = root / 'manifests' / f'{sample}.inputs.json'
    records.sort(key=lambda r: r['path'])
    inputs_json.write_text(json.dumps([r['path'] for r in records], indent=2) + '\n')
    input_directory = root / 'inputs' / sample
    input_directory.mkdir(parents=True, exist_ok=True)
    for i, record in enumerate(records):
        target = input_directory / f'{i:05d}_{pathlib.Path(record["path"]).name}'
        if target.is_symlink():
            assert target.readlink() == pathlib.Path(record['path'])
        else:
            target.symlink_to(record['path'])
    samples.append(dict(sample=sample, library=library, batch=batch, quality=quality,
                        nanopore_barcodes=sorted({r['nanopore_barcode'] for r in records}),
                        inputs_json=str(inputs_json), input_directory=str(input_directory),
                        layout=str(layout), global_kit='10x_Vis_V1', custom_whitelist=None,
                        output_directory=str(root / 'rad' / sample),
                        raw_file_count=len(records), compressed_bytes=sum(r['bytes'] for r in records)))
# First supply chunks from both principal libraries, then run remaining groups.
samples.sort(key=lambda s: (s['library'] not in ['KH01', 'KH02'], s['quality'] != 'pass', s['batch'] != '110ng', s['library'], s['batch']))
(root / 'manifests/samples.json').write_text(json.dumps(samples, indent=2) + '\n')
(root / 'manifests/run_config.json').write_text(json.dumps(dict(scope=args.scope, chunk_records=100000,
    organism='human', rad_branch='dev', rad_commit='1d1cdad8ec56d0fc0351793b239e22b233c7371e',
    rad_spatial_barcode_nt=16, rad_umi_nt=12, rad_catalog='10x_Vis_V1',
    library_mapping=dict(barcode12='KH01', barcode14='KH02'),
    tissue_mapping='Unproven; retain original KH01/KH02 library labels and full Visium catalog.',
    raw_reads='RAD-demultiplexed FASTQ reads directly before assembly or consensus; per user clarification.',
    igblast_input='RAD-demultiplexed FASTQ reads directly before any assembly or consensus',
    libraries=sorted({s['library'] for s in samples}), groups=len(samples),
    nanopore_files=sum(s['raw_file_count'] for s in samples),
    nanopore_compressed_bytes=sum(s['compressed_bytes'] for s in samples)), indent=2) + '\n')
print(json.dumps(dict(groups=len(samples), files=sum(s['raw_file_count'] for s in samples), bytes=sum(s['compressed_bytes'] for s in samples))))
