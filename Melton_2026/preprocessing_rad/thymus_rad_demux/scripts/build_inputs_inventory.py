#!/usr/bin/env python3
"""Make manifests/inputs_inventory.json for configure_run.py from a folder of ONT RAGE-seq FASTQs.

configure_run.py reads this file. The original inventory was made by hand and is not in the
code archive, so this script rebuilds the part that configure_run.py uses.

Expected layout under --ont-dir (the same as the delivered Nanopore run folders):
  .../KH_Rage-Pool1_<batch>/<run folder>/fastq_pass/barcodeNN/*.fastq.gz
  .../KH_Rage-Pool1_<batch>/<run folder>/fastq_pass/unclassified/*.fastq.gz
Only fastq_pass files are listed (configure_run.py ignores fail reads).
"""
import argparse, json, os, sys
from datetime import datetime, timezone
from pathlib import Path

p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
p.add_argument('--root', type=Path, required=True, help='run folder (preprocessing_rad/thymus_rad_demux)')
p.add_argument('--ont-dir', type=Path, default=Path(os.environ.get('ANALYSIS_ROOT', '.'), 'raw_data/ont_visium_fastq'))
args = p.parse_args()
ont = args.ont_dir.resolve()
if not ont.is_dir():
    sys.exit('ONT FASTQ folder not found: %s (set RAW_DATA_DIR in config.sh)' % ont)

records = []
for dirpath, dirnames, filenames in os.walk(ont):
    parts = Path(dirpath).parts
    if 'fastq_pass' not in parts:
        continue
    batch = next((x for x in parts if x.startswith('KH_Rage-Pool1_')), None)
    if batch is None:
        continue
    barcode = parts[-1]
    for name in sorted(filenames):
        if not name.endswith(('.fastq.gz', '.fq.gz')):
            continue
        path = Path(dirpath, name)
        records.append(dict(path=str(path), data_kind='nanopore_rage', quality_category='pass',
                            nanopore_barcode=barcode, batch=batch, bytes=path.stat().st_size))
records.sort(key=lambda r: r['path'])
if not records:
    sys.exit('No fastq_pass FASTQ files found under %s' % ont)
out = args.root / 'manifests/inputs_inventory.json'
out.parent.mkdir(parents=True, exist_ok=True)
out.write_text(json.dumps(dict(schema_version=1, created_at=datetime.now(timezone.utc).isoformat(),
                               source_root=str(ont), records=records), indent=2) + '\n')
print('wrote %s: %d pass FASTQ files, %d bytes' % (out, len(records), sum(r['bytes'] for r in records)))
