#!/usr/bin/env python3
"""Freeze the verified 16-file input scope and the common annotation recipe."""
import argparse, csv, hashlib, json, os, shutil
from datetime import datetime, timezone
from pathlib import Path

DEFAULT_ROOT = Path(os.environ['ANALYSIS_ROOT'], 'preprocessing_rad/igblast_unified')
INVENTORY = Path(os.environ['ANALYSIS_ROOT'], 'preprocessing_rad/igblast_unified/inputs_RAD_FASTQ_paths.tsv')
EXPECTED = {'kh01':12719685,'kh02':16293665}
# Experiments run for the paper. Set IGBLAST_EXPERIMENTS to change the list.
EXPECTED_FILES = {'kh01':3,'kh02':3}
SELECTED = [x.strip() for x in os.environ.get('IGBLAST_EXPERIMENTS','kh01,kh02').split(',') if x.strip()]
EXPECTED = {k:v for k,v in EXPECTED.items() if k in SELECTED}

def sha(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as f:
        for block in iter(lambda:f.read(1024*1024),b''):h.update(block)
    return h.hexdigest()

def atomic_json(path,value):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    temporary=path.with_name(path.name+'.tmp.'+str(os.getpid()))
    temporary.write_text(json.dumps(value,indent=2,sort_keys=True)+'\n')
    temporary.replace(path)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--root',type=Path,default=DEFAULT_ROOT)
    p.add_argument('--freeze',action='store_true')
    args=p.parse_args();root=args.root.resolve()
    target=root/'manifests/run_config.json'
    if target.exists() and json.loads(target.read_text()).get('frozen'):
        print('Run is already frozen:',target);return
    experiments={key:{'label':key.upper(),'expected_records':EXPECTED[key],'inputs':[]} for key in EXPECTED}
    with INVENTORY.open() as f:
        inventory=list(csv.DictReader(f,delimiter='\t'))
    inventory=[row for row in inventory if row['dataset'].lower() in EXPECTED]
    assert len(inventory)==sum(EXPECTED_FILES[k] for k in EXPECTED),'Unexpected number of RAD FASTQ files for the selected experiments'
    for item in inventory:
        slug=item['dataset'].lower();path=Path(item['rad_fastq']).resolve(strict=True)
        library=item['batch_or_library'];stat=path.stat()
        assert stat.st_size==int(item['compressed_bytes']) and stat.st_size>0
        if slug.startswith('kh'):
            evidence=path.parent/'COMPLETE.json';d=json.loads(evidence.read_text())
            assert d['validation']=='PASS'
            records=d['counts']['records_serialized'];compressed_sha=d['fastq_sha256']
        experiments[slug]['inputs'].append(dict(path=str(path),library=library,size_bytes=stat.st_size,mtime_ns=stat.st_mtime_ns,
            expected_records=int(records),expected_gzip_sha256=compressed_sha,source_validation=str(evidence),source_validation_sha256=sha(evidence)))
    assert all(sum(i['expected_records'] for i in v['inputs'])==v['expected_records'] for v in experiments.values())
    reference=root/'software/Homo_sapiens_imgt'
    manifest=reference/'manifest.json'
    if args.freeze:
        assert manifest.is_file(),'Reference build is not complete'
        markers=[reference/'COMPLETE',reference/'REFERENCE_COMPLETE.json',reference/'COMPLETE.json']
        assert any(m.exists() for m in markers),'Reference completion marker missing'
        assert not list((root/'status/annotation').glob('**/chunk_*.json')),'Cannot change config after annotation starts'
    config=dict(schema_version=1,root=str(root),frozen=args.freeze,created_utc=datetime.now(timezone.utc).isoformat(),
        input_scope='All records from the selected RAD-demultiplexed FASTQs; KH Pass only. No complete-pair, tissue, length, productivity, receptor-hit, UMI or consensus filter.',
        reference_choice='User selected fresh complete human IMGT official-source germlines plus unmodified patched NCBI annotations on 2026-11-03.',
        reference_dir=str(reference),reference_manifest_sha256=sha(manifest) if manifest.exists() else None,
        chunk_records=100000,threads_per_search=1,num_alignments_C=2,organism='human',domain_system='imgt',
        receptors=['bcr','tcr'],constant_region_search={'bcr':True,'tcr':True},
        command_template=['{reference}/bin/igblastn','-query','{query}','-out','{output}','-organism','human','-domain_system','imgt',
            '-ig_seqtype','{Ig_or_TCR}','-germline_db_V','{reference}/{IG_or_TR}_V','-germline_db_D','{reference}/{IG_or_TR}_D',
            '-germline_db_J','{reference}/{IG_or_TR}_J','-auxiliary_data','{reference}/human_gl.aux','-c_region_db','{reference}/{IG_or_TR}_C',
            '-num_alignments_C','2','-strand','both','-outfmt','19','-num_clonotype','0','-num_threads','1'],
        experiments=experiments,total_input_records=sum(v['expected_records'] for v in experiments.values()),
        total_annotation_records=2*sum(v['expected_records'] for v in experiments.values()),
        resources=dict(cpus_per_worker=4,searches_per_worker=4,memory_per_worker='16G',worker_time='02:00:00'),
        expected_outputs=[str(root/key/(rec+'.tsv.gz')) for key in experiments for rec in ['bcr','tcr']])
    assert config['total_input_records']==sum(EXPECTED.values())
    if args.freeze:
        from unified_common import command_template_sha
        modules=['prepare_chunks.py','annotate_chunk.py','merge_experiment.py','unified_common.py']
        config['consistency']=dict(execution_scripts_sha256={name:sha(root/'scripts'/name) for name in modules},
            script_sha256=sha(root/'scripts/annotate_chunk.py'),common_sha256=sha(root/'scripts/unified_common.py'),
            command_template_sha256={rec:command_template_sha(config,rec) for rec in ['bcr','tcr']})
        config['worker_script_sha256']=config['consistency']['script_sha256']
        config['command_template_sha256']=config['consistency']['command_template_sha256']
    atomic_json(target,config)
    shutil.copyfile(INVENTORY,root/'manifests/source_RAD_FASTQ_paths.tsv')
    if args.freeze:
        (root/'manifests/run_config.sha256').write_text(sha(target)+'  run_config.json\n')
    print(json.dumps({'config':str(target),'frozen':args.freeze,'files':len(inventory),'expected_records_per_receptor':config['total_input_records']},indent=2))

if __name__=='__main__':main()
