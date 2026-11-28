#!/usr/bin/env python3
"""Frozen formats and integrity checks for the unified RAD IgBLAST run."""
import gzip, hashlib, json, os, re, shutil, socket, tempfile, fcntl
from pathlib import Path
from datetime import datetime, timezone

CONTROL_ID = '__UNIFIED_IGBLAST_REFERENCE_CONTROL__'
COMPLEMENT = str.maketrans('ACGTRYSWKMBDHVN', 'TGCAYRSWMKVHDBN')
SOURCE_FIELDS = ['experiment', 'library', 'original_read_id', 'original_header',
 'source_fastq', 'source_file_index', 'source_record_index', 'query_record_index',
 'input_sequence_length', 'parent_read_id', 'raw_alias', 'cell_barcode', 'umi',
 'rad_CB', 'rad_CR', 'rad_UB', 'rad_UR', 'rad_TS', 'segment', 'orientation', 'concatemer_trim']
METADATA_FIELDS = ['sequence_id', *SOURCE_FIELDS]
ANNOTATION_FIELDS = ['raw_annotation_status', 'raw_annotation_reason', 'j_aux_coverage', 'j_aux_missing_alleles']
REQUIRED_AIRR_FIELDS = {'sequence_id','sequence','locus','v_call','d_call','j_call','c_call','productive','complete_vdj','junction_aa'}
COUNT_KEYS = ['output_records','with_v_call','with_j_call','with_c_call','productive',
 'complete_vdj','complete_productive','native_hit','native_no_hit','unannotated_zero_acgt','j_aux_unlisted']

def utc():
    return datetime.now(timezone.utc).isoformat()

def read_json(path):
    return json.loads(Path(path).read_text())

def digest(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as f:
        for block in iter(lambda:f.read(4*1024*1024),b''):h.update(block)
    return h.hexdigest()

def atomic_json(path,obj):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    tmp=path.with_name(path.name+f'.tmp.{os.getpid()}')
    with tmp.open('w') as f:
        json.dump(obj,f,indent=2);f.write('\n');f.flush();os.fsync(f.fileno())
    tmp.replace(path)

def snapshot(path):
    path=Path(path);st=path.stat()
    return dict(path=str(path),size_bytes=st.st_size,mtime_ns=st.st_mtime_ns)

def signature(root,script):
    root=Path(root).resolve();p=root/'manifests/run_config.json';c=read_json(p)
    assert Path(c['root']).resolve()==root,'Configuration root mismatch'
    assert c.get('frozen',True),'Run configuration is not frozen'
    assert isinstance(c['reference_manifest_sha256'],str) and re.fullmatch('[0-9a-f]{64}',c['reference_manifest_sha256'])
    assert c['organism']=='human' and c['domain_system']=='imgt'
    assert int(c['threads_per_search'])>0 and int(c['chunk_records'])>0
    assert int(c['num_alignments_C'])==2,'Common C-alignment setting changed'
    if 'constant_region_search' in c:
        assert c['constant_region_search']=={'bcr':True,'tcr':True}
    if 'command_template' in c:
        for receptor,prefix,kind in [('bcr','IG','Ig'),('tcr','TR','TCR')]:
            expanded=[s.format(reference='__FROZEN_REFERENCE__',query='__QUERY__',output='__OUTPUT__',Ig_or_TCR=kind,IG_or_TR=prefix) for s in c['command_template']]
            assert expanded==command('__FROZEN_REFERENCE__','__QUERY__','__OUTPUT__',receptor,c),'Published command template differs from actual executor'
    actual_script=digest(script);actual_common=digest(__file__);consistency=c.get('consistency',{})
    if c.get('frozen') is True:
        assert {'prepare_chunks.py','annotate_chunk.py','merge_experiment.py','unified_common.py'}<=set(consistency.get('execution_scripts_sha256',{})),'Frozen implementation hash mapping absent'
    if consistency.get('common_sha256'):
        assert actual_common==consistency['common_sha256'],'Common implementation differs from frozen configuration'
    if Path(script).name=='annotate_chunk.py' and consistency.get('script_sha256'):
        assert actual_script==consistency['script_sha256'],'Annotator differs from frozen configuration'
    for name,expected in consistency.get('execution_scripts_sha256',{}).items():
        assert Path(name).name==name,'Implementation hash map must use basenames'
        assert digest(Path(__file__).parent/name)==expected,f'Frozen execution script changed: {name}'
    if c.get('worker_script_sha256'):
        assert digest(Path(__file__).with_name('annotate_chunk.py'))==c['worker_script_sha256'],'Published worker hash differs from implementation'
    if consistency.get('command_template_sha256'):
        for receptor in ('bcr','tcr'):
            assert command_template_sha(c,receptor)==consistency['command_template_sha256'][receptor]
    return c,dict(config_sha256=digest(p),reference_manifest_sha256=c['reference_manifest_sha256'],
                  script_sha256=actual_script,common_sha256=actual_common)

def query_id(experiment,index):
    return f'{experiment}:query{index:012d}'

def chunk_path(root,experiment,index):
    return Path(root)/'chunks'/experiment/f'chunk_{index:06d}.json'

def annotation_status_path(root,experiment,receptor,index):
    return Path(root)/'status/annotation'/experiment/receptor/f'chunk_{index:06d}.json'

def check_signature(saved,current):
    for key,value in current.items():assert saved.get(key)==value,f'Frozen signature mismatch: {key}'

def check_sources(c,experiment):
    inputs=c['experiments'][experiment]['inputs']
    assert inputs and len({str(Path(x['path']).resolve()) for x in inputs})==len(inputs)
    for entry in inputs:
        p=Path(entry['path']);st=p.stat()
        assert p.is_file() and st.st_size==entry['size_bytes'] and st.st_mtime_ns==entry['mtime_ns'],f'Source changed: {p}'
    return inputs

def source_metadata(header,experiment,library,path,file_index,file_record,index,length):
    original=header[1:].rstrip(b'\r\n').decode('utf-8');name=original.split(None,1)[0]
    tags=dict(re.findall(r'(?:^|\s)([A-Za-z][A-Za-z0-9]):[AifZHB]:([^\s]*)',original))
    pipe=dict(re.findall(r'\|(barcode|umi):([^|\s]*)',original))
    suffix=re.search(r'(?:/seg(?P<segment>\d+))?-(?P<orientation>[FR])(?P<trim>-CT)?$',name)
    return dict(sequence_id=query_id(experiment,index),experiment=experiment,library=library,
      original_read_id=name,original_header=original,source_fastq=str(path),source_file_index=file_index,
      source_record_index=file_record,query_record_index=index,input_sequence_length=length,
      parent_read_id=name[:suffix.start()] if suffix else name,raw_alias=re.sub(r'/seg\d+','',name),
      cell_barcode=tags.get('CB',pipe.get('barcode','')),umi=tags.get('UB',pipe.get('umi','')),
      rad_CB=tags.get('CB',''),rad_CR=tags.get('CR',''),rad_UB=tags.get('UB',''),rad_UR=tags.get('UR',''),
      rad_TS=tags.get('TS',''),segment=(suffix.group('segment') or '') if suffix else '',
      orientation=suffix.group('orientation') if suffix else '',concatemer_trim='T' if suffix and suffix.group('trim') else 'F')

def first_sequence(path):
    seq=[]
    with Path(path).open() as f:
        assert next(f).startswith('>')
        for line in f:
            if line.startswith('>'):break
            seq.append(line.strip())
    assert seq
    return ''.join(seq).upper()

def control_sequence(reference,prefix):
    return ''.join(first_sequence(Path(reference)/f'{prefix}_{r}') for r in ('V','D','J','C'))

def auxiliary_j_names(reference):
    names={line.split()[0].replace('|','/') for line in (Path(reference)/'human_gl.aux').read_text().splitlines() if line.strip() and not line.lstrip().startswith('#')}
    assert names
    return names

def j_aux_fields(row,names):
    calls=[x.strip() for x in row['j_call'].split(',') if x.strip()]
    missing=[x for x in calls if x.replace('|','/') not in names]
    return dict(j_aux_coverage='' if not calls else ('F' if missing else 'T'),j_aux_missing_alleles=','.join(missing))

def count_row(row):
    prod=row.get('productive')=='T';complete=row.get('complete_vdj')=='T';status=row.get('raw_annotation_status','')
    return dict(output_records=1,with_v_call=bool(row.get('v_call')),with_j_call=bool(row.get('j_call')),
      with_c_call=bool(row.get('c_call')),productive=prod,complete_vdj=complete,complete_productive=prod and complete,
      native_hit=status=='native_hit',native_no_hit=status=='native_no_hit',
      unannotated_zero_acgt=status=='unannotated_zero_acgt',j_aux_unlisted=bool(row.get('j_aux_missing_alleles')))

def command(reference,query,output,receptor,c):
    assert receptor in ('bcr','tcr');ref=Path(reference);prefix='IG' if receptor=='bcr' else 'TR'
    return [str(ref/'bin/igblastn'),'-query',str(query),'-out',str(output),'-organism',c['organism'],
      '-domain_system',c['domain_system'],'-ig_seqtype','Ig' if receptor=='bcr' else 'TCR',
      '-germline_db_V',str(ref/(prefix+'_V')),'-germline_db_D',str(ref/(prefix+'_D')),
      '-germline_db_J',str(ref/(prefix+'_J')),'-auxiliary_data',str(ref/'human_gl.aux'),
      '-c_region_db',str(ref/(prefix+'_C')),'-num_alignments_C',str(c['num_alignments_C']),
      '-strand','both','-outfmt','19','-num_clonotype','0','-num_threads',str(c['threads_per_search'])]

def command_template_sha(c,receptor):
    return hashlib.sha256(json.dumps(command('__FROZEN_REFERENCE__','__QUERY__','__OUTPUT__',receptor,c),separators=(',',':')).encode()).hexdigest()

def reference_artifacts(manifest):
    if 'artifact_sha256' in manifest:entries=list(manifest['artifact_sha256'].items())
    elif 'files' in manifest:
        fs=manifest['files'];entries=list(fs.items()) if isinstance(fs,dict) else [(x['path'],x['sha256']) for x in fs]
    elif 'artifacts' in manifest:
        fs=manifest['artifacts'];entries=[(n,v['sha256'] if isinstance(v,dict) else v) for n,v in fs.items()] if isinstance(fs,dict) else [(x['path'],x['sha256']) for x in fs]
    else:raise AssertionError('Reference manifest has no recognized artifact hashes')
    assert entries
    for name,expected in entries:
        assert not Path(name).is_absolute() and '..' not in Path(name).parts
        assert re.fullmatch('[0-9a-f]{64}',expected)
    return entries

def verify_reference(path,c,force=False):
    path=Path(path)
    assert digest(path/'manifest.json')==c['reference_manifest_sha256'],'Reference manifest changed'
    artifacts=reference_artifacts(read_json(path/'manifest.json'))
    marker=path/'CACHE_VALIDATION.json'
    cached=read_json(marker) if marker.is_file() and not force else None
    if cached:
        assert cached['reference_manifest_sha256']==c['reference_manifest_sha256']
        for name,_ in artifacts:assert snapshot(path/name)==cached['files'][name],f'Staged reference changed: {name}'
    else:
        for name,expected in artifacts:assert digest(path/name)==expected,f'Reference artifact mismatch: {name}'
    for name in ('bin/igblastn','IG_V','IG_D','IG_J','IG_C','TR_V','TR_D','TR_J','TR_C','human_gl.aux'):
        assert (path/name).is_file(),f'Required shared artifact absent: {name}'
    return artifacts

def stage_reference(root,c):
    override=os.environ.get('IGBLAST_REFERENCE_ROOT')
    if override:
        path=Path(override);verify_reference(path,c);return path
    source=Path(c['reference_dir'])
    if not source.is_absolute():source=Path(root)/source
    assert digest(source/'manifest.json')==c['reference_manifest_sha256']
    scratch=Path(os.environ.get('SLURM_TMPDIR') or os.environ.get('TMPDIR') or '/tmp')
    parent=scratch/('unified_igblast_'+str(os.getuid()));parent.mkdir(parents=True,exist_ok=True)
    target=parent/('reference_'+c['reference_manifest_sha256'])
    with (parent/(target.name+'.lock')).open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        if (target/'CACHE_VALIDATION.json').is_file():verify_reference(target,c)
        else:
            temporary=Path(tempfile.mkdtemp(prefix=target.name+'.tmp.',dir=parent))
            try:
                shutil.copytree(source,temporary,dirs_exist_ok=True)
                artifacts=verify_reference(temporary,c,force=True)
                stamps={}
                for name,_ in artifacts:
                    stamps[name]=snapshot(temporary/name);stamps[name]['path']=str(target/name)
                atomic_json(temporary/'CACHE_VALIDATION.json',dict(reference_manifest_sha256=c['reference_manifest_sha256'],
                  checked_utc=utc(),host=socket.getfqdn(),artifacts_checked=len(artifacts),files=stamps))
                if target.exists():shutil.rmtree(target)
                temporary.replace(target)
            finally:
                if temporary.exists():shutil.rmtree(temporary)
    return target

def read_fasta(path):
    queries={};logical=hashlib.sha256()
    with gzip.open(path,'rb') as f:
        while True:
            header=f.readline()
            if not header:break
            seq=f.readline();assert header.startswith(b'>') and seq.endswith(b'\n')
            name=header[1:].rstrip(b'\r\n').decode('ascii');assert name not in queries
            queries[name]=seq.rstrip(b'\r\n').decode('ascii');logical.update(header);logical.update(seq)
    return queries,logical.hexdigest()

class HashingOutput:
    def __init__(self,raw):self.raw=raw;self.hash=hashlib.sha256();self.size=0
    def write(self,data):
        n=self.raw.write(data);self.hash.update(data[:n]);self.size+=n;return n
    def flush(self):return self.raw.flush()
    def fileno(self):return self.raw.fileno()

class HashingInput:
    def __init__(self,raw):self.raw=raw;self.hash=hashlib.sha256();self.size=0
    def read(self,n=-1):
        data=self.raw.read(n);self.hash.update(data);self.size+=len(data);return data

def checked_output(saved,sig,path,command_sha=None):
    assert saved['state']=='PASS';check_signature(saved,sig)
    if command_sha is not None:assert saved['command_template_sha256']==command_sha
    assert str(path)==saved['output_path'] and Path(path).stat().st_size==saved['output_size_bytes']
    if 'output_mtime_ns' in saved:
        assert Path(path).stat().st_mtime_ns==saved['output_mtime_ns'],f'Completed output timestamp changed: {path}'
    assert digest(path)==saved['output_sha256'],f'Completed output changed: {path}'
