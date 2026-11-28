#!/usr/bin/env python3
"""Validate and merge ordered chunk rows into one experiment/receptor AIRR table."""
import argparse,fcntl,gzip,hashlib,os,signal,socket,time,traceback
from collections import Counter
from pathlib import Path
from unified_common import (COUNT_KEYS,HashingInput,HashingOutput,annotation_status_path,atomic_json,
 check_signature,check_sources,checked_output,command_template_sha,digest,query_id,read_json,signature,utc)

def interrupted(signum,frame):
    raise InterruptedError(f'Merge interrupted by signal {signum}')

def main(root,experiment,receptor):
    root=Path(root).resolve();c,sig=signature(root,__file__);assert experiment in c['experiments']
    expected=int(c['experiments'][experiment]['expected_records']);check_sources(c,experiment)
    _,prep_sig=signature(root,Path(__file__).with_name('prepare_chunks.py'))
    _,worker_sig=signature(root,Path(__file__).with_name('annotate_chunk.py'))
    prep=read_json(root/'status/preparation'/f'{experiment}.json')
    check_signature(prep,prep_sig);assert prep['state']=='PASS' and prep['records']==expected
    chunk_files=sorted((root/'chunks'/experiment).glob('chunk_*.json'))
    assert len(chunk_files)==prep['chunks']
    output=root/experiment/(receptor+'.tsv.gz');output.parent.mkdir(parents=True,exist_ok=True)
    status_path=root/'status/final'/f'{experiment}_{receptor}.json'
    with (output.parent/(receptor+'.merge.lock')).open('a') as lock:
        try:fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        except BlockingIOError:print('Merge already held by another process',flush=True);return
        previous=None
        if status_path.exists():
            old=read_json(status_path);check_signature(old,sig)
            previous=old
            if old['state']=='PASS':
                try:checked_output(old,sig,output)
                except (AssertionError,OSError) as error:
                    invalid=dict(old,state='FAILED',invalidated_utc=utc(),error='Completed-output integrity check failed: '+repr(error))
                    atomic_json(status_path,invalid)
                    raise
                assert old['records']==expected
                print('Already validated:',output,flush=True);return
        assert not output.exists() or previous is not None,f'Refusing untracked existing final output: {output}'
        started=time.monotonic();temporary=output.with_name(output.name+f'.tmp.{os.getpid()}')
        state=dict(**sig,state='RUNNING',experiment=experiment,receptor=receptor,records=0,
          expected_records=expected,chunks_total=len(chunk_files),chunks_completed=0,
          output_path=str(output),started_utc=utc(),updated_utc=utc(),execution_host=socket.getfqdn(),
          slurm_job_id=os.environ.get('SLURM_JOB_ID'),command_template_sha256=command_template_sha(c,receptor))
        atomic_json(status_path,state);rows=0;header=None;proofs=[];counts=Counter({key:0 for key in COUNT_KEYS});ids=hashlib.sha256()
        try:
            with temporary.open('wb') as raw:
                hashed=HashingOutput(raw);compressed=gzip.GzipFile(filename='',mode='wb',fileobj=hashed,mtime=0,compresslevel=1)
                try:
                    for index,p in enumerate(chunk_files):
                        chunk=read_json(p);assert chunk['experiment']==experiment and chunk['chunk_index']==index
                        check_signature(chunk,prep_sig)
                        assert chunk['first_record_index']==rows+1
                        ann=read_json(annotation_status_path(root,experiment,receptor,index))
                        check_signature(ann,worker_sig)
                        assert ann['state']=='PASS' and ann['records']==chunk['records']
                        assert ann['input_fasta_sha256']==chunk['fasta_sha256']
                        assert ann['command_template_sha256']==state['command_template_sha256']
                        assert ann['all_input_ids_and_sequences_preserved'] and ann['native_airr_columns_unchanged'] and ann['metadata_values_preserved']
                        assert ann['ordered_ids_sha256']==chunk['ordered_ids_sha256']
                        source=Path(ann['output_path']);assert source.stat().st_size==ann['output_size_bytes']
                        chunk_ids=hashlib.sha256();n=0
                        with source.open('rb') as source_raw:
                            checked=HashingInput(source_raw)
                            with gzip.GzipFile(fileobj=checked,mode='rb') as source_gzip:
                                current_header=source_gzip.readline();assert current_header.endswith(b'\n')
                                assert current_header.decode().rstrip('\r\n').split('\t')==ann['header']
                                if header is None:header=current_header;compressed.write(header)
                                assert current_header==header,'Chunk header mismatch'
                                for line in source_gzip:
                                    assert line.endswith(b'\n'),'Unterminated chunk row'
                                    name=line.split(b'\t',1)[0]
                                    assert name==query_id(experiment,rows+1).encode(),'Chunk record order or query ID mismatch'
                                    compressed.write(line);chunk_ids.update(name+b'\n');ids.update(name+b'\n');n+=1;rows+=1
                            assert checked.size==ann['output_size_bytes'] and checked.hash.hexdigest()==ann['output_sha256'],'Chunk checksum mismatch'
                        assert n==chunk['records'] and chunk['last_record_index']==rows
                        assert chunk_ids.hexdigest()==chunk['ordered_ids_sha256']
                        counts.update(ann['counts'])
                        proofs.append(dict(chunk_index=index,records=n,input_fasta_sha256=chunk['fasta_sha256'],
                          annotation_sha256=ann['output_sha256'],ordered_ids_sha256=chunk_ids.hexdigest(),
                          reference_manifest_sha256=ann['reference_manifest_sha256'],command_template_sha256=ann['command_template_sha256']))
                        state.update(records=rows,chunks_completed=index+1,updated_utc=utc(),elapsed_seconds=time.monotonic()-started)
                        atomic_json(status_path,state)
                        print(f'Merged {experiment} {receptor} chunk {index:06d}; {rows:,}/{expected:,} rows',flush=True)
                finally:compressed.close()
                raw.flush();os.fsync(raw.fileno());output_sha=hashed.hash.hexdigest();output_size=hashed.size
            assert rows==expected==counts['output_records'] and header is not None
            check_sources(c,experiment)
            assert read_json(root/'status/preparation'/f'{experiment}.json')==prep,'Preparation status changed during merge'
            if output.exists():
                assert output.stat().st_size==output_size and digest(output)==output_sha,f'Existing orphan final differs; preserving it for review: {output}'
                temporary.unlink()
            else:temporary.replace(output)
            state.update(state='PASS',records=rows,output_sha256=output_sha,output_size_bytes=output_size,
              output_mtime_ns=output.stat().st_mtime_ns,
              sha256=output_sha,size_bytes=output_size,path=str(output),header=header.decode().rstrip('\r\n').split('\t'),
              counts=dict(counts),chunks_completed=len(chunk_files),chunk_proofs=proofs,
              ordered_ids_sha256=ids.hexdigest(),exactly_one_header=True,
              all_input_ids_and_sequences_preserved=True,native_airr_columns_unchanged=True,
              metadata_values_preserved=True,all_chunk_reference_and_command_hashes_identical=True,
              completed_utc=utc(),updated_utc=utc(),elapsed_seconds=time.monotonic()-started)
            atomic_json(status_path,state);print(f'PASS {output}: {rows:,} rows',flush=True)
        except BaseException as error:
            state.update(state='INTERRUPTED' if isinstance(error,(InterruptedError,KeyboardInterrupt)) else 'FAILED',
              records=rows,updated_utc=utc(),elapsed_seconds=time.monotonic()-started,error=repr(error),traceback=traceback.format_exc())
            atomic_json(status_path,state);raise
        finally:temporary.unlink(missing_ok=True)

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--root',required=True,type=Path)
    parser.add_argument('--experiment',required=True);parser.add_argument('--receptor',required=True,choices=['bcr','tcr'])
    a=parser.parse_args();signal.signal(signal.SIGTERM,interrupted);signal.signal(signal.SIGINT,interrupted)
    main(a.root,a.experiment,a.receptor)
