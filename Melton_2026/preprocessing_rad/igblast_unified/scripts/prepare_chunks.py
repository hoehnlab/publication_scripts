#!/usr/bin/env python3
"""Stream every source RAD record into shared BCR/TCR query chunks."""
import argparse,csv,fcntl,gzip,hashlib,io,os,signal,socket,time,traceback
from pathlib import Path
from unified_common import (METADATA_FIELDS,HashingInput,atomic_json,check_signature,
 check_sources,chunk_path,digest,query_id,read_json,signature,source_metadata,utc)

def interrupted(signum,frame):
    raise InterruptedError(f'Preparation interrupted by signal {signum}')

def main(root,experiment):
    root=Path(root).resolve();c,sig=signature(root,__file__)
    assert experiment in c['experiments']
    inputs=check_sources(c,experiment);expected=int(c['experiments'][experiment]['expected_records'])
    folder=root/'chunks'/experiment;folder.mkdir(parents=True,exist_ok=True)
    status_path=root/'status/preparation'/f'{experiment}.json'
    with (folder/'preparation.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        if status_path.exists():
            old=read_json(status_path);check_signature(old,sig)
            if old['state']=='PASS':
                assert old['records']==expected
                manifests=sorted(folder.glob('chunk_*.json'))
                assert len(manifests)==old['chunks']
                for i,p in enumerate(manifests):
                    chunk=read_json(p);assert chunk['chunk_index']==i
                    assert digest(chunk['fasta'])==chunk['fasta_gzip_sha256']
                    assert digest(chunk['metadata'])==chunk['metadata_sha256']
                print(f'Already prepared: {experiment} {expected:,} records',flush=True);return
        started=time.monotonic();total=bases=0;manifests=[];files=[];current=None
        state=dict(**sig,state='RUNNING',experiment=experiment,expected_records=expected,
          records=0,chunks=0,started_utc=utc(),updated_utc=utc(),execution_host=socket.getfqdn(),
          slurm_job_id=os.environ.get('SLURM_JOB_ID'),scope='all supplied RAD FASTQ records; no barcode-pair, tissue, receptor, productivity or length selection')
        atomic_json(status_path,state)

        def open_chunk():
            index=len(manifests);stem=folder/f'chunk_{index:06d}'
            fa_tmp=Path(str(stem)+f'.fasta.gz.tmp.{os.getpid()}')
            md_tmp=Path(str(stem)+f'.metadata.tsv.gz.tmp.{os.getpid()}')
            fa_raw=fa_tmp.open('wb');md_raw=md_tmp.open('wb')
            fa=gzip.GzipFile(filename='',mode='wb',fileobj=fa_raw,mtime=0,compresslevel=1)
            md=io.TextIOWrapper(gzip.GzipFile(filename='',mode='wb',fileobj=md_raw,mtime=0,compresslevel=1),encoding='utf-8',newline='')
            writer=csv.DictWriter(md,fieldnames=METADATA_FIELDS,delimiter='\t',lineterminator='\n');writer.writeheader()
            return dict(index=index,stem=stem,fa_tmp=fa_tmp,md_tmp=md_tmp,fa_raw=fa_raw,md_raw=md_raw,
              fa=fa,md=md,writer=writer,records=0,bases=0,logical=hashlib.sha256(),ids=hashlib.sha256(),first_record_index=total+1)

        def publish(item):
            item['fa'].close();item['md'].close()
            for key in ('fa_raw','md_raw'):
                item[key].flush();os.fsync(item[key].fileno());item[key].close()
            fa=Path(str(item['stem'])+'.fasta.gz');md=Path(str(item['stem'])+'.metadata.tsv.gz')
            chunk=dict(**sig,experiment=experiment,chunk_index=item['index'],records=item['records'],bases=item['bases'],
              fasta=str(fa),fasta_sha256=item['logical'].hexdigest(),fasta_gzip_sha256=digest(item['fa_tmp']),
              metadata=str(md),metadata_sha256=digest(item['md_tmp']),ordered_ids_sha256=item['ids'].hexdigest(),
              first_record_index=item['first_record_index'],last_record_index=total)
            for temporary,final,label in [(item['fa_tmp'],fa,'fasta'),(item['md_tmp'],md,'metadata')]:
                st=(final if final.exists() else temporary).stat()
                chunk[label+'_size_bytes']=st.st_size
                chunk[label+'_mtime_ns']=st.st_mtime_ns
            target=chunk_path(root,experiment,item['index'])
            if target.exists():assert read_json(target)==chunk,'Previously published chunk differs'
            for temporary,final,key in [(item['fa_tmp'],fa,'fasta_gzip_sha256'),(item['md_tmp'],md,'metadata_sha256')]:
                if final.exists():
                    assert digest(final)==chunk[key],f'Published chunk changed: {final}';temporary.unlink()
                else:temporary.replace(final)
            for final,label in [(fa,'fasta'),(md,'metadata')]:
                st=final.stat()
                assert st.st_size==chunk[label+'_size_bytes'] and st.st_mtime_ns==chunk[label+'_mtime_ns'],'Chunk changed during publication'
            if not target.exists():atomic_json(target,chunk)
            manifests.append(str(target))
            state.update(records=total,bases=bases,chunks=len(manifests),updated_utc=utc(),elapsed_seconds=time.monotonic()-started)
            atomic_json(status_path,state)
            print(f'{experiment}: published chunk {item["index"]:06d}; {total:,}/{expected:,} records',flush=True)

        try:
            for file_index,entry in enumerate(inputs):
                path=Path(entry['path']);n=nbases=0;logical=hashlib.sha256()
                with path.open('rb') as raw:
                    compressed=HashingInput(raw)
                    with gzip.GzipFile(fileobj=compressed,mode='rb') as f:
                        while True:
                            h=f.readline()
                            if not h:break
                            s=f.readline();p=f.readline();q=f.readline()
                            seq=s.rstrip(b'\r\n');qual=q.rstrip(b'\r\n')
                            assert h.startswith(b'@') and p.startswith(b'+') and s.endswith(b'\n') and q.endswith(b'\n'),f'Malformed FASTQ {path}:{n+1}'
                            assert len(seq)==len(qual) and set(seq.upper())<=set(b'ACGTRYSWKMBDHVN'),f'Invalid sequence/quality {path}:{n+1}'
                            assert seq,'Empty RAD sequence cannot be submitted to IgBLAST'
                            logical.update(h);logical.update(s);logical.update(p);logical.update(q)
                            if current is None:current=open_chunk()
                            total+=1;n+=1;bases+=len(seq);nbases+=len(seq)
                            name=query_id(experiment,total)
                            metadata=source_metadata(h,experiment,entry['library'],path,file_index,n,total,len(seq))
                            payload=b'>'+name.encode()+b'\n'+seq+b'\n'
                            current['fa'].write(payload);current['logical'].update(payload)
                            current['writer'].writerow(metadata);current['ids'].update(name.encode()+b'\n')
                            current['records']+=1;current['bases']+=len(seq)
                            if current['records']==int(c['chunk_records']):publish(current);current=None
                    # EOF/CRC checks also consume trailing concatenated gzip members.
                    assert compressed.size==entry['size_bytes'],'Compressed source was not fully consumed'
                    compressed_sha=compressed.hash.hexdigest()
                if entry.get('expected_gzip_sha256'):
                    assert compressed_sha==entry['expected_gzip_sha256'],f'Compressed source checksum mismatch: {path}'
                if entry.get('expected_records') is not None:assert n==int(entry['expected_records']),f'Source record count mismatch: {path}'
                check_sources(c,experiment)
                files.append(dict(source_fastq=str(path),library=entry['library'],records=n,bases=nbases,
                  gzip_sha256=compressed_sha,logical_fastq_sha256=logical.hexdigest()))
            if current:publish(current);current=None
            assert total==expected,f'Input record count differs: {total} vs {expected}'
            assert len(list(folder.glob('chunk_*.json')))==len(manifests),'Unexpected extra chunks'
            state.update(state='PASS',records=total,bases=bases,chunks=len(manifests),files=files,
              completed_utc=utc(),updated_utc=utc(),elapsed_seconds=time.monotonic()-started,
              complete_gzip_crc_verified=True,all_input_records_retained=True,sequence_bytes_unchanged=True)
            atomic_json(status_path,state)
        except BaseException as error:
            state.update(state='INTERRUPTED' if isinstance(error,(InterruptedError,KeyboardInterrupt)) else 'FAILED',records=total,chunks=len(manifests),updated_utc=utc(),error=repr(error),traceback=traceback.format_exc())
            atomic_json(status_path,state);raise
        finally:
            if current:
                for key in ('fa','md','fa_raw','md_raw'):
                    try:current[key].close()
                    except Exception:pass
                for key in ('fa_tmp','md_tmp'):
                    current[key].unlink(missing_ok=True)

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--root',required=True,type=Path);parser.add_argument('--experiment',required=True)
    a=parser.parse_args();signal.signal(signal.SIGTERM,interrupted);signal.signal(signal.SIGINT,interrupted);main(a.root,a.experiment)
