#!/usr/bin/env python3
"""Run one frozen receptor search and retain every RAD query with its metadata."""
import argparse,csv,fcntl,gzip,hashlib,io,os,resource,signal,socket,subprocess,tempfile,time,traceback
from collections import Counter
from pathlib import Path
from unified_common import (ANNOTATION_FIELDS,COMPLEMENT,CONTROL_ID,COUNT_KEYS,METADATA_FIELDS,
 REQUIRED_AIRR_FIELDS,SOURCE_FIELDS,HashingOutput,annotation_status_path,atomic_json,
 auxiliary_j_names,check_signature,checked_output,chunk_path,command,command_template_sha,
 control_sequence,count_row,digest,j_aux_fields,query_id,read_fasta,read_json,signature,stage_reference,utc)

def interrupted(signum,frame):
    raise InterruptedError(f'Annotation interrupted by signal {signum}')

def main(root,experiment,receptor,index):
    root=Path(root).resolve();c,sig=signature(root,__file__);assert experiment in c['experiments']
    threads=int(c['threads_per_search'])
    assert threads<=int(os.environ.get('SLURM_CPUS_PER_TASK',threads)),'Search exceeds allocated CPUs'
    chunk=read_json(chunk_path(root,experiment,index))
    assert chunk['experiment']==experiment and chunk['chunk_index']==index
    for key in ('config_sha256','reference_manifest_sha256','common_sha256'):assert chunk[key]==sig[key]
    assert chunk['script_sha256']==digest(Path(__file__).with_name('prepare_chunks.py')),'Preparation implementation changed'
    folder=root/'annotations'/experiment/receptor;folder.mkdir(parents=True,exist_ok=True)
    output=folder/f'chunk_{index:06d}.tsv.gz';status_path=annotation_status_path(root,experiment,receptor,index)
    template_sha=command_template_sha(c,receptor)
    with (folder/f'chunk_{index:06d}.lock').open('a') as lock:
        try:fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        except BlockingIOError:
            print('Chunk already held by another worker',flush=True);return
        previous=None
        if status_path.exists():
            old=read_json(status_path);check_signature(old,sig)
            previous=old
            assert old['input_fasta_sha256']==chunk['fasta_sha256']
            if old['state']=='PASS':
                try:checked_output(old,sig,output,template_sha)
                except (AssertionError,OSError) as error:
                    invalid=dict(old,state='FAILED',invalidated_utc=utc(),error='Completed-output integrity check failed: '+repr(error))
                    atomic_json(status_path,invalid)
                    raise
                assert old['records']==chunk['records'];print('Already validated:',output,flush=True);return
        assert not output.exists() or previous is not None,f'Refusing untracked existing annotation output: {output}'
        started=time.monotonic();attempt=f'{time.time_ns()}_{os.getpid()}'
        logs=root/'logs/annotation'/experiment/receptor;logs.mkdir(parents=True,exist_ok=True)
        prefix=logs/f'chunk_{index:06d}.attempt_{attempt}'
        receipt=Path(str(prefix)+'.json')
        state=dict(**sig,state='RUNNING',experiment=experiment,receptor=receptor,chunk_index=index,
          records=chunk['records'],input_fasta_sha256=chunk['fasta_sha256'],
          command_template_sha256=template_sha,started_utc=utc(),updated_utc=utc(),attempt=attempt,
          execution_host=socket.getfqdn(),slurm_job_id=os.environ.get('SLURM_JOB_ID'),
          threads=threads,attempt_receipt=str(receipt),output_path=str(output),
          stdout_log=str(prefix)+'.stdout.log',stderr_log=str(prefix)+'.stderr.log',time_log=str(prefix)+'.time.txt')
        process=None;temporary=output.with_name(output.name+f'.tmp.{os.getpid()}')
        def save():
            state.update(updated_utc=utc(),elapsed_seconds=time.monotonic()-started)
            state['python_peak_rss_kib']=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
            state['child_peak_rss_kib']=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
            atomic_json(receipt,state);atomic_json(status_path,state)
        save()
        try:
            reference=stage_reference(root,c)
            assert digest(chunk['fasta'])==chunk['fasta_gzip_sha256']
            assert digest(chunk['metadata'])==chunk['metadata_sha256']
            queries,logical=read_fasta(chunk['fasta'])
            assert logical==chunk['fasta_sha256'] and len(queries)==chunk['records']
            with gzip.open(chunk['metadata'],'rt',newline='') as f:
                reader=csv.DictReader(f,delimiter='\t');assert reader.fieldnames==METADATA_FIELDS
                metadata=list(reader)
            assert len(metadata)==len(queries)
            ids_hash=hashlib.sha256()
            for offset,((name,sequence),record) in enumerate(zip(queries.items(),metadata)):
                expected=query_id(experiment,chunk['first_record_index']+offset)
                assert name==record['sequence_id']==expected
                assert int(record['input_sequence_length'])==len(sequence)
                assert int(record['query_record_index'])==chunk['first_record_index']+offset
                ids_hash.update(name.encode()+b'\n')
            assert ids_hash.hexdigest()==chunk['ordered_ids_sha256']
            prefix_ref='IG' if receptor=='bcr' else 'TR';control=control_sequence(reference,prefix_ref)
            assert CONTROL_ID not in queries
            scratch=Path(os.environ.get('SLURM_TMPDIR') or os.environ.get('TMPDIR') or '/tmp')
            scratch.mkdir(parents=True,exist_ok=True)
            with tempfile.TemporaryDirectory(prefix='unified_igblast_query_',dir=scratch) as td:
                td=Path(td);query=td/'runtime_query_with_control.fasta';native=td/'native.airr.tsv'
                with query.open('wb') as f:
                    f.write(f'>{CONTROL_ID}\n{control}\n'.encode())
                    for name,sequence in queries.items():f.write(f'>{name}\n{sequence}\n'.encode())
                cmd=command(reference,query,native,receptor,c)
                env=dict(os.environ,IGDATA=str(reference),OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',
                  MKL_NUM_THREADS='1',NUMEXPR_NUM_THREADS='1',CUDA_VISIBLE_DEVICES='')
                state.update(command=cmd,environment={k:env[k] for k in ('IGDATA','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS','CUDA_VISIBLE_DEVICES')},
                  reference_runtime_dir=str(reference),runtime_query_sha256=digest(query),runtime_input_records=len(queries)+1,
                  runtime_control_query_id=CONTROL_ID,runtime_control_sequence_sha256=hashlib.sha256(control.encode()).hexdigest(),
                  runtime_control_excluded_from_output=True,annotation_reuse=False)
                save()
                with Path(state['stdout_log']).open('w') as stdout,Path(state['stderr_log']).open('w') as stderr:
                    process=subprocess.Popen(['/usr/bin/time','-v','-o',state['time_log'],*cmd],stdout=stdout,stderr=stderr,env=env,cwd=td,start_new_session=True)
                    assert process.wait()==0,f'IgBLAST failed: {state["stderr_log"]}'
                state['native_output_sha256_before_processing']=digest(native)
                def parse_native(path,expected,require_control=True):
                    rows={};control_row=None
                    with Path(path).open(newline='') as f:
                        reader=csv.DictReader(f,delimiter='\t');fields=reader.fieldnames
                        assert REQUIRED_AIRR_FIELDS<=set(fields or []) and fields[0]=='sequence_id'
                        for row in reader:
                            assert None not in row and None not in row.values(),'Malformed native AIRR row'
                            name=row['sequence_id']
                            if name==CONTROL_ID:
                                assert control_row is None and row['v_call'],'Control absent, repeated or lacks V hit'
                                assert row['sequence'].upper() in (control,control.translate(COMPLEMENT)[::-1])
                                control_row=row
                            else:
                                assert name in expected and name not in rows,'Unexpected or duplicate native query ID'
                                rows[name]=row
                    assert not require_control or control_row is not None,'Native control row missing'
                    return rows,fields,control_row
                rows,fields,control_row=parse_native(native,queries)
                assert not (set(fields)&set(ANNOTATION_FIELDS+SOURCE_FIELDS)),'Native/source column collision'
                missing_searchable=[n for n in queries if n not in rows and set(queries[n].upper())&set('ACGT')]
                assert len(missing_searchable)<=100,'Too many searchable native omissions; inspect stderr'
                retries=[]
                for n in missing_searchable:
                    rq=td/'retry.fasta';ro=td/'retry.airr.tsv'
                    rq.write_text(f'>{CONTROL_ID}\n{control}\n>{n}\n{queries[n]}\n')
                    retry_cmd=command(reference,rq,ro,receptor,c);retries.append(dict(sequence_id=n,command=retry_cmd))
                    state['retry_commands']=retries;save()
                    with Path(state['stderr_log']).open('a') as stderr:
                        process=subprocess.Popen(['/usr/bin/time','-v','-a','-o',state['time_log'],*retry_cmd],env=env,cwd=td,stdout=subprocess.DEVNULL,stderr=stderr,start_new_session=True)
                        assert process.wait()==0,'Isolated native retry failed'
                    rr,rf,_=parse_native(ro,{n:queries[n]});assert rf==fields and n in rr,'Searchable query still omitted after native retry'
                    rows[n]=rr[n]
                aux=auxiliary_j_names(reference);counts=Counter({key:0 for key in COUNT_KEYS});loci=Counter()
                with temporary.open('wb') as raw:
                    hashed=HashingOutput(raw)
                    compressed=gzip.GzipFile(filename='',mode='wb',fileobj=hashed,mtime=0,compresslevel=1)
                    text=io.TextIOWrapper(compressed,encoding='utf-8',newline='')
                    writer=csv.DictWriter(text,fieldnames=[*fields,*ANNOTATION_FIELDS,*SOURCE_FIELDS],delimiter='\t',lineterminator='\n');writer.writeheader()
                    for (name,sequence),record in zip(queries.items(),metadata):
                        upper=sequence.upper();has_acgt=bool(set(upper)&set('ACGT'))
                        if name in rows:
                            row=rows.pop(name)
                            assert row['sequence'].upper() in (upper,upper.translate(COMPLEMENT)[::-1]),f'IgBLAST changed query sequence: {name}'
                            locus=row['locus'];assert not locus or locus in (['IGH','IGK','IGL'] if receptor=='bcr' else ['TRA','TRB','TRD','TRG'])
                            status='native_hit' if any(row[k] for k in ('v_call','d_call','j_call','c_call')) else 'native_no_hit'
                            reason='' if has_acgt else 'Native IgBLAST row for a query with zero unambiguous A/C/G/T bases.'
                        else:
                            assert not has_acgt,'Searchable query missing after retry'
                            row=dict.fromkeys(fields,'');row.update(sequence_id=name,sequence=sequence)
                            status='unannotated_zero_acgt';reason='Submitted to IgBLAST; native output omitted this zero-ACGT query. Blank calls are not a native annotation.'
                        row.update(raw_annotation_status=status,raw_annotation_reason=reason)
                        row.update(j_aux_fields(row,aux));row.update({key:record[key] for key in SOURCE_FIELDS})
                        assert not any('\n' in str(v) or '\r' in str(v) for v in row.values()),'Embedded newline would break preserved-row merge'
                        writer.writerow(row);counts.update(count_row(row));loci[row.get('locus','')]+=1
                    assert not rows and counts['output_records']==chunk['records']
                    text.close();raw.flush();os.fsync(raw.fileno())
                    output_sha=hashed.hash.hexdigest();output_size=hashed.size
                if output.exists():
                    assert output.stat().st_size==output_size and digest(output)==output_sha,f'Existing orphan output differs; preserving it for review: {output}'
                    temporary.unlink()
                else:temporary.replace(output)
                state.update(state='PASS',output_sha256=output_sha,output_size_bytes=output_size,
                  output_mtime_ns=output.stat().st_mtime_ns,
                  header=[*fields,*ANNOTATION_FIELDS,*SOURCE_FIELDS],native_fields=fields,counts=dict(counts),loci=dict(loci),
                  ordered_ids_sha256=ids_hash.hexdigest(),all_input_ids_and_sequences_preserved=True,
                  native_airr_columns_unchanged=True,metadata_values_preserved=True,
                  searchable_missing_query_retries=missing_searchable,runtime_control_native_v_call=control_row['v_call'],
                  runtime_control_native_c_call=control_row.get('c_call',''),completed_utc=utc())
                save();print(f'PASS {experiment} {receptor} chunk {index:06d}: {chunk["records"]:,} records',flush=True)
        except BaseException as error:
            if process is not None and process.poll() is None:
                try:os.killpg(process.pid,signal.SIGTERM);process.wait(timeout=10)
                except (ProcessLookupError,subprocess.TimeoutExpired):
                    try:os.killpg(process.pid,signal.SIGKILL)
                    except ProcessLookupError:pass
                    process.wait()
            state.update(state='INTERRUPTED' if isinstance(error,(InterruptedError,KeyboardInterrupt)) else 'FAILED',error=repr(error),traceback=traceback.format_exc())
            save();raise
        finally:temporary.unlink(missing_ok=True)

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root',required=True,type=Path);parser.add_argument('--experiment',required=True)
    parser.add_argument('--receptor',required=True,choices=['bcr','tcr']);parser.add_argument('--chunk-index',required=True,type=int)
    a=parser.parse_args();signal.signal(signal.SIGTERM,interrupted);signal.signal(signal.SIGINT,interrupted)
    main(a.root,a.experiment,a.receptor,a.chunk_index)
