#!/usr/bin/env python3
"""Freeze fresh official human IMGT/NCBI germlines for one shared IgBLAST run.

No IRA or previous local germline FASTAs are used. IMGT/GENE-DB query 7.1
retains all supplied F/ORF/P alleles. NCBI auxiliary annotation is never edited.
The generated manifest explicitly lists official-source J alleles missing from
the official auxiliary patch, so callers can report that limitation per query.
"""
import argparse
import csv
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
import hashlib
import html
import io
import json
from pathlib import Path
import re
import shutil
import subprocess
import tarfile
import tempfile
import time
import urllib.request

GROUPS = {
    'IG_V': ['IGHV', 'IGKV', 'IGLV'],
    'IG_D': ['IGHD'],
    'IG_J': ['IGHJ', 'IGKJ', 'IGLJ'],
    'TR_V': ['TRAV', 'TRBV', 'TRDV', 'TRGV'],
    'TR_D': ['TRBD', 'TRDD'],
    'TR_J': ['TRAJ', 'TRBJ', 'TRDJ', 'TRGJ'],
}
RUNTIME_URL = 'https://ftp.ncbi.nih.gov/blast/executables/igblast/release/1.22.0/ncbi-igblast-1.22.0-x64-linux.tar.gz'
NCBI_C_URL = 'https://ftp.ncbi.nih.gov/blast/executables/igblast/release/database/ncbi_human_c_genes.tar'
PATCH = 'https://ftp.ncbi.nih.gov/blast/executables/igblast/release/patch/optional_file/'
REFERENCE_PAGE = 'https://www.imgt.org/vquest/refseqh.html'


def utc():
    return datetime.now(timezone.utc).isoformat()


def digest(path, algorithm='sha256'):
    h = hashlib.new(algorithm)
    with Path(path).open('rb') as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def atomic_json(path, value):
    temporary = Path(str(path) + '.tmp')
    temporary.write_text(json.dumps(value, indent=2) + '\n')
    temporary.replace(path)


def download(item):
    url, target = item
    target.parent.mkdir(parents=True, exist_ok=True)
    record = target.with_name(target.name + '.download.json')
    if target.is_file() and record.is_file():
        saved = json.loads(record.read_text())
        if saved['url'] == url and saved['sha256'] == digest(target):
            return saved
        raise RuntimeError('Existing download does not match its receipt: ' + str(target))
    error = None
    for attempt in range(3):
        temporary = target.with_name(target.name + '.part')
        try:
            request = urllib.request.Request(url, headers={'User-Agent': 'IgBLAST-reproducibility-reference-freeze/20261103'})
            with urllib.request.urlopen(request, timeout=45) as response, temporary.open('wb') as out:
                final_url = response.geturl()
                headers = dict(response.headers)
                shutil.copyfileobj(response, out, 1024 * 1024)
            assert temporary.stat().st_size > 0, url
            temporary.replace(target)
            result = dict(url=url, final_url=final_url, downloaded_utc=utc(),
                          relative_path=str(target.relative_to(REF)), bytes=target.stat().st_size,
                          md5=digest(target, 'md5'), sha256=digest(target), http_headers=headers)
            atomic_json(record, result)
            print('Downloaded', result['relative_path'], result['bytes'], flush=True)
            return result
        except Exception as exc:
            error = exc
            temporary.unlink(missing_ok=True)
            if attempt < 2:
                time.sleep(attempt + 1)
    raise RuntimeError('Download failed: ' + url) from error


def extract_pre_fasta(source):
    blocks = re.findall(r'<pre\b[^>]*>(.*?)</pre>', source.read_text(), re.I | re.S)
    assert blocks, 'No IMGT FASTA <pre> blocks: ' + str(source)
    texts = []
    for block in blocks:
        text = html.unescape(re.sub(r'<[^>]+>', '', block))
        lines = [line.strip() for line in text.splitlines() if line.strip()]
        if any(line.startswith('>') for line in lines):
            texts.extend(lines)
    assert texts and texts[0].startswith('>'), source
    return '\n'.join(texts) + '\n'


def fasta_records(text):
    header, sequence = None, []
    for line in text.splitlines() + ['>END']:
        line = line.strip()
        if line.startswith('>'):
            if header is not None:
                seq = ''.join(sequence).upper()
                assert re.fullmatch(r'[ACGTRYSWKMBDHVN.]+', seq), (header, seq[:50])
                yield header, seq
            header = None if line == '>END' else line[1:]
            sequence = []
        elif line and header is not None:
            sequence.append(line)


def source_records(group, code):
    source = REF / 'sources/imgt' / (group + '.' + code + '.html')
    extracted = REF / 'source_fasta' / (group + '.' + code + '.fasta')
    extracted.parent.mkdir(parents=True, exist_ok=True)
    text = extract_pre_fasta(source)
    extracted.write_text(text)
    records = list(fasta_records(text))
    assert records, group
    return extracted, records


def run(command, name):
    COMMANDS.append(dict(name=name, argv=[str(x) for x in command]))
    log = REF / 'build_logs' / (name + '.log')
    log.parent.mkdir(parents=True, exist_ok=True)
    with log.open('w') as handle:
        subprocess.run([str(x) for x in command], stdout=handle, stderr=subprocess.STDOUT, check=True)


def combine_database(db, records):
    merged = {}
    for name, seq in records:
        seq = seq.upper()
        assert re.fullmatch(r'[ACGTRYSWKMBDHVN]+', seq), (db, name)
        if name in merged:
            assert merged[name] == seq, ('Conflicting official sequences for allele ID', db, name)
        else:
            merged[name] = seq
    assert merged, db
    with (REF / db).open('w') as out:
        for name, seq in merged.items():
            out.write('>' + name + '\n' + seq + '\n')
    # NCBI's access(2) precheck can report non-writable NFS directories despite
    # successful actual owner writes through the site's NFSv4 ACLs. Build the
    # tiny index on owned node-local storage and copy its exact bytes back.
    with tempfile.TemporaryDirectory(prefix='igblast_reference_build_') as temporary:
        local_prefix = Path(temporary)/db
        run([REF/'bin/makeblastdb', '-parse_seqids', '-dbtype', 'nucl',
             '-in', REF/db, '-out', local_prefix, '-title', 'Official human reference ' + db], 'makeblastdb_' + db)
        for built in Path(temporary).glob(db+'.*'):
            shutil.copyfile(built, REF/built.name)
    raw = subprocess.check_output([str(REF/'bin/blastdbcmd'), '-db', str(REF/db),
                                   '-entry', 'all', '-outfmt', '%a\t%s'], text=True)
    indexed = {}
    for line in raw.splitlines():
        name, seq = line.split('\t', 1)
        if name.startswith('lcl|'):
            name = name[4:]
        assert name not in indexed, (db, name)
        indexed[name] = seq.upper()
    assert indexed == merged, ('FASTA versus actual BLAST index mismatch', db)
    print('Built and verified', db, len(merged), flush=True)
    return merged


def main():
    if (REF/'COMPLETE').exists():
        old = json.loads((REF/'manifest.json').read_text())
        for name, expected in old['artifact_sha256'].items():
            assert digest(REF/name) == expected, name
        print('Existing complete reference verified:', REF)
        return
    REF.mkdir(parents=True, exist_ok=True)
    (REF/'bin').mkdir(exist_ok=True)
    jobs = [(RUNTIME_URL, REF/'sources/ncbi/ncbi-igblast-1.22.0-x64-linux.tar.gz'),
            (NCBI_C_URL, REF/'sources/ncbi/ncbi_human_c_genes.tar'),
            (PATCH+'human_gl.aux', REF/'sources/ncbi/human_gl.aux'),
            (PATCH+'mouse_gl.aux', REF/'sources/ncbi/mouse_gl.aux'),
            (REFERENCE_PAGE, REF/'sources/imgt/reference_directory.html')]
    for group in [part for parts in GROUPS.values() for part in parts]:
        jobs.append(('https://www.imgt.org/genedb/GENElect?query=7.1+'+group+'&species=Homo+sapiens',
                     REF/'sources/imgt'/(group+'.7.1.html')))
    for group in ['TRAC', 'TRBC', 'TRDC', 'TRGC']:
        jobs.append(('https://www.imgt.org/genedb/GENElect?query=14.1+'+group+'&species=Homo+sapiens',
                     REF/'sources/imgt'/(group+'.14.1.html')))
    with ThreadPoolExecutor(max_workers=5) as pool:
        sources = list(pool.map(download, jobs))
    atomic_json(REF/'sources.json', sources)
    with tarfile.open(REF/'sources/ncbi/ncbi-igblast-1.22.0-x64-linux.tar.gz') as archive:
        members = archive.getmembers()
        for binary in ['igblastn', 'makeblastdb', 'blastdbcmd', 'edit_imgt_file.pl']:
            candidates = [m for m in members if m.isfile() and m.name.endswith('/bin/'+binary)]
            assert len(candidates) == 1, binary
            target = REF/'bin'/binary
            with archive.extractfile(candidates[0]) as src, target.open('wb') as out:
                shutil.copyfileobj(src, out)
            target.chmod(target.stat().st_mode | 0o111)
        for member in members:
            if not member.isfile() or '/internal_data/' not in member.name:
                continue
            relative = member.name.split('/internal_data/', 1)[1]
            assert '..' not in Path(relative).parts
            target = REF/'internal_data'/relative
            target.parent.mkdir(parents=True, exist_ok=True)
            with archive.extractfile(member) as src, target.open('wb') as out:
                shutil.copyfileobj(src, out)
        for member in members:
            if not member.isfile() or '/optional_file/' not in member.name:
                continue
            relative = member.name.split('/optional_file/', 1)[1]
            assert '..' not in Path(relative).parts
            target = REF/'optional_file'/relative
            target.parent.mkdir(parents=True, exist_ok=True)
            with archive.extractfile(member) as src, target.open('wb') as out:
                shutil.copyfileobj(src, out)
    for name in ['human_gl.aux', 'mouse_gl.aux']:
        shutil.copyfile(REF/'sources/ncbi'/name, REF/'optional_file'/name)
        shutil.copyfile(REF/'sources/ncbi'/name, REF/name)
    assert digest(REF/'human_gl.aux', 'md5') == 'b9c61de21689a7e19cf4cb8e681fef1e'
    assert digest(REF/'mouse_gl.aux', 'md5') == 'ab1f700d334639588a4685af1b5d15ef'
    assert (REF/'internal_data/human/human.ndm.imgt').is_file()
    version = subprocess.check_output([str(REF/'bin/igblastn'), '-version'], text=True).strip()
    assert '1.22.0' in version, version
    databases, catalogue = {}, []
    for db, groups in GROUPS.items():
        processed_records = []
        for group in groups:
            extracted, original = source_records(group, '7.1')
            edited = REF/'source_fasta'/(group+'.ncbi_edited.fasta')
            command = ['perl', str(REF/'bin/edit_imgt_file.pl'), str(extracted)]
            COMMANDS.append(dict(name='edit_imgt_'+group, argv=command))
            with edited.open('w') as out:
                subprocess.run(command, stdout=out, check=True)
            edited_records = list(fasta_records(edited.read_text()))
            assert len(edited_records) == len(original), group
            for (header, seq), (name, normalized) in zip(original, edited_records):
                fields = header.split('|')
                assert fields[2] == 'Homo sapiens' or fields[2].startswith('Homo sapiens_'), header
                assert name == fields[1], (group, name, fields[1])
                assert normalized == seq.replace('.', ''), (group, name)
                processed_records.append((name, normalized))
                catalogue.append(dict(database=db, group=group, allele=name,
                                      functionality=fields[3], region=fields[4], length=len(normalized),
                                      sequence_sha256=hashlib.sha256(normalized.encode()).hexdigest(),
                                      source_header=header,
                                      source_url='https://www.imgt.org/genedb/GENElect?query=7.1+'+group+'&species=Homo+sapiens'))
        databases[db] = combine_database(db, processed_records)
    assert 'TRBD1*01' in databases['TR_D'] and 'TRDD1*01' in databases['TR_D']
    c_dir = REF/'sources/ncbi/c_database'
    c_dir.mkdir(exist_ok=True)
    with tarfile.open(REF/'sources/ncbi/ncbi_human_c_genes.tar') as archive:
        for member in archive.getmembers():
            assert member.isfile() and Path(member.name).name == member.name, member.name
            with archive.extractfile(member) as src, (c_dir/member.name).open('wb') as out:
                shutil.copyfileobj(src, out)
    c_fasta = subprocess.check_output([str(REF/'bin/blastdbcmd'), '-db', str(c_dir/'ncbi_human_c_genes'),
                                       '-entry', 'all', '-outfmt', '%f'], text=True)
    (REF/'source_fasta/ncbi_human_c_genes.fasta').write_text(c_fasta)
    ig_c = [(h.split()[0], s) for h, s in fasta_records(c_fasta)]
    assert len(ig_c) == 15
    databases['IG_C'] = combine_database('IG_C', ig_c)
    for name, seq in ig_c:
        catalogue.append(dict(database='IG_C', group='NCBI_human_C', allele=name,
                              functionality='NCBI_curated', region='spliced_constant', length=len(seq),
                              sequence_sha256=hashlib.sha256(seq.encode()).hexdigest(),
                              source_header=name, source_url=NCBI_C_URL))
    tr_c = []
    for group in ['TRAC', 'TRBC', 'TRDC', 'TRGC']:
        extracted, original = source_records(group, '14.1')
        for header, seq in original:
            fields = header.split('|')
            assert fields[2] == 'Homo sapiens' or fields[2].startswith('Homo sapiens_'), header
            normalized = seq.replace('.', '')
            tr_c.append((fields[1], normalized))
            catalogue.append(dict(database='TR_C', group=group, allele=fields[1],
                                  functionality=fields[3], region=fields[4], length=len(normalized),
                                  sequence_sha256=hashlib.sha256(normalized.encode()).hexdigest(),
                                  source_header=header,
                                  source_url='https://www.imgt.org/genedb/GENElect?query=14.1+'+group+'&species=Homo+sapiens'))
    databases['TR_C'] = combine_database('TR_C', tr_c)
    assert {n.split('*')[0] for n in databases['TR_C']} == {'TRAC','TRBC1','TRBC2','TRDC','TRGC1','TRGC2'}
    with (REF/'reference_catalogue.tsv').open('w', newline='') as out:
        writer = csv.DictWriter(out, fieldnames=list(catalogue[0]), delimiter='\t', lineterminator='\n')
        writer.writeheader(); writer.writerows(catalogue)
    aux_ids = {line.split()[0] for line in (REF/'human_gl.aux').read_text().splitlines()
               if line.strip() and not line.startswith('#')}
    missing = []
    for row in catalogue:
        if row['database'] in ['IG_J', 'TR_J'] and row['allele'] not in aux_ids:
            if not any(r['database']==row['database'] and r['allele']==row['allele'] for r in missing):
                missing.append(row)
    auxiliary_coverage = dict(policy='Use official patched human_gl.aux unchanged. Retain every supplied IMGT allele. Report native calls and flag per-query J calls lacking auxiliary coverage; no invented frame/CDR3 annotations.',
                              complete_J_auxiliary_coverage=not missing,
                              missing_J_alleles=missing,
                              missing_functional_J_alleles=[r['allele'] for r in missing if r['functionality'].strip('()[]')=='F'])
    atomic_json(REF/'auxiliary_coverage.json', auxiliary_coverage)
    atomic_json(REF/'build_commands.json', COMMANDS)
    reference_html = (REF/'sources/imgt/reference_directory.html').read_text()
    release = re.search(r'IMGT/V-QUEST reference directory sets release\s+([^<\n]+)', reference_html)
    manifest = dict(schema_version=1, created_utc=utc(), reference_family='Homo_sapiens_imgt',
                    source_policy='Fresh official IMGT/GENE-DB query7.1 full V/D/J: F+ORF+all P, including orphons. No IRA or historical local germline sequence sources.',
                    IMGT_GENE_DB_release='No independent release identifier supplied by dynamic query7.1 pages; frozen retrieval receipts, exact originals and hashes identify this snapshot.',
                    IMGT_VQUEST_release_page_context=html.unescape(release.group(1)).strip() if release else None,
                    IMGT_VQUEST_release_context_note='This names the separate V-QUEST set on the linked page; it is not asserted as the release ID of the full all-P GENE-DB query7.1 snapshot.',
                    igblast_version=version, runtime_archive_url=RUNTIME_URL,
                    runtime_source='Official unmodified NCBI1.22.0 archive; bundled internal_data unchanged; optional human/mouse aux overlaid from official patch URLs.',
                    databases={k:len(v) for k,v in databases.items()},
                    auxiliary_files={n:dict(md5=digest(REF/n,'md5'),sha256=digest(REF/n),bytes=(REF/n).stat().st_size) for n in ['human_gl.aux','mouse_gl.aux']},
                    auxiliary_coverage=auxiliary_coverage,
                    constant_region_search=True, sources=sources,
                    normalization='Official NCBI edit_imgt_file.pl for V/D/J headers and IMGT dot gaps; uppercase only; identical repeated allele IDs across groups collapsed after sequence equality check. Published spliced TR C sequences used directly without manual exon joining.',
                    validated=dict(all_database_indices_equal_fasta=True, first_TR_D_alleles_present=True,
                                   runtime_internal_data_from_official_archive=True, patched_auxiliary_md5_confirmed=True),
                    build_script_sha256=digest(__file__))
    manifest['artifact_sha256'] = {str(p.relative_to(REF)): digest(p)
                                   for p in sorted(REF.rglob('*')) if p.is_file() and p.name not in ['manifest.json','COMPLETE','COMPLETE.json']}
    for name, expected in manifest['artifact_sha256'].items():
        assert digest(REF/name) == expected, name
    atomic_json(REF/'manifest.json', manifest)
    atomic_json(REF/'COMPLETE.json', dict(validation='PASS', completed_utc=utc(),
                                       manifest_sha256=digest(REF/'manifest.json'),
                                       checked_artifacts=len(manifest['artifact_sha256']), databases=manifest['databases']))
    temporary = REF/'COMPLETE.tmp'
    temporary.write_text('PASS\n'); temporary.replace(REF/'COMPLETE')
    print(json.dumps(dict(validation='PASS', reference=str(REF), databases=manifest['databases'],
                          missing_aux_J=[r['allele'] for r in missing], manifest_sha256=digest(REF/'manifest.json')), indent=2), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--reference-root', type=Path, default=Path(__file__).resolve().parents[1]/'software/Homo_sapiens_imgt')
    args = parser.parse_args()
    REF = args.reference_root.resolve()
    COMMANDS = []
    main()
