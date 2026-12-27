#!/usr/bin/env python3
"""Annotate and compare the 39 MHC genes evaluated by Mishra et al. (2026).

Use the same output FASTAs and Q100 parents as the sequence evaluation. Gene
annotation and pairwise alignment follow the commands in Supplementary Table S8.
An annotation or a high-identity local alignment alone is not a completeness test.
"""
import argparse
import gzip
import hashlib
import json
import os
from pathlib import Path
import re
import shlex
import subprocess
import time

from gene_metrics import (PAIRED_GENE_DEFINITION, assign_copies, parse_alignment,
                          summarize, summarize_pairs, verify)

GENES = (
    'HLA-F', 'HLA-V', 'HLA-P', 'HLA-G', 'HLA-H', 'HLA-T', 'HLA-K',
    'HLA-U', 'HLA-A', 'HLA-W', 'HLA-J', 'HLA-L', 'HLA-N', 'HLA-E',
    'HLA-C', 'HLA-B', 'HLA-S', 'MICA', 'MICB', 'HLA-DRA', 'HLA-DRB5',
    'HLA-DRB1', 'HLA-DQA1', 'HLA-DQB1', 'HLA-DQA2', 'HLA-DQB2',
    'HLA-DOB', 'TAP2', 'TAP1', 'HLA-DMB', 'HLA-DMA', 'HLA-DOA',
    'HLA-DPA1', 'HLA-DPB1', 'HLA-DPA2', 'HLA-DPB2', 'HLA-DRB4',
    'HLA-Y', 'HLA-DRB3',
)
DEFAULT_REFERENCE = 'HG002-Q100-v1.1-chr6'
IMMUANNOT_COMMIT = '31362c370123f6706a04ffdda6a3bf0c108328e0'
TRUTH_SHA256 = {
    'MATERNAL': 'f8308b16669454a413ce68eb4ccf543d6fe3b5e3d3fa91ebb0fc211334617cdb',
    'PATERNAL': 'bee6c6e7da210fb9291993d3533f40cd782b6c646d69168807f9aab35921db8e',
}


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(8 << 20), b''):
            h.update(block)
    return h.hexdigest()


def save(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix('.tmp')
    temporary.write_text(json.dumps(value, indent=2, allow_nan=False)+'\n')
    temporary.replace(path)


def read_fasta(path):
    result, name, parts = {}, None, []
    with Path(path).open() as stream:
        for line in stream:
            if line.startswith('>'):
                if name is not None:
                    assert name not in result, ('Duplicate FASTA name', name)
                    result[name] = ''.join(parts).upper()
                name, parts = line[1:].split()[0], []
            else:
                parts.append(line.strip())
    if name is not None:
        assert name not in result
        result[name] = ''.join(parts).upper()
    return result


def run(command, log, env=None, output=None):
    command = list(map(str, command))
    with log.open('a') as errors:
        errors.write('$ '+shlex.join(command)+'\n')
        errors.flush()
        if output is None:
            subprocess.run(command, stdout=errors, stderr=errors, env=env, check=True)
        else:
            with output.open('w') as stream:
                subprocess.run(command, stdout=stream, stderr=errors, env=env, check=True)


def prepare_reference(args):
    """Restore two tab separators from the pinned upstream curated record.

    The Zenodo metadata joins description/type and startCodon/stopCodon with
    spaces. Immuannot's GTF writer splits fields on tabs and crashes when this
    allele is selected. The upstream curated file has the correct delimiters.
    Allele sequences, coordinates and all metadata values remain unchanged.
    """
    source = args.immuannot/'scripts.pub.v3/prepare-reference/curated/DRB3.ele.csv'
    corrected = source.read_text().strip()
    assert 'ID=HLA00895x' in corrected
    path = args.refdir/'alleles.csv.gz'
    with gzip.open(path, 'rt') as stream:
        lines = stream.read().splitlines()
    indices = [i for i, line in enumerate(lines) if '\tID=HLA00895x\t' in line]
    assert len(indices) == 1
    i = indices[0]
    assert lines[i].split() == corrected.split(), 'Reference correction would change metadata values'
    if lines[i] != corrected:
        lines[i] = corrected
        with path.open('wb') as stream:
            with gzip.GzipFile(filename='', mode='wb', fileobj=stream, mtime=0) as compressed:
                compressed.write(('\n'.join(lines)+'\n').encode())
    return dict(record='HLA00895x', correction='Restore two tab delimiters; metadata values and allele sequences are unchanged.',
                source='https://github.com/YingZhou001/Immuannot/blob/'+IMMUANNOT_COMMIT+'/scripts.pub.v3/prepare-reference/curated/DRB3.ele.csv',
                curated_record_sha256=hashlib.sha256(corrected.encode()).hexdigest())


def prepare(args):
    data = json.loads(args.input.read_text())
    tasks, rows = {}, []
    for row in data['rows']:
        files = []
        for name, digest in sorted(row['sequence']['inputs'].items()):
            path = (args.work/name).resolve()
            assert path.is_file() and sha(path) == digest, path
            files.append(dict(path=name, sha256=digest))
            if row['status'] == 'COMPLETE':
                assert any(read_fasta(path).values()), path
                tasks.setdefault(digest, dict(path=str(path), sha256=digest, role='inferred'))
        assert len(files) == 2 and row['status'] in ('COMPLETE', 'NO_DIPLOID_OUTPUT')
        # Per-locus tools (COSIGT, Locityper) write one contig per target gene, named after it.
        rows.append({**{k: row[k] for k in ('method', 'mode', 'depth', 'status')}, 'files': files,
                     **({'per_locus': True} if row.get('per_locus') else {})})
    truth = []
    for parent, path in (('MATERNAL', args.truth_maternal), ('PATERNAL', args.truth_paternal)):
        digest = sha(path)
        if args.reference_id.startswith(DEFAULT_REFERENCE):
            assert digest == TRUTH_SHA256[parent], ('Q100 parent mismatch', parent, path)
        task = dict(path=str(path.resolve()), sha256=digest, role=parent)
        truth.append(task)
    # Annotate truth first, then each distinct output FASTA exactly once.
    tasks = truth+list(tasks.values())
    commit = subprocess.check_output(['git', '-C', str(args.immuannot), 'rev-parse', 'HEAD'], text=True).strip()
    assert commit == IMMUANNOT_COMMIT, ('Immuannot version differs', commit)
    correction = prepare_reference(args)
    reference = {str(p.relative_to(args.refdir)): sha(p) for p in sorted(args.refdir.rglob('*')) if p.is_file()}
    assert reference and (args.refdir/'gen.fa.gz').is_file()
    version = subprocess.check_output([str(args.minimap2), '--version'], text=True).strip()
    manifest = dict(genes=list(GENES), reference_id=args.reference_id,
                    protocol='https://doi.org/10.64898/2026.11.15.766871',
                    immuannot_commit=commit, reference_dataset='Data-2024Feb02',
                    reference_correction=correction,
                    reference_sha256=reference, minimap2_version=version,
                    minimap2_sha256=sha(args.minimap2), rows=rows, tasks=tasks,
                    truth_files=truth, depths=data['depths'])
    path = args.output_dir/'manifest.json'
    if path.exists():
        assert json.loads(path.read_text()) == manifest, 'Inputs changed; choose a new output directory'
    else:
        save(path, manifest)
    print(f'Validated {len(rows)} comparisons and {len(tasks)} annotation inputs', flush=True)


def extract_genes(fasta, gtf, out):
    sequences = read_fasta(fasta)
    records = []
    with gzip.open(gtf, 'rt') as stream:
        for line in stream:
            if line.startswith('#'):
                continue
            fields = line.rstrip().split('\t')
            if len(fields) != 9 or fields[2] != 'gene':
                continue
            attributes = dict(re.findall(r'(\w+)\s+"([^"]*)"', fields[8]))
            gene = attributes.get('gene_name')
            if gene not in GENES:
                continue
            start, end = int(fields[3])-1, int(fields[4])
            assert 0 <= start < end <= len(sequences[fields[0]]), fields
            sequence = sequences[fields[0]][start:end]
            assert fields[6] in ('+', '-')
            if fields[6] == '-':
                sequence = sequence.translate(str.maketrans('ACGTN', 'TGCAN'))[::-1]
            name = f'{gene}_{len(records)+1}'
            path = out/(name+'.fa')
            path.write_text('>'+name+'\n'+sequence+'\n')
            records.append(dict(id=name, gene=gene, contig=fields[0], start=start,
                                end=end, strand=fields[6], length=len(sequence),
                                sequence_sha256=hashlib.sha256(sequence.encode()).hexdigest(),
                                file=path.name, attributes=attributes))
    save(out/'genes.json', records)
    assert len({(g['gene'], g['contig'], g['start'], g['end'], g['strand'])
                for g in records}) == len(records), ('Duplicate annotation', gtf)
    return records


def annotate(args):
    manifest_path = args.output_dir/'manifest.json'
    manifest = json.loads(manifest_path.read_text())
    signature = sha(manifest_path)
    tasks = manifest['tasks']
    if args.task is not None:
        tasks = [tasks[args.task]]
    else:
        tasks = tasks[args.shard::args.shards]
    env = os.environ.copy()
    env['PATH'] = str(args.minimap2.parent)+os.pathsep+env['PATH']
    for task in tasks:
        out = args.output_dir/'annotations'/task['sha256']
        out.mkdir(parents=True, exist_ok=True)
        receipt = out/'COMPLETE.json'
        if receipt.exists():
            prior = json.loads(receipt.read_text())
            assert prior['manifest_sha256'] == signature
            assert sha(out/'annotation.gtf.gz') == prior['gtf_sha256']
            assert not re.search(r'Traceback|\[ERROR\]|Segmentation fault|Killed', (out/'commands.log').read_text())
            print('Cached', task['role'], task['path'], flush=True)
            continue
        path = Path(task['path'])
        assert sha(path) == task['sha256']
        start = time.monotonic()
        run(['bash', args.immuannot/'scripts.pub.v3/immuannot.sh', '-c', path,
             '-r', args.refdir, '-o', out/'annotation', '-t', args.threads],
            out/'commands.log', env)
        log_text = (out/'commands.log').read_text()
        assert not re.search(r'Traceback|\[ERROR\]|Segmentation fault|Killed', log_text), out/'commands.log'
        gtf = out/'annotation.gtf.gz'
        assert gtf.is_file(), ('Missing annotation output', out)
        genes = extract_genes(path, gtf, out)
        assert genes or task['role'] == 'inferred', ('No truth genes annotated', task)
        save(receipt, dict(manifest_sha256=signature, source_sha256=task['sha256'],
                           gtf_sha256=sha(gtf), genes=len(genes),
                           seconds=time.monotonic()-start))
        print('Annotated', task['role'], task['path'], len(genes), 'genes', flush=True)


def annotated_records(args, source, haplotype):
    folder = args.output_dir/'annotations'/source['sha256']
    receipt = json.loads((folder/'COMPLETE.json').read_text())
    assert receipt['manifest_sha256'] == sha(args.output_dir/'manifest.json')
    assert receipt['source_sha256'] == source['sha256']
    assert receipt['gtf_sha256'] == sha(folder/'annotation.gtf.gz')
    assert not re.search(r'Traceback|\[ERROR\]|Segmentation fault|Killed', (folder/'commands.log').read_text())
    records = json.loads((folder/'genes.json').read_text())
    assert receipt['genes'] == len(records)
    result = []
    for gene in records:
        sequence = next(iter(read_fasta(folder/gene['file']).values()))
        assert hashlib.sha256(sequence.encode()).hexdigest() == gene['sequence_sha256']
        assert len(sequence) == gene['length'] == gene['end']-gene['start']
        result.append({**gene, 'source_sha256': source['sha256'], 'haplotype': haplotype,
                       'key': f'{haplotype}:{gene["id"]}',
                       'fasta': str((folder/gene['file']).relative_to(args.output_dir))})
    return result


def score(args):
    manifest = json.loads((args.output_dir/'manifest.json').read_text())
    assert sha(args.minimap2) == manifest['minimap2_sha256']
    truth = []
    for source in manifest['truth_files']:
        truth.extend(annotated_records(args, source, source['role']))
    assert truth and len({g['key'] for g in truth}) == len(truth)
    cache_dir = args.output_dir/'alignments'
    cache_dir.mkdir(exist_ok=True)
    checked = 0
    for target in truth:
        path = args.output_dir/target['fasta']
        paf = cache_dir/(sha(path)+'_'+sha(path)+'.paf')
        if not paf.exists():
            temporary = paf.with_suffix('.tmp')
            run([args.minimap2, '-x', 'asm20', '-c', '--eqx', '--cs',
                 '--secondary=no', '-t', '1', path, path],
                cache_dir/'commands.log', output=temporary)
            temporary.replace(paf)
        values = [parse_alignment(line) for line in paf.read_text().splitlines() if line]
        assert any(a['full_length'] and a['perfect_identity'] for a in values), target
        checked += 1
    rows = []
    for row in manifest['rows']:
        result = {k: row[k] for k in ('method', 'mode', 'depth', 'status', 'files')}
        if row['status'] != 'COMPLETE':
            rows.append({**result, 'summary': None, 'paired_summary': None,
                         'genes': [], 'extra_calls': []})
            continue
        predicted = []
        for i, source in enumerate(row['files'], 1):
            predicted.extend(annotated_records(args, source, str(i)))
        records, extra = [], []
        for gene in GENES:
            targets = [g for g in truth if g['gene'] == gene]
            queries = [g for g in predicted if g['gene'] == gene
                       and (not row.get('per_locus') or g['contig'].split('#')[0] == gene)]
            alignments = {}
            for target in targets:
                for query in queries:
                    # Cache by full file digest: headers as well as sequence affect PAF.
                    tpath, qpath = args.output_dir/target['fasta'], args.output_dir/query['fasta']
                    signature = sha(tpath)+'_'+sha(qpath)
                    paf = cache_dir/(signature+'.paf')
                    if not paf.exists():
                        tmp = paf.with_suffix('.tmp')
                        run([args.minimap2, '-x', 'asm20', '-c', '--eqx', '--cs',
                             '--secondary=no', '-t', '1', tpath, qpath],
                            cache_dir/'commands.log', output=tmp)
                        tmp.replace(paf)
                    candidates = [parse_alignment(line) for line in paf.read_text().splitlines() if line]
                    if candidates:
                        # A gene must have one contiguous alignment; do not join fragments.
                        best = max(candidates, key=lambda a: (a['alignment_length'], a['matches']))
                        assert best['truth_length'] == target['length']
                        assert best['query_length'] == query['length']
                        alignments[target['key'], query['key']] = {
                            **best, 'paf': str(paf.relative_to(args.output_dir)), 'paf_sha256': sha(paf),
                            'alignment_records': len(candidates)}
            matches, unmatched = assign_copies(targets, queries, alignments)
            records.extend(matches)
            extra.extend(unmatched)
        summary = summarize(records)
        rows.append({**result, 'summary': summary, 'paired_summary': summarize_pairs(records),
                     'genes': records, 'extra_calls': extra})
        print(row['method'], row['mode'], row['depth'], summary['counts'], flush=True)
    result = dict(protocol=manifest['protocol'], reference_id=manifest['reference_id'],
                  genes=list(GENES), truth_genes=truth, truth_copy_count=len(truth),
                  truth_sha256={t['role']: t['sha256'] for t in manifest['truth_files']},
                  truth_self_check=dict(copies=checked, full_length_perfect=checked),
                  immuannot_commit=manifest['immuannot_commit'],
                  reference_dataset=manifest['reference_dataset'],
                  reference_correction=manifest['reference_correction'],
                  minimap2_version=manifest['minimap2_version'],
                  minimap2_sha256=manifest['minimap2_sha256'],
                  reference_sha256=manifest['reference_sha256'],
                  manifest_sha256=sha(args.output_dir/'manifest.json'),
                  alignment_command='minimap2 -x asm20 -c --eqx --cs --secondary=no -t 1 truth_gene.fa inferred_gene.fa',
                  identity_definition='100 * PAF matching bases / PAF alignment block length',
                  full_length_definition='A single alignment spans both entire annotated gene sequences: query_start=truth_start=0, query_end=query_length, truth_end=truth_length.',
                  matching='One-to-one assignment maximizing summed alignment identity; ties prefer more full-length alignments, then greater aligned truth fraction. Parental orientation may differ between genes.',
                  paired_gene_definition=PAIRED_GENE_DEFINITION,
                  rows=rows)
    save(args.output_dir/'genes.json', result)
    if manifest['reference_id'] == DEFAULT_REFERENCE:  # checks specific to the HG002 Q100 benchmark
        verify(args.output_dir/'genes.json', args.input)
    audit = dict(
        annotations={task['sha256']: {
            'gtf': gzip.open(args.output_dir/'annotations'/task['sha256']/'annotation.gtf.gz', 'rt').read(),
            'genes': json.loads((args.output_dir/'annotations'/task['sha256']/'genes.json').read_text()),
        } for task in manifest['tasks']},
        alignments={p.name: p.read_text() for p in sorted(cache_dir.glob('*.paf'))},
    )
    with (args.output_dir/'gene-audit.json.gz').open('wb') as stream:
        with gzip.GzipFile(filename='', mode='wb', fileobj=stream, mtime=0) as compressed:
            compressed.write(json.dumps(audit, sort_keys=True).encode())
    print('Wrote', args.output_dir/'genes.json', flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action', choices=('prepare', 'annotate', 'score'))
    parser.add_argument('--work', type=Path, required=True)
    parser.add_argument('--input', type=Path, required=True)
    parser.add_argument('--output-dir', type=Path, required=True)
    parser.add_argument('--truth-maternal', type=Path, required=True)
    parser.add_argument('--truth-paternal', type=Path, required=True)
    parser.add_argument('--immuannot', type=Path, required=True)
    parser.add_argument('--refdir', type=Path, required=True)
    parser.add_argument('--minimap2', type=Path, required=True)
    parser.add_argument('--threads', type=int, default=3)
    parser.add_argument('--reference-id', default=DEFAULT_REFERENCE,
                        help='truth label; other samples use their DiGi MHC haplotypes (Zenodo 24690644)')
    parser.add_argument('--task', type=int)
    parser.add_argument('--shard', type=int, default=0)
    parser.add_argument('--shards', type=int, default=1)
    args = parser.parse_args()
    assert args.threads > 0 and args.shards > 0 and 0 <= args.shard < args.shards
    globals()[args.action](args)


if __name__ == '__main__':
    main()
