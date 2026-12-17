#!/usr/bin/env python3
"""Check KMC-based QV against direct canonical k-mer enumeration on small FASTAs."""
from collections import Counter
import json
import os
from pathlib import Path
import random
import shutil
import tempfile

import qv


def reverse_complement(sequence):
    return sequence.translate(str.maketrans('ACGT', 'TGCA'))[::-1]


def kmers(sequences):
    for sequence in sequences:
        for start in range(len(sequence)-qv.K+1):
            word = sequence[start:start+qv.K]
            if set(word) <= set('ACGT'):
                yield min(word, reverse_complement(word))


def main():
    qv.KMC = Path(shutil.which(os.environ.get('KMC', 'kmc')) or os.environ['KMC'])
    qv.KMC_TOOLS = Path(shutil.which(os.environ.get('KMC_TOOLS', 'kmc_tools'))
                        or os.environ['KMC_TOOLS'])
    rng = random.Random(814)
    maternal = ''.join(rng.choices('ACGT', k=160))
    paternal = maternal[:65] + reverse_complement(maternal[65]) + maternal[66:]
    truth = [maternal, paternal, 'ACGT'*30]
    query = [maternal[:45] + reverse_complement(paternal) + maternal[:45],
             maternal[:44] + 'NN' + paternal[28:80], maternal[:19], 'ACGT'*50]
    trusted = set(kmers(truth))
    expected = Counter(kmers(query))
    absent = sum(count for word, count in expected.items() if word not in trusted)
    with tempfile.TemporaryDirectory(prefix='q100-qv-check-') as directory:
        root = Path(directory)
        log = root/'commands.log'
        for name, sequences in [('truth', truth), ('query', query)]:
            fasta = root/(name+'.fa')
            fasta.write_text(''.join(f'>{i}\n{s}\n' for i,s in enumerate(sequences)))
            stats = qv.count(fasta, root/name, log, presence=name=='truth', threads=2, memory=2)
            assert stats['#Total_sequences'] == len(sequences)
            assert stats['#Total no. of k-mers'] == sum(1 for _ in kmers(sequences))
        qv.run([qv.KMC_TOOLS, '-t2', 'simple', root/'query', root/'truth',
                'kmers_subtract', root/'errors', '-cs1000000000'], log)
        assert qv.total_count(root/'errors', log) == absent
        assert qv.total_count(root/'query', log) == sum(expected.values())
        assert qv.fasta_stats(root/'query.fa')['windows'] == sum(expected.values())
    assert qv.from_counts(0, 0)['QV'] is None
    assert qv.from_counts(0, 100)['QV'] == 'Inf'
    assert qv.from_counts(100, 100)['QV'] == 0
    print(json.dumps(dict(status='PASS', **qv.from_counts(absent, sum(expected.values())))))


if __name__ == '__main__':
    main()
