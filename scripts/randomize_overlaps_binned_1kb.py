import pandas as pd
import pyranges as pr
import numpy as np

from pickle import dump

from itertools import combinations

import sys


nrand10 = int(sys.argv[1])

def load_genome_bins(fasta_file, reso):
    
    try:
        return load(open(f'../data/genome/binned_{reso//1000}kb.pickle', 'rb'))
    except:
        pass

    genome = {}
    chromosome = None
    for line in open(fasta_file):
        if line.startswith('>'):
            if chromosome:
                genome[chromosome] = seq
            chromosome = line[1:].strip()
            seq = ''
        else:
            seq += line.strip()
    genome[chromosome] = seq

    genome = dict((c, genome[c]) for c in genome if c not in ['chrY', 'chrM'])

    hreso = reso // 2
    callables = np.array([(c, pos + 1, pos + reso) 
                          for c in genome for pos in range(0, len(genome[c]), reso) 
                          if genome[c][pos:pos + reso].count('N') < 1000], 
                         dtype=[('Chromosome', str, 5), ('Start', np.int32), ('End', np.int32)])
    out = open(f'../data/genome/binned_{reso//1000}kb.pickle', 'wb')
    dump(callables, out)
    out.close()

    return callables


fasta = '../data/genome/Mus_musculus-GRCm38.p6.fa'
reso = 1_000
callables = load_genome_bins(fasta, reso)

c, b, e = zip(*callables)


pr_bins = pr.PyRanges(chromosomes=c, starts=b, ends=e)

marks = ['DIDO3', 
         'Rpb1',       # PolII
         'H3K36me3',   # gene body, active TSS, poised enhancer
         'H3K4me3',    # promoter
         'H3K27ac',    # promoter/enhancer
         'CTCF', 
         'PRC2',       # Polycomb PRC2|
#          'Suz12',      # Polycomb PRC2| Initialize repression,| methylates H3K27me3
         'Ring1B',     # Polycomb PRC1. Stabilizes repression
         'H3K27me3',   # polycomb repression
        ]

pr_marks = {}
for mark in marks:
    pr_marks[mark] = pr.PyRanges(pd.read_csv(f'../data/processed/peaks_{mark}.csv'))

np.random.seed(nrand10)

rng = np.random.default_rng()

rnd_data = {}

step = 20
for nrand in range(nrand10 * step, nrand10 * step + step):
    rnd_data = {}
    pr_randoms = pr_bins[['Chromsome', 'Start', 'End']]
    for mark in marks:
        random_marks = pd.DataFrame(rng.choice(callables, size=len(pr_marks[mark])))
        random_marks = random_marks.drop_duplicates()
        random_marks = pr.PyRanges(random_marks)
        pr_randoms = pr_randoms.count_overlaps(random_marks)
        pr_randoms = pr_randoms.assign(mark, lambda df: df.NumberOverlaps)
        pr_randoms = pr_randoms.drop(drop='NumberOverlaps')
    exec('pr_randoms = pr_randoms['  + ' | '.join("(getattr(pr_randoms, '{}') > 0)".format(mark) for mark in marks) + ']')
    for keys in [i for l in (combinations(marks, i) for i in range(1, 9)) for i in l]:
        exec('aa = sum(' + ' & '.join("(getattr(pr_randoms, '{}') > 0)".format(mark) for mark in keys) + ')')
        rnd_data[keys] = aa

    out = open(f'../results/randomizations/binned_1kb/{nrand}.pickle', 'wb')
    dump(rnd_data, out)
    # out.write(''.join('{}\t{}\n'.format(','.join(k), rnd_data[k]) for k in rnd_data))
    out.close()
