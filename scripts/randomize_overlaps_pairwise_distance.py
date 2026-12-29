import pandas as pd
import pyranges as pr
import numpy as np

from random import random

from pickle import dump

import sys


nrand10 = int(sys.argv[1])

reso = 1_000

cut_off = 1_000

np.random.seed(nrand10)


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
callables = load_genome_bins(fasta, reso)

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

len_marks = {}
for mark in marks:
    len_marks[mark] = sum(1 for _ in open(f'../data/processed/peaks_{mark}.csv')) - 1


rng = np.random.default_rng()

step = 20
for nrand in range(nrand10 * step, nrand10 * step + step):
    rnd_data = {}
    for nmark, mark1 in enumerate(marks, 1):
        c, b = list(zip(*((c, b + int(random() * reso)) 
                          for c, b, e in rng.choice(callables, size=len_marks[mark1]))))
        tmp_pr1 = pr.PyRanges(chromosomes=c , starts=b, ends=b)
        for mark2 in marks[nmark:]:
            c, b = list(zip(*((c, b + int(random() * reso)) 
                              for c, b, e in rng.choice(callables, size=len_marks[mark2]))))
            tmp_pr2 = pr.PyRanges(chromosomes=c , starts=b, ends=b)
            tmp_pr = tmp_pr1.nearest(tmp_pr2)
            rnd_data[mark1, mark2] = sum(tmp_pr.Distance < cut_off)
    out = open(f'../results/randomizations/pairwise_distance/{nrand}.pickle', 'wb')
    dump(rnd_data, out)
    out.close()
