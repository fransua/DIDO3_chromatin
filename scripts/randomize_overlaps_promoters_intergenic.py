import pandas as pd
import pyranges as pr
import numpy as np

from random import random

from pickle import dump, load

import sys


nrand10 = int(sys.argv[1])

reso = 1_000

cut_off = 1_000

intergen_cut = 5_000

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


input_path = '../data/input/'

NCBI_genes = {}
gene_synonyms = {}

fh = open(input_path + 'annotation/GRCm38_NCBI_genes.tsv', 'r')
_ = next(fh)
for line in fh:
    elts = line.split('\t')
    try:
        b, e, s = elts[12:15]
    except ValueError:
        print(line)
        continue
    if 'pseudogene' in line:
        continue
    if '\tpredicted gene' in line:
        continue
    if 'uncharacterized' in line:
        continue
    if 'deletion,' in line:
        continue
    if 'inversion,' in line:
        continue
    if 'translocation,' in line:
        continue
    if 'duplication,' in line:
        continue
    if 'DNA segment,' in line:
        continue
    if 'DNA Segment,' in line:
        continue
    if 'RIKEN cDNA' in line:
        continue
    if 'cDNA RIKEN' in line:
        continue
    if 'Riken cDNA' in line:
        continue
    if 'Rsph10b' in line:
        b, e, s = 143933035, 143985719, 'plus' 
    try:
        if not int(elts[15]) >= 1:
            continue
    except ValueError:
        continue
    g  = elts[5]
    if g.startswith('LOC'):
        continue
    gs = elts[6].split(', ')
    c = elts[10]
    try:
        b = int(b)
        e = int(e)
        if g in NCBI_genes and NCBI_genes[g]['Alternative_name'] == False:
            b = min(b, NCBI_genes[g]['Start_gene'])
            e = max(b, NCBI_genes[g]['End_gene'])
        if s == 'minus':
            s = -1
            tss = e
        else:
            s = 1
            tss = b
        NCBI_genes[g] = {'name': g, 'Chromosome': 'chr' + c, 'strand': s, 
                         'Start_gene': b, 'End_gene': e, 
#                          'Start': b, 'End': e, 
                         'Start': tss, 'End': tss,
                         'Strand': '+' if s == 1 else '-',
                         'Alternative_name': False}
    except ValueError:  # no coordinates
        continue
    for g2 in gs:
        if g2 and not g2 in NCBI_genes:
            gene_synonyms[g2] = g
#             try:
#                 NCBI_genes[g] = {'name': g, 'Chromosome': 'chr' + c, 'strand': s, 
#                                  'Start_gene': b, 'End_gene': e,
#                                  'Start': tss, 'End': tss, 
#                                  'Strand': '+' if s == 1 else '-',
#                                  'Alternative_name': True}
#             except ValueError:  # no coordinates
#                 continue

c = []
b = []
e = []
for gene in NCBI_genes:
    c.append(NCBI_genes[gene]['Chromosome'])
    if NCBI_genes[gene]['Strand'] == '+':
        b.append(NCBI_genes[gene]['Start'] - 1000)
        e.append(NCBI_genes[gene]['Start'])
    else:
        b.append(NCBI_genes[gene]['Start'])
        e.append(NCBI_genes[gene]['Start'] + 1000)
        
promoters = pr.PyRanges(chromosomes=c, starts=b, ends=e)

c = []
b = []
e = []
for gene in NCBI_genes:
    c.append(NCBI_genes[gene]['Chromosome'])
    if NCBI_genes[gene]['Strand'] == '+':
        b.append(NCBI_genes[gene]['Start'] - 1000)
        e.append(NCBI_genes[gene]['End_gene'])
    else:
        b.append(NCBI_genes[gene]['End_gene'])
        e.append(NCBI_genes[gene]['Start'] + 1000)


genes = pr.PyRanges(chromosomes=c, starts=b, ends=e)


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

len_marks = {}
for mark in marks:
    len_marks[mark] = list(pr_marks[mark].End - pr_marks[mark].Start)

del(pr_marks)

rng = np.random.default_rng()

step = 20
for nrand in range(nrand10 * step, nrand10 * step + step):
    rnd_data = {}
    rnd_data_promoter = {}
    rnd_data_intergen = {}
    for nmark, mark1 in enumerate(marks, 1):
        c, b = list(zip(*((c, b + int(random() * reso)) 
                          for c, b, e in rng.choice(callables, size=len(len_marks[mark1])))))
        e = np.array(len_marks[mark1]) + b
        tmp_pr1 = pr.PyRanges(chromosomes=c , starts=b, ends=e)
        for mark2 in marks[nmark:]:
            c, b = list(zip(*((c, b + int(random() * reso)) 
                              for c, b, e in rng.choice(callables, size=len(len_marks[mark2])))))
            e = np.array(len_marks[mark2]) + b
            tmp_pr = tmp_pr1.overlap(pr.PyRanges(chromosomes=c , starts=b, ends=e))
            tmp_dist = tmp_pr.nearest(genes)

            rnd_data[mark1, mark2]          = len(tmp_pr)
            rnd_data_promoter[mark1, mark2] = len(tmp_pr.intersect(promoters))
            rnd_data_intergen[mark1, mark2] = len(tmp_dist[tmp_dist.Distance > intergen_cut])

    for nmark, mark1 in enumerate(marks, 1):
        c, b = list(zip(*((c, b + int(random() * reso)) 
                          for c, b, _ in rng.choice(callables, size=len(len_marks[mark1])))))
        e = np.array(len_marks[mark1]) + b
        tmp_pr1 = pr.PyRanges(chromosomes=c , starts=b, ends=e)
        for mark2 in marks[nmark:]:
            c, b = list(zip(*((c, b + int(random() * reso)) 
                              for c, b, _ in rng.choice(callables, size=len(len_marks[mark2])))))
            e = np.array(len_marks[mark2]) + b
            tmp_pr2 = pr.PyRanges(chromosomes=c , starts=b, ends=e)
            rnd_data[mark1, mark2] = len(tmp_pr1.overlap(tmp_pr2))
    out = open(f'../results/randomizations/promoters_intergenic/{nrand}_all.pickle', 'wb')
    dump(rnd_data, out)
    out.close()
    out = open(f'../results/randomizations/promoters_intergenic/{nrand}_prm.pickle', 'wb')
    dump(rnd_data_promoter, out)
    out.close()
    out = open(f'../results/randomizations/promoters_intergenic/{nrand}_ign.pickle', 'wb')
    dump(rnd_data_intergen, out)
    out.close()
