from argparse                        import ArgumentParser


def main():
    opts        = get_options()

    fh = open(opts.inmat, 'r')

    out = open(opts.outfile, 'w')

    chromosomes = []
    for line in fh:
        out.write(line)
        if line.startswith('# RESOLUTION'):
            resolution = int(line.split()[-1])
            break
        cname, clen = line.split()[-2:]
        chromosomes.append((cname, int(clen)))

    badcols = next(fh)
    out.write(badcols)

    beg, end = map(int, opts.window.split('-'))
    beg //= resolution
    end //= resolution

    chrom_bin = {}
    counter = 0
    for cname, clen in chromosomes:
        clen = clen // resolution + 1
        chrom_bin.update((i, counter) for i in range(counter, counter + clen))
        counter += clen

    for line in fh:
        b1, b2 = map(int, line.split('\t', 2)[:2])
        cb1 = chrom_bin[b1]
        cb2 = chrom_bin[b2]

        if cb1 != cb2:
            continue

        b1 += cb1
        b2 += cb2

        if not beg <= b2 - b1 <= end:
            continue

        out.write(line)
    out.close()


def get_options():
    parser = ArgumentParser()

    parser.add_argument('-i', dest='inmat', required=True, default=False,
                        help='Input TSV file')
    parser.add_argument('-o', '--out', dest='outfile', required=True, default=False,
                        help='Output file to store counts')
    parser.add_argument('-w', '--window', dest='window', required=False,
                        default='all', metavar='INT-INT', type=str,
                        help='''[%(default)s] If only interested in some
                        intervals to check: "-w 1000000-2000000"
                        correspond to the window interval, from 1Mb to 2Mb.
                        Use "-w inter" for inter-chromosomal regions, "-w intra" for
                        intra-chromosomal, "-w all" for all combinations
                        (without distance restriction)''')
    opts = parser.parse_args()

    return opts


if __name__ == '__main__':
    exit(main())
