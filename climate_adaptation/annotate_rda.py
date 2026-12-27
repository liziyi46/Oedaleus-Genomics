"""python annotate_rda.py results/official_candidate_snps.tsv genes.gff3.gz genes.tsv"""

import csv
import gzip
import re
import sys
from bisect import bisect_left
from collections import defaultdict
from urllib.parse import unquote


def chromosome(name):
    m = re.fullmatch(r'(?:chr|chromosome|linkage[_ -]?group|LG)[_ -]?(\d+)', name, re.I)
    return 'LG' + str(int(m[1])) if m else name


def gene_id(attributes):
    fields = dict(re.findall(r'(?:^|;)\s*([^;=\s]+)[= ]+([^;]+)', attributes))
    for key in ('gene_id', 'ID', 'locus_tag', 'Name'):
        if fields.get(key):
            name = unquote(fields[key].strip('"')).split()[0]
            return re.sub(r'^(?:gene|rna|transcript|cds)[:-]', '', name)
    raise ValueError('Missing gene identifier: ' + attributes)


def annotate(candidates, gff, output):
    sites, hits = defaultdict(list), defaultdict(set)
    pvalues = {}
    with open(candidates) as f:
        rows = csv.DictReader(f, delimiter='\t')
        if not {'variant_id', 'p.value'}.issubset(rows.fieldnames or []):
            raise ValueError('Expected variant_id and p.value columns')
        for row in rows:
            variant, p = row['variant_id'], row['p.value']
            chrom, pos, *_ = variant.split(':')
            if variant in pvalues or int(pos) < 1 or not 0 <= float(p) <= 1:
                raise ValueError('Duplicate or invalid candidate: ' + variant)
            sites[chromosome(chrom)].append((int(pos), variant))
            pvalues[variant] = p
    for group in sites.values():
        group.sort()

    genes = {}
    opener = gzip.open if gff.endswith('.gz') else open
    with opener(gff, 'rt') as f:
        for line in f:
            if line.startswith('##FASTA'):
                break
            fields = line.rstrip().split('\t')
            if len(fields) != 9 or fields[2].lower() != 'gene' or line.startswith('#'):
                continue
            chrom = chromosome(fields[0])
            if chrom not in sites:
                continue
            start, end = map(int, fields[3:5])
            gene = gene_id(fields[8])
            region = (chrom, start, end)
            if start < 1 or end < start or genes.setdefault(gene, region) != region:
                raise ValueError('Invalid or conflicting coordinates for ' + gene)
            # Both endpoints are included in GFF3 coordinates.
            group = sites[chrom]
            for _, variant in group[bisect_left(group, (start,)):bisect_left(group, (end + 1,))]:
                hits[variant].add(gene)
    missing = set(sites) - {region[0] for region in genes.values()}
    if missing:
        raise ValueError('No gene records for ' + ', '.join(sorted(missing)))

    with open(output, 'w', newline='') as f:
        writer = csv.writer(f, delimiter='\t', lineterminator='\n')
        writer.writerow(['variant_id', 'p.value', 'gene_id'])
        for variant, p in pvalues.items():
            for gene in sorted(hits[variant]) or ['']:
                writer.writerow([variant, p, gene])


if __name__ == '__main__':
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    annotate(*sys.argv[1:])
