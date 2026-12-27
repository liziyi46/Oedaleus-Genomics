"""python enrichment.py results background_913_eggnog_annotations.tsv

Use the original eggNOG table (#query and KEGG_Pathway). Of the 913
background genes, 249 had KEGG pathway assignments in this annotation.
"""
import csv
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

import pandas as pd
from scipy.stats import false_discovery_control, fisher_exact


def pathways(path, genes):
    # eggNOG lists both ko and map identifiers for the same pathway.
    mapping = {}
    with open(path) as f:
        rows = csv.DictReader((s for s in f if not s.startswith('##')), delimiter='\t')
        for row in rows:
            match = re.search(r'LOCMIG\d+', row['#query'])
            if not match or match[0] not in genes or match[0] in mapping:
                continue
            terms = set()
            for token in re.split('[,;]', row['KEGG_Pathway']):
                key = re.fullmatch(r'(?:ko|map)?(\d{5})', token.strip(), re.I)
                if key:
                    terms.add('ko' + key[1])
            mapping[match[0]] = terms
    return {g: terms for g, terms in mapping.items() if terms}


def enrich(selected, background_counts, total, minimum):
    n = len(selected)
    members = defaultdict(set)
    for gene, terms in selected.items():
        for term in terms:
            members[term].add(gene)

    results = []
    for term, hits in sorted(members.items()):
        a = len(hits)
        if a < minimum:
            continue
        b = background_counts[term]
        counts = [[a, n - a], [b - a, total - n - b + a]]
        p = fisher_exact(counts, alternative='greater').pvalue
        results.append((term, a, n, b, total, (a / n) / (b / total), p, ','.join(sorted(hits))))
    columns = ['term_id', 'candidate_term_count', 'candidate_annotated_total',
               'background_term_count', 'background_annotated_total',
               'fold_enrichment', 'p_value', 'candidate_genes']
    table = pd.DataFrame(results, columns=columns)
    table['FDR'] = false_discovery_control(table.p_value.to_numpy(float), method='bh')
    return table.sort_values(['FDR', 'p_value', 'term_id'])


if __name__ == '__main__':
    folder = Path(sys.argv[1])
    background = set(pd.read_table(folder / 'oa_od_genes.tsv').gene)
    mapping = pathways(sys.argv[2], background)
    if not mapping:
        raise ValueError('No KEGG pathways matched the gene panel')
    counts = Counter(term for terms in mapping.values() for term in terms)
    # Both contrasts use the same annotated background and distinct minimum hit counts.
    for contrast, minimum in [('oa_od', 2), ('cn_mn', 1)]:
        data = pd.read_table(folder / f'{contrast}_genes.tsv')
        candidates = set(data.loc[data.FDR < .05, 'gene'])
        selected = {g: mapping[g] for g in candidates & mapping.keys()}
        result = enrich(selected, counts, len(mapping), minimum)
        result.to_csv(folder / f'{contrast}_kegg.tsv', sep='\t', index=False)
