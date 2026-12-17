#!/usr/bin/env python3
"""Summarise the digester MAG catalogue benchmark: mcrA and routes by organism name.

Genomes are classed by their NCBI organism name, never by mcrA. Every methanogenesis gate requires
mcrA, so counting the mcrA-negative genomes as "non-methanogens" would make zero false positives true
by construction, and would count methanogens with an undetected mcrA as correct negatives.

Usage:
  summarise_catalogue_benchmark.py --work $DB/ad_panel_test/biogas_catalogue [--scored DIR]

--work holds catalogue_taxonomy.tsv (scripts/fetch_biogas_catalogue.sh); --scored is the directory of
*.summary.txt files inside it. Stdlib only.
"""
import argparse
import collections
import pathlib
import re
import sys

# Names too broad to say methanogen or not: a phylum and an order that hold both.
UNRESOLVED = {'Methanobacteriota', 'Thermoplasmatales'}
CLASSES = ('named methanogen lineage', 'archaea with unresolved names', 'all other genomes')
ROUTE = re.compile(r'\[x\]\s+methanogenesis:\s*(\S+)')
MCRA = 'mcrA (master methanogen marker): PRESENT'


def klass(taxon):
    if taxon in UNRESOLVED:
        return CLASSES[1]
    return CLASSES[0] if taxon.startswith('Methano') else CLASSES[2]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--work', required=True, type=pathlib.Path)
    ap.add_argument('--scored', default='scored', help='scored subdirectory of --work (default: scored)')
    args = ap.parse_args()

    taxon = {}
    for line in (args.work / 'catalogue_taxonomy.tsv').open():
        f = line.rstrip('\n').split('\t')
        m = re.search(r'g__([^;]+)', f[1]) if not line.startswith('#') and len(f) > 1 else None
        if m:
            taxon[f[0]] = m.group(1)

    files = sorted((args.work / args.scored).glob('*.summary.txt'))
    if not files:
        sys.exit(f'!! no scored genomes under {args.work / args.scored}')
    count = {c: collections.Counter() for c in CLASSES}
    for p in files:
        acc = p.name[:-len('.summary.txt')]
        if acc not in taxon:
            sys.exit(f'!! {acc} is scored but has no row in catalogue_taxonomy.tsv')
        text, c = p.read_text(), count[klass(taxon[acc])]
        c['genomes'] += 1
        c['mcrA'] += MCRA in text
        c['route'] += bool(ROUTE.search(text))

    print('class\tgenomes\tmcrA_detected\troute_assigned')
    for k in CLASSES:
        print(k, count[k]['genomes'], count[k]['mcrA'], count[k]['route'], sep='\t')


if __name__ == '__main__':
    main()
