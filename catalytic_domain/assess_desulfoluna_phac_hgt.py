"""Are the Desulfoluna MAG's phaC copies consistent with horizontal transfer?

No BLAST, no NCBI and no nucleotide sequence is available locally, so this does
the part that can be done rigorously with what the project already holds: the
all-vs-all MMseqs2 search of every atlas phaC against every other
(catalytic_domain/selfsearch/hits.tsv), joined to GTDB taxonomy.

The question each copy is asked is the standard one for a transfer candidate:
is its nearest relative in the same phylum as the genome carrying it? A gene
inherited vertically sits closest to relatives in its own lineage. A gene whose
closest relatives are in a different phylum, at an identity far above what that
phylum-level distance would predict, is a transfer candidate.

What this cannot settle, stated plainly because the limits matter more than the
ranking: the search pool is ocean metagenome phaC only, so a donor outside this
catalogue is invisible and "no close outside-phylum relative" is weak evidence
of anything. Nucleotide composition (GC, codon usage) and mobile-element
context, which is where direct evidence of recent acquisition would come from,
need sequence this repository does not carry.

Usage:
    ./.venv/bin/python catalytic_domain/assess_desulfoluna_phac_hgt.py
"""
import csv
import sys
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
FA = ROOT / 'PHA_bioprospecting/omdb_search/results'
sys.path.insert(0, str(ROOT / 'figures/scripts'))
import _phac_qc  # noqa: E402

csv.field_size_limit(1 << 30)
PREFIX = 'OMDBv2.0_AA_G_NR100_'
GENOME = 'CARD22-1_SAMN24292811_MAG_00000010'
HOST_PHYLUM = 'Desulfobacterota'
HOST_GENUS = 'Desulfoluna'
TOP_N = 12
OUT = ROOT / 'catalytic_domain/desulfoluna_phac_hgt.tsv'


def short(target_id):
    return target_id[len(PREFIX):].lstrip('0')


print('loading the genome\'s phaC copies')
copies = []
with open(ROOT / 'figures/card22_desulfoluna_phac_paralogs.tsv', newline='') as f:
    for row in csv.DictReader(f, delimiter='\t'):
        copies.append(row)
copy_ids = {row['target_id'] for row in copies}
print(f'  {len(copies)} copies: {", ".join(short(r["target_id"]) for r in copies)}')

bad = _phac_qc.load_bad_targets()

print('mapping proteins to genomes and taxonomy')
taxonomy = {}
with open(FA / 'omdb_all_genome_taxonomy.tsv', newline='') as f:
    for row in csv.DictReader(f, delimiter='\t'):
        taxonomy[row['genome']] = (row.get('gtdb_phylum') or '', row.get('gtdb_genus') or '')

target_genomes = defaultdict(set)
with open(ROOT / 'phaC_all_genomes_from_nr100_clusters.tsv', newline='') as f:
    r = csv.reader(f, delimiter='\t')
    next(r)
    for target_id, genome in r:
        if target_id not in bad:
            target_genomes[target_id].add(genome)


def taxon_of(target_id):
    """The phylum and genus most often seen among the genomes carrying it."""
    phyla, genera = Counter(), Counter()
    for genome in target_genomes.get(target_id, ()):
        phylum, genus = taxonomy.get(genome, ('', ''))
        if phylum:
            phyla[phylum] += 1
        if genus:
            genera[genus] += 1
    return (phyla.most_common(1)[0][0] if phyla else '?',
            genera.most_common(1)[0][0] if genera else '?',
            len(target_genomes.get(target_id, ())))


print('reading the all-vs-all search for these copies')
hits = defaultdict(list)
with open(ROOT / 'catalytic_domain/selfsearch/hits.tsv', newline='') as f:
    reader = csv.DictReader(f, delimiter='\t')
    for row in reader:
        query = row['query']
        if query not in copy_ids:
            continue
        target = row['target']
        if target == query or target in bad:
            continue
        hits[query].append({
            'target': target, 'pident': float(row['pident']), 'bits': float(row['bits']),
            'evalue': row['evalue'], 'qcov': float(row['qcov']), 'tcov': float(row['tcov']),
        })
for query in hits:
    hits[query].sort(key=lambda h: -h['bits'])
print(f'  {sum(len(v) for v in hits.values())} hits across {len(hits)} copies')

print('reading 70% cluster membership')
cluster_of, cluster_members = {}, defaultdict(list)
with open(FA / 'phaC_cluster0.7_cluster.tsv', newline='') as f:
    for cluster_id, target_id in csv.reader(f, delimiter='\t'):
        if target_id in bad:
            continue
        cluster_of[target_id] = cluster_id
        cluster_members[cluster_id].append(target_id)

rows_out = []
print()
for copy in copies:
    tid = copy['target_id']
    label = short(tid)
    own_hits = hits.get(tid, [])
    cluster = cluster_of.get(tid, '')
    members = [m for m in cluster_members.get(cluster, []) if m != tid]
    cluster_phyla = Counter(taxon_of(m)[0] for m in members)

    print('=' * 78)
    print(f'copy {label}  ({copy["protein_length_aa"]} aa, class-relative '
          f'{copy["best_class_relative"]}, triad_complete={copy["triad_complete"]})')
    print(f'  70% cluster {short(cluster)}: {len(members)} other proteins'
          + (f' -- {dict(cluster_phyla.most_common(4))}' if members else ' (singleton)'))

    if not own_hits:
        print('  no hits in the all-vs-all search')
        continue

    same, other = None, None
    for hit in own_hits:
        phylum, genus, n = taxon_of(hit['target'])
        if phylum == HOST_PHYLUM and same is None:
            same = (hit, phylum, genus, n)
        if phylum not in (HOST_PHYLUM, '?') and other is None:
            other = (hit, phylum, genus, n)
        if same and other:
            break

    print(f'  top {min(TOP_N, len(own_hits))} relatives in the atlas:')
    for hit in own_hits[:TOP_N]:
        phylum, genus, n = taxon_of(hit['target'])
        mark = ' ' if phylum == HOST_PHYLUM else '*'
        print(f'   {mark} {hit["pident"]:5.1f}% id  bits {hit["bits"]:6.0f}  '
              f'{phylum:22s} {genus:24s} ({n} genome{"s" if n != 1 else ""})')

    best_same = f'{same[0]["pident"]:.1f}% ({same[2]})' if same else 'none'
    best_other = (f'{other[0]["pident"]:.1f}% ({other[1]} / {other[2]})' if other else 'none')
    gap = (other[0]['pident'] - same[0]['pident']) if (same and other) else None
    print(f'  closest {HOST_PHYLUM}: {best_same}')
    print(f'  closest other phylum:  {best_other}')
    if gap is not None:
        verdict = ('outside-phylum relative is CLOSER' if gap > 0
                   else 'own phylum is closer')
        print(f'  -> {verdict} by {abs(gap):.1f} points')
    print()

    rows_out.append({
        'copy': label,
        'length_aa': copy['protein_length_aa'],
        'class_relative': copy['best_class_relative'],
        'triad_complete': copy['triad_complete'],
        'cluster': short(cluster),
        'cluster_other_members': len(members),
        'cluster_phyla': ';'.join(f'{k}:{v}' for k, v in cluster_phyla.most_common()),
        'n_hits': len(own_hits),
        'top_pident': f'{own_hits[0]["pident"]:.1f}',
        'top_phylum': taxon_of(own_hits[0]['target'])[0],
        'top_genus': taxon_of(own_hits[0]['target'])[1],
        'best_same_phylum_pident': f'{same[0]["pident"]:.1f}' if same else '',
        'best_same_phylum_genus': same[2] if same else '',
        'best_other_phylum_pident': f'{other[0]["pident"]:.1f}' if other else '',
        'best_other_phylum': other[1] if other else '',
        'best_other_phylum_genus': other[2] if other else '',
        'outside_minus_own': f'{gap:+.1f}' if gap is not None else '',
    })

with open(OUT, 'w', newline='') as f:
    writer = csv.DictWriter(f, fieldnames=list(rows_out[0]), delimiter='\t', lineterminator='\n')
    writer.writeheader()
    writer.writerows(rows_out)
print('=' * 78)
print(f'wrote {OUT}')

# The sequences, for a search against a pool this repository does not hold --
# NCBI nr above all, where a donor outside the ocean catalogue could show up.
# Headers carry what is needed to read a hit table without coming back here.
FASTA = ROOT / 'catalytic_domain/desulfoluna_phac_copies.faa'
SEQUENCE_FILES = [
    FA / 'phaC_cluster_sequences.faa',
    FA / 'phaC_all_representatives_filtered.faa',
    FA / 'phaC_all_representatives.faa',
]
sequences = {}
for path in SEQUENCE_FILES:
    if not path.exists():
        continue
    name, chunks = None, []
    with open(path) as handle:
        for line in handle:
            if line.startswith('>'):
                if name in copy_ids and name not in sequences:
                    sequences[name] = ''.join(chunks)
                name, chunks = line[1:].split()[0], []
            else:
                chunks.append(line.strip())
    if name in copy_ids and name not in sequences:
        sequences[name] = ''.join(chunks)

missing = copy_ids - set(sequences)
with open(FASTA, 'w') as f:
    for copy in copies:
        tid = copy['target_id']
        if tid not in sequences:
            continue
        f.write(f">{short(tid)} {GENOME} {copy['protein_length_aa']}aa "
                f"class_relative={copy['best_class_relative']} "
                f"triad_complete={copy['triad_complete']} "
                f"scaffold={copy['own_scaffold']}:{copy['own_gene_index']}\n")
        seq = sequences[tid]
        for i in range(0, len(seq), 60):
            f.write(seq[i:i + 60] + '\n')
print(f'wrote {FASTA} ({len(sequences)} of {len(copies)} sequences'
      + (f'; missing {", ".join(short(m) for m in sorted(missing))}' if missing else '') + ')')
