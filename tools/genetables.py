# Rebuilds the two gene tables the viewer reads:
#   assets/hgnc_aliases.tsv.gz  approved HGNC symbols: symbol, Entrez id, previous|alias symbols (previous first)
#   assets/gene_lengths.tsv.gz  protein-coding genes (HGNC "gene with protein product") by genomic length on GRCh38:
#                               the locus span over all the gene's RefSeq NM_ transcripts on one primary chromosome
#                               (the longest, for genes in both pseudoautosomal regions), longest first
#   python genetables.py <hgnc_complete_set.txt> <ncbiRefSeq.txt.gz> [--write]
# Sources: HGNC complete set (https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt)
# and UCSC hg38 ncbiRefSeq (https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/ncbiRefSeq.txt.gz).
# Without --write it only compares with the tables in assets/.
import sys, csv, gzip, os, re, collections
hgnc_f, refseq_f = sys.argv[1:3]; write = '--write' in sys.argv
A = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'assets') + '/'
csv.field_size_limit(1 << 24)
H = [r for r in csv.DictReader(open(hgnc_f, encoding='utf-8'), delimiter='\t') if r['status'] == 'Approved']
split = lambda s: [x for x in s.strip('"').split('|') if x]
alias_lines = ['# HGNC complete set (genenames.org), approved symbols: symbol, Entrez id, previous|alias symbols']
for r in sorted(H, key=lambda r: r['symbol']):
    alias_lines.append(f"{r['symbol']}\t{r['entrez_id']}\t{'|'.join(split(r['prev_symbol']) + split(r['alias_symbol']))}")
spans = collections.defaultdict(dict)   # symbol -> chrom -> [start, end]
for line in gzip.open(refseq_f, 'rt'):
    p = line.split('\t'); name, chrom, s, e, sym = p[1], p[2], int(p[4]), int(p[5]), p[12]
    if not name.startswith('NM_') or not re.fullmatch(r'chr([0-9]+|X|Y)', chrom): continue
    c = spans[sym].setdefault(chrom, [s, e]); c[0] = min(c[0], s); c[1] = max(c[1], e)
pc = [r for r in H if r['locus_type'] == 'gene with protein product']
rows = sorted(((r['symbol'], r['entrez_id'], max(e - s for s, e in spans[r['symbol']].values())) for r in pc if r['symbol'] in spans), key=lambda x: (-x[2], x[0]))
len_lines = ['# Protein-coding genes (HGNC approved, gene with protein product) by genomic length on GRCh38/hg38:',
             '# gene locus span over all its NCBI RefSeq transcripts (ncbiRefSeq, UCSC). symbol, entrez, length (bp)'] + [f'{s}\t{e}\t{n}' for s, e, n in rows]
def old(name):
    return {l.split('\t')[0]: l.rstrip('\n').split('\t') for l in gzip.open(A + name, 'rt') if not l.startswith('#') and l.strip()}
for name, lines in (('hgnc_aliases.tsv.gz', alias_lines), ('gene_lengths.tsv.gz', len_lines)):
    o = old(name); n = {l.split('\t')[0]: l.split('\t') for l in lines if not l.startswith('#')}
    same = sum(1 for k in n if k in o and o[k] == n[k])
    print(f'{name}: now {len(o)} rows, rebuilt {len(n)}; identical rows {same}; only in the current table {len(set(o) - set(n))}; only in the rebuilt {len(set(n) - set(o))}')
    if name.startswith('gene'):
        both = [k for k in n if k in o]; diff = [k for k in both if o[k][2] != n[k][2]]
        print(f'   lengths differ for {len(diff)} of {len(both)} genes; first: ' + ', '.join(f'{k} {o[k][2]}->{n[k][2]}' for k in diff[:6]))
    if write: open(A + name, 'wb').write(gzip.compress(('\n'.join(lines) + '\n').encode(), 9))
