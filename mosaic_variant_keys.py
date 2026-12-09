"""
The keys Mosaic stores variants under, as its vcf upload computes them (server/analytics/variant-loader.sh),
and as an annotation tsv row must give them to attach to the variant: chromosome, start, end (exclusive) and
alt. Mosaic's annotation upload matches a row on exactly these (not on ref), and silently drops a row whose
variant isn't stored, so a tsv is only as good as its keys.

  chromosome   no "chr" prefix; the mitochondrial chromosome is M (Mosaic's chr map turns chrM, chrMT and MT
               into M)
  short        the vcf after bcftools norm -m - -f <reference> (the normalising upload types, e.g.
               no-validation): POS, END + 1 (END from the REF, or INFO/END if the record has one), ALT
  SV           (sv-no-validation, which does not normalise) POS; END + 1, except that a span SV with a
               one-base REF whose END is its POS ends at POS + |SVLEN|; alt is the SVTYPE, except a CNV's,
               which is CNV:DEL for a <DEL...> ALT, CNV:DUP for a <DUP...> ALT, else CNV
"""

import subprocess

def chromosome(chrom):
  chrom = chrom[3:] if chrom.startswith('chr') else chrom

  return 'M' if chrom in ('MT', 'M') else chrom

def cnv_alt(alt):
  if alt.startswith('<DEL'):
    return 'CNV:DEL'
  if alt.startswith('<DUP'):
    return 'CNV:DUP'

  return 'CNV'

def is_int(value):
  try:
    int(value)
    return True
  except (TypeError, ValueError):
    return False

# The key of one ALT of an SV record, as variant-loader.sh's SV branch stores it
def sv_key(chrom, pos, end, ref, alt, svtype, svlen):
  lengths = [value for value in str(svlen).split(',')]
  length = int(lengths[0]) if lengths and is_int(lengths[0]) else 0
  stop = int(end)
  if stop == int(pos) and len(ref) == 1 and svtype not in ('BND', 'TRA', 'INS'):
    stop = int(pos) + abs(length)

  return (chromosome(chrom), int(pos), stop + 1, cnv_alt(alt) if svtype == 'CNV' else svtype)

# Read the records of a vcf with bcftools query. Yields the fields of each line
def query(bcftools, vcf, query_format, pre = None):
  if pre:
    first = subprocess.Popen(pre + [vcf], stdout = subprocess.PIPE)
    process = subprocess.Popen([bcftools, 'query', '-f', query_format, '-'], stdin = first.stdout, stdout = subprocess.PIPE, universal_newlines = True)
    first.stdout.close()
  else:
    first = None
    process = subprocess.Popen([bcftools, 'query', '-f', query_format, vcf], stdout = subprocess.PIPE, universal_newlines = True)
  for line in process.stdout:
    yield line.rstrip('\n').split('\t')
  if process.wait() != 0 or (first and first.wait() != 0):
    raise RuntimeError('Failed to read ' + vcf)

# The keys of a vcf uploaded with a normalising upload type: {key: (pos, ref, alt) as normalised}
def short_keys(bcftools, vcf, reference):
  keys = {}
  for chrom, pos, end, ref, alts in query(bcftools, vcf, '%CHROM\t%POS\t%END\t%REF\t%ALT\n', [bcftools, 'norm', '-m', '-', '-w', '10000', '-f', reference, '-O', 'u']):
    for alt in alts.split(','):
      keys[(chromosome(chrom), int(pos), int(end) + 1, alt)] = (pos, ref, alt)

  return keys

# The keys of an SV vcf uploaded with sv-no-validation: {key: (pos, end, ALT)}, and a lookup from what Exomiser
# reports of a record ({(chromosome, pos, ALT): [keys]}) to its keys
def sv_keys(bcftools, vcf):
  keys = {}
  lookup = {}
  for chrom, pos, end, ref, alts, svtype, svlen in query(bcftools, vcf, '%CHROM\t%POS\t%END\t%REF\t%ALT\t%SVTYPE\t%SVLEN\n'):
    if svtype == '.':
      continue
    for alt in alts.split(','):
      key = sv_key(chrom, pos, end, ref, alt, svtype, svlen)
      keys[key] = (pos, end, alt)
      lookup.setdefault((chromosome(chrom), int(pos), alt), []).append((int(end), key))

  return keys, lookup

# The Mosaic key of an SV Exomiser reports (chromosome, start, END, ALT as Exomiser gives them), from the vcf
# record it came from: the record at that position with that ALT, preferring the one with that END. None if
# there is none
def exomiser_sv_key(lookup, chrom, start, end, alt):
  candidates = lookup.get((chromosome(chrom), int(start), alt)) or []
  for record_end, key in candidates:
    if record_end == int(end):
      return key

  return candidates[0][1] if candidates else None
