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

import os
import re
import subprocess
import tempfile

def chromosome(chrom):
  chrom = chrom[3:] if chrom.startswith('chr') else chrom

  return 'M' if chrom in ('MT', 'M') else chrom

def cnv_alt(alt):
  if alt.startswith('<DEL'):
    return 'CNV:DEL'
  if alt.startswith('<DUP'):
    return 'CNV:DUP'

  return 'CNV'

# A record written with sequence alleles whose length changes by this much or more is an SV: the split uploads it as
# one, symbolic (REF its first base, ALT <SVTYPE>), so its sequence is never stored
sv_min_length = 50

# The length change of a sequence allele record's ALT (0 for a symbolic or breakend ALT). An allele given as '-' is
# empty (a trimmed indel, as Exomiser may report one)
def length_change(ref, alt):
  if alt.startswith('<') or '[' in alt or ']' in alt or alt in ('.', '*'):
    return 0

  return abs(len(ref.strip('-')) - len(alt.strip('-')))

# An allele with no sequence: only Ns (e.g. DRAGEN writes a large deletion starting in a reference gap with ALT N)
def unknown_sequence(allele):
  return bool(allele) and set(allele.upper()) == {'N'}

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
  for chrom, pos, end, ref, alts, svtype, svlen, info in query(bcftools, vcf, '%CHROM\t%POS\t%END\t%REF\t%ALT\t%SVTYPE\t%SVLEN\t%INFO\n'):
    if svtype == '.':
      continue
    for alt in alts.split(','):
      key = sv_key(chrom, pos, end, ref, alt, svtype, svlen)
      keys[key] = (pos, end, alt)
      lookup.setdefault((chromosome(chrom), int(pos), alt), []).append((int(end), key))
      # By length change too, for a sequence allele record the split made symbolic (Exomiser reports its alleles)
      length = net_length_change(svlen, info)
      if alt.startswith('<') and length is not None and length >= sv_min_length:
        entries = lookup.setdefault(('length', chromosome(chrom), length), [])
        if (int(pos), key) not in entries:
          entries.append((int(pos), key))

  return keys, lookup

# The length change of a record's alleles: from its CIGAR, if it has one (inserted less deleted bases: DRAGEN writes
# a complex indel, e.g. CIGAR=1M1I109D, with SVLEN only the larger part, -109, where the alleles change the length
# by 108), else its SVLEN (the first, for several ALTs). None if neither is known
cigar_operation = re.compile(r'(\d+)([MIDNSHP=X])')

def net_length_change(svlen, info):
  for field in str(info).split(';'):
    if field.startswith('CIGAR='):
      operations = cigar_operation.findall(field[len('CIGAR='):].split(',')[0])
      if operations:
        return abs(sum(int(count) for count, operation in operations if operation == 'I') - sum(int(count) for count, operation in operations if operation == 'D'))
  lengths = str(svlen).split(',')

  return abs(int(lengths[0])) if lengths and is_int(lengths[0]) else None

# The Mosaic key of an SV Exomiser reports (chromosome, start, END, ALT as Exomiser gives them), from the vcf
# record it came from: the record at that position with that ALT, preferring the one with that END. None if
# there is none
def exomiser_sv_key(lookup, chrom, start, end, alt):
  candidates = lookup.get((chromosome(chrom), int(start), alt)) or []
  for record_end, key in candidates:
    if record_end == int(end):
      return key

  return candidates[0][1] if candidates else None

# The Mosaic key of a sequence allele SV Exomiser reports (its alleles), which the split uploaded as a symbolic SV:
# the symbolic record with the same length change nearest its position (within sequence_sv_window, as Exomiser may
# trim the padding base or report it elsewhere in a repeat). None if there is none
sequence_sv_window = 1000

def exomiser_sequence_sv_key(lookup, chrom, start, ref, alt):
  length = length_change(ref, alt)
  if length < sv_min_length:
    return None
  candidates = [(abs(pos - int(start)), pos, key) for pos, key in lookup.get(('length', chromosome(chrom), length)) or [] if abs(pos - int(start)) <= sequence_sv_window]

  return min(candidates)[2] if candidates else None

# The reference's name for a Mosaic chromosome (with or without chr; the mitochondrial chromosome as the
# reference has it)
def reference_chromosome(chrom, contigs):
  for name in ([chrom, 'chr' + chrom] + (['MT', 'chrM', 'chrMT'] if chrom == 'M' else [])):
    if name in contigs:
      return name

  return None

# The Mosaic keys of short variants (Mosaic chromosome, pos, ref, alt, e.g. as Exomiser reports them), as the
# normalising upload types store them: bcftools norm -m - -w 10000 -f <reference> left-aligns an indel in a
# repeat, so a variant reported at another position in the repeat moves to where Mosaic has it. Returns
# (chromosome, pos, end (exclusive), ref, alt) for each, in order; a variant on a contig the reference lacks,
# or with a '*' allele, is returned unchanged
def normalise_short(bcftools, reference, variants):
  with open(reference + '.fai') as fai:
    contigs = [line.split('\t')[0] for line in fai]
  order = {contig: index for index, contig in enumerate(contigs)}
  result = [(chrom, int(pos), int(pos) + len(ref), ref, alt) for chrom, pos, ref, alt in variants]
  records = []
  for index, (chrom, pos, ref, alt) in enumerate(variants):
    name = reference_chromosome(chrom, order)
    if name and '*' not in (ref, alt) and ref and alt:
      records.append((order[name], int(pos), name, index, ref, alt))
  if not records:
    return result
  records.sort()
  handle, path = tempfile.mkstemp(suffix = '.vcf')
  try:
    with os.fdopen(handle, 'w') as vcf:
      print('##fileformat=VCFv4.2', file = vcf)
      for contig in contigs:
        print('##contig=<ID=', contig, '>', sep = '', file = vcf)
      print('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO', file = vcf)
      for _, pos, name, index, ref, alt in records:
        print(name, pos, index, ref, alt, '.', '.', '.', sep = '\t', file = vcf)
    # -c w: a ref that doesn't match the reference is left as it is (and the Exomiser check will report it)
    output = subprocess.run([bcftools, 'norm', '-m', '-', '-w', '10000', '-c', 'w', '-f', reference, '-O', 'v', path],
                            stdout = subprocess.PIPE, stderr = subprocess.PIPE, universal_newlines = True)
    if output.returncode != 0:
      raise RuntimeError('bcftools norm failed: ' + output.stderr)
    for line in output.stdout.splitlines():
      if line.startswith('#'):
        continue
      fields = line.split('\t')
      pos, ref, alt = int(fields[1]), fields[3], fields[4]
      result[int(fields[2])] = (chromosome(fields[0]), pos, pos + len(ref), ref, alt)
  finally:
    os.remove(path)

  return result
