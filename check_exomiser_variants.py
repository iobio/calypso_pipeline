"""
Check that every variant in Exomiser's variants.tsv outputs is in the vcfs that will be uploaded to
Mosaic, so that no Exomiser annotation is attached to a variant missing from the project. Variants are
compared as parse_exomiser_variants.py identifies them: short variants by chromosome, position, ref and
alt; structural variants (symbolic or breakend alts) by chromosome, position and SV type.

Short variants are compared after trimming the bases their alleles share, as bcftools norm does when Mosaic
loads a vcf (and as Exomiser does): e.g. a complex record 100 ATGAC / AGG is 101 TGAC / GG. So an Exomiser
variant matches the record it came from however the caller wrote it. Left-alignment is not repeated (it
needs the reference), so an indel the caller didn't left-align could still differ.

Exits 1, listing (up to 20 of) the missing variants, if any is not found.

  python3 check_exomiser_variants.py -v snv.vcf.gz -v sv_filtered.vcf.gz -e run1/x.variants.tsv -e run2/x.variants.tsv
"""

import argparse
import os
import subprocess
import sys

def main():
  args = parse_command_line()
  known = set()
  for vcf in args.vcf:
    known |= vcf_variants(args.bcftools, vcf)

  missing = []
  checked = 0
  for tsv in args.exomiser:
    if not os.path.exists(tsv):
      fail('The exomiser output ' + tsv + ' does not exist')
    for variant in exomiser_variants(tsv):
      checked += 1
      if variant not in known:
        missing.append((os.path.basename(os.path.dirname(tsv)),) + variant)

  if missing:
    print('ERROR: ', len(missing), ' of ', checked, ' exomiser variants are not in the vcfs to upload (', ', '.join(args.vcf), '):', sep = '')
    for record in missing[:20]:
      print('  ', record[0], ': ', ' '.join(str(value) for value in record[1:]), sep = '')
    sys.exit(1)
  print('All ', checked, ' exomiser variants are in the vcfs to upload', sep = '')

# The variants of a vcf, one per alt allele
def vcf_variants(bcftools, vcf):
  variants = set()
  process = subprocess.Popen([bcftools, 'query', '-f', '%CHROM\t%POS\t%REF\t%ALT\n', vcf], stdout = subprocess.PIPE, universal_newlines = True)
  for line in process.stdout:
    chrom, pos, ref, alts = line.rstrip('\n').split('\t')
    for alt in alts.split(','):
      variants.add(variant_key(chrom, pos, ref, alt))
  if process.wait() != 0:
    fail('Failed to read ' + vcf)

  return variants

# The variants of an exomiser variants.tsv
def exomiser_variants(tsv):
  columns = None
  with open(tsv) as tsv_file:
    for line in tsv_file:
      fields = line.rstrip('\n').split('\t')
      if columns is None:
        header = [field.lstrip('#') for field in fields]
        missing = [column for column in ('CONTIG', 'START', 'REF', 'ALT') if column not in header]
        if missing:
          fail(tsv + ' is missing the columns ' + ', '.join(missing))
        columns = {column: header.index(column) for column in header}
        continue
      yield variant_key(fields[columns['CONTIG']], fields[columns['START']], fields[columns['REF']], fields[columns['ALT']])

def variant_key(chrom, pos, ref, alt):
  # As Mosaic stores them: no "chr" prefix, and the mitochondrial chromosome is M (Exomiser writes MT)
  chrom = chrom[3:] if chrom.startswith('chr') else chrom
  chrom = 'M' if chrom == 'MT' else chrom
  if alt.startswith('<'):
    return (chrom, int(pos), 'SV', alt.strip('<>').split(':')[0])
  if '[' in alt or ']' in alt:
    return (chrom, int(pos), 'SV', 'BND')
  ref = '*' if ref == 'N' else ref
  alt = '*' if alt == 'N' else alt
  pos = int(pos)
  if ref != '*' and alt != '*':
    pos, ref, alt = trim(pos, ref, alt)

  return (chrom, pos, ref, alt)

# Trim the bases two alleles share, keeping at least one base in each: first the shared last bases, then
# the shared first bases (moving the position), as bcftools norm does
def trim(pos, ref, alt):
  while len(ref) > 1 and len(alt) > 1 and ref[-1] == alt[-1]:
    ref, alt = ref[:-1], alt[:-1]
  while len(ref) > 1 and len(alt) > 1 and ref[0] == alt[0]:
    ref, alt, pos = ref[1:], alt[1:], pos + 1

  return pos, ref, alt

def fail(message):
  print('ERROR: ', message, sep = '')
  sys.exit(1)

def parse_command_line():
  parser = argparse.ArgumentParser(description = __doc__, formatter_class = argparse.RawDescriptionHelpFormatter)
  parser.add_argument('--vcf', '-v', required = True, action = 'append', metavar = 'string', help = 'A vcf that will be uploaded (repeat for each)')
  parser.add_argument('--exomiser', '-e', required = True, action = 'append', metavar = 'string', help = 'An exomiser variants.tsv (repeat for each run)')
  parser.add_argument('--bcftools', '-b', required = False, default = 'bcftools', metavar = 'string', help = 'The bcftools executable. Default: bcftools')

  return parser.parse_args()

if __name__ == '__main__':
  main()
