"""
Check that every row of the Exomiser tsvs to be uploaded to Mosaic will attach to a variant: that its key
(chromosome, start, end, alt: what Mosaic's annotation upload matches on) is one Mosaic will store for the
vcfs that will be uploaded. Mosaic silently drops a row whose variant isn't stored, so this is what makes sure
every variant Exomiser reports gets its annotations.

The keys are computed as Mosaic's upload computes them (mosaic_variant_keys.py): the short variant vcfs
(normalising upload, e.g. no-validation) after bcftools norm against the reference, and the SV vcfs
(sv-no-validation) by their SVTYPE, or a CNV's direction.

Exits 1, listing (up to 20 of) the rows that would be dropped, if any.

  python3 check_exomiser_variants.py -r ref.fa -v snv.vcf.gz -v sv_sequence.vcf.gz -s sv.vcf.gz -t exomiser_snv_indel.tsv -t ...
"""

import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.realpath(__file__)))
import mosaic_variant_keys as keys

def main():
  args = parse_command_line()
  known = set()
  try:
    for vcf in args.vcf or []:
      known |= set(keys.short_keys(args.bcftools, vcf, args.reference))
    for vcf in args.sv_vcf or []:
      known |= set(keys.sv_keys(args.bcftools, vcf)[0])
  except RuntimeError as error:
    fail(str(error))

  missing = []
  checked = 0
  for tsv in args.tsv:
    if not os.path.exists(tsv):
      # The parser removes a tsv with no rows
      print('No ', tsv, ' (no Exomiser variants in it)', sep = '')
      continue
    with open(tsv) as tsv_file:
      header = tsv_file.readline().rstrip('\n').split('\t')
      if header[:5] != ['CHROM', 'START', 'END', 'REF', 'ALT']:
        fail(tsv + ' does not start with the columns CHROM, START, END, REF, ALT')
      for line in tsv_file:
        chrom, start, end, ref, alt = line.rstrip('\n').split('\t')[:5]
        checked += 1
        if (chrom, int(start), int(end), alt) not in known:
          missing.append((os.path.basename(tsv), chrom, start, end, ref, alt))

  if missing:
    print('ERROR: ', len(missing), ' of ', checked, ' Exomiser rows match no variant Mosaic will store for the vcfs to upload, so their annotations would be dropped:', sep = '')
    print('  tsv: chromosome start end(exclusive) ref alt')
    for record in missing[:20]:
      print('  ', record[0], ': ', ' '.join(record[1:]), sep = '')
    sys.exit(1)
  print('All ', checked, ' Exomiser rows match a variant Mosaic will store', sep = '')

def fail(message):
  print('ERROR: ', message, sep = '')
  sys.exit(1)

def parse_command_line():
  parser = argparse.ArgumentParser(description = __doc__, formatter_class = argparse.RawDescriptionHelpFormatter)
  parser.add_argument('--reference', '-r', required = True, metavar = 'string', help = 'The reference fasta Mosaic normalises against')
  parser.add_argument('--vcf', '-v', required = False, action = 'append', metavar = 'string', help = 'A vcf that will be uploaded with a normalising upload type (repeat for each)')
  parser.add_argument('--sv_vcf', '-s', required = False, action = 'append', metavar = 'string', help = 'An SV vcf that will be uploaded with sv-no-validation (repeat for each)')
  parser.add_argument('--tsv', '-t', required = True, action = 'append', metavar = 'string', help = 'An Exomiser tsv that will be uploaded (repeat for each)')
  parser.add_argument('--bcftools', '-b', required = False, default = 'bcftools', metavar = 'string', help = 'The bcftools executable. Default: bcftools')

  return parser.parse_args()

if __name__ == '__main__':
  main()
