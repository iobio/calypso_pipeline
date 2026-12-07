import argparse
import csv
import gzip
import io
import os
import re
import subprocess
import sys
import zipfile

# Convert the variants tsvs downloaded from one or more Mosaic projects (the /variants/tsv endpoint) into sites only vcf
# files: one for SNVs / Indels and one for SVs / CNVs. A vcf is only written if there are variants of that kind. Variants
# that appear in multiple tsvs (e.g. the same variant in different projects) are only included once. The vcf
# records are built so that the annotation tsvs generated from them map back to exactly the same Mosaic variants:
#   - Mosaic positions are 1-based, so r_start is the vcf POS
#   - Mosaic end positions are exclusive. For SNVs / Indels, r_end is POS + len(REF), which the annotation tsv
#     generator recreates from the vcf END. For SVs, the vcf END is r_end - 1 (generate_sv_annotation_tsv.py adds 1)
#   - SV records have the SV type in the alt column (e.g. DUP). This is written as the SVTYPE and as a symbolic ALT
#     allele (<DUP>), which generate_sv_annotation_tsv.py uses as the SV type in the Mosaic identifier

# The columns required from the Mosaic variants tsv
REQUIRED_COLUMNS = ['id', 'chr', 'r_start', 'r_end', 'ref', 'alt', 'var_type']

# SNVs / Indels have nucleotide REF and ALT alleles. All other records are SVs / CNVs
NUCLEOTIDES = re.compile('^[ACGTN]+$')

# SV types with no meaningful length
NO_SVLEN_TYPES = ['INS', 'BND']

# The order of the non-numeric chromosomes
CHROM_ORDER = {'X': 23, 'Y': 24, 'M': 25, 'MT': 25}

def main():
  parser = argparse.ArgumentParser(description = 'Convert a Mosaic project variants tsv into SNV / Indel and SV vcf files')
  parser.add_argument('--input_tsv', '-i', required = True, nargs = '+', metavar = 'string', help = 'One or more variants tsvs downloaded from Mosaic (may be gzip or zip compressed)')
  parser.add_argument('--output_prefix', '-o', required = True, metavar = 'string', help = 'The prefix (including path) for the output vcf files')
  parser.add_argument('--reference', '-r', required = True, metavar = 'string', help = 'The reference genome (GRCh37 or GRCh38)')
  parser.add_argument('--bcftools', '-b', required = False, default = 'bcftools', metavar = 'string', help = 'The bcftools executable')
  args = parser.parse_args()

  short_vcf, sv_vcf = tsv_to_vcfs(args.input_tsv, args.output_prefix, args.reference, args.bcftools)
  for vcf in [short_vcf, sv_vcf]:
    if vcf:
      print('Wrote ', vcf, sep = '')

# Convert the Mosaic variants tsvs into vcf files. input_tsvs is a single tsv or a list of tsvs. Returns the names of the
# SNV / Indel and SV vcfs, or False for either if there are no variants of that kind
def tsv_to_vcfs(input_tsvs, output_prefix, reference, bcftools):
  if reference not in ['GRCh37', 'GRCh38']:
    fail('Unknown reference: ' + str(reference))
  if isinstance(input_tsvs, str):
    input_tsvs = [input_tsvs]

  # Read the variants from each tsv. Variants already read from a previous tsv are not added again
  short_variants = {}
  sv_variants = {}
  duplicates = 0
  for input_tsv in input_tsvs:
    variants, duplicates_in_tsv = read_variants(read_tsv(input_tsv), reference, short_variants, sv_variants)
    duplicates += duplicates_in_tsv
    if variants == 0:
      warning(str(input_tsv) + ' contains no variants')
    elif len(input_tsvs) > 1:
      print('Read ', variants, ' variants from ', input_tsv, sep = '')
  if duplicates:
    print('Removed ', duplicates, ' duplicate variants', sep = '')
  if not short_variants and not sv_variants:
    fail('The Mosaic project(s) contain no variants')

  short_vcf = False
  if short_variants:
    short_vcf = str(output_prefix) + '_snv_indel.vcf.gz'
    write_vcf(short_vcf, short_variants, reference, bcftools, False)
    print('Found ', len(short_variants), ' SNVs / Indels', sep = '')
  sv_vcf = False
  if sv_variants:
    sv_vcf = str(output_prefix) + '_sv.vcf.gz'
    write_vcf(sv_vcf, sv_variants, reference, bcftools, True)
    print('Found ', len(sv_variants), ' SVs / CNVs', sep = '')

  return short_vcf, sv_vcf

# Read the tsv, which Mosaic may return compressed (gzip or zip)
def read_tsv(input_tsv):
  with open(input_tsv, 'rb') as tsv_file:
    data = tsv_file.read()
  if data[:2] == b'\x1f\x8b':
    data = gzip.decompress(data)
  elif data[:4] == b'PK\x03\x04':
    with zipfile.ZipFile(io.BytesIO(data)) as archive:
      names = [name for name in archive.namelist() if not name.endswith('/')]
      if len(names) != 1:
        fail('Expected a single file in the zipped variants tsv, but found: ' + ', '.join(names))
      data = archive.read(names[0])

  return data.decode('utf-8')

# Parse the variants into the SNV / Indel and SV records. Duplicate variants (within this tsv, or already read from
# another tsv) are only included once. Returns the number of variants in the tsv and the number of duplicates
def read_variants(text, reference, short_variants, sv_variants):
  reader = csv.DictReader(io.StringIO(text), delimiter = '\t')
  missing_columns = [column for column in REQUIRED_COLUMNS if column not in (reader.fieldnames or [])]
  if missing_columns:
    fail('The Mosaic variants tsv is missing the columns: ' + ', '.join(missing_columns) + '. Found columns: ' + ', '.join(reader.fieldnames or []))

  variants = 0
  duplicates = 0
  end_mismatches = 0
  skipped_svs = 0
  for line_number, row in enumerate(reader, start = 2):
    try:
      chrom = vcf_chrom(row['chr'].strip(), reference)
      pos = int(row['r_start'])
      r_end = int(row['r_end'])
    except (ValueError, AttributeError):
      fail('Invalid coordinates on line ' + str(line_number) + ' of the Mosaic variants tsv: ' + str(row))
    ref = row['ref'].strip().upper()
    alt = row['alt'].strip()
    variant_id = row['id'].strip()
    variants += 1

    # SNVs / Indels. The tsv generators use the vcf END (POS + len(REF) - 1) to build the Mosaic end position, so
    # count any variants where this doesn't match Mosaic, as their annotations will not map to the Mosaic variant
    if NUCLEOTIDES.match(ref) and NUCLEOTIDES.match(alt.upper()):
      if pos + len(ref) != r_end:
        end_mismatches += 1
      key = (chrom, pos, ref, alt.upper())
      if key in short_variants:
        duplicates += 1
      else:
        short_variants[key] = variant_id

    # SVs / CNVs. The SV type is the alt column
    else:
      sv_type = alt.strip('<>').upper()
      end = r_end - 1
      if not sv_type or end < pos:
        skipped_svs += 1
        continue
      key = (chrom, pos, ref or 'N', sv_type, end)
      if key in sv_variants:
        duplicates += 1
      else:
        sv_variants[key] = variant_id

  if end_mismatches:
    warning(str(end_mismatches) + ' SNVs / Indels have an end position that does not match their REF allele. Annotations for these variants may not be associated with the Mosaic variants')
  if skipped_svs:
    warning(str(skipped_svs) + ' SVs were skipped as they have no SV type or an end position before the start position')

  return variants, duplicates

# Mosaic chromosomes have no "chr" prefix. Use the chromosome format of the reference: "chr1" for GRCh38, "1" for GRCh37
def vcf_chrom(chrom, reference):
  chrom = chrom[3:] if chrom.startswith('chr') else chrom
  if chrom == '':
    raise ValueError
  if reference == 'GRCh38':
    return 'chrM' if chrom in ['M', 'MT'] else 'chr' + chrom

  return 'MT' if chrom == 'M' else chrom

# Sort chromosomes numerically, then X, Y, MT, then any others alphabetically
def chrom_key(chrom):
  chrom = chrom[3:] if chrom.startswith('chr') else chrom
  if chrom.isdigit():
    return (0, int(chrom), '')
  if chrom in CHROM_ORDER:
    return (0, CHROM_ORDER[chrom], '')

  return (1, 0, chrom)

# Write a sorted, bgzipped and indexed sites only vcf
def write_vcf(vcf, variants, reference, bcftools, is_sv):
  chroms = sorted(set(key[0] for key in variants), key = chrom_key)
  records = sorted(variants.items(), key = lambda item: (chrom_key(item[0][0]), item[0][1]))
  plain_vcf = vcf[:-3] if vcf.endswith('.gz') else vcf + '.tmp'

  with open(plain_vcf, 'w') as output:
    print('##fileformat=VCFv4.2', file = output)
    print('##source=calypso_project_variants', file = output)
    print('##reference=', reference, sep = '', file = output)
    for chrom in chroms:
      print('##contig=<ID=', chrom, '>', sep = '', file = output)
    if is_sv:
      for sv_type in sorted(set(key[3] for key in variants)):
        print('##ALT=<ID=', sv_type, ',Description="', sv_type, ' from the Mosaic project">', sep = '', file = output)
      print('##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type of structural variant">', file = output)
      print('##INFO=<ID=END,Number=1,Type=Integer,Description="End position of the variant">', file = output)
      print('##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="Length of the structural variant">', file = output)
    print('\t'.join(['#CHROM', 'POS', 'ID', 'REF', 'ALT', 'QUAL', 'FILTER', 'INFO']), file = output)

    for key, variant_id in records:
      if is_sv:
        chrom, pos, ref, sv_type, end = key
        info = 'SVTYPE=' + sv_type + ';END=' + str(end)
        if sv_type not in NO_SVLEN_TYPES:
          length = end - pos
          info += ';SVLEN=' + str(-length if sv_type == 'DEL' else length)
        print(chrom, pos, variant_id, ref, '<' + sv_type + '>', '.', 'PASS', info, sep = '\t', file = output)
      else:
        chrom, pos, ref, alt = key
        print(chrom, pos, variant_id, ref, alt, '.', 'PASS', '.', sep = '\t', file = output)

  # Compress and index the vcf
  run([bcftools, 'view', '-O', 'z', '-o', vcf, plain_vcf])
  run([bcftools, 'index', '-t', '-f', vcf])
  os.remove(plain_vcf)

# Run a command, failing if it does not complete successfully
def run(command):
  try:
    result = subprocess.run(command, stdout = subprocess.PIPE, stderr = subprocess.PIPE, universal_newlines = True)
  except FileNotFoundError:
    fail('Could not run ' + str(command[0]))
  if result.returncode != 0:
    fail('Command failed: ' + ' '.join(command) + '\n' + result.stderr.strip())

def warning(message):
  print('WARNING: ', message, sep = '')

def fail(message):
  print('ERROR: ', message, sep = '')
  sys.exit(1)

if __name__ == '__main__':
  main()
