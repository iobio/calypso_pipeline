from os.path import exists

import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.realpath(__file__)))
import mosaic_variant_keys as keys

# Parse an Exomiser variants.tsv file into a tsv that can be uploaded to Mosaic. The Exomiser annotations are
# semi-public annotations that already exist in Mosaic: their values are specific to the project they are
# uploaded to, so no project specific (private) annotations need to be created. Exomiser runs four ways (SNVs /
# Indels, or SNVs / Indels + SVs, each with or without HPO terms), and each run has its own set of the same 10
# annotations, distinguished by a uid suffix
def main():

  # Parse the command line
  args = parse_command_line()

  # Remove any annotations that are to be excluded from the tsv
  if args.skip_fields:
    for field in args.skip_fields.split(','):
      if field not in exomiser_fields:
        fail('Unknown exomiser annotation to skip: ' + str(field))
      del exomiser_fields[field]

  # Check that the exomiser output file exists
  if not exists(args.input):
    fail('The file ' + str(args.input) + ' was not found')

  # The SV vcf to be uploaded, so that each SV Exomiser reports is keyed as Mosaic stores it (its SVTYPE, or a
  # CNV's direction, from the record)
  sv_lookup = keys.sv_keys(args.bcftools, args.sv_vcf)[1] if args.sv_vcf else None

  # Read the exomiser variants. A variant can appear multiple times (e.g. under different modes of inheritance).
  # Mosaic allows a single value per variant (keyed on chromosome, start, end and alt: a second row with the
  # same key is an error), so keep the values from the best (lowest) rank, but list all of the modes of
  # inheritance
  rows = []
  columns = False
  with open(args.input, 'r') as variants_file:
    for line in variants_file:
      fields = line.rstrip('\n').split('\t')

      # Get the column positions from the header line
      if line.startswith('#'):
        header = [field.lstrip('#') for field in fields]
        missing_columns = [column for column in required_columns if column not in header]
        if missing_columns:
          fail('The exomiser file (' + str(args.input) + ') is missing the columns: ' + ', '.join(missing_columns))
        columns = {column: header.index(column) for column in required_columns}
        continue
      if not columns:
        fail('The exomiser file (' + str(args.input) + ') does not have a header line')

      rows.append((get_variant(fields, columns, sv_lookup), [fields[columns[column]] for column in exomiser_fields.values()],
                   fields[columns['MOI']], float(fields[columns['RANK']])))

  # Short variants as Mosaic stores them: an indel in a repeat is left-aligned on upload, and Exomiser may report
  # it elsewhere in the repeat
  if args.reference:
    short = [index for index, row in enumerate(rows) if not row[0][5]]
    normalised = keys.normalise_short(args.bcftools, args.reference, [(rows[index][0][0], rows[index][0][1], rows[index][0][3], rows[index][0][4]) for index in short])
    for index, (chrom, pos, end, ref, alt) in zip(short, normalised):
      rows[index] = ((chrom, str(pos), str(end), ref, alt, False),) + rows[index][1:]

  variants = {}
  for variant, values, moi, rank in rows:
    variant = variant[:5]
    key = (variant[0], variant[1], variant[2], variant[4])
    if key not in variants:
      variants[key] = {'variant': variant, 'rank': rank, 'values': values, 'moi': [moi]}
    else:
      if rank < variants[key]['rank']:
        variants[key]['rank'] = rank
        variants[key]['values'] = values
      if moi not in variants[key]['moi']:
        variants[key]['moi'].append(moi)

  # Write the variants to the output tsv. The header uses the uid for this exomiser run and the version
  moi_index = list(exomiser_fields.keys()).index('moi') if 'moi' in exomiser_fields else False
  with open(args.output, 'w') as output_file:
    print('CHROM', 'START', 'END', 'REF', 'ALT', '\t'.join(str(uid) + str(args.uid_suffix) + '@' + str(args.version) for uid in exomiser_fields), sep = '\t', file = output_file)
    for record in variants.values():
      values = record['values']
      if moi_index is not False:
        values[moi_index] = ','.join(record['moi'])
      print('\t'.join(record['variant']), '\t'.join(values), sep = '\t', file = output_file)

  # Remove the tsv if there were no variants
  remove_if_empty(args.output)

# Input options
def parse_command_line():
  parser = argparse.ArgumentParser(description='Process the command line')

  # Required arguments
  parser.add_argument('--input', '-i', required = True, metavar = 'string', help = 'The exomiser variants.tsv file')
  parser.add_argument('--output', '-o', required = True, metavar = 'string', help = 'The output tsv file to upload to Mosaic')
  parser.add_argument('--uid_suffix', '-s', required = True, metavar = 'string', choices = allowed_suffixes, help = 'The suffix of the Mosaic annotation uids for this exomiser run. Allowed values: ' + ', '.join(allowed_suffixes))

  # Optional arguments
  parser.add_argument('--skip_fields', '-k', required = False, metavar = 'string', help = 'A comma separated list of annotations (uids without the suffix) to exclude from the tsv')
  parser.add_argument('--version', '-v', required = False, metavar = 'string', default = 'v15.1.0_data-2602_v1', help = 'The Mosaic annotation version to upload to')
  parser.add_argument('--sv_vcf', '-sv', required = False, metavar = 'string', help = 'The SV / CNV vcf that will be uploaded (sv-no-validation), to key each SV as Mosaic stores it. Without it, an SV is keyed by its ALT (a CNV\'s direction is lost)')
  parser.add_argument('--reference', '-r', required = False, metavar = 'string', help = 'The reference fasta (indexed). Short variants are normalised against it (left-aligned) as Mosaic stores them')
  parser.add_argument('--bcftools', '-b', required = False, default = 'bcftools', metavar = 'string', help = 'The bcftools executable. Default: bcftools')

  return parser.parse_args()

# Get the Mosaic variant identifier (CHROM, START, END, REF, ALT) for an exomiser variant: the key Mosaic
# stores it under (see mosaic_variant_keys.py), with the ref, and whether it is an SV. A short variant's key
# is as Exomiser reports it here: main() normalises it when given the reference
def get_variant(fields, columns, sv_lookup = None):
  chrom = keys.chromosome(fields[columns['CONTIG']])
  start = fields[columns['START']]
  end = fields[columns['END']]
  ref = fields[columns['REF']]
  alt = fields[columns['ALT']]

  # Structural variants: from the uploaded SV vcf's record if given. Otherwise by the SV type in the ALT, e.g.
  # <DEL> or <DUP:TANDEM> are DEL and DUP, and breakends are BND
  if alt.startswith('<') or '[' in alt or ']' in alt:
    key = keys.exomiser_sv_key(sv_lookup, chrom, start, end, alt) if sv_lookup is not None else None
    if key:
      return (key[0], str(key[1]), str(key[2]), ref, key[3], True)
    alt = alt.strip('<>').split(':')[0] if alt.startswith('<') else 'BND'
    return (chrom, start, str(int(end) + 1), ref, alt, True)

  # A record with no ALT sequence (only Ns) that the split put in the SV upload, as an SV
  if sv_lookup is not None and keys.unknown_sequence(alt):
    key = keys.exomiser_sv_key(sv_lookup, chrom, start, end, alt)
    if key:
      return (key[0], str(key[1]), str(key[2]), ref, key[3], True)

  # A record with sequence alleles changing the length by keys.sv_min_length or more, which the split put in the SV
  # upload as a symbolic SV (its sequence is never stored): REF is its first base, as uploaded
  if sv_lookup is not None:
    key = keys.exomiser_sequence_sv_key(sv_lookup, chrom, start, ref, alt)
    if key:
      return (key[0], str(key[1]), str(key[2]), ref[:1], key[3], True)

  # For small variants, if the ref or alt allele are 'N', change them to '*'
  ref = '*' if ref == 'N' else ref
  alt = '*' if alt == 'N' else alt

  # The end position is exclusive
  return (chrom, start, str(int(end) + 1), ref, alt, False)

# Delete a tsv that has no records (only a header line), so that empty tsvs are never uploaded to Mosaic
def remove_if_empty(tsv):
  with open(tsv, 'r') as tsv_file:
    tsv_file.readline()
    has_records = tsv_file.readline() != ''
  if not has_records:
    os.remove(tsv)
    print('No records were written to ', tsv, ', so it has been removed', sep = '')

# If the script fails, provide an error message and exit
def fail(message):
  print('ERROR: ', message, sep = '')
  exit(1)

# The suffixes of the Mosaic uids for each exomiser run
allowed_suffixes = ['_snv_indel', '_snv_indel_no_hpo', '_snv_indel_sv', '_snv_indel_sv_no_hpo']

# The Mosaic annotation uids (without the suffix) and the exomiser column they are populated from
exomiser_fields = {'rank': 'RANK',
                   'p_value': 'P-VALUE',
                   'moi': 'MOI',
                   'variant_score': 'EXOMISER_VARIANT_SCORE',
                   'gene_variant_score': 'EXOMISER_GENE_VARIANT_SCORE',
                   'gene_phenotype_score': 'EXOMISER_GENE_PHENO_SCORE',
                   'gene_combined_score': 'EXOMISER_GENE_COMBINED_SCORE',
                   'contributing_variant': 'CONTRIBUTING_VARIANT',
                   'acmg_classification': 'EXOMISER_ACMG_CLASSIFICATION',
                   'acmg_evidence': 'EXOMISER_ACMG_EVIDENCE'}

# All the columns required from the exomiser variants file
required_columns = list(exomiser_fields.values()) + ['CONTIG', 'START', 'END', 'REF', 'ALT']

if __name__ == "__main__":
  main()
