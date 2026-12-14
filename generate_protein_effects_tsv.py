import argparse
import os
import re
import subprocess
import sys

# Write the MANE protein effects of each variant in a VEP annotated vcf to a tsv for upload to Mosaic (Mosaic #7263).
# There is one row per variant per MANE transcript (MANE Select, and MANE Plus Clinical where a gene has one), for
# consequences with a protein position. Mosaic matches variants with the same protein change on the structured fields
# (transcript, protein start and end, reference and alternative amino acids), never on the HGVS strings, which are for
# display only. The VEP version is included on every row, as Mosaic only compares protein effects from the same version.
#
# The vcf must be normalised (left-aligned, multi-allelic sites split) before VEP, as calypso.py does, so that START,
# END, REF and ALT match the variant in Mosaic. The coordinates follow the convention of the other annotation tsvs.

# The VEP fields this script reads. calypso.py adds them to the VEP call on GRCh38
REQUIRED_FIELDS = ['Consequence', 'Feature', 'ENSP', 'MANE_SELECT', 'MANE_PLUS_CLINICAL', 'Protein_position', 'Amino_acids', 'Codons', 'HGVSc', 'HGVSp']

HEADER = ['CHROM', 'START', 'END', 'REF', 'ALT', 'TRANSCRIPT', 'PROTEIN_ID', 'REFSEQ_TRANSCRIPT', 'MANE_TYPE', 'PROTEIN_START',
          'PROTEIN_END', 'REF_AA', 'ALT_AA', 'CODONS', 'CONSEQUENCE', 'HGVSC', 'HGVSP', 'VEP_VERSION']

def main():

  # Parse the command line
  args = parse_command_line()

  # Remove any output from a previous run, so a stale tsv is never left behind if no tsv is written
  if os.path.exists(args.output_tsv):
    os.remove(args.output_tsv)

  # Define the executable bcftools command
  if args.tools_directory:
    if not args.tools_directory.endswith('/'): args.tools_directory = str(args.tools_directory) + '/'
    bcftools = args.tools_directory + 'bcftools/bcftools'
  else:
    bcftools = 'bcftools'

  # Get the order of the fields in the VEP info field, and the VEP version, from the vcf header
  header = run([bcftools, 'view', '-h', args.input_vcf])
  csq_fields = get_csq_fields(header, args.info_field)
  vep_version = get_vep_version(header)

  # If the vcf was annotated without the required fields (e.g. --skip_annotation with a vcf annotated before they were
  # added), no tsv can be made. Skip it with a warning rather than failing, so the other annotation tsvs are still made
  missing = [field for field in REQUIRED_FIELDS if field not in csq_fields]
  if missing:
    skip('the ' + args.info_field + ' field in ' + args.input_vcf + ' is missing the VEP fields: ' + ', '.join(missing))
  if not vep_version:
    skip('the vcf header has no ##VEP line, so the VEP version is unknown')
  index = {field: csq_fields.index(field) for field in REQUIRED_FIELDS}

  # Loop over the records and write a row for each MANE transcript with a protein position
  rows = 0
  # The records are streamed one at a time: a release's sites vcf with its CSQ strings is larger than the job's memory
  query = subprocess.Popen([bcftools, 'query', '-i', 'INFO/' + args.info_field + '!="."', '-f',
                            '%CHROM\\t%POS\\t%END\\t%REF\\t%ALT\\t%INFO/' + args.info_field + '\\n', args.input_vcf],
                           stdout = subprocess.PIPE, universal_newlines = True)
  with open(args.output_tsv, 'w') as output:
    print('\t'.join(HEADER), file = output)
    for record in query.stdout:
      chrom, pos, end, ref, alt, csq = record.rstrip('\n').split('\t')
      chrom, end = update_coords(chrom, end)

      # Each comma separated entry is the variant's consequence on one transcript
      for entry in csq.split(','):
        values = entry.split('|')
        value = lambda field: decode(values[index[field]])
        mane_select = value('MANE_SELECT')
        mane_plus_clinical = value('MANE_PLUS_CLINICAL')
        protein_start, protein_end = parse_protein_position(value('Protein_position'))
        if not (mane_select or mane_plus_clinical) or not (protein_start or protein_end): continue
        ref_aa, alt_aa = split_change(value('Amino_acids'))
        print('\t'.join([
          chrom, pos, end, ref, alt,
          value('Feature'),
          value('ENSP'),
          mane_select or mane_plus_clinical,
          'select' if mane_select else 'plus_clinical',
          protein_start,
          protein_end,
          ref_aa,
          alt_aa,
          value('Codons'),
          value('Consequence'),
          value('HGVSc'),
          value('HGVSp'),
          vep_version,
        ]), file = output)
        rows += 1

  # Fail if bcftools did, rather than leave a partial tsv
  query.stdout.close()
  if query.wait() != 0:
    os.remove(args.output_tsv)
    fail('bcftools query failed (exit code ' + str(query.returncode) + ') on ' + args.input_vcf)

  # Remove the tsv if no variants had MANE protein effects
  if rows == 0:
    os.remove(args.output_tsv)
    print('No MANE protein effects were found, so no tsv was written')
  else:
    print(str(rows) + ' MANE protein effects written to ' + args.output_tsv)

# Input options
def parse_command_line():
  parser = argparse.ArgumentParser(description = 'Write the MANE protein effects in a VEP annotated vcf to a tsv for Mosaic')
  parser.add_argument('--input_vcf', '-i', required = True, metavar = 'string', help = 'The VEP annotated vcf file')
  parser.add_argument('--output_tsv', '-o', required = True, metavar = 'string', help = 'The tsv file to write')
  parser.add_argument('--tools_directory', '-s', required = False, metavar = 'string', help = 'The path to the directory where the tools live')
  parser.add_argument('--info_field', '-f', required = False, default = 'CSQ', metavar = 'string', help = 'The INFO field holding the VEP annotations (default: CSQ)')
  return parser.parse_args()

# Run a command and return its output, failing if the command fails (Python 3.6: no capture_output or text)
def run(command):
  result = subprocess.run(command, stdout = subprocess.PIPE, stderr = subprocess.PIPE, universal_newlines = True)
  if result.returncode != 0: fail('Command failed: ' + ' '.join(command) + '\n' + result.stderr)
  return result.stdout

# The fields in the VEP info field, in order, from its header line, e.g.
# ##INFO=<ID=CSQ,...,Description="Consequence annotations from Ensembl VEP. Format: Allele|Consequence|...">
def get_csq_fields(header, info_field):
  for line in header.splitlines():
    if line.startswith('##INFO=<ID=' + info_field + ','):
      match = re.search(r'Format: ([^"]+)"', line)
      if match: return [(field.split() or [''])[0] for field in match.group(1).split('|')]
  return []

# The VEP release that annotated the vcf, from the ##VEP header line, e.g. ##VEP="v113" time=... cache=...
def get_vep_version(header):
  for line in header.splitlines():
    match = re.match(r'##VEP="?v?([^"\s]+)', line)
    if match: return match.group(1)
  return None

# Strip a "chr" prefix and add one to the end position, as the other annotation tsvs do. Mosaic names the mitochondrial
# chromosome MT
def update_coords(chrom, end):
  if chrom.startswith('chr'): chrom = chrom[3:]
  if chrom == 'M': chrom = 'MT'
  return chrom, str(int(end) + 1)

# VEP percent-encodes some characters in the INFO field, e.g. "=" in a synonymous HGVSp
def decode(value):
  return value.replace('%3D', '=').replace('%3B', ';').replace('%2C', ',')

# Protein_position is "156" for a single residue, "369-372" for a range, and may hold "?" for an unknown end, e.g. "?-5"
# or "1-?". An unknown end is left empty. Returns empty strings when there is no protein position
def parse_protein_position(position):
  if not position: return '', ''
  start, _, end = position.partition('-')
  end = end or start
  return (start if start.isdigit() else ''), (end if end.isdigit() else '')

# Amino_acids is "R/H" for a change, or a single value (e.g. "R") when the amino acid is unchanged (synonymous)
def split_change(change):
  if not change: return '', ''
  ref, _, alt = change.partition('/')
  return ref, alt or ref

# Write no tsv, with a warning, and exit without an error
def skip(message):
  print('WARNING: no MANE protein effects tsv was written: ' + message, file = sys.stderr)
  sys.exit(0)

# If the script fails, provide an error message and exit
def fail(message):
  print(message, file = sys.stderr)
  sys.exit(1)

if __name__ == "__main__":
  main()
