import argparse
import os
import re
import subprocess
import sys

import read_resource_jsons as read_resources

# Write the HGVS codes of each variant in a VEP annotated vcf to a tsv for upload to Mosaic, on MANE transcripts only.
#
# Each code keeps its transcript or protein, at its version, as VEP writes it (ENST00000375437.7:c.123+5G>A,
# ENSP00000364586.2:p.Arg853Gln): a code is only readable against the transcript it was made on, and Mosaic's gene page
# places a variant on the MANE Select protein only when its HGVSp names that protein at the same version.
#
# The MANE transcripts are the ones VEP flags itself (the MANE_SELECT and MANE_PLUS_CLINICAL CSQ fields, from --mane),
# so they always match the versions in VEP's cache. A vcf annotated without them (GRCh37, or one annotated before
# --mane was added) falls back to the MANE list in the toml, matched on the transcript the HGVSc names and its version,
# or on the transcript alone if either is unversioned. A variant on no MANE transcript gets no HGVS codes.
#
# A variant on several MANE transcripts (MANE Select and MANE Plus Clinical, or overlapping genes) gets a code for each,
# comma separated: Mosaic stores each as its own value. The positions of HGVSc, HGVSp and the MANE fields are read from
# the vcf's own CSQ header, so they can't go stale against the Mosaic json.

def main():

  # Parse the command line
  args = parse_command_line()

  # Define the executable bcftools command
  if args.tools_directory:
    if not args.tools_directory.endswith('/'): args.tools_directory = str(args.tools_directory) + '/'
    bcftools = args.tools_directory + 'bcftools/bcftools'
  else:
    bcftools = 'bcftools'

  # Read the mosaicJson file to get the HGVS annotations to upload to Mosaic
  mosaic_info = read_resources.read_mosaic_json(args.mosaic_json, args.reference)
  hgvs = mosaic_info['resources'].get('HGVS')
  if not hgvs: fail('The Mosaic json has no HGVS resource')
  info_field = hgvs.get('info_field') or 'CSQ'
  delimiter = hgvs.get('delimiter')
  if not delimiter: fail('The delimiter field is not provided for resource HGVS, so its annotation cannot be processed')

  # Each annotation is the HGVSc or the HGVSp, from its name or uid
  columns = []
  for annotation, details in hgvs['annotations'].items():
    kind = 'HGVSp' if 'hgvsp' in annotation.lower() or 'hgvsp' in str(details.get('uid', '')).lower() else 'HGVSc'
    columns.append((details['uid'], kind))
  if sorted(kind for _, kind in columns) != ['HGVSc', 'HGVSp']:
    fail('The HGVS resource in the Mosaic json must have one HGVSc and one HGVSp annotation')

  # The positions of the fields in the CSQ, from the vcf header
  csq_fields = get_csq_fields(run([bcftools, 'view', '-h', args.input_vcf]), info_field, delimiter)
  missing = [field for field in ('Feature', 'HGVSc', 'HGVSp') if field not in csq_fields]
  if missing: fail('The ' + info_field + ' field in ' + args.input_vcf + ' is missing the VEP fields: ' + ', '.join(missing))
  index = {field: csq_fields.index(field) for field in csq_fields}
  mane_names = [field for field in ('MANE_SELECT', 'MANE_PLUS_CLINICAL') if field in index]
  mane_fields = [index[field] for field in mane_names]

  # Without VEP's MANE flags, use the MANE list from the toml
  mane_ids = None
  if mane_fields:
    print('MANE transcripts are those VEP flagged in ' + ', '.join(mane_names))
  else:
    mane_ids = read_mane_list(args.toml)
    print('The vcf has no MANE fields from VEP, so transcripts are matched to the MANE list in ' + str(args.toml))

  feature_i = index['Feature']
  code_i = [('HGVSc', index['HGVSc']), ('HGVSp', index['HGVSp'])]
  width = max(index.values()) + 1

  # Open an output tsv file to write annotations to
  output_file = open('hgvs.tsv', 'w')
  print('CHROM\tSTART\tEND\tREF\tALT\t' + '\t'.join(str(uid) for uid, _ in columns), file = output_file)

  # Loop over the records one at a time: the release sites vcf with its CSQ strings is far larger than the job's memory,
  # so it is never read in whole. bcftools drops the records with no CSQ
  counts = {'written': 0, 'no_mane': 0, 'too_long': 0, 'other_version': 0}
  query_format = '%CHROM\t%POS\t%END\t%REF\t%ALT\t%INFO/' + info_field + '\n'
  query = subprocess.Popen([bcftools, 'query', '-i', 'INFO/' + info_field + '!="."', '-f', query_format, str(args.input_vcf)],
                           stdout = subprocess.PIPE, universal_newlines = True)
  for record in query.stdout:
    chrom, pos, end, ref, alt, csq = record.rstrip('\n').split('\t')

    # The codes on each MANE transcript, in the order VEP lists them, each once
    codes = {'HGVSc': [], 'HGVSp': []}
    on_mane = False
    for entry in csq.split(','):
      values = entry.split(delimiter)
      if len(values) < width: continue
      if mane_fields:
        if not any(values[i] for i in mane_fields): continue
      else:
        match = is_mane(transcript_of(values[code_i[0][1]]) or values[feature_i], mane_ids)
        if match == 'other version': counts['other_version'] += 1
        if match != 'yes': continue
      on_mane = True
      for kind, i in code_i:
        code = values[i]
        if ':' not in code: continue
        code = decode(code)
        if len(code) > 254:
          code = 'HGVS code too long'
          counts['too_long'] += 1
        if code not in codes[kind]: codes[kind].append(code)

    if not on_mane:
      counts['no_mane'] += 1
      continue
    if not codes['HGVSc'] and not codes['HGVSp']: continue

    chrom, end = update_coords(chrom, end)
    print('\t'.join([chrom, pos, end, ref, alt] + [','.join(codes[kind]) for _, kind in columns]), file = output_file)
    counts['written'] += 1

  # Fail if bcftools did, rather than leave a partial tsv
  query.stdout.close()
  output_file.close()
  if query.wait() != 0:
    os.remove('hgvs.tsv')
    fail('bcftools query failed (exit code ' + str(query.returncode) + ') on ' + str(args.input_vcf))
  print(str(counts['written']) + ' variants have HGVS codes on MANE transcripts; ' + str(counts['no_mane']) +
        ' variants with a ' + info_field + ' are on no MANE transcript, so have none' +
        ('; ' + str(counts['too_long']) + ' codes over 254 characters were replaced' if counts['too_long'] else '') +
        ('; ' + str(counts['other_version']) + ' transcript calls were on a MANE transcript at another version than the MANE list\'s, so were left out'
         if counts['other_version'] else ''))
  remove_if_empty('hgvs.tsv')

# Input options
def parse_command_line():
  parser = argparse.ArgumentParser(description = 'Write the HGVS codes on MANE transcripts in a VEP annotated vcf to a tsv for Mosaic')

  # Required arguments
  parser.add_argument('--input_vcf', '-i', required = True, metavar = 'string', help = 'The input vcf file to annotate')
  parser.add_argument('--reference', '-r', required = True, metavar = 'string', help = 'The genome reference file used')
  parser.add_argument('--tools_directory', '-s', required = True, metavar = 'string', help = 'The path to the directory where the tools live')
  parser.add_argument('--mosaic_json', '-m', required = True, metavar = 'string', help = 'The json file describing the Mosaic parameters')
  parser.add_argument('--toml', '-t', required = True, metavar = 'string', help = 'The toml file pointing to the MANE list, used if the vcf has no MANE fields from VEP')

  return parser.parse_args()

# Run a command and return its output, failing if the command fails (Python 3.6: no capture_output or text)
def run(command):
  result = subprocess.run(command, stdout = subprocess.PIPE, stderr = subprocess.PIPE, universal_newlines = True)
  if result.returncode != 0: fail('Command failed: ' + ' '.join(command) + '\n' + result.stderr)
  return result.stdout

# The fields in the VEP info field, in order, from its header line, e.g.
# ##INFO=<ID=CSQ,...,Description="Consequence annotations from Ensembl VEP. Format: Allele|Consequence|...">
def get_csq_fields(header, info_field, delimiter):
  for line in header.splitlines():
    if line.startswith('##INFO=<ID=' + info_field + ','):
      match = re.search(r'Format: ([^"]+)"', line)
      if match: return [(field.split() or [''])[0] for field in match.group(1).split(delimiter)]
  fail('The vcf header has no ' + info_field + ' INFO field with a Format')

# The MANE transcripts from the file the toml's [[mane]] section points to, with and without their versions
def read_mane_list(toml):
  mane_file = None
  try:
    with open(toml, 'r') as toml_file:
      for line in toml_file:
        if line.rstrip().startswith('[[mane]]'):

          # The path is the next line after the title
          info = toml_file.readline().rstrip().split('=', 1)
          if len(info) == 2: mane_file = info[1].strip().strip('"')
          break
  except (IOError, OSError):
    fail('The file ' + str(toml) + ' was not found')
  if not mane_file: fail('The toml file did not contain the expected path to the MANE file')
  try:
    with open(mane_file, 'r') as mane:
      ids = set(line.strip() for line in mane if line.strip())
  except (IOError, OSError):
    fail('Failed to open the MANE file ' + str(mane_file) + ' from the toml file')
  if not ids: fail('The MANE file ' + str(mane_file) + ' is empty')
  return {'versioned': ids, 'unversioned': set(i.split('.', 1)[0] for i in ids), 'has_versions': any('.' in i for i in ids)}

# The transcript an HGVSc names (ENST00000375437.7:c.123A>G), which VEP always writes with its version, unlike Feature
def transcript_of(hgvsc):
  return hgvsc.split(':', 1)[0] if ':' in hgvsc else None

# Whether a transcript is MANE: 'yes' if it is in the list at its version, or by its id alone when the transcript or the
# list has no version; 'other version' if the list has it at another version (its sequence may differ, so its codes
# could be wrong for the MANE transcript), else 'no'
def is_mane(transcript, mane_ids):
  if not transcript: return 'no'
  if transcript in mane_ids['versioned']: return 'yes'
  stable_id = transcript.split('.', 1)[0]
  if stable_id not in mane_ids['unversioned']: return 'no'
  return 'yes' if '.' not in transcript or not mane_ids['has_versions'] else 'other version'

# VEP percent-encodes some characters in the INFO field, e.g. "=" in a synonymous HGVSp. A comma stays escaped, as Mosaic
# splits a value on unescaped commas
def decode(value):
  if '%' not in value: return value
  return value.replace('%3D', '=').replace('%3B', ';').replace('%2C', '\\,')

# Strip a "chr" prefix and add one to the end position, as the other annotation tsvs do. Mosaic names the mitochondrial
# chromosome MT
def update_coords(chrom, end):
  if chrom.startswith('chr'): chrom = chrom[3:]
  if chrom == 'M': chrom = 'MT'
  return chrom, str(int(end) + 1)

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
  print(message, file = sys.stderr)
  sys.exit(1)

if __name__ == "__main__":
  main()
