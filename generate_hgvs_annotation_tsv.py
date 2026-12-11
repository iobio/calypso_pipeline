from datetime import date
from os.path import exists
from sys import path
from pprint import pprint

import argparse
import os
import subprocess
import sys

import read_resource_jsons as read_resources

def main():

  # Parse the command line
  args = parse_command_line()

  # Define the executable bcftools command
  if args.tools_directory:
    if not args.tools_directory.endswith('/'): args.tools_directory = str(args.tools_directory) + '/'
    bcftools = args.tools_directory + 'bcftools/bcftools'
  else:
    bcftools = 'bcftools'

  # Read the mosaicJson file to get information on how to process different annotations
  mosaic_info = read_resources.read_mosaic_json(args.mosaic_json, args.reference)

  # Open the toml file and get the path to the toml file
  mane_file = False
  try:
    with open(args.toml, 'r') as file:
      for line in file:
        if line.rstrip().startswith('[[mane]]'):

          # The path is the next line after the title
          info = file.readline().rstrip().split('=')
          mane_file = info[1].rstrip('"').strip('"')
          break
  except FileNotFoundError:
    fail('The file ' + str(args.toml) + ' was not found')
  if not mane_file:
    fail('The toml file did not contain the expected path to the MANE file')

  # Open an output tsv file to write annotations to
  outputFile = open('hgvs.tsv', 'w')

  # Loop over the annotations that are to be uploaded to Mosaic for this resource and get the annotation name, uid and
  # type
  annotations = {}
  uids        = []
  for annotation in mosaic_info['resources']['HGVS']['annotations']:
    uid     = mosaic_info['resources']['HGVS']['annotations'][annotation]['uid']
    tagType = mosaic_info['resources']['HGVS']['annotations'][annotation]['type']
    annotations[annotation] = {'uid': uid, 'type': tagType}

  # Write the header line to the tsv file
  print('CHROM\tSTART\tEND\tREF\tALT\t', '\t'.join(str(x['uid']) for x in annotations.values()), sep = '', file = outputFile)

  # Check that the delimiter is provided to determine how to split up the compound annotation. If it is not set, then provide a
  # warning and do not preceed with this annotation
  try:
    delimiter = mosaic_info['resources']['HGVS']['delimiter']
  except:
    fail('The delimiter field is not provided for resource ' + str(resource) + ' and so its annotation cannot be processed.')

  # Get all the MANE transcript ids
  try:
    mane = open(mane_file, 'r')
  except FileNotFoundError:
    fail('Failed to open Mane file from toml file')
  # (a set: every transcript of every record is looked up)
  maneIds = set(record.rstrip() for record in mane)
  mane.close()
  
  # Loop over all records in the vcf file, one at a time: the release sites vcf with its CSQ strings is far
  # larger than the job's memory, so it is never read in whole
  query_format = '%CHROM\t%POS\t%END\t%REF\t%ALT\t%INFO/' + mosaic_info['resources']['HGVS']['info_field'] + '\n'
  query = subprocess.Popen([bcftools, 'query', '-f', query_format, str(args.input_vcf)], stdout = subprocess.PIPE, universal_newlines = True)
  for record in query.stdout:

    # Split the record on tabs
    fields = record.rstrip().split('\t')
  
    # If all values are '.', this line can be ignored
    uniqueValues = set(fields[5:])
    if len(uniqueValues) == 1 and list(uniqueValues)[0] == '.':
      continue

    # Update the chromosome and position
    fields[0], fields[2] = updateCoords(fields[0], fields[2])

    # If there are multiple annotations, e.g. there could be HGVS codes for multiple transcripts, break the
    # annotations up
    hgvsFields    = fields.pop()
    combinedCodes = hgvsFields.split(',') if ',' in hgvsFields else [hgvsFields]
    positions = []
    for annotation in mosaic_info['resources']['HGVS']['annotations']:
      position = mosaic_info['resources']['HGVS']['annotations'][annotation]['position']
      if position:
        positions.append(position)

    # Loop over the HGVS annotations
    options       = {}
    optionalCodes = {}
    for i, code in enumerate(combinedCodes):
      options[i]       = False
      hgvsCodes        = code.split(delimiter)
      optionalCodes[i] = {}
      for position in positions:
        fullCode = hgvsCodes[int(position) - 1]
        hgvsCode = fullCode.split(':')
        if not fullCode: continue
        if '%' in hgvsCode[1]: hgvsCode[1] = hgvsCode[1].replace('%3D', '=')
        if hgvsCode[0] in maneIds: options[i] = True
        optionalCodes[i][position] = hgvsCode
      if len(optionalCodes[i]) != 2 and options[i]: options[i] = 'mane'
      elif len(optionalCodes[i]) == 2 and not options[i]: options[i] = 'nonmane'
      elif len(optionalCodes[i]) == 0: del optionalCodes[i]

    # If no options were found (e.g. the HGVS codes were empty), skip this field
    if len(optionalCodes) == 0: continue

    # Loop over the available HGVS codes and choose the best option
    topChoices = []
    for i in options:
      if options[i] == True: topChoices.append(i)

    # If there was a single top choice, use this:
    if len(topChoices) == 1:
      fields = updateFields(fields, optionalCodes[topChoices[0]][positions[0]][1])
      fields = updateFields(fields, optionalCodes[topChoices[0]][positions[1]][1])

    # If there are multiple top choices, include all of them. These will likely come from different, overlapping genes
    elif len(topChoices) > 1:
      code = ''
      for i in topChoices: code += str(optionalCodes[i][positions[0]][1]) + ','
      fields = updateFields(fields, code.rstrip(','))

      code = ''
      for i in topChoices: code += str(optionalCodes[i][positions[1]][1]) + ','
      fields = updateFields(fields, code.rstrip(','))

    # If there are no top choices, look for MANE transcripts, but records that don't have both a c. and a p.
    else:
      maneChoices = []
      for i in options:
        if options[i] == 'mane': maneChoices.append(i)

      # If there was a single mane, use this, otherwise pick from the options if there are
      # multiple. If there are no manes, move to non-mane transcripts that have both a c. and p.
      if len(maneChoices) == 1:
        if positions[0] in optionalCodes[maneChoices[0]]: fields = updateFields(fields, optionalCodes[maneChoices[0]][positions[0]][1])
        else: fields.append('')
        if positions[1] in optionalCodes[maneChoices[0]]: fields = updateFields(fields, optionalCodes[maneChoices[0]][positions[1]][1])
        else: fields.append('')
      elif len(maneChoices) > 1:
        i = list(optionalCodes.keys())[0]
        if positions[0] in optionalCodes[i]: fields = updateFields(fields, optionalCodes[i][positions[0]][1])
        else: fields.append('')
        if positions[1] in optionalCodes[i]: fields = updateFields(fields, optionalCodes[i][positions[1]][1])
        else: fields.append('')
      else:
        nonManeChoices = []
        for i in options:
          if options[i] == 'nonmane': nonManeChoices.append(i)

        # Look through the options as before
        if len(nonManeChoices) == 1:
          if positions[0] in optionalCodes[nonManeChoices[0]]: fields = updateFields(fields, optionalCodes[nonManeChoices[0]][positions[0]][1])
          else: fields.append('')
          if positions[1] in optionalCodes[nonManeChoices[0]]: fields = updateFields(fields, optionalCodes[nonManeChoices[0]][positions[1]][1])
          else: fields.append('')
        elif len(nonManeChoices) > 1:
          i = list(optionalCodes.keys())[0]
          if positions[0] in optionalCodes[i]: fields = updateFields(fields, optionalCodes[i][positions[0]][1])
          else: fields.append('')
          if positions[1] in optionalCodes[i]: fields = updateFields(fields, optionalCodes[i][positions[1]][1])
          else: fields.append('')
        else:

          # If there is a single non mane, use it, otherwise just take the first value
          if len(optionalCodes) >= 1:
            i = list(optionalCodes.keys())[0]
            if positions[0] in optionalCodes[i]: fields = updateFields(fields, optionalCodes[i][positions[0]][1])
            else: fields.append('')
            if positions[1] in optionalCodes[i]: fields = updateFields(fields, optionalCodes[i][positions[1]][1])
            else: fields.append('')
  
    print('\t'.join(fields), file = outputFile)

  # Fail if bcftools did, rather than leave a partial tsv
  query.stdout.close()
  if query.wait() != 0:
    outputFile.close()
    os.remove('hgvs.tsv')
    fail('bcftools query failed (exit code ' + str(query.returncode) + ') on ' + str(args.input_vcf))

  # Close the output tsv file
  outputFile.close()
  remove_if_empty('hgvs.tsv')

# Input options
def parse_command_line():
  global version
  parser = argparse.ArgumentParser(description='Process the command line')

  # Required arguments
  parser.add_argument('--input_vcf', '-i', required = True, metavar = 'string', help = 'The input vcf file to annotate')
  parser.add_argument('--reference', '-r', required = True, metavar = 'string', help = 'The genome reference file used')
  parser.add_argument('--tools_directory', '-s', required = True, metavar = 'string', help = 'The path to the directory where the tools live')
  parser.add_argument('--mosaic_json', '-m', required = True, metavar = 'string', help = 'The json file describing the Mosaic parameters')
  parser.add_argument('--toml', '-t', required = True, metavar = 'string', help = 'The toml file pointing to required files')

  return parser.parse_args()

# Update the chromosome and position in the tsv file
def updateCoords(chrom, pos):

  # Check that the chromosome does not include "chr" prefix. Mosaic names the mitochondrial chromosome MT
  if chrom.startswith('chr'): chrom = chrom[3:]
  if chrom == 'M': chrom = 'MT'

  # Add one to the end position
  pos = str(int(pos) + 1)

  # Return the updated values
  return chrom, pos

# Add the value to the fields list ensuring that it is a valid value
def updateFields(fields, value):

  # Ensuret he value is under the 255 character limit
  if len(value) > 254: value = 'HGVS code too long'

  # Append the value and return
  fields.append(value)
  return fields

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
  print(message, sep = '')
  exit(1)

# Initialise global variables

if __name__ == "__main__":
  main()
