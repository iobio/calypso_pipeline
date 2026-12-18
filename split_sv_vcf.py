"""
Split a filtered SV / CNV vcf for upload to Mosaic:

  --symbolic   the records with a symbolic (<DEL>, <DUP:TANDEM>, ...), breakend or missing ALT, and those whose
               ALT alleles are only Ns and that have an SVTYPE (DRAGEN writes a large deletion starting in a
               reference gap as REF NNN...N[ACGT...], ALT N: there's no ALT sequence to normalise), for the SV upload (sv-no-validation), as they are
               and the records written with sequence alleles whose length changes by keys.sv_min_length (50) or
               more (DRAGEN writes some large deletions and insertions sequence-resolved, e.g. a 42 kb deletion
               with its whole REF): these are written symbolic, REF its first base, ALT <SVTYPE> (from SVTYPE, else
               DEL or INS), END and SVLEN from the alleles if missing, so Mosaic stores them as SVs, by type and
               size, and never their sequence. A record with several ALTs, any that long, stays a sequence
               record (reported)
  --sequence   the other records written with sequence alleles, for the short variant upload (no-validation, which
               normalises them), without their END, SVTYPE and SVLEN INFO fields, so Mosaic stores them as the
               short variants Exomiser reports them as (its end then comes from the REF), and optionally with
               the chromosomes named as the reference names them (--reference), so they normalise against it
               (the SV pipeline removes the chr prefix, and its M is chrM in a chr reference)

Mosaic's SV upload doesn't normalise, and stores every record of an SV vcf as an SV keyed on its SVTYPE, so a
sequence-allele record left in it would lose its alleles, and its Exomiser annotations would match nothing.

The fields are removed from the text, as bcftools writes END back for a record whose END disagrees with its REF.

  python3 split_sv_vcf.py -i filtered.vcf.gz -y sv_upload.vcf.gz -q sv_sequence.vcf.gz -r reference.fa
"""

import argparse
import os
import re
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.realpath(__file__)))
import mosaic_variant_keys as keys

removed_fields = ('END', 'SVTYPE', 'SVLEN')
removed_header = re.compile(r'^##INFO=<ID=(' + '|'.join(removed_fields) + '),')
contig_header = re.compile(r'^##contig=<ID=([^,>]+)')
symbolic_types = ('DEL', 'INS', 'DUP', 'INV')
symbolic_headers = {
  'ALT': ['##ALT=<ID=' + svtype + ',Description="' + description + '">' for svtype, description in (('DEL', 'Deletion'), ('INS', 'Insertion'), ('DUP', 'Duplication'), ('INV', 'Inversion'))],
  'END': '##INFO=<ID=END,Number=1,Type=Integer,Description="End position of the variant">',
  'SVTYPE': '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type of structural variant">',
  'SVLEN': '##INFO=<ID=SVLEN,Number=.,Type=Integer,Description="Difference in length between REF and ALT alleles">',
}

def main():
  args = parse_command_line()
  # The reference's name for each chromosome (a chromosome it lacks keeps its name)
  rename = lambda chrom: chrom
  if args.reference:
    with open(args.reference + '.fai') as fai:
      contigs = {line.split('\t')[0] for line in fai}
    names = {}
    rename = lambda chrom: names.setdefault(chrom, keys.reference_chromosome(keys.chromosome(chrom), contigs) or chrom)
  written_contigs = set()

  reader = subprocess.Popen([args.bcftools, 'view', args.input], stdout = subprocess.PIPE, universal_newlines = True)
  symbolic = subprocess.Popen([args.bcftools, 'view', '-O', 'z', '-o', args.symbolic, '-'], stdin = subprocess.PIPE, universal_newlines = True)
  if args.rename_chrs:
    renamer = subprocess.Popen([args.bcftools, 'annotate', '--rename-chrs', args.rename_chrs, '-O', 'z', '-o', args.sequence, '-'], stdin = subprocess.PIPE, universal_newlines = True)
  else:
    renamer = subprocess.Popen([args.bcftools, 'view', '-O', 'z', '-o', args.sequence, '-'], stdin = subprocess.PIPE, universal_newlines = True)

  counts = {'symbolic': 0, 'made symbolic': 0, 'sequence': 0, 'mixed': 0}
  seen_headers = set()
  for line in reader.stdout:
    if line.startswith('#CHROM'):
      # The headers the records made symbolic need, if the vcf lacks them
      for name in ('END', 'SVTYPE', 'SVLEN'):
        if name not in seen_headers:
          symbolic.stdin.write(symbolic_headers[name] + '\n')
      for header in symbolic_headers['ALT']:
        if header.split(',')[0] not in seen_headers:
          symbolic.stdin.write(header + '\n')
    if line.startswith('#'):
      if line.startswith('##INFO=<ID='):
        seen_headers.add(line[len('##INFO=<ID='):].split(',')[0])
      elif line.startswith('##ALT=<ID='):
        seen_headers.add(line.split(',')[0])
      symbolic.stdin.write(line)
      contig = contig_header.match(line)
      if contig:
        name = rename(contig.group(1))
        if name in written_contigs:
          continue
        written_contigs.add(name)
        line = line.replace('ID=' + contig.group(1), 'ID=' + name, 1)
      if not removed_header.match(line):
        renamer.stdin.write(line)
      continue
    fields = line.rstrip('\n').split('\t')
    if is_symbolic(fields[4]) or (no_sequence(fields[4]) and has_svtype(fields[7])):
      symbolic.stdin.write(line)
      counts['symbolic'] += 1
    elif large(fields[3], fields[4]) == 'all':
      symbolic.stdin.write('\t'.join(make_symbolic(fields)) + '\n')
      counts['made symbolic'] += 1
    else:
      if large(fields[3], fields[4]) == 'some':
        counts['mixed'] += 1
      info = [field for field in fields[7].split(';') if field.split('=')[0] not in removed_fields]
      fields[7] = ';'.join(info) if info else '.'
      fields[0] = rename(fields[0])
      renamer.stdin.write('\t'.join(fields) + '\n')
      counts['sequence'] += 1

  failed = reader.wait() != 0
  for process in (symbolic, renamer):
    process.stdin.close()
    failed = process.wait() != 0 or failed
  if failed:
    print('ERROR: failed to split ', args.input, sep = '')
    sys.exit(1)
  for path in (args.symbolic, args.sequence):
    if subprocess.run([args.bcftools, 'index', '-t', '-f', path]).returncode != 0:
      print('ERROR: failed to index ', path, sep = '')
      sys.exit(1)
  print('SV / CNV records: ', counts['symbolic'], ' symbolic or breakend, and ', counts['made symbolic'], ' with sequence alleles changing the length by ', keys.sv_min_length,
        ' bp or more, written symbolic (SV upload); ', counts['sequence'], ' with sequence alleles (short variant upload)', sep = '')
  if counts['mixed']:
    print('WARNING: ', counts['mixed'], ' records have several ALTs, some ', keys.sv_min_length, ' bp or more: uploaded as short variants, with their sequence', sep = '')

# A symbolic, breakend or missing ALT (any of a record's ALTs)
def is_symbolic(alts):
  return any(alt.startswith('<') or '[' in alt or ']' in alt or alt in ('.', '*') for alt in alts.split(','))

# Every ALT allele of a record is only Ns (its REF may be partly reference sequence)
def no_sequence(alts):
  return all(keys.unknown_sequence(alt) for alt in alts.split(','))

# Whether a sequence allele record is an SV to write symbolic: 'all' for one ALT changing the length by
# keys.sv_min_length or more; 'some' for a record with several ALTs, any that long (left a sequence record: written
# symbolic, its ALTs could become the same allele twice); else ''
def large(ref, alts):
  changes = [keys.length_change(ref, alt) >= keys.sv_min_length for alt in alts.split(',')]
  if not any(changes):
    return ''

  return 'all' if len(changes) == 1 else 'some'

# A sequence allele SV record (one ALT) as a symbolic one: REF its first base, ALT <SVTYPE>, and END, SVTYPE and
# SVLEN (from the alleles where the record lacks them)
def make_symbolic(fields):
  ref, alts = fields[3], fields[4].split(',')
  info = [field for field in fields[7].split(';') if field and field != '.']
  values = {field.split('=')[0]: field.split('=', 1)[1] for field in info if '=' in field}
  svtype = values.get('SVTYPE')
  if svtype not in symbolic_types:
    svtype = 'DEL' if len(ref) > len(alts[0]) else 'INS'
  added = []
  if 'END' not in values:
    added.append('END=' + str(int(fields[1]) + len(ref) - 1))
  if 'SVTYPE' not in values:
    added.append('SVTYPE=' + svtype)
  if 'SVLEN' not in values:
    added.append('SVLEN=' + str(len(alts[0]) - len(ref)))
  symbolic = list(fields)
  symbolic[3] = ref[0]
  symbolic[4] = '<' + svtype + '>'
  symbolic[7] = ';'.join(info + added) or '.'

  return symbolic

def has_svtype(info):
  return any(field.startswith('SVTYPE=') for field in info.split(';'))

def parse_command_line():
  parser = argparse.ArgumentParser(description = __doc__, formatter_class = argparse.RawDescriptionHelpFormatter)
  parser.add_argument('--input', '-i', required = True, metavar = 'string', help = 'The filtered SV / CNV vcf')
  parser.add_argument('--symbolic', '-y', required = True, metavar = 'string', help = 'The output vcf (bgzipped) of the symbolic and breakend records')
  parser.add_argument('--sequence', '-q', required = True, metavar = 'string', help = 'The output vcf (bgzipped) of the sequence allele records')
  parser.add_argument('--reference', '-r', required = False, metavar = 'string', help = 'The reference fasta (indexed): the sequence allele records\' chromosomes are named as it names them')
  parser.add_argument('--rename_chrs', '-n', required = False, metavar = 'string', help = 'A bcftools --rename-chrs map for the sequence allele records (instead of --reference)')
  parser.add_argument('--bcftools', '-b', required = False, default = 'bcftools', metavar = 'string', help = 'The bcftools executable. Default: bcftools')

  return parser.parse_args()

if __name__ == '__main__':
  main()
