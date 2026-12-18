"""
Generate the Calypso scripts for a release: a batch of families whose SNV / Indel vcfs are already
annotated and filtered (e.g. the UDN DRAGEN releases), so only the SV / CNV vcfs are annotated and
filtered here, Exomiser is run per family, and the annotation tsvs are generated once for the whole
release rather than once per project. Nothing in Mosaic changes: Mosaic is only read, to check which
annotations exist. Uploading the variants and tsvs is a later step.

Input: a manifest json (written by the UDN release phase 2, release_2_setup.py step 2.3):

  {"release": "DRAGEN_12_26", "reference": "GRCh38",
   "projects": [{"name": "UDN123456", "project_id": 123, "proband": "UDN123456-789",
                 "snv_vcf": "/path/x.mosaic.vcf.gz",
                 "snv_samples": ["UDN123456-789", ...],      vcf samples to use, in vcf order
                 "sv_vcf": "/path/x.sv.vcf.gz" or null,
                 "cnv_vcf": "/path/x.cnv.vcf.gz" or null,
                 "sv_rename": {"sv name": "snv name"},     SV / CNV samples named differently from the SNV vcf
                 "cnv_rename": {...},
                 "exomiser_ped": "/path/x.exomiser.ped",     the sequenced samples, named as in the SNV vcf
                 "hpo": ["HP:0001250", ...]}]}               the proband's observed HPO terms

Output, in --output_dir:

  projects/<name>/pipeline.sh   per project, in order, stopping at the first failure:
                                  1. the SNV vcf, keeping only snv_samples (if the vcf has others)
                                  2. the SV / CNV vcfs: renamed to the SNV sample names, merged, kept to
                                     the SNV samples, annotated (svafotate) and filtered (Max_AF < 0.025)
                                  3. the SNV vcf merged with the filtered SV / CNV vcf, for Exomiser
                                  4. Exomiser: SNVs / Indels, and SNVs / Indels / SVs, each with and
                                     without HPO terms
                                  5. the Exomiser results parsed into the tsvs of their Mosaic annotations
                                  6. a check that every variant Exomiser reports is in the vcfs that will
                                     be uploaded (the SNV vcf of step 1 and the filtered SV / CNV vcf)
                                  7. pipeline.done, listing the files the upload step uses
  release/snv_tsvs.sh           the sites of every SNV vcf, combined without duplicates, and the
                                annotation tsvs generated from their (shipped) INFO fields, once. The
                                sites are split into chunks of the genome (--chunk_mb), made in
                                parallel (--release_threads, with release/snv_tsvs_part.sh) and
                                merged. A rerun reuses the sites if the vcfs are unchanged, and the
                                chunks already done, so a job out of time carries on where it stopped
  release/sv_tsv.sh             the sites of every filtered SV / CNV vcf, combined, and the SV tsv.
                                Needs every project pipeline to have finished
  submit.sh                     runs everything: with --queue, sbatch each project pipeline not yet
                                done, release/snv_tsvs.sh, and release/sv_tsv.sh once the projects
                                finish; without, runs them in turn
  generation.json               per project: ready, or the error; and for the release: the annotations
                                used, those skipped (field not in the vcf, or uid not in Mosaic)

The HGVS annotation is read from the vcf's own CSQ format (the positions of HGVSc and HGVSp in its
"Format:" header), so a vcf annotated with a shorter CSQ than Calypso's works. The MANE protein
effects tsv needs VEP fields a shortened CSQ does not have, and is not generated.

--release_scripts rewrites only the release-wide scripts, e.g. after a Calypso update changed them.

Rerunning regenerates the scripts. A project whose pipeline.done exists is left alone unless --force, or unless it
finished under an older pipeline version (pipeline_version below), when its pipeline.done is removed so it reruns.
"""

import argparse
import gzip
import json
import os
import re
import shlex
import sys

root_path = os.path.dirname(os.path.realpath(__file__))

# The version of the project pipeline. pipeline.sh sets it and pipeline.done records it, so a pipeline that
# finished under an older version (whose outputs the upload can't use as they are) is seen as outdated. Raise it
# whenever a change means finished pipelines must be rerun
pipeline_version = 2
sys.path.insert(0, root_path)
import calypso as cal
import parse_exomiser_variants as exomiser
import read_resource_jsons as read_resources

def main():
  args = parse_command_line()
  manifest = read_manifest(args.manifest)
  reference = manifest['reference']
  output_dir = os.path.abspath(args.output_dir) + '/'
  os.makedirs(output_dir + 'projects', exist_ok = True)
  os.makedirs(output_dir + 'release', exist_ok = True)

  # Resources and tools, as Calypso finds them
  data_directory, tools_directory = resolve_directories(args)
  resource_json = args.resource_json or data_directory + 'resources_' + reference + '.json'
  resource_info = cal.check_resources(reference, data_directory, tools_directory, resource_json)
  resource_info = read_resources.read_resources(reference, root_path, resource_info, True)
  resource_info = cal.calypso_tools(resource_info, False)
  mosaic_json = args.mosaic_json or data_directory + 'resources_mosaic_' + reference + '.json'
  mosaic_info = read_resources.read_mosaic_json(mosaic_json, reference)
  mosaic_sv_json = args.mosaic_sv_json or resource_info.get('sv_json')
  if not mosaic_sv_json:
    cal.fail('No Mosaic SV json: set --mosaic_sv_json, or "SV json" in the resources json')

  # The annotations available in Mosaic, from the first project (read only)
  sys.path.append(args.api_client)
  from mosaic import Mosaic
  api_mosaic = Mosaic(config_file = args.client_config)
  projects = manifest['projects']
  if args.projects:
    wanted = set(args.projects.split(','))
    projects = [project for project in projects if project['name'] in wanted]
  if not projects:
    cal.fail('No projects to generate scripts for')
  first = api_mosaic.get_project(projects[0]['project_id'])
  check_args = argparse.Namespace(ignore_missing_annotations = True)
  _, public_annotations, private_resources, missing_uids = cal.check_annotations(check_args, first, mosaic_info)

  # Exomiser annotations available in Mosaic, per run suffix
  exomiser_skip = {}
  for suffix in exomiser_suffixes:
    exomiser_skip[suffix] = [field for field in exomiser.exomiser_fields if str(field) + str(suffix) not in public_annotations]

  generation = {'release': manifest['release'], 'reference': reference, 'projects': {}, 'annotations': {}}

  # With --release_scripts, every project's pipeline is left as it is (and its entry in generation.json kept). With
  # --projects, the other projects' entries are kept and only these projects' are replaced
  if args.release_scripts:
    projects = []
  if args.release_scripts or args.projects:
    if os.path.exists(output_dir + 'generation.json'):
      with open(output_dir + 'generation.json') as generation_file:
        generation['projects'] = json.load(generation_file).get('projects') or {}

  # The per project pipelines
  for project in projects:
    project_dir = output_dir + 'projects/' + project['name'] + '/'
    done_version = finished_version(project_dir + 'pipeline.done')
    if done_version == pipeline_version and not args.force:
      generation['projects'][project['name']] = {'status': 'done', 'project_id': project['project_id'], 'detail': 'pipeline.done exists (use --force to regenerate)'}
      continue
    if done_version is not None:
      # Finished under an older pipeline version (or --force): its pipeline.done is removed so submit.sh reruns it
      os.remove(project_dir + 'pipeline.done')
    try:
      problems = check_project(project)
      if problems:
        raise Exception('; '.join(problems))
      os.makedirs(project_dir, exist_ok = True)
      write_project_pipeline(args, project, project_dir, reference, resource_info, exomiser_skip)
      generation['projects'][project['name']] = {'status': 'ready', 'project_id': project['project_id'], 'script': project_dir + 'pipeline.sh'}
    except Exception as e:
      generation['projects'][project['name']] = {'status': 'error', 'project_id': project['project_id'], 'detail': str(e)}
      cal.warning(project['name'] + ': ' + str(e))

  # The release tsv scripts, from every project in the manifest (not just --projects)
  all_projects = manifest['projects']
  write_snv_tsvs_script(args, output_dir, all_projects, reference, resource_info, mosaic_info, private_resources, missing_uids, generation)
  write_sv_tsv_script(args, output_dir, all_projects, reference, resource_info, mosaic_sv_json)
  write_submit_script(args, output_dir, all_projects)

  with open(output_dir + 'generation.json', 'w') as generation_file:
    json.dump(generation, generation_file, indent = 1)

  statuses = {}
  for name, result in generation['projects'].items():
    statuses.setdefault(result['status'], []).append(name)
  print('Projects: ', ', '.join(status + ' ' + str(len(names)) for status, names in sorted(statuses.items())), sep = '')
  for name in statuses.get('error', []):
    print('  ERROR ', name, ': ', generation['projects'][name]['detail'], sep = '')
  skipped = {resource: info for resource, info in generation['annotations'].items() if info.get('skipped')}
  for resource, info in skipped.items():
    print('  Annotation ', resource, ': skipping ', ', '.join(info['skipped']), sep = '')
  print('Run: bash ', output_dir, 'submit.sh', sep = '')

##################
# Inputs
##################

# The pipeline version a project's pipeline.done records: None if there is no pipeline.done, 1 if it records none
def finished_version(path):
  if not os.path.exists(path):
    return None
  with open(path) as done_file:
    for line in done_file:
      fields = line.rstrip('\n').split('\t')
      if fields[0] == 'pipeline_version' and len(fields) > 1 and fields[1].isdigit():
        return int(fields[1])

  return 1

def read_manifest(path):
  try:
    with open(path) as manifest_file:
      manifest = json.load(manifest_file)
  except Exception as e:
    cal.fail('Failed to read the manifest ' + str(path) + ': ' + str(e))
  if manifest.get('reference') not in cal.allowed_references:
    cal.fail('The manifest reference (' + str(manifest.get('reference')) + ') must be one of ' + ', '.join(cal.allowed_references))
  names = [project['name'] for project in manifest.get('projects') or []]
  duplicates = sorted({name for name in names if names.count(name) > 1})
  if duplicates:
    cal.fail('Projects listed more than once in the manifest: ' + ', '.join(duplicates))

  return manifest

def resolve_directories(args):
  data_directory = args.data_directory or '/'.join(root_path.split('/')[0:-1]) + '/data/'
  tools_directory = args.tools_directory or '/'.join(root_path.split('/')[0:-1]) + '/tools/'
  data_directory = data_directory if data_directory.endswith('/') else data_directory + '/'
  tools_directory = tools_directory if tools_directory.endswith('/') else tools_directory + '/'
  if not os.path.isdir(data_directory):
    cal.fail('The data directory does not exist (' + data_directory + ')')
  if not os.path.isdir(tools_directory):
    cal.fail('The tools directory does not exist (' + tools_directory + ')')

  return data_directory, tools_directory

# The problems that stop a project's pipeline being generated
def check_project(project):
  problems = []
  for key in ('snv_vcf', 'exomiser_ped'):
    if not project.get(key) or not os.path.exists(project[key]):
      problems.append(key + ' does not exist: ' + str(project.get(key)))
  for key in ('snv_vcf', 'sv_vcf', 'cnv_vcf'):
    if project.get(key) and not (os.path.exists(project[key] + '.tbi') or os.path.exists(project[key] + '.csi')):
      problems.append(key + ' is not indexed: ' + str(project[key]))
    if key != 'snv_vcf' and project.get(key) and not os.path.exists(project[key]):
      problems.append(key + ' does not exist: ' + str(project[key]))
  if not project.get('snv_samples') or project.get('proband') not in project['snv_samples']:
    problems.append('The proband (' + str(project.get('proband')) + ') is not among the SNV samples')
  if not problems:
    vcf_samples = read_vcf_samples(project['snv_vcf'])
    missing = [sample for sample in project['snv_samples'] if sample not in vcf_samples]
    if missing:
      problems.append('The SNV vcf does not have the samples ' + ', '.join(missing))

  return problems

def read_vcf_samples(path):
  with gzip.open(path, 'rt') as vcf:
    for line in vcf:
      if line.startswith('#CHROM'):
        return line.rstrip('\n').split('\t')[9:]
      if not line.startswith('#'):
        break

  return []

# The INFO fields of a vcf, and the CSQ format (the field names in its "Format: a|b|c" description)
# The field names of a CSQ "Format:" description. A note after the last name is dropped, e.g.
# "SYMBOL|Feature|HGVSc|HGVSp (from consequence_reference.vcf.gz)" ends in HGVSp
def csq_field_names(format_text, delimiter = '|'):
  return [(field.split() or [''])[0] for field in format_text.split(delimiter)]

def read_vcf_info(path):
  fields = {}
  with gzip.open(path, 'rt') as vcf:
    for line in vcf:
      if line.startswith('##INFO=<ID='):
        name = line[len('##INFO=<ID='):].split(',', 1)[0]
        fields[name] = line
      elif not line.startswith('##'):
        break

  return fields

##################
# The project pipeline
##################

exomiser_suffixes = ['_snv_indel_no_hpo', '_snv_indel', '_snv_indel_sv_no_hpo', '_snv_indel_sv']

def write_project_pipeline(args, project, project_dir, reference, resource_info, exomiser_skip):
  name = project['name']
  proband = project['proband']
  has_sv = bool(project.get('sv_vcf') or project.get('cnv_vcf'))
  hpo = ','.join(project.get('hpo') or [])
  script_path = project_dir + 'pipeline.sh'
  script = open(script_path, 'w')

  if args.queue:
    cal.queue_header(script, '24:00:00', 2, '64G')
  else:
    print('#!/usr/bin/env bash', file = script)
  print('# Calypso release pipeline for ', name, ' (project ', project['project_id'], '), generated by calypso_release.py', sep = '', file = script)
  print('set -eou pipefail', file = script)
  print(file = script)
  print('PIPELINE_VERSION=', pipeline_version, sep = '', file = script)
  print('TOOLPATH=', resource_info['toolsPath'], sep = '', file = script)
  print('BCFTOOLS=$TOOLPATH/bcftools/bcftools', file = script)
  print('DATAPATH=', resource_info['path'], sep = '', file = script)
  print('REF=$DATAPATH/', resource_info['resources']['fasta']['file'], sep = '', file = script)
  print('WORKINGPATH=', project_dir, sep = '', file = script)
  print('CALYPSO_PATH=', root_path, sep = '', file = script)
  print('cd $WORKINGPATH', file = script)
  print('rm -f $WORKINGPATH/pipeline.done', file = script)
  print('# Outputs of an earlier, failed run (Calypso\'s SV steps index without overwriting)', file = script)
  print('rm -f $WORKINGPATH/', proband, '_sv_cnv_* $WORKINGPATH/', proband, '_snv_indel_sv_merged.vcf.gz* $WORKINGPATH/', proband, '_sv_for_merge.vcf.gz* $WORKINGPATH/merge_*', sep = '', file = script)
  print(file = script)

  # 1. The SNV vcf with only the samples to use. If the vcf has exactly these samples, it is used as it is
  snv_vcf = project['snv_vcf']
  vcf_samples = read_vcf_samples(snv_vcf)
  print('# 1. The SNV / Indel vcf', file = script)
  if vcf_samples == project['snv_samples']:
    print('SNV_VCF=', snv_vcf, sep = '', file = script)
  else:
    print('SNV_VCF=$WORKINGPATH/', proband, '_snv.vcf.gz', sep = '', file = script)
    print('echo -n "Keeping the samples ', ','.join(project['snv_samples']), ' of the SNV / Indel vcf..."', sep = '', file = script)
    print('$BCFTOOLS view -s ', ','.join(project['snv_samples']), ' -c 1 -O z -o $SNV_VCF ', snv_vcf, sep = '', file = script)
    print('$BCFTOOLS index -t -f $SNV_VCF', file = script)
    print('echo "complete"', file = script)
  print(file = script)

  # 2. The SV / CNV vcfs: renamed to the SNV names where needed, then Calypso's SV pipeline, which merges them,
  # keeps the SNV samples, annotates and filters them, and removes the chr prefix
  filtered_sv_vcf = None
  if has_sv:
    print('# 2. The SV / CNV vcfs', file = script)
    inputs = {}
    for kind in ('sv', 'cnv'):
      path = project.get(kind + '_vcf')
      if not path:
        inputs[kind] = False
        continue
      rename = project.get(kind + '_rename') or {}
      if rename:
        names_file = project_dir + kind + '_rename.txt'
        with open(names_file, 'w') as names:
          names.write(''.join(old + ' ' + new + '\n' for old, new in rename.items()))
        renamed = project_dir + proband + '_' + kind + '_renamed.vcf.gz'
        print('$BCFTOOLS reheader -s ', names_file, ' -o ', renamed, ' ', path, sep = '', file = script)
        print('$BCFTOOLS index -t -f ', renamed, sep = '', file = script)
        inputs[kind] = renamed
      else:
        inputs[kind] = path
    filtered_sv_vcf = cal.filter_sv_vcf(script, project_dir, resource_info, inputs['sv'], inputs['cnv'], ','.join(project['snv_samples']), proband, False)
    print('SV_FILTERED_VCF=$WORKINGPATH/', filtered_sv_vcf, sep = '', file = script)
    print(file = script)

    # 2b. Split the filtered vcf for upload. Mosaic's SV upload (sv-no-validation) doesn't normalise, and stores
    # every record of an SV vcf as an SV keyed on its SVTYPE, so a record written with sequence alleles would lose
    # them, and the Exomiser rows for it (which give the alleles) would match nothing. Those records are
    # uploaded as short variants instead (no-validation normalises them), without their SV INFO fields, and named
    # like the SNV vcf's chromosomes so they normalise against the same reference. A sequence record changing the
    # length by 50 bp or more (keys.sv_min_length) is an SV: it is written symbolic to the SV upload, so its
    # sequence (up to tens of kb) is never stored, and its Exomiser rows are keyed to it by length and position
    print('# 2b. Split the filtered SV / CNV vcf: symbolic and breakend records for the SV upload, sequence alleles for the short variant upload', file = script)
    print('SV_UPLOAD_VCF=$WORKINGPATH/', proband, '_sv_upload.vcf.gz', sep = '', file = script)
    print('SV_SEQUENCE_VCF=$WORKINGPATH/', proband, '_sv_sequence.vcf.gz', sep = '', file = script)
    print('python3 $CALYPSO_PATH/split_sv_vcf.py -b $BCFTOOLS -i $SV_FILTERED_VCF -y $SV_UPLOAD_VCF -q $SV_SEQUENCE_VCF -r $REF', file = script)
    print(file = script)

    # 3. The SNV vcf merged with the filtered SV / CNV vcf, for Exomiser. The SV pipeline removes the chr prefix, so
    # it is restored if the SNV vcf uses it
    print('# 3. Merge the SNV / Indel and filtered SV / CNV vcfs for Exomiser', file = script)
    print('MERGED_VCF=$WORKINGPATH/', proband, '_snv_indel_sv_merged.vcf.gz', sep = '', file = script)
    print('SV_FOR_MERGE=$WORKINGPATH/', proband, '_sv_for_merge.vcf.gz', sep = '', file = script)
    print('if $BCFTOOLS view -h $SNV_VCF | grep "^##contig=<ID=chr" > /dev/null; then', file = script)
    print('  $BCFTOOLS annotate --rename-chrs $DATAPATH/nochr_chr_map.txt -O z -o $SV_FOR_MERGE $SV_FILTERED_VCF', file = script)
    print('else', file = script)
    print('  cp $SV_FILTERED_VCF $SV_FOR_MERGE', file = script)
    print('fi', file = script)
    print('$BCFTOOLS index -t -f $SV_FOR_MERGE', file = script)
    cal.write_vcf_merge(script, 'SNV / Indel and SV / CNV', [{'variable': 'SNV_VCF', 'name': 'snv'}, {'variable': 'SV_FOR_MERGE', 'name': 'sv'}], 'MERGED_VCF', proband, 'the SNV / Indel and SV / CNV vcf files')
    print('rm -f $SV_FOR_MERGE $SV_FOR_MERGE.tbi', file = script)
    print(file = script)

  # 4. Exomiser. The yml files hold the vcf paths, so the runs on the SNV vcf use its final path
  runs = [{'suffix': '_snv_indel_no_hpo', 'merged': False, 'hpo': False, 'description': 'SNVs / Indels, no HPO terms'}]
  if hpo:
    runs.append({'suffix': '_snv_indel', 'merged': False, 'hpo': hpo, 'description': 'SNVs / Indels'})
  if has_sv:
    runs.append({'suffix': '_snv_indel_sv_no_hpo', 'merged': True, 'hpo': False, 'description': 'SNVs / Indels / SVs, no HPO terms'})
    if hpo:
      runs.append({'suffix': '_snv_indel_sv', 'merged': True, 'hpo': hpo, 'description': 'SNVs / Indels / SVs'})
  snv_path = snv_vcf if vcf_samples == project['snv_samples'] else project_dir + proband + '_snv.vcf.gz'
  merged_path = project_dir + proband + '_snv_indel_sv_merged.vcf.gz'
  analysis_ymls = {}
  cal.application_properties(project_dir, reference)
  for run in runs:
    run['sample_yml'] = cal.generate_sample_yml(project_dir, proband, reference, merged_path if run['merged'] else snv_path, project['exomiser_ped'], run['hpo'], run['suffix'])
    if bool(run['hpo']) not in analysis_ymls:
      analysis_ymls[bool(run['hpo'])] = cal.generate_analysis_yml(project_dir, bool(run['hpo']))
    run['analysis_yml'] = analysis_ymls[bool(run['hpo'])]
    run['output_yml'] = cal.generate_output_yml(project_dir, proband, run['suffix'])
    run['skip_fields'] = exomiser_skip.get(run['suffix'], [])
    run['upload'] = len(run['skip_fields']) < len(exomiser.exomiser_fields)
  print('# 4. Exomiser', file = script)
  print('EXOMISER=', resource_info['toolsPath'], 'exomiser-cli-', cal.exomiser_version, '/exomiser-cli-', cal.exomiser_version, '.jar', sep = '', file = script)
  print('module load openjdk/23.0.1', file = script)
  for run in runs:
    run_name = run['suffix'].lstrip('_').upper()
    print('echo -n "Running exomiser (', run['description'], ')..."', sep = '', file = script)
    print('if ! java -jar $EXOMISER analyse --sample $WORKINGPATH/', run['sample_yml'], ' --analysis $WORKINGPATH/', run['analysis_yml'], ' --output $WORKINGPATH/', run['output_yml'],
          ' > $WORKINGPATH/exomiser', run['suffix'], '.stdout 2> $WORKINGPATH/exomiser', run['suffix'], '.stderr; then', sep = '', file = script)
    print('  echo "Exomiser failed (', run['description'], '). See $WORKINGPATH/exomiser', run['suffix'], '.stderr"', sep = '', file = script)
    print('  exit 1', file = script)
    print('fi', file = script)
    print('echo "complete"', file = script)
  print(file = script)

  # 5. The Exomiser results as tsvs of their Mosaic annotations
  print('# 5. Parse the Exomiser results', file = script)
  exomiser_tsvs = []
  for run in runs:
    if not run['upload']:
      print('echo "Not parsing exomiser (', run['description'], '): none of its annotations are in Mosaic"', sep = '', file = script)
      continue
    print('python3 $CALYPSO_PATH/parse_exomiser_variants.py -i $WORKINGPATH/exomiser_results', run['suffix'], '/', proband, '.variants.tsv -o $WORKINGPATH/exomiser', run['suffix'], '.tsv -s ', run['suffix'],
          (' -k ' + ','.join(run['skip_fields']) if run['skip_fields'] else ''), ' -v ', cal.exomiser_annotation_version, ' -r $REF -b $BCFTOOLS', (' -sv $SV_UPLOAD_VCF' if run['merged'] else ''), sep = '', file = script)
    exomiser_tsvs.append('exomiser' + run['suffix'] + '.tsv')
  print(file = script)

  # 6. Every variant Exomiser reports must be in the vcfs that will be uploaded
  print('# 6. Check that every row of the Exomiser tsvs matches a variant Mosaic will store for the vcfs to upload', file = script)
  check = 'python3 $CALYPSO_PATH/check_exomiser_variants.py -b $BCFTOOLS -r $REF -v $SNV_VCF' + (' -v $SV_SEQUENCE_VCF -s $SV_UPLOAD_VCF' if has_sv else '')
  for tsv in exomiser_tsvs:
    check += ' -t $WORKINGPATH/' + tsv
  print(check, file = script)
  print(file = script)

  # 7. Done: record the files the upload step uses
  print('# 7. Done', file = script)
  print('{', file = script)
  print('  printf "pipeline_version\\t%s\\n" "$PIPELINE_VERSION"', file = script)
  print('  printf "snv_vcf\\t%s\\n" "$SNV_VCF"', file = script)
  if has_sv:
    print('  printf "sv_vcf\\t%s\\n" "$SV_UPLOAD_VCF"', file = script)
    print('  printf "sv_sequence_vcf\\t%s\\n" "$SV_SEQUENCE_VCF"', file = script)
  for tsv in exomiser_tsvs:
    print('  if [[ -f $WORKINGPATH/', tsv, ' ]]; then printf "exomiser_tsv\\t%s\\n" "$WORKINGPATH/', tsv, '"; fi', sep = '', file = script)
  print('} > $WORKINGPATH/pipeline.done', file = script)
  print('echo "Pipeline for ', name, ' completed"', sep = '', file = script)
  script.close()
  os.chmod(script_path, 0o755)

##################
# Release tsvs
##################

def write_snv_tsvs_script(args, output_dir, projects, reference, resource_info, mosaic_info, private_resources, missing_uids, generation):
  release_dir = output_dir + 'release/'
  vcfs = sorted({project['snv_vcf'] for project in projects if project.get('snv_vcf')})

  # A changed vcf list (projects added to the release) makes the existing tsvs stale: remove
  # snv_tsvs.done so submit.sh runs snv_tsvs.sh again
  vcf_list_path = release_dir + 'snv_vcfs.txt'
  if os.path.exists(vcf_list_path) and os.path.exists(release_dir + 'snv_tsvs.done'):
    with open(vcf_list_path) as vcf_list:
      previous = [line.strip() for line in vcf_list if line.strip()]
    if previous != vcfs:
      os.remove(release_dir + 'snv_tsvs.done')
      print('The release SNV vcfs changed (', len(previous), ' -> ', len(vcfs), '), so release/snv_tsvs.sh will run again', sep = '')
  with open(vcf_list_path, 'w') as vcf_list:
    vcf_list.write(''.join(vcf + '\n' for vcf in vcfs))

  # The INFO fields the vcfs carry (from the first readable vcf; the vcfs of a release are annotated alike)
  info_fields = {}
  for vcf in vcfs:
    if os.path.exists(vcf):
      info_fields = read_vcf_info(vcf)
      break
  if not info_fields:
    cal.fail('None of the SNV vcfs could be read')

  # The Mosaic json with the HGVS positions taken from this vcf's CSQ format
  release_mosaic_json = release_dir + 'mosaic_resources_release.json'
  hgvs = write_release_mosaic_json(args, reference, info_fields, release_mosaic_json, generation)

  # The tsv commands, one tsv per resource from the fields the vcf carries, run on the $SITES of a chunk
  commands = []
  tsvs = []
  for resource in mosaic_info['resources']:
    if resource in ('HGVS', 'variant_quality', 'GQ') or resource in private_resources:
      continue
    annotations = mosaic_info['resources'][resource]['annotations']
    not_in_vcf = [annotation for annotation in annotations if annotation not in info_fields]
    not_in_mosaic = [annotations[annotation]['uid'] for annotation in annotations if annotations[annotation]['uid'] in missing_uids.get(resource, [])]
    skip_uids = sorted(set(not_in_mosaic) | {annotations[annotation]['uid'] for annotation in not_in_vcf})
    used = [annotation for annotation in annotations if annotations[annotation]['uid'] not in skip_uids]
    generation['annotations'][resource] = {'used': used, 'skipped': [annotation + (' (not in the vcf)' if annotation in not_in_vcf else ' (uid not in Mosaic)') for annotation in annotations if annotations[annotation]['uid'] in skip_uids]}
    if not used:
      continue
    tsv = resource + '.tsv'
    commands.append('echo -n "Creating tsv file for ' + resource + '..."')
    commands.append('python3 $CALYPSO_PATH/generate_annotation_tsv.py -i $SITES -o ' + tsv + ' -e ' + shlex.quote(resource) + ' -r ' + reference + ' -m $MOSAIC_JSON' +
                    (' -k ' + ','.join(skip_uids) if skip_uids else '') + ' -s $TOOLPATH')
    commands.append('echo "complete"')
    tsvs.append(tsv)
  if hgvs:
    commands.append('echo -n "Creating tsv file for HGVS..."')
    commands.append('python3 $CALYPSO_PATH/generate_hgvs_annotation_tsv.py -i $SITES -r "' + reference + '" -m $MOSAIC_JSON -s $TOOLPATH -t $INPUT_TOML')
    commands.append('echo "complete"')
    tsvs.append('hgvs.tsv')

  settings = ['TOOLPATH=' + resource_info['toolsPath'],
              'BCFTOOLS=$TOOLPATH/bcftools/bcftools',
              'CALYPSO_PATH=' + root_path,
              'WORKINGPATH=' + release_dir,
              'MOSAIC_JSON=' + release_mosaic_json,
              'INPUT_TOML=' + args.toml]

  # release/snv_tsvs_part.sh: one part of the job, run in parallel with the others.
  #   sites <n> <vcf>              the sites of one vcf, without genotypes
  #   chunk <n> <region> <start>   the tsvs of the sites starting in one region (a record overlapping the region's start
  #                                belongs to the chunk before), in chunks/<n>; chunks/<n>/done once it succeeds
  part_path = release_dir + 'snv_tsvs_part.sh'
  with open(part_path, 'w') as part:
    print('#!/usr/bin/env bash', file = part)
    print('# One part of release/snv_tsvs.sh, generated by calypso_release.py', file = part)
    print('set -eou pipefail', file = part)
    print('\n'.join(settings), file = part)
    print('cd $WORKINGPATH', file = part)
    print('if [[ $1 == sites ]]; then', file = part)
    print('  $BCFTOOLS view -G -O z -o sites/$2.vcf.gz "$3"', file = part)
    print('  $BCFTOOLS index -t -f sites/$2.vcf.gz', file = part)
    print('  exit 0', file = part)
    print('fi', file = part)
    print('CHUNK=$2', file = part)
    print('REGION=$3', file = part)
    print('START=$4', file = part)
    print('[[ -f chunks/$CHUNK/done ]] && exit 0', file = part)
    print('rm -rf chunks/$CHUNK', file = part)
    print('mkdir -p chunks/$CHUNK', file = part)
    print('cd chunks/$CHUNK', file = part)
    print('SITES=sites.vcf.gz', file = part)
    # The region as a regions file (contig, start, end in columns): a contig name can hold ':' (HLA-DRB1*03:01:01:01),
    # which bcftools can't parse in a -r region
    print('if [[ $REGION =~ ^(.+):([0-9]+)-([0-9]+)$ ]]; then', file = part)
    print('  printf "%s\\t%s\\t%s\\n" "${BASH_REMATCH[1]}" "${BASH_REMATCH[2]}" "${BASH_REMATCH[3]}" > region.txt', file = part)
    print('else', file = part)
    print('  printf "%s\\t1\\t2147483647\\n" "$REGION" > region.txt', file = part)
    print('fi', file = part)
    print('$BCFTOOLS view -R region.txt -i "POS>=$START" -O z -o $SITES $WORKINGPATH/release_snv_sites.vcf.gz', file = part)
    print('$BCFTOOLS index -t -f $SITES', file = part)
    print('if ! (', file = part)
    print('\n'.join('  ' + command for command in commands), file = part)
    print(') > log 2>&1; then', file = part)
    print('  echo "Chunk $CHUNK ($REGION) FAILED. The end of its log ($WORKINGPATH/chunks/$CHUNK/log):" | tee /dev/stderr', file = part)
    print('  tail -n 5 log | tee /dev/stderr', file = part)
    print('  exit 1', file = part)
    print('fi', file = part)
    print('rm -f $SITES $SITES.tbi', file = part)
    print('touch done', file = part)
    print('echo "Chunk $CHUNK ($REGION) complete"', file = part)
  os.chmod(part_path, 0o755)

  # release/snv_tsvs.sh: the sites of every vcf combined, split into chunks of the genome, the chunks' tsvs made
  # in parallel and merged. A rerun reuses the sites if the vcfs are the same, and the chunks already done if the
  # commands are the same too, so a job that ran out of time carries on where it stopped
  script_path = release_dir + 'snv_tsvs.sh'
  script = open(script_path, 'w')
  if args.queue:
    cal.queue_header(script, '24:00:00', args.release_threads, '32G')
  else:
    print('#!/usr/bin/env bash', file = script)
  print('# The annotation tsvs for every SNV / Indel of the release, generated by calypso_release.py', file = script)
  print('set -eou pipefail', file = script)
  print('\n'.join(settings), file = script)
  print('SITES=$WORKINGPATH/release_snv_sites.vcf.gz', file = script)
  print('THREADS=${SLURM_CPUS_PER_TASK:-', args.release_threads, '}', sep = '', file = script)
  print('CHUNK_SIZE=', args.chunk_mb * 1000000, sep = '', file = script)
  print('cd $WORKINGPATH', file = script)
  print('rm -f snv_tsvs.done', file = script)
  print(file = script)
  print('# The sites of every SNV / Indel vcf, without genotypes, combined without duplicates (reused if the vcfs are unchanged)', file = script)
  print('if [[ -f sites.done && -f $SITES ]] && cmp -s sites.done snv_vcfs.txt; then', file = script)
  print('  echo "Using the SNV / Indel sites of an earlier run (the vcfs are unchanged)"', file = script)
  print('else', file = script)
  print('  rm -rf sites chunks sites.done', file = script)
  print('  mkdir sites', file = script)
  print('  echo -n "Combining the SNV / Indel sites of $(wc -l < snv_vcfs.txt) vcfs, $THREADS at a time..."', file = script)
  print('  awk \'{ print "sites", NR, $0 }\' snv_vcfs.txt | xargs -P $THREADS -L 1 bash $WORKINGPATH/snv_tsvs_part.sh', file = script)
  print('  awk \'{ print "sites/" NR ".vcf.gz" }\' snv_vcfs.txt > sites/list.txt', file = script)
  print('  $BCFTOOLS concat -a -d exact -f sites/list.txt -O z -o $SITES', file = script)
  print('  $BCFTOOLS index -t -f $SITES', file = script)
  print('  rm -rf sites', file = script)
  print('  cp snv_vcfs.txt sites.done', file = script)
  print('  echo "complete"', file = script)
  print('fi', file = script)
  print(file = script)
  print('# The chunks: each contig with sites, in pieces of CHUNK_SIZE bases. Kept from an earlier run only if the tsv', file = script)
  print('# commands are the same (the commands block of snv_tsvs_part.sh, so a change to how a chunk is set up keeps them)', file = script)
  print('VERSION=$(sed -n \'/^if ! (/,/^) > log/p\' snv_tsvs_part.sh | cksum)', file = script)
  print('if [[ ! -f chunks/regions.txt || ! -f chunks/version ]] || [[ $(cat chunks/version) != "$VERSION" ]]; then', file = script)
  print('  rm -rf chunks', file = script)
  print('  mkdir chunks', file = script)
  print('  $BCFTOOLS index -s $SITES | awk -F \'\\t\' -v size=$CHUNK_SIZE \'', file = script)
  print('    $2 == "." || $2 + 0 == 0 { print ++n, $1, 1; next }', file = script)
  print('    { for (start = 1; start <= $2; start += size) { end = start + size - 1; if (end > $2) end = $2; print ++n, $1 ":" start "-" end, start } }\' > chunks/regions.txt', file = script)
  print('  echo "$VERSION" > chunks/version', file = script)
  print('fi', file = script)
  print('CHUNKS=$(wc -l < chunks/regions.txt | tr -d " ")', file = script)
  print('DONE=$(find chunks -name done | wc -l | tr -d " ")', file = script)
  print('echo "Creating the annotation tsvs in $CHUNKS chunks of the genome, $THREADS at a time ($DONE done in an earlier run)"', file = script)
  print('sed \'s/^/chunk /\' chunks/regions.txt | xargs -P $THREADS -L 1 bash $WORKINGPATH/snv_tsvs_part.sh || {', file = script)
  print('  echo "$(find chunks -name done | wc -l | tr -d " ") of $CHUNKS chunks done; the failed ones are above. Rerunning this script redoes only the chunks not done"', file = script)
  print('  exit 1', file = script)
  print('}', file = script)
  print(file = script)
  print('# Merge each tsv: the header of the first chunk with it, then every chunk\'s rows in genome order', file = script)
  print('echo -n "Merging the chunk tsvs..."', file = script)
  print('rm -f snv_tsvs.done.tmp', file = script)
  print('touch snv_tsvs.done.tmp', file = script)
  print('for TSV in ', ' '.join(tsvs), '; do', sep = '', file = script)
  print('  FILES=$(awk -v tsv=$TSV \'{ print "chunks/" $1 "/" tsv }\' chunks/regions.txt | while read -r FILE; do [[ -s $FILE ]] && echo $FILE || true; done)', file = script)
  print('  rm -f $TSV', file = script)
  print('  if [[ -n $FILES ]]; then', file = script)
  print('    awk \'FNR == 1 && NR != 1 { next } { print }\' $FILES > $TSV', file = script)
  print('    echo $TSV >> snv_tsvs.done.tmp', file = script)
  print('  fi', file = script)
  print('done', file = script)
  print('echo "complete"', file = script)
  print('rm -rf chunks', file = script)
  print('mv snv_tsvs.done.tmp snv_tsvs.done', file = script)
  print('echo "SNV / Indel annotation tsvs completed"', file = script)
  script.close()
  os.chmod(script_path, 0o755)

# Copy the Mosaic json, setting the HGVS positions to those of HGVSc and HGVSp in this vcf's CSQ format.
# Returns True if the HGVS tsv can be generated
def write_release_mosaic_json(args, reference, info_fields, path, generation):
  data_directory, _ = resolve_directories(args)
  source = args.mosaic_json or data_directory + 'resources_mosaic_' + reference + '.json'
  with open(source) as source_file:
    data = json.load(source_file)
  resources = data.get('resources') or {}
  hgvs = resources.get('HGVS')
  usable = False
  if not hgvs:
    generation['annotations']['HGVS'] = {'used': [], 'skipped': ['all (no HGVS resource in the Mosaic json)']}
  else:
    info_field = hgvs.get('info_field', 'CSQ')
    header = info_fields.get(info_field)
    match = re.search(r'Format: ([^"]+)"', header or '')
    if not match:
      generation['annotations']['HGVS'] = {'used': [], 'skipped': ['all (the vcf has no ' + info_field + ' with a Format)']}
    else:
      csq_fields = csq_field_names(match.group(1), hgvs.get('delimiter') or '|')
      positions = {}
      for annotation, details in (hgvs.get('annotations') or {}).items():
        wanted = 'HGVSp' if 'hgvsp' in annotation.lower() or 'hgvsp' in str(details.get('uid', '')).lower() else 'HGVSc'
        if wanted in csq_fields:
          details['position'] = csq_fields.index(wanted) + 1
          positions[annotation] = wanted + ' at ' + str(details['position'])
      usable = len(positions) == len(hgvs.get('annotations') or {}) and len(positions) == 2
      generation['annotations']['HGVS'] = {'used': [annotation + ' (' + where + ')' for annotation, where in positions.items()] if usable else [],
                                            'skipped': [] if usable else ['all (HGVSc / HGVSp not both in the ' + info_field + ' format: ' + '|'.join(csq_fields) + ')']}
  with open(path, 'w') as output:
    json.dump(data, output, indent = 2)

  return usable

def write_sv_tsv_script(args, output_dir, projects, reference, resource_info, mosaic_sv_json):
  release_dir = output_dir + 'release/'
  script_path = release_dir + 'sv_tsv.sh'
  sv_projects = [project for project in projects if project.get('sv_vcf') or project.get('cnv_vcf')]
  with open(release_dir + 'sv_projects.txt', 'w') as project_list:
    project_list.write(''.join(output_dir + 'projects/' + project['name'] + '\n' for project in sv_projects))
  script = open(script_path, 'w')
  if args.queue:
    cal.queue_header(script, '10:00:00', 1, '32G')
  else:
    print('#!/usr/bin/env bash', file = script)
  print('# The SV / CNV annotation tsv for every filtered SV / CNV of the release, generated by calypso_release.py', file = script)
  print('set -eou pipefail', file = script)
  print('TOOLPATH=', resource_info['toolsPath'], sep = '', file = script)
  print('BCFTOOLS=$TOOLPATH/bcftools/bcftools', file = script)
  print('CALYPSO_PATH=', root_path, sep = '', file = script)
  print('WORKINGPATH=', release_dir, sep = '', file = script)
  print('MOSAIC_SV_JSON=', mosaic_sv_json, sep = '', file = script)
  print('SITES=$WORKINGPATH/release_sv_sites.vcf.gz', file = script)
  print('cd $WORKINGPATH', file = script)
  print('rm -f sv_tsv.done sv_vcfs.tmp', file = script)
  print(file = script)
  print('# Every project with SVs / CNVs must have finished its pipeline', file = script)
  print('rm -f sv_sites_list.txt', file = script)
  print('missing=0', file = script)
  print('while read -r DIR; do', file = script)
  print('  SV=$(awk -F "\\t" \'$1 == "sv_vcf" { print $2 }\' "$DIR/pipeline.done" 2>/dev/null || true)', file = script)
  print('  if [[ -z "$SV" ]]; then echo "Not finished: $DIR"; missing=$((missing + 1)); continue; fi', file = script)
  print('  echo "$SV" >> sv_vcfs.tmp', file = script)
  print('done < sv_projects.txt', file = script)
  print('if [[ $missing -gt 0 ]]; then echo "ERROR: $missing project pipelines have not finished"; rm -f sv_vcfs.tmp; exit 1; fi', file = script)
  print(file = script)
  print('echo -n "Combining the SV / CNV sites..."', file = script)
  print('mkdir -p sv_sites', file = script)
  print('n=0', file = script)
  print('while read -r VCF; do', file = script)
  print('  n=$((n + 1))', file = script)
  print('  $BCFTOOLS view -G -O z -o sv_sites/$n.vcf.gz "$VCF"', file = script)
  print('  $BCFTOOLS index -t -f sv_sites/$n.vcf.gz', file = script)
  print('  echo sv_sites/$n.vcf.gz >> sv_sites_list.txt', file = script)
  print('done < sv_vcfs.tmp', file = script)
  print('$BCFTOOLS concat -a -d exact -f sv_sites_list.txt -O z -o $SITES', file = script)
  print('$BCFTOOLS index -t -f $SITES', file = script)
  print('rm -rf sv_sites sv_sites_list.txt sv_vcfs.tmp', file = script)
  print('echo "complete"', file = script)
  print(file = script)
  print('echo -n "Creating tsv file for SV / CNV..."', file = script)
  print('python3 $CALYPSO_PATH/generate_sv_annotation_tsv.py -v $SITES -o $WORKINGPATH/SV_SVAF.tsv -r ', reference, ' -m $MOSAIC_SV_JSON -s $TOOLPATH', sep = '', file = script)
  print('echo "complete"', file = script)
  print('echo "SV_SVAF.tsv" > sv_tsv.done', file = script)
  script.close()
  os.chmod(script_path, 0o755)

# The queued submit: Slurm caps the jobs a user may have queued (QOSMaxSubmitJobPerUserLimit), far below the projects of a
# release, so each sbatch that hits the cap waits and retries. A project or release job already queued or running (found
# by its working directory and script name in squeue when it starts) is not submitted again, so this can be stopped and rerun at any
# time. The SV tsv job is submitted last, after the project jobs still queued or running; one queued by an earlier run
# is cancelled and resubmitted so it waits for the new ones
QUEUE_SUBMIT = r"""WAIT=${WAIT:-120}
active() { squeue -u "$USER" -h -o '%i|%Z|%j' 2>/dev/null | sed 's:/|:|:'; }
ACTIVE=$(active)
queued() { awk -F'|' -v dir="${1%/}" -v name="$2" '$2 == dir && $3 == name {print $1}' <<< "$ACTIVE"; }
submit() {
  local out
  while true; do
    if out=$(sbatch --parsable "$@" 2>&1); then echo "${out%%;*}"; return 0; fi
    if [[ $out == *MaxSubmitJob* ]]; then
      echo "  $(date +%H:%M) at Slurm's limit of queued jobs ($(squeue -u "$USER" -h | wc -l | tr -d " ") queued): retrying in ${WAIT}s" >&2
      sleep "$WAIT"
      continue
    fi
    echo "$out" >&2
    return 1
  done
}

# The release SNV tsvs first, so they don't wait behind every project
if [[ ! -f release/snv_tsvs.done && -z $(queued "${OUTPUT}release" snv_tsvs.sh) ]]; then
  echo "Submitted release/snv_tsvs.sh: $(submit --chdir ${OUTPUT}release -o snv_tsvs.out -e snv_tsvs.err release/snv_tsvs.sh)"
fi

SUBMITTED=0
SKIPPED=0
for DIR in projects/*/; do
  if [[ ! -f $DIR/pipeline.sh || -f $DIR/pipeline.done ]]; then continue; fi
  if [[ -n $(queued "$OUTPUT$DIR" pipeline.sh) ]]; then SKIPPED=$((SKIPPED + 1)); continue; fi
  submit --chdir $OUTPUT$DIR $OUTPUT${DIR}pipeline.sh > /dev/null
  SUBMITTED=$((SUBMITTED + 1))
  if (( SUBMITTED % 100 == 0 )); then echo "  $SUBMITTED project pipelines submitted"; fi
done
echo "Submitted $SUBMITTED project pipelines ($SKIPPED already queued or running)"

# The SV tsv, after the project jobs still queued or running
ACTIVE=$(active)
for JOB in $(queued "${OUTPUT}release" sv_tsv.sh); do scancel "$JOB"; done
JOBS=$(awk -F'|' -v dir="${OUTPUT}projects/" '$3 == "pipeline.sh" && index($2, dir) == 1 {print $1}' <<< "$ACTIVE" | paste -sd: -)
DEPENDENCY=${JOBS:+--dependency=afterany:$JOBS}
echo "Submitted release/sv_tsv.sh: $(submit $DEPENDENCY --chdir ${OUTPUT}release -o sv_tsv.out -e sv_tsv.err release/sv_tsv.sh)"
echo "The SV tsv runs once the project pipelines finish, and fails if any did not"
"""

def write_submit_script(args, output_dir, projects):
  script_path = output_dir + 'submit.sh'
  script = open(script_path, 'w')
  print('#!/usr/bin/env bash', file = script)
  print('# Run the release pipelines. Projects whose pipeline.done exists are skipped, so rerun this after fixing a failure', file = script)
  print('set -eu', file = script)
  print('OUTPUT=', output_dir, sep = '', file = script)
  print('cd $OUTPUT', file = script)
  print(file = script)
  if args.queue:
    script.write(QUEUE_SUBMIT)
  else:
    print('FAILED=0', file = script)
    print('for DIR in projects/*/; do', file = script)
    print('  if [[ ! -f $DIR/pipeline.sh || -f $DIR/pipeline.done ]]; then continue; fi', file = script)
    print('  bash $DIR/pipeline.sh || { echo "FAILED: $DIR"; FAILED=$((FAILED + 1)); }', file = script)
    print('done', file = script)
    print('if [[ ! -f release/snv_tsvs.done ]]; then bash release/snv_tsvs.sh; fi', file = script)
    print('if [[ $FAILED -eq 0 ]]; then bash release/sv_tsv.sh; else echo "$FAILED project pipelines failed: fix them and rerun"; exit 1; fi', file = script)
  script.close()
  os.chmod(script_path, 0o755)

def parse_command_line():
  parser = argparse.ArgumentParser(description = __doc__, formatter_class = argparse.RawDescriptionHelpFormatter)
  parser.add_argument('--api_client', '-a', required = True, metavar = 'string', help = 'The api_client directory')
  parser.add_argument('--client_config', '-c', required = True, metavar = 'string', help = 'The ini config file for Mosaic')
  parser.add_argument('--manifest', '-m', required = True, metavar = 'string', help = 'The release manifest json')
  parser.add_argument('--output_dir', '-od', required = True, metavar = 'string', help = 'The directory for the release scripts and outputs')
  parser.add_argument('--toml', '-to', required = True, metavar = 'string', help = 'The static toml file with file paths (as for calypso.py), for the MANE transcripts')
  parser.add_argument('--data_directory', '-d', required = False, metavar = 'string', help = 'The Calypso data directory. Default: ../data from this script')
  parser.add_argument('--tools_directory', '-s', required = False, metavar = 'string', help = 'The Calypso tools directory. Default: ../tools from this script')
  parser.add_argument('--resource_json', '-j', required = False, metavar = 'string', help = 'The resources json. Default: resources_<reference>.json in the data directory')
  parser.add_argument('--mosaic_json', '-mj', required = False, metavar = 'string', help = 'The Mosaic resources json. Default: resources_mosaic_<reference>.json in the data directory')
  parser.add_argument('--mosaic_sv_json', '-sm', required = False, metavar = 'string', help = 'The Mosaic SV json. Default: the "SV json" of the resources json')
  parser.add_argument('--queue', '-q', required = False, action = 'store_true', help = 'Write slurm headers and submit with sbatch')
  parser.add_argument('--release_scripts', required = False, action = 'store_true', help = 'Only rewrite the release-wide scripts (release/snv_tsvs.sh, release/sv_tsv.sh and submit.sh), leaving every project pipeline as it is')
  parser.add_argument('--release_threads', required = False, type = int, default = 16, metavar = 'integer', help = 'The chunks release/snv_tsvs.sh runs at once (its Slurm CPUs). Default: 16')
  parser.add_argument('--chunk_mb', required = False, type = int, default = 10, metavar = 'integer', help = 'The size of the genome chunks release/snv_tsvs.sh splits the sites into, in Mb. Default: 10')
  parser.add_argument('--projects', '-p', required = False, metavar = 'string', help = 'Only generate the pipelines of these projects (comma separated manifest names)')
  parser.add_argument('--force', '-f', required = False, action = 'store_true', help = 'Regenerate the pipelines of projects that have finished (pipeline.done)')

  return parser.parse_args()

if __name__ == '__main__':
  main()
