import argparse
import hashlib
import io
import json
import os
import subprocess
import sys

from datetime import date
from os.path import exists
from pprint import pprint
from subprocess import Popen
from sys import path

import parse_exomiser_variants as exomiser
import project_variants
import read_resource_jsons as read_resources

def main():

  # Parse the command line
  args = parse_command_line()

  if args.verbose_output:
    print()
    print('Starting the Calypso pipeline')

  # Check the supplied parameters are as expected, then expand the path to enable scripts and api commands
  # to be accessed for Calypso
  root_path = os.path.dirname(__file__)
  check_arguments(args, root_path)

  # Import the api client
  path.append(args.api_client)
  from mosaic import Mosaic, Project, Store
  api_store  = Store(config_file = args.client_config)
  api_mosaic = Mosaic(config_file = args.client_config)

  # Open an api client project object for each defined project. Multiple projects are only allowed when only annotating
  # the project variants, and must all use the same reference genome
  projects = {}
  reference = False
  for project_id in args.project_ids:
    projects[project_id] = api_mosaic.get_project(project_id)
    project_reference = projects[project_id].get_project_settings()['reference']
    if reference and project_reference != reference:
      fail('All projects must use the same reference genome. Project ' + str(project_id) + ' uses ' + str(project_reference) + ', but project ' + str(args.project_ids[0]) + ' uses ' + str(reference))
    reference = project_reference
  project = projects[args.project_ids[0]]

  # Check the reference genome
  if reference not in allowed_references:
    fail('The specified reference (' + str(reference) + ') is not recognised. Allowed values are: ' + str(', '.join(allowed_references)))
  if args.verbose_output:
    print('Using the reference: ', reference, sep = '')

  # Read the resources json file to identify all the resources that will be used in the annotation pipeline
  if args.resource_json:
    resource_info = check_resources(reference, args.data_directory, args.tools_directory, args.resource_json)
  else:
    args.resource_json = str(args.data_directory) + 'resources_' + str(reference) + '.json'
    resource_info = check_resources(reference, args.data_directory, args.tools_directory, args.resource_json)
  if args.verbose_output:
    print('Using resources file: ', args.resource_json, sep = '')
  resource_info = read_resources.read_resources(reference, root_path, resource_info, args.no_vep)

  # Check if a mosaic SV json is present in the resources json
  # If -sv is specified, -sm is also required
  if args.sv_vcf or args.cnv_vcf:
    if not args.mosaic_sv_json:
      if not resource_info['sv_json']:
        fail('The --sv_vcf (-sv) is set which requires that --mosaic_sv_json (-sm) is also set')
      else:
        args.mosaic_sv_json = resource_info['sv_json']

  # If threads were not set, default to 4
  args.threads = 4 if not args.threads else args.threads

  # Define the tools to be used by Calypso
  resource_info = calypso_tools(resource_info, args.verbose_output)

  # Define paths to be used by Calypso. Runs using only the project variants use their own directory, named with the
  # project id(s) (after any user supplied prefix), so they don't overwrite the files of a standard run or of another run
  set_script_identifier(args.project_ids)
  directory_prefix = args.directory_prefix
  if args.only_use_project_variants:
    directory_prefix = (str(directory_prefix) + '_' if directory_prefix else '') + str(script_identifier) + '_project_variants'
  set_working_directory(resource_info['version'], directory_prefix)

  # If only the variants already in the project are to be annotated, no vcf files or sample information are used, so
  # run the project variants pipeline instead
  if args.only_use_project_variants:
    project_variants_pipeline(args, root_path, projects, api_store, reference, resource_info)
    return

  # Samples with no sequencing data (e.g. relatives added to the pedigree only to connect other family members) can be
  # listed on the command line. These samples are ignored when checking the vcf files and are excluded from the ped file
  non_sequenced_samples = [x.strip() for x in args.non_sequenced_samples.split(',') if x.strip()] if args.non_sequenced_samples else []

  # Get the samples in the Mosaic projects and determine the id of the proband, and the family structure
  mosaic_samples = {}
  mosaic_sample_ids = {}
  proband = False
  has_mother = False
  has_father = False
  has_other_relations = False
  for sample in project.get_samples():
    relation = False
    sex = False
    affected_status = False
    for attribute in project.get_attributes_for_sample(sample['id']):
      if attribute['name'] == 'Relation':
        for value in attribute['values']:
          if value['sample_id'] == sample['id']:
            relation = value['value']
            break

      # Get the sample sex
      elif attribute['uid'] == 'sex':
        for value in attribute['values']:
          if value['sample_id'] == sample['id']:
            sex = value['value']
            break

      # Get the samples affectation status
      elif attribute['uid'] == 'affected_status':
        for value in attribute['values']:
          if value['sample_id'] == sample['id']:
            affected_status = value['value']
            break

    # Non-sequenced samples only serve to connect relatives in the pedigree, so the attributes required for analysis
    # are not needed. They cannot be the proband
    if sample['name'] in non_sequenced_samples:
      if relation == 'Proband':
        fail('The proband (' + sample['name'] + ') cannot be listed as a non-sequenced sample')
      mosaic_samples[sample['name']] = {'id': sample['id'], 'relation': relation, 'sex': sex, 'affected_status': affected_status, 'sequenced': False, 'vcf_file': False, 'vcf_sample_name': False}
      mosaic_sample_ids[sample['id']] = sample['name']
      continue

    # Fail if this sample has no Relation set, and store the sample name if this is the proband
    if not relation:
      fail('The Relation attribute is not set for sample ' + sample['name'])
    elif relation == 'Proband':

      # Only one proband is allowed in the project
      if proband:
        fail('Project has multiple probands. Ensure only one proband exists in the project')
      proband = sample['name']
    elif relation == 'Mother':

      # Only one proband is allowed in the project
      if has_mother:
        fail('Project has multiple mother. Ensure only one proband exists in the project')
      has_mother = True
    elif relation == 'Father':

      # Only one father is allowed in the project
      if has_father:
        fail('Project has multiple fathers. Ensure only one proband exists in the project')
      has_father = True
    else:
      has_other_relations = True
    if not sex:
      fail('The Sex attribute is not set for sample ' + sample['name'])
    if not affected_status:
      fail('The Affected Status attribute is not set for sample ' + sample['name'])

    # Add this sample to the list of samples
    mosaic_samples[sample['name']] = {'id': sample['id'], 'relation': relation, 'sex': sex, 'affected_status': affected_status, 'sequenced': True}
    mosaic_sample_ids[sample['id']] = sample['name']

  # Fail if no proband is defined
  if not proband:
    fail('Could not find a proband for this project')

  # Check that all samples listed as non-sequenced are in the project
  unknown_samples = [x for x in non_sequenced_samples if x not in mosaic_samples]
  if unknown_samples:
    fail('The following samples were listed as non-sequenced, but are not in the project:\n  ' + '\n  '.join(unknown_samples))
  if non_sequenced_samples:
    print('The following samples are not sequenced and will be ignored: ', ', '.join(non_sequenced_samples), sep = '')

  # Get the vcf file for each sample. Currently, Calypso only works for projects with a single multi-sample vcf.
  # Determine the name of this vcf file, then determine if this file has chromosomes listed as e.g. '1' or 'chr1'.
  # If a vcf was supplied on the command line, use this. This is for occasions where the vcf file has not been
  # linked to samples in Mosaic
  if args.input_vcf:
    vcf = os.path.abspath(args.input_vcf)

    # Check the file exists
    if not exists(vcf):
      fail('Input vcf file does not exist')

    # Check that the index file also exists
    index_file = vcf + '.tbi'
    if not exists(index_file):
      fail('The vcf index file does not exist')

    # Get the vcf header
    header = os.popen(str(resource_info['tools']['bcftools']) + ' view -h ' + str(vcf)).read()
    for line in header.split('\n'):
      if line.startswith('#CHROM'):
        vcf_samples = line.rstrip().split('\t')[9:]
        break

    # Loop over the samples in the vcf file and find the ones in the mosaic_samples list
    missing_samples = []
    for vcf_sample in vcf_samples:

      # This is a hack for UDN where the sample name has the experiment id appended
      vcf_sample_name = vcf_sample
      if args.udn:
        if '-' in vcf_sample:
          vcf_sample = vcf_sample.split('-')[0]
          if vcf_sample in mosaic_samples:
            if mosaic_samples[vcf_sample]['sequenced']:
              mosaic_samples[vcf_sample]['vcf_file'] = vcf
              mosaic_samples[vcf_sample]['vcf_sample_name'] = vcf_sample_name
            else:
              warning(' Sample ' + vcf_sample + ' is listed as non-sequenced, but appears in the vcf header. It will be ignored')
          else:
            missing_samples.append(vcf_sample)

      else:
        if vcf_sample in mosaic_samples:
          if mosaic_samples[vcf_sample]['sequenced']:
            mosaic_samples[vcf_sample]['vcf_file'] = vcf
            mosaic_samples[vcf_sample]['vcf_sample_name'] = vcf_sample
          else:
            warning(' Sample ' + vcf_sample + ' is listed as non-sequenced, but appears in the vcf header. It will be ignored')
        else:
          missing_samples.append(vcf_sample)
      if args.verbose_output:
        print('  Sample ', vcf_sample, ' appears as "', vcf_sample_name, '" in the header of vcf file: ', vcf, sep = '')

    # Check that all samples have been associated with a vcf file
    samples_with_no_vcf = []
    for sample in mosaic_samples:
      if 'vcf_file' not in mosaic_samples[sample]:
        samples_with_no_vcf.append(sample)
    if missing_samples:
      warning(' The following samples are in the vcf file, but not in the project:\n  ' + '\n  '.join(missing_samples))
    if samples_with_no_vcf:
      fail(' The following samples do not appear in the vcf header:\n  ' + '\n  '.join(samples_with_no_vcf) + '\nIf these samples have no sequencing data, list them with --non_sequenced_samples (-ns)')

  # If the vcf wasn't specified on the command line, get it from the Mosaic project
  else:
    all_vcfs = []

    # Loop over all the samples
    for sample in mosaic_samples:

      # Skip samples with no sequencing data
      if not mosaic_samples[sample]['sequenced']:
        continue
      vcf_files = {}
      sample_id = mosaic_samples[sample]['id']
      for sample_file in project.get_sample_files(sample_id):
        if sample_file['type'] == 'vcf':
          vcf_files[sample_file['id']] = {'name': sample_file['name'], 'uri': sample_file['uri'], 'vcf_sample_name': sample_file['vcf_sample_name']}
  
      # If there are no vcf files for this sample output a warning, but continue, unless this is the proband
      if len(vcf_files) == 0:
        if mosaic_samples[sample]['relation'] == 'Proband':
          fail('calypso_vcf_files: The proband (' + sample + ') is not associated with any vcf files. The proband must appear in a vcf file (a vcf file can be specified on the command line using the --input_vcf (-i) argument)')
        else:
          print('  WARNING: Sample ' + sample + ', listed as having the relationship ' + mosaic_samples[sample]['relation'] + ' is not associated with a vcf and so will contribute no variants')
          mosaic_samples[sample]['vcf_file'] = False
          mosaic_samples[sample]['vcf_sample_name'] = False
  
      # If there is more than one vcf file for the sample, fail
      elif len(vcf_files) > 1:
        vcf_file_names = []
        for vcf_file_id in vcf_files:
          vcf_file_names.append(vcf_files[vcf_file_id]['name'])
        if args.verbose_output:
          print()
        fail('Multiple vcf files for the same sample (' + sample + ', id: ' + str(sample_id) + '). Calypso requires a single multi sample vcf. The following vcf files were found:\n  ' + '\n  '.join(vcf_file_names))
      else:
        for vcf_file in vcf_files:
          uri = vcf_files[vcf_file]['uri']
  
          # If the uri begins with 'file://', this needs to be removed
          final_uri = uri[6:] if uri.startswith('file://') else uri
          vcf_name = vcf_files[vcf_file]['vcf_sample_name']
          if final_uri not in all_vcfs:
            all_vcfs.append(final_uri)
        mosaic_samples[sample]['vcf_file'] = final_uri
        mosaic_samples[sample]['vcf_sample_name'] = vcf_name
        if args.verbose_output:
          print('Sample ', sample, ' appears as "', vcf_name, '" in the header of vcf file: ', final_uri, sep = '')
  
    # If there are multiple VCF files, not all samples are in a single joint-called vcf. This case
    # is not yet handled:
    if len(all_vcfs) > 1:
      fail('Multiple vcf files for the samples. Calypso requires a single multi sample vcf. The following vcf files were found:\n  ' + '\n  '.join(all_vcfs))

    # Store the name of the vcf file
    vcf = mosaic_samples[proband]['vcf_file']
    index_file = vcf + '.tbi'

  # If the ped file has not been defined, generate a bed file from pedigree information in Mosaic
  if not args.ped:

    # Open a ped file in the working directory
    ped_filename = str(working_directory) + str(proband) + '.ped'
    ped_file = open(ped_filename, 'w')
    print('#Family_id', 'individual_id', 'paternal_id', 'maternal_id', 'sex', 'affected_status', sep = '\t', file = ped_file)

    # If this is a singleton, there may be no pedigree information
    if len(mosaic_samples) == 1:
      sample_vcf_id = mosaic_samples[proband]['vcf_sample_name']
      sex = mosaic_samples[proband]['sex']
      if sex == 'Male':
        sex_id = 1
      elif sex == 'Female':
        sex_id = 2
      else:
        sex_id = 0
        print('WARNING: Unknown sex for sample: ', proband, sep = '')
      affected_status = mosaic_samples[proband]['affected_status']
      if affected_status == 'Affected':
        affected_id = 2
      elif affected_status == 'Unaffected':
        affected_id = 1
      else:
        affected_id = 0
        print('WARNING: Unknown affected status for sample: ', proband, sep = '')
        
      print(sample_vcf_id, sample_vcf_id, '0', '0', sex_id, affected_id, sep = '\t', file = ped_file)

    # If there are multiple samples, get the pedigree information
    else:
 
      # Parse the pedigree associated with the proband
      for pedigree_line in project.get_pedigree(mosaic_samples[proband]['id']):
        kindred_id = pedigree_line['pedigree']['kindred_id']
        sample_id = mosaic_sample_ids[pedigree_line['pedigree']['sample_id']]
        paternal_id = mosaic_sample_ids[pedigree_line['pedigree']['paternal_id']] if pedigree_line['pedigree']['paternal_id'] else 0
        maternal_id = mosaic_sample_ids[pedigree_line['pedigree']['maternal_id']] if pedigree_line['pedigree']['maternal_id'] else 0
        sex = pedigree_line['pedigree']['sex']
        affection_status = pedigree_line['pedigree']['affection_status']
  
        # The ped file must use the names as they appear in the vcf file, so use the sample_id to get the vcf_sample_name.
        # Samples that do not appear in the vcf (e.g. non-sequenced relatives) are excluded, and are set to unknown (0)
        # if they are the parent of a sample in the vcf
        sample_vcf_id = mosaic_samples[sample_id]['vcf_sample_name']
        if not sample_vcf_id:
          continue
        paternal_vcf_id = (mosaic_samples[paternal_id]['vcf_sample_name'] or 0) if paternal_id != 0 else 0
        maternal_vcf_id = (mosaic_samples[maternal_id]['vcf_sample_name'] or 0) if maternal_id != 0 else 0
        print(kindred_id, sample_vcf_id, paternal_vcf_id, maternal_vcf_id, sex, affection_status, sep = '\t', file = ped_file)

    # Close the ped file
    ped_file.close()

    # Set args.ped to the created ped file
    args.ped = ped_filename

  # Check that the reference genome associated with the vcf file matches the project reference
  header = os.popen(str(resource_info['tools']['bcftools']) + ' view -h ' + str(vcf)).read()
  chr1_length = False
  for line in header.split('\n'):
    if line.startswith('##contig=<ID=chr1,'):
      for contig_field in line.rstrip().replace('##contig=<ID=chr1,', '').rstrip('>').split(','):
        if contig_field.startswith('length='):
          chr1_length = contig_field.split('=')[1]
          break
      break
    elif line.startswith('##contig=<ID=1,'):
      for contig_field in line.rstrip().replace('##contig=<ID=1,', '').rstrip('>').split(','):
        if contig_field.startswith('length='):
          chr1_length = contig_field.split('=')[1]
          break
      break

  # Check the length of chr1
  is_correct = False
  if args.ignore_vcf_ref_check:
    print('Check on VCF reference genome NOT performed')
  else:
    if not chr1_length:
      print('Could not verify the reference genome for the vcf file')
    else:
      if reference == 'GRCh38' and str(chr1_length).startswith('248956422'):
        is_correct = True
      elif reference == 'GRCh37' and str(chr1_length).startswith('249250621'):
        is_correct = True
  
    if is_correct:
      if args.verbose_output:
        print('The vcf file matches the reference genome of the project (', str(reference), ')', sep = '')
    else:
      print('The vcf file DOES NOT match the reference genome of the project (', str(reference), ')', sep = '')
      print('Please verify the reference genome in Mosaic and ensure these match')
      exit(1)

  # Check that we have read access to the vcf file
  if not os.access(vcf, os.R_OK):
    fail('\nFAILED: Calypso does not have access to the vcf file which is required to complete the pipeline')
##########
##########
########## DELETE WHEN HANDLED S3 FILES
##########
##########
  if vcf.startswith('s3'):
    vcf = vcf.split('/')[-1]

  # Determine the format of the chromosomes in the vcf file
  header = os.popen(str(resource_info['tools']['bcftools']) + ' view -h ' + str(vcf)).read()
  for line in header.split('\n'):
    if line.startswith('##contig'):
      chr_id = (line.split('=')[2]).split(',')[0]
      chr_format = True if chr_id.startswith('chr') else False
      break

  # Loop over all the samples. For each sample, get the header final header line from its associated vcf file (which
  # contains the list of all samples in the vcf) and determine at which position this sample appears
  for sample in mosaic_samples:
    sample_vcf = mosaic_samples[sample]['vcf_file']
    vcf_sample_name = mosaic_samples[sample]['vcf_sample_name']

    # Only process samples associated with vcf files
    if sample_vcf:

####################
####################
#################### HACK FOR UDN S3 files
#################### DELETE
####################
####################
      if sample_vcf.startswith('s3://udn-joint-analysis/wgs/joint-by-family/'):
        sample_vcf = sample_vcf.replace('s3://udn-joint-analysis/wgs/joint-by-family/', './')

      # Get the final header line
      data = os.popen(str(resource_info['tools']['bcftools']) + ' view -h ' + str(sample_vcf)).readlines()[-1].rstrip().split('\t')

      # Read through the samples and define the sample order
      for index, vcf_sample in enumerate(data[9:]):
        if vcf_sample == vcf_sample_name:
          mosaic_samples[sample]['vcf_position'] = index

  # Check that every sample in samples has vcf_position set
  for sample in mosaic_samples:
    if mosaic_samples[sample]['vcf_file'] and 'vcf_position' not in mosaic_samples[sample]:
      fail('Sample ' + str(sample) + ' is listed in the ped file, but does not appear in the vcf header')

  # If the HPO terms are not specified on the command line, get them from the project. If they are specified on the command
  # line, use these
  if not args.hpo:
    hpo_terms = []
    for hpo_term in project.get_sample_hpo_terms(mosaic_samples[proband]['id']):
      if hpo_term['hpo_id'] not in hpo_terms:
        hpo_terms.append(hpo_term['hpo_id'])
    args.hpo = ','.join(hpo_terms)
  if args.verbose_output:
    if args.hpo:
      print('Using the HPO terms: ', args.hpo, sep = '')
    else:
      print('Using the HPO terms: No terms available')

  # Get all the project attributes in the target Mosaic project

  # Get all the project attributes from Mosaic for the project
  project_attributes = {}
  for attribute in project.get_project_attributes():
    for attribute_project in attribute['values']:
      value = False
      if int(attribute_project['project_id']) == int(args.project_id):
        value = attribute_project['value']
    project_attributes[attribute['uid']] = {'name': attribute['name'], 'id': attribute['id'], 'value': value}

  # Get all of the public attributes that are available for import
  public_attributes = {}
  for attribute in api_mosaic.get_public_project_attributes():
    public_attributes[attribute['uid']] = {'name': attribute['name'], 'id': attribute['id']}

  # Read the Mosaic json and validate its contents
  mosaic_info = read_mosaic_info(args, reference, resource_info)

  # Check that a variant filters file has been supplied. The validity of the file will be checked when it is parsed.
  # For now, it is sufficient that a file exists. If no file is supplied, use the one that should exist in the
  # Calypso data directory
  if not args.variant_filters:
    if mosaic_info['variantFilters']:
      args.variant_filters = str(args.data_directory) + str(mosaic_info['variantFilters'])
    else:
      fail('No json file describing the variant filter is specified. This can be specified in the mosaic resources file or on the command line')
  if not os.path.exists(args.variant_filters):
    fail('ERROR: The json file describing the preset variant filters does not exist (' + str(args.variant_filters) + ')')

  # Get the project and public annotations, and check that the annotations in the Mosaic resources file are available
  project_annotations, public_annotations, private_resources, missing_uids = check_annotations(args, project, mosaic_info)

  # Variant quality is written to the semi-public annotation with the uid variant_quality. Import it into the project
  has_variant_quality = 'variant_quality' in mosaic_info['resources']
  if has_variant_quality and 'variant_quality' not in project_annotations:
    if 'variant_quality' not in public_annotations:
      missing_annotation(args, 'The annotation with uid variant_quality is not available for import into the project')
      has_variant_quality = False
    else:
      project.post_import_annotation(public_annotations['variant_quality']['id'])
      project_annotations['variant_quality'] = {'id': public_annotations['variant_quality']['id'], 'name': public_annotations['variant_quality']['name'], 'type': public_annotations['variant_quality']['type']}

  # Build the toml file for vcfanno. This defines all of the annotations that vcfanno needs to use
  # with the path to the required files. The build the lua file that vcfanno uses to grab lua functions
  # for postannotation
  toml_filename = buildToml(working_directory, resource_info)
  lua_filename = generate_lua_file(working_directory)
#
#  # Check if parents exist for this sample
#  has_mother = False
#  has_father = False
#  for sample in mosaic_samples:
#    if mosaic_samples[sample]['relation'] == 'Mother':
#      has_mother = True
#    elif mosaic_samples[sample]['relation'] == 'Fother':
#      has_father = True
#
#  has_parents = True if has_mother and has_father else False

  # Generate the bash script to run the annotation pipeline
  bash_filename, bash_file = open_script(working_directory, 1, 'calypso_annotation_pipeline')
  annotated_vcf, filtered_vcf = bash_resources(args.queue, resource_info, working_directory, bash_file, vcf, chr_format, args.ped, lua_filename, toml_filename)

  # If the annotation step is to be skipped, set the ANNOTATEDVCF to the input VCF
  if args.skip_annotation:
    print('# Annotation step has been skipped, so set the annotated file to the input file', file = bash_file)
    print('ANNOTATEDVCF=$VCF', file = bash_file)
    print(file = bash_file)
  else:
    annotate_vcf(resource_info, bash_file, chr_format, args.threads, mosaic_samples)
  filter_vcf(args, bash_file, mosaic_samples, proband, resource_info, args.threads)

  # Close the bash script and make it executable
  if args.verbose_output:
    print('echo "SNV / Indel annotation and filtering completed successfully"', sep = '', file = bash_file)
  bash_file.close()
  make_executable = os.popen('chmod +x ' + bash_filename).read()

  # Set up experiments
  experiment_file_ids = []
  for project_sample in project.get_samples():
    for sample_file in project.get_sample_files(project_sample['id']):
      if sample_file['name'] == vcf.split('/')[-1]:
        experiment_file_ids.append(sample_file['id'])
      if sample_file['name'] == index_file.split('/')[-1]:
        experiment_file_ids.append(sample_file['id'])

  # Get the cram files
  cram_experiment_file_ids = []
  for project_sample in project.get_samples():
    for sample_file in project.get_sample_files(project_sample['id']):
      if sample_file['name'].split('.')[-1] == 'cram':
        cram_experiment_file_ids.append(sample_file['id'])
      if sample_file['name'].split('.')[-1] == 'crai':
        cram_experiment_file_ids.append(sample_file['id'])
  create_experiments = True if len(cram_experiment_file_ids) == 2 else False
  experiment_file_ids.extend(cram_experiment_file_ids)
  has_experiment = False
  for experiment in project.get_experiments():
    if experiment['name'] == 'Short Variants':
      has_experiment = True
  if not has_experiment and create_experiments:
    project.post_experiment(name = 'Short Variants', file_ids = experiment_file_ids)

  # If SV and / or CNV vcf files were provided, merge, annotate, and filter them
  filtered_sv_vcf = False
  if args.sv_vcf or args.cnv_vcf:
    sv_vcf = False
    cnv_vcf = False
    if args.sv_vcf:
      sv_vcf = os.path.abspath(args.sv_vcf)
    if args.cnv_vcf:
      cnv_vcf = os.path.abspath(args.cnv_vcf)

    # Check the file(s) exists
    if sv_vcf:
      if not exists(sv_vcf):
        fail('Input SV vcf file (' + str(sv_vcf) + ') does not exist')
    if cnv_vcf:
      if not exists(cnv_vcf):
        fail('Input CNV vcf file (' + str(cnv_vcf) + ') does not exist')

    # Check that the index file also exists
    sv_experiment_file_ids = []
    if sv_vcf:
      sv_index_file = sv_vcf + '.tbi'
      if not exists(sv_index_file):
        fail('The vcf index file for the SV vcf (' + str(sv_vcf) + ') does not exist')

      # Loop over all of the sample files and get the ids of the SV files for the SV experiment
      for project_sample in project.get_samples():
        for sample_file in project.get_sample_files(project_sample['id']):
          if sample_file['name'] == sv_vcf.split('/')[-1]:
            sv_experiment_file_ids.append(sample_file['id'])
          if sample_file['name'] == sv_index_file.split('/')[-1]:
            sv_experiment_file_ids.append(sample_file['id'])
    cnv_experiment_file_ids = []
    if cnv_vcf:
      cnv_index_file = cnv_vcf + '.tbi'
      if not exists(cnv_index_file):
        fail('The vcf index file for the CNV vcf (' + str(cnv_vcf) + ') does not exist')

      # Loop over all of the sample files and get the ids of the CNV files for the CNV experiment
      for project_sample in project.get_samples():
        for sample_file in project.get_sample_files(project_sample['id']):
          if sample_file['name'] == cnv_vcf.split('/')[-1]:
            cnv_experiment_file_ids.append(sample_file['id'])
          if sample_file['name'] == cnv_index_file.split('/')[-1]:
            cnv_experiment_file_ids.append(sample_file['id'])

    # Get the existing experiments so we don't duplicate
    has_sv = False
    has_cnv = False
    for experiment in project.get_experiments():
      if experiment['name'] == 'DRAGEN SV':
        has_sv = True
      if experiment['name'] == 'DRAGEN CNV':
        has_cnv = True

    if len(sv_experiment_file_ids) > 0 and create_experiments and not has_sv:
      sv_experiment_file_ids.extend(cram_experiment_file_ids)
      project.post_experiment(name = 'DRAGEN SV', file_ids = sv_experiment_file_ids)
    if len(cnv_experiment_file_ids) > 0 and create_experiments and not has_cnv:
      cnv_experiment_file_ids.extend(cram_experiment_file_ids)
      project.post_experiment(name = 'DRAGEN CNV', file_ids = cnv_experiment_file_ids)

    # If no variant filter json is specified, check to see if the resources file had one
    if not args.sv_filters_json:
      if 'sv_variant_filters' in mosaic_info:
        args.sv_filters_json = str(args.data_directory) + str(mosaic_info['sv_variant_filters'])
    # Subset the SV / CNV vcfs to the samples used from the SNV / Indel vcf
    vcf_sample_names = ','.join(mosaic_samples[x]['vcf_sample_name'] for x in mosaic_samples if mosaic_samples[x]['vcf_sample_name'])
    sv_filename, sv_output_file = open_script(working_directory, 2, 'calypso_sv_annotation_pipeline')
    filtered_sv_vcf = filter_sv_vcf(sv_output_file, working_directory, resource_info, sv_vcf, cnv_vcf, vcf_sample_names, mosaic_samples[proband]['vcf_sample_name'], args.queue)
    sv_output_file.close()
    make_executable = os.popen('chmod +x ' + sv_filename).read()

  # Exomiser identifies the proband by its UDN id if necessary
  exomiser_proband = proband
  if args.udn:
    exomiser_proband = mosaic_samples[proband]['vcf_sample_name']

  # Generate the script to merge the filtered SNV / Indel vcf with the filtered SV / CNV vcf, and to generate the tsv
  # files for all annotations
  tsv_filename, tsv_file = open_script(working_directory, 3, 'calypso_merge_and_generate_tsvs')
  if args.queue:
    queue_header(tsv_file, '24:00:00', 4)
  print('set -eou pipefail', file = tsv_file)
  print(file = tsv_file)
  if resource_info['toolsPath']:
    print('TOOLPATH=', resource_info['toolsPath'], sep = '', file = tsv_file)
    print('BCFTOOLS=$TOOLPATH/bcftools/bcftools', sep = '', file = tsv_file)
  else:
    print('BCFTOOLS=bcftools', file = tsv_file)
  print('WORKINGPATH=', working_directory, sep = '', file = tsv_file)
  print('FILTEREDVCF=$WORKINGPATH/', filtered_vcf, sep = '', file = tsv_file)
  print(file = tsv_file)

  # Merge the filtered SNV / Indel and SV / CNV vcfs for exomiser. The SV / CNV pipeline removes the "chr" prefix, so if
  # the SNV / Indel vcf uses it, the prefix is restored. If a variant appears in both, the SNV / Indel record is retained
  merged_vcf = False
  if filtered_sv_vcf:
    merged_vcf = str(working_directory) + str(exomiser_proband) + '_snv_indel_sv_merged.vcf.gz'
    print('SV_FILTERED_VCF=$WORKINGPATH/', filtered_sv_vcf, sep = '', file = tsv_file)
    print('MERGED_VCF=', merged_vcf, sep = '', file = tsv_file)
    sv_input = {'variable': 'SV_FILTERED_VCF', 'name': 'sv'}
    if chr_format:
      print('NOCHR_CHR_MAP=', resource_info['path'], '/nochr_chr_map.txt', sep = '', file = tsv_file)
      sv_input['rename'] = '$NOCHR_CHR_MAP'
    print(file = tsv_file)
    print('# Check the filtered vcf files exist', file = tsv_file)
    print('for MERGE_INPUT in $FILTEREDVCF $SV_FILTERED_VCF; do', file = tsv_file)
    print('  if [[ ! -f $MERGE_INPUT ]]; then', file = tsv_file)
    print('    echo "ERROR: $MERGE_INPUT does not exist. Run ', script_filename(1, 'calypso_annotation_pipeline'), ' and ', script_filename(2, 'calypso_sv_annotation_pipeline'), ' before this script"', sep = '', file = tsv_file)
    print('    exit 1', file = tsv_file)
    print('  fi', file = tsv_file)
    print('done', file = tsv_file)
    print(file = tsv_file)
    write_vcf_merge(tsv_file, 'filtered SNV / Indel and SV / CNV', [{'variable': 'FILTEREDVCF', 'name': 'snv'}, sv_input], 'MERGED_VCF', mosaic_samples[proband]['vcf_sample_name'], 'the filtered SNV / Indel and SV / CNV vcf files')

  # Process the filtered vcf file to extract the annotations to be uploaded to Mosaic. The tsv files are written to the
  # current directory, so run from the working directory, where the upload script expects them
  print('# Generate tsv files to upload annotations to Mosaic', file = tsv_file)
  print('cd $WORKINGPATH', file = tsv_file)
  print('GENERATE_TSV=', root_path, '/generate_annotation_tsv.py', sep = '', file = tsv_file)
  print('GENERATE_HGVS_TSV=', root_path, '/generate_hgvs_annotation_tsv.py', sep = '', file = tsv_file)
  print('GENERATE_PROTEIN_EFFECTS_TSV=', root_path, '/generate_protein_effects_tsv.py', sep = '', file = tsv_file)
  print('GENERATE_VARIANT_QUALITY_TSV=', root_path, '/generate_variant_quality_tsv.py', sep = '', file = tsv_file)
  print('MOSAIC_JSON=', args.mosaic_json, sep = '', file = tsv_file)
  print('INPUT_TOML=', args.toml, sep = '', file = tsv_file)

  # Write the commands to generate a tsv for each resource to be uploaded to Mosaic
  variant_quality_sample = mosaic_samples[proband]['vcf_sample_name'] if has_variant_quality else False
  tsv_files = write_annotation_tsv_commands(tsv_file, mosaic_info, missing_uids, private_resources, reference, resource_info, variant_quality_sample)

  # Generate a single SV / CNV tsv. No tsv is generated if there are no annotations, so it is only uploaded if it exists
  sv_tsv = 'SV_SVAF.tsv'
  if filtered_sv_vcf:
    print(file = tsv_file)
    print('# Resource: SV / CNV', file = tsv_file)
    print('echo "Creating tsv file for SV / CNV..."', file = tsv_file)
    print('GENERATE_SV_TSV=', root_path, '/generate_sv_annotation_tsv.py', sep = '', file = tsv_file)
    print('MOSAIC_SV_JSON=', args.mosaic_sv_json, sep = '', file = tsv_file)
    print('python3 $GENERATE_SV_TSV ', end = '', file = tsv_file)
    print('-v $SV_FILTERED_VCF ', end = '', file = tsv_file)
    print('-o $WORKINGPATH/', sv_tsv, ' ', sep = '', end = '', file = tsv_file)
    print('-r ', reference, ' ', sep = '', end = '', file = tsv_file)
    print('-m $MOSAIC_SV_JSON', end = '', file = tsv_file)
    print(' -s $TOOLPATH' if resource_info['toolsPath'] else '', file = tsv_file)

  # Close the tsv script and make it executable
  tsv_file.close()
  make_executable = os.popen('chmod +x ' + tsv_filename).read()

  # Prepare the target project. This includes:
  # 1. Remove any unnecessary annotations from the project
  # 2. Import public annotations into the project
  # 3. Set the default annotations for the project
  # 4. Set up required variant filters
  # 5. Add and set project attributes
  import_project_annotations(project, mosaic_info, missing_uids, project_annotations, public_annotations)

  # Exomiser is run on the SNV / Indel vcf and, if SV and / or CNV vcfs are supplied, on the filtered SNV / Indel vcf merged
  # with the filtered SV / CNV vcfs. Each is run with and without HPO terms (if the proband has any). The results of each run
  # are uploaded to their own set of semi-public annotations, whose uids carry the suffix naming the run. Import these
  # annotations into the project. Both SNV / Indel sets are always imported, as the exomiser variant filters use them
  exomiser_runs = [{'suffix': '_snv_indel_no_hpo', 'merged': False, 'hpo': False, 'description': 'SNVs / Indels, no HPO terms'}]
  if args.hpo:
    exomiser_runs.append({'suffix': '_snv_indel', 'merged': False, 'hpo': args.hpo, 'description': 'SNVs / Indels'})
  if args.sv_vcf or args.cnv_vcf:
    exomiser_runs.append({'suffix': '_snv_indel_sv_no_hpo', 'merged': True, 'hpo': False, 'description': 'SNVs / Indels / SVs, no HPO terms'})
    if args.hpo:
      exomiser_runs.append({'suffix': '_snv_indel_sv', 'merged': True, 'hpo': args.hpo, 'description': 'SNVs / Indels / SVs'})
  import_suffixes = ['_snv_indel_no_hpo', '_snv_indel'] + [run['suffix'] for run in exomiser_runs if run['merged']]
  missing_exomiser_fields = {}
  for suffix in import_suffixes:
    for field in exomiser.exomiser_fields:
      uid = str(field) + str(suffix)
      if uid not in project_annotations:
        if uid not in public_annotations:
          missing_annotation(args, 'Exomiser annotation with uid ' + str(uid) + ' is not available for import into the project')
          missing_exomiser_fields.setdefault(suffix, []).append(field)
          continue
        project.post_import_annotation(public_annotations[uid]['id'])
        project_annotations[uid] = {'id': public_annotations[uid]['id'], 'name': public_annotations[uid]['name'], 'type': public_annotations[uid]['type']}

  # Missing exomiser annotations are excluded from the tsv for their run, and if all are missing, the run's results are
  # not parsed or uploaded
  for run in exomiser_runs:
    run['tsv'] = 'exomiser' + str(run['suffix']) + '.tsv'
    run['skip_fields'] = missing_exomiser_fields.get(run['suffix'], [])
    run['upload'] = len(run['skip_fields']) < len(exomiser.exomiser_fields)
    if not run['upload']:
      warning('The results of exomiser (' + str(run['description']) + ') will not be uploaded as all of its annotations are missing')

  # Set the projects default annotations
  set_default_annotations(project, mosaic_info, project_annotations, public_annotations)

  # Generate the script to upload the filtered SNV / Indel and SV / CNV variants, and all the annotation tsvs, to Mosaic
  upload_filename, upload_file = open_script(working_directory, 4, 'calypso_upload_variants_and_annotations')
  annotation_project_id = get_annotation_project_id(api_store, reference)
  print('API_CLIENT=', args.api_client, sep = '', file = upload_file)
  print('CONFIG=', args.client_config, sep = '', file = upload_file)
  print('WORKINGPATH=', working_directory, sep = '', file = upload_file)

  # Upload the filtered SNV / Indel variants
  print(file = upload_file)
  print('# Upload SNV / Indel variants to Mosaic', file = upload_file)
  print('echo "Uploading filtered SNV / Indel VCF"', file = upload_file)
  print('VCF=$WORKINGPATH/', filtered_vcf, sep = '', file = upload_file)
  print('python3 $API_CLIENT/variants/upload_variants.py ', end = '', file = upload_file)
  print('-a $API_CLIENT ', end = '', file = upload_file)
  print('-c $CONFIG ', end = '', file = upload_file)
  print('-p ', str(args.project_id) + ' ', sep = '', end = '', file = upload_file)
  print('-m "no-validation" ', sep = '', end = '', file = upload_file)
  print('-v $VCF ', file = upload_file)

  # Upload the filtered SV / CNV variants
  if filtered_sv_vcf:
    print(file = upload_file)
    print('# Upload SV / CNV variants to Mosaic', file = upload_file)
    print('echo "Uploading filtered SV / CNV VCF"', file = upload_file)
    print('SV_VCF=$WORKINGPATH/', filtered_sv_vcf, sep = '', file = upload_file)
    print('python3 $API_CLIENT/variants/upload_variants.py ', end = '', file = upload_file)
    print('-a $API_CLIENT ', end = '', file = upload_file)
    print('-c $CONFIG ', end = '', file = upload_file)
    print('-p ', str(args.project_id) + ' ', sep = '', end = '', file = upload_file)
    print('-m "sv-no-validation" ', sep = '', end = '', file = upload_file)
    print('-v $SV_VCF ', file = upload_file)

  # Upload the annotation tsvs
  write_annotation_upload_commands(upload_file, tsv_files, annotation_project_id, args.project_id)

  # Upload the SV / CNV tsv, if one was generated, and set the SV variant filters
  if filtered_sv_vcf:
    print(file = upload_file)
    print('# Upload SV / CNV annotations', file = upload_file)
    print('SV_TSV=$WORKINGPATH/', sv_tsv, sep = '', file = upload_file)
    write_upload_if_exists(upload_file, '$SV_TSV', annotation_project_id, sv_tsv)

    # If no variant filters json was provided, provide a warning that no filters will be created
    if not args.sv_filters_json:
      warning('No json file provided for SV filters. No filters will be created')
    else:
      print(file = upload_file)
      print('# Set SV variant filters', file = upload_file)
      print('FILTERS_JSON=', args.sv_filters_json, sep = '', file = upload_file)
      print('python3 $API_CLIENT/project_setup/set_variant_filters.py ', end = '', file = upload_file)
      print('-a $API_CLIENT ', end = '', file = upload_file)
      print('-c $CONFIG ', end = '', file = upload_file)
      print('-p ', str(args.project_id), ' ', sep = '', end = '', file = upload_file)
      print('-f $FILTERS_JSON', file = upload_file)

  # Close the upload file and make it executable
  upload_file.close()
  make_executable = os.popen('chmod +x ' + str(upload_filename)).read()

  # Determine all of the variant filters (from the calypso_mosaic_filters.json) that are to be added; remove any filters that already
  # exist with the same name; fill out variant filter details not in the json (e.g. the uids of private annotations created by
  # Calypso); create the filters; and finally update the project settings to put the filters in the correct category and sort order.
  # Note that the filters to be applied depend on the family structure. E.g. de novo filters won't be added to projects without parents
  if not args.variant_filters:
    args.variant_filters = mosaic_info['variant_filters']
  if args.api_client.endswith('/'):
    variant_filter_command = 'python3 ' + args.api_client + 'project_setup/set_variant_filters.py'
  else:
    variant_filter_command = 'python3 ' + args.api_client + '/project_setup/set_variant_filters.py'
  variant_filter_command += ' -a ' + args.api_client
  variant_filter_command += ' -c ' + args.client_config
  variant_filter_command += ' -p ' + args.project_id
  variant_filter_command += ' -f ' + args.variant_filters
  os.system(variant_filter_command)

  # Output a summary file listing the actions undertaken by Calypso with all version histories
  #res.calypsoSummary(working_directory, version, resource_info, reference)
  #print('Calypso pipeline version ', version, ' completed successfully', sep = '')

  # Run Exomiser and process the exomiser outputs into tsv files for the semi-public exomiser annotations
  print('Generating exomiser scripts...', end = '')
  application_properties(working_directory, reference)

  # Exomiser can use the full vcf (default) or the filtered vcf for the SNV / Indel runs. Ensure the correct vcf is passed
  # to the yml. The runs including SVs use the merged filtered SNV / Indel and SV / CNV vcf (generated by script 03)
  exomiser_vcf = filtered_vcf if args.exomiser_filtered_vcf else annotated_vcf
  # Each run uses a sample, analysis, and output yml. The analysis yml only depends on whether HPO terms are used, so
  # is shared between runs
  analysis_ymls = {}
  for run in exomiser_runs:
    run_vcf = merged_vcf if run['merged'] else str(working_directory) + str(exomiser_vcf)
    run['sample_yml'] = generate_sample_yml(working_directory, exomiser_proband, reference, run_vcf, args.ped, run['hpo'], run['suffix'])
    has_hpo = bool(run['hpo'])
    if has_hpo not in analysis_ymls:
      analysis_ymls[has_hpo] = generate_analysis_yml(working_directory, has_hpo)
    run['analysis_yml'] = analysis_ymls[has_hpo]
    run['output_yml'] = generate_output_yml(working_directory, exomiser_proband, run['suffix'])
  exomiser_script_name, exomiser_script = generate_exomiser_script(working_directory, args.tools_directory, exomiser_runs, merged_vcf, args.queue)
  print('complete')

  # Check the variant filters json is set
  if not args.exomiser_filters_json:
    if 'exomiser_variant_filters' in mosaic_info:
      args.exomiser_filters_json = str(args.data_directory) + str(mosaic_info['exomiser_variant_filters'])
    else:
      fail('No json file describing the exomiser variant filters is specified. This can be specified in the mosaic resources file or on the command line')
  if not os.path.exists(args.exomiser_filters_json):
    fail('ERROR: The json file describing the preset exomiser variant filters does not exist (' + str(args.exomiser_filters_json) + ')')
  
  # The exomiser script currently uses the filtered vcf, so no new variants will need to be uploaded
  #upload_exomiser_variants(working_directory, args.api_client, args.client_config, args.project_id, proband)
  print('Applying exomiser filters...', end = '')
  exomiser_annotations(root_path, working_directory, args.api_client, args.client_config, args.project_id, exomiser_proband, args.exomiser_filters_json, exomiser_runs)
  print('complete')

  print('Calypso pipeline completed successfully')

# Input options
def parse_command_line():
  global version
  parser = argparse.ArgumentParser(description='Process the command line')

  # Define groups for arguments to make the help easier to read
  api_arguments = parser.add_argument_group('API Arguments')
  mosaic_arguments = parser.add_argument_group('Mosaic Arguments')
  resource_files = parser.add_argument_group('Resource jsons')
  directories = parser.add_argument_group('Required Paths')
  input_files = parser.add_argument_group('Input Files')
  case_arguments = parser.add_argument_group('Case Arguments')
  annotation_arguments = parser.add_argument_group('Annotation Arguments')
  variant_filters = parser.add_argument_group('Variant Filters')
  execution_arguments = parser.add_argument_group('Execution arguments')
  exomiser_arguments = parser.add_argument_group('Exomiser arguments')

  # Define the location of the api_client and the ini config file
  api_arguments.add_argument('--api_client', '-a', required = True, metavar = 'string', help = 'The api_client directory')
  api_arguments.add_argument('--client_config', '-c', required = True, metavar = 'string', help = 'The ini config file for Mosaic')

  # Required arguments
  directories.add_argument('--data_directory', '-d', required = False, metavar = 'string', help = 'The path to the directory where the resources live')
  directories.add_argument('--tools_directory', '-s', required = False, metavar = 'string', help = 'The path to the directory where the tools to use live')
  case_arguments.add_argument('--non_sequenced_samples', '-ns', required = False, metavar = 'string', help = 'A comma separated list of Mosaic sample names with no sequencing data (e.g. relatives added only to connect the pedigree). These samples are ignored by the pipeline')
  case_arguments.add_argument('--ped', '-e', required = False, metavar = 'string', help = 'The pedigree file for the family. Not required for singletons')
  mosaic_arguments.add_argument('--project_id', '-p', required = True, metavar = 'string', help = 'The project id that variants will be uploaded to. With --only_use_project_variants (-pv), this can be a comma separated list of project ids, whose variants are all annotated together')

  # Annotate the variants already in the Mosaic project, instead of variants from vcf files
  input_files.add_argument('--only_use_project_variants', '-pv', required = False, action = 'store_true', help = 'Annotate the variants already in the Mosaic project and upload the annotations. No vcf files are used, and no filtering or exomiser steps are performed')

  # Input vcf files
  input_files.add_argument('--input_vcf', '-i', required = False, metavar = 'string', help = 'The input vcf file to annotate')
  input_files.add_argument('--sv_vcf', '-sv', required = False, metavar = 'string', help = 'The input SV vcf file')
  input_files.add_argument('--cnv_vcf', '-cnv', required = False, metavar = 'string', help = 'The input CNV vcf file')

  # Variant filters jsons
  variant_filters.add_argument('--variant_filters', '-f', required = False, metavar = 'string', help = 'The json file describing the variant filters to apply to each project')
  variant_filters.add_argument('--sv_filters_json', '-svf', required = False, metavar = 'string', help = 'The json describing the filters for SVs')
  variant_filters.add_argument('--exomiser_filters_json', '-x', required = False, metavar = 'string', help = 'The json describing the exomiser filters')

  # Optional pipeline arguments
  case_arguments.add_argument('--reference', '-r', required = False, metavar = 'string', help = 'The reference genome to use. Allowed values: ' + ', '.join(allowed_references))
  resource_files.add_argument('--resource_json', '-j', required = False, metavar = 'string', help = 'The json file describing the annotation resources')
  execution_arguments.add_argument('--no_vep', '-n', required = False, action = "store_false", help = "If set, do not run VEP annotation")
  execution_arguments.add_argument('--threads', '-t', required = False, metavar = 'integer', help = 'The number of threads to use')

  # Optional argument to handle HPO terms
  case_arguments.add_argument('--hpo', '-o', required = False, metavar = "string", help = "A comma separate list of hpo ids for the proband")

  # Choose which annotations to filter with
  annotation_arguments.add_argument('--gnomad_4_1', '-g41', required = False, action = "store_true", help = 'Use gnomAD 4.1 in filtering')

  # Optional mosaic arguments
  resource_files.add_argument('--mosaic_json', '-m', required = False, metavar = 'string', help = 'The json file describing the Mosaic parameters')
  resource_files.add_argument('--mosaic_sv_json', '-sm', required = False, metavar = 'string', help = 'The json file describing the Mosaic SV parameters')

  # Static toml file with file names
  resource_files.add_argument('--toml', '-to', required = True, metavar = 'string', help = 'A static toml file with file paths')

  # Flag for UDN projects as they have a slightly different naming convention
  execution_arguments.add_argument('--udn', '-u', required = False, action = 'store_true', help = 'Set for UDN projects to handle the request id in the sample name')

  # Do not check the vcf header to verify the reference genome based on chromosome length
  execution_arguments.add_argument('--ignore_vcf_ref_check', '-g', required = False, action = 'store_true', help = 'Ignore the check on the VCF reference genome')

  # Options for exomiser
  exomiser_arguments.add_argument('--exomiser_filtered_vcf', '-ef', required = False, action = 'store_true', help = 'By default, exomiser will use the full vcf, but if this flag is set, it will use the filtered vcf')

  # Use the queue in Utah
  execution_arguments.add_argument('--queue', '-q', required = False, action = 'store_true', help = 'Add queue information to the 01 script')

  # Add a prefix to the output directory
  directories.add_argument('--directory_prefix', '-dp', required = False, metavar = 'string', help = 'Add this prefix to the output directory where the scripts are created')

  # Skip the annotation step
  execution_arguments.add_argument('--skip_annotation', '-sa', required = False, action = 'store_true', help = 'If the vcf file has already been annotated, start with filtering and skip the annotation step')
  execution_arguments.add_argument('--ignore_missing_annotations', '-im', required = False, action = 'store_true', help = 'If annotations are not available in Mosaic, skip them with a warning instead of failing')
  execution_arguments.add_argument('--verbose_output', '-v', required = False, action = 'store_true', help = 'Provide a verbose output')

  return parser.parse_args()

# Check the supplied arguments
def check_arguments(args, root_path):

  # If Calypso is being run from the standard directory, the location of the data directory is
  # predictable. If the directory has not been specified on the command line, check for the
  # existence of this known directory
  if not args.data_directory: args.data_directory = '/'.join(root_path.split('/')[0:-1]) + '/data/'
  if not args.tools_directory: args.tools_directory = '/'.join(root_path.split('/')[0:-1]) + '/tools/'

  # Ensure the data path ends with a "/", then add the reference directory and check that the
  # directory exists
  if args.data_directory[-1] != '/': args.data_directory += '/'
  if not os.path.isdir(args.data_directory): fail('ERROR: The data directory does not exist (' + str(args.data_directory) + ')')

  # Check that the tools directory exists and add to the path so scripts from here can be used
  if args.tools_directory[-1] != '/': args.tools_directory += '/'
  if not os.path.exists(args.tools_directory): fail('ERROR: The tools directory does not exist (' + str(args.tools_directory) + ')')

  # Check that the api_client directory exists
  if args.api_client[-1] != '/': args.api_client += '/'
  if not os.path.exists(args.api_client): fail('ERROR: The api client directory does not exist (' + str(args.api_client) + ')')

  # Parse the project ids. Multiple (comma separated) project ids are only allowed when only annotating the project
  # variants. args.project_id is set to the first project id
  args.project_ids = []
  for project_id in str(args.project_id).split(','):
    project_id = project_id.strip()
    if not project_id:
      continue
    if not project_id.isdigit():
      fail('The project id (' + str(project_id) + ') must be an integer')
    if project_id not in args.project_ids:
      args.project_ids.append(project_id)
  if not args.project_ids:
    fail('No project id was supplied')
  if len(args.project_ids) > 1 and not args.only_use_project_variants:
    fail('Multiple project ids can only be supplied with --only_use_project_variants (-pv)')
  args.project_id = args.project_ids[0]

  # When only the project variants are annotated, the variants come from Mosaic, so input vcfs cannot be supplied. Options
  # that only apply to samples, filtering, or exomiser are ignored
  if args.only_use_project_variants:
    vcf_arguments = [name for name, value in [('--input_vcf', args.input_vcf), ('--sv_vcf', args.sv_vcf), ('--cnv_vcf', args.cnv_vcf)] if value]
    if vcf_arguments:
      fail('--only_use_project_variants (-pv) annotates the variants in the Mosaic project, so cannot be used with: ' + ', '.join(vcf_arguments))
    ignored_arguments = [name for name, value in [('--ped', args.ped), ('--hpo', args.hpo), ('--non_sequenced_samples', args.non_sequenced_samples), ('--variant_filters', args.variant_filters), ('--sv_filters_json', args.sv_filters_json), ('--exomiser_filters_json', args.exomiser_filters_json), ('--exomiser_filtered_vcf', args.exomiser_filtered_vcf), ('--gnomad_4_1', args.gnomad_4_1), ('--skip_annotation', args.skip_annotation), ('--udn', args.udn), ('--ignore_vcf_ref_check', args.ignore_vcf_ref_check)] if value]
    if ignored_arguments:
      warning('The following arguments are not used with --only_use_project_variants (-pv) and will be ignored: ' + ', '.join(ignored_arguments))

# Create a directory where all Calypso associated files will be stored
def set_working_directory(version, prefix):
  global working_directory

  working_directory = os.getcwd() + '/'
  if prefix:
    working_directory += str(prefix) + '_'
  working_directory += 'calypso_r' + str(version) + '/'

  # If the directory doesn't exist, create it
  if not os.path.exists(working_directory):
    os.makedirs(working_directory)







######
###### Following are routines for reading the resources json
######

# Check the supplied arguments
def check_resources(reference, data_directory, tools_directory, filename):
  resource_info = {}
  resource_info['path'] = data_directory + str(reference) + '/'

  # Store the directory where tools reside if defined
  if tools_directory:
    resource_info['toolsPath'] = str(tools_directory) if tools_directory.endswith('/') else str(tools_directory) + str('/')
  else:
    resource_info['toolsPath'] = False

  if not exists(filename):
    fail('The resource file "' + filename + '" does not exist')
  resource_info['json'] = filename

  # Return the info on resources
  return resource_info

# Define all of the tools to be used in Calypso, check they exist and output their versions
def calypso_tools(resource_info, verbose):

  # Define the tools. If no path to the tools is provided, assume the tools are available in the system and don't need a path.
  # The preference is to use the parh to the Calypso tools directory
  resource_info['tools'] = {}
  if resource_info['toolsPath']:
    resource_info['tools']['bcftools'] = str(resource_info['toolsPath']) + 'bcftools/bcftools'
    resource_info['tools']['vcfanno'] = str(resource_info['toolsPath']) + 'vcfanno'
    resource_info['tools']['slivar'] = str(resource_info['toolsPath']) + 'slivar'
    resource_info['tools']['vep'] = str(resource_info['toolsPath']) + 'ensembl-vep/vep'
  else:
    resource_info['tools']['bcftools'] = 'bcftools'
    resource_info['tools']['vcfanno'] = 'vcfanno'
    resource_info['tools']['slivar'] = 'slivar'
    resource_info['tools']['vep'] = 'vep'
  if verbose:
    print('Using the following tools:')

  # Bcftools
  bcftoolsVersion = os.popen(resource_info['tools']['bcftools'] +  ' -v').readlines()[0].rstrip()
  if verbose:
    print('    ', bcftoolsVersion, sep = '')

  # vcfanno
  proc = Popen(resource_info['tools']['vcfanno'], stdout=subprocess.PIPE, stderr=subprocess.PIPE)
  if verbose:
    print('    ', proc.stderr.readlines()[2].decode().rstrip(), sep = '')

  # slivar
  proc = Popen(resource_info['tools']['slivar'], stdout=subprocess.PIPE, stderr=subprocess.PIPE)
  if verbose:
    print('    ', proc.stderr.readlines()[0].decode().rstrip()[2:], sep = '')

  # vep. Running vep writes warnings to stderr (e.g. if tabix is not in the PATH, or Perl warnings) that are not relevant
  # to getting the version, so stderr is discarded
  vepInfo = subprocess.run(resource_info['tools']['vep'], stdout = subprocess.PIPE, stderr = subprocess.DEVNULL, universal_newlines = True).stdout.splitlines()
  if verbose:
    print('    vep versions:')
    for i in range(5, 9, 1): print('    ', vepInfo[i].rstrip(), sep = '')

  # Return the updated resource_info
  return resource_info









######
###### Following are routines for parsing the mosaic json
######

# Check that all Mosaic resources are defined in the resources json
def check_mosaic_resources(mosaic_info, resource_info):
  failed_resources = []
  for resource in mosaic_info['resources']:
    if resource not in resource_info['resources'].keys():
      failed_resources.append(resource)

  # Return the list of failed resources
  return failed_resources

















######
###### Following are routines for setting up annotations in the Mosaic project, shared by all modes
######

# Read the Mosaic resources json, which defines the annotations to upload to Mosaic
def read_mosaic_info(args, reference, resource_info):
  if not args.mosaic_json:
    args.mosaic_json = args.data_directory + 'resources_mosaic_' + reference + '.json'
  if args.verbose_output:
    print('Using Mosaic resources file: ', args.mosaic_json, sep = '')
  mosaic_info = read_resources.read_mosaic_json(args.mosaic_json, reference)

  # Check that the Mosaic resource file does not include resources that are not defined in the resources json
  check_mosaic_resources(mosaic_info, resource_info)

  return mosaic_info

# Get the annotations already in the project and those available for import, and check that the public annotations
# in the Mosaic resources file are available. Missing annotations are recorded by resource so they can be skipped
def check_annotations(args, project, mosaic_info):

  # Get all the project annotations already in the Mosaic project
  project_annotations = get_project_annotations(project)

  # Get all available public annotations
  public_annotations = {}
  for annotation in project.get_variant_annotations_to_import():
    public_annotations[annotation['uid']] = {'name': annotation['name'], 'id': annotation['id'], 'type': annotation['value_type']}

  # Calypso no longer creates private annotations. Resources in the Mosaic resources file with the annotation_type
  # "private" are skipped
  private_resources = [resource for resource in mosaic_info['resources'] if mosaic_info['resources'][resource]['annotation_type'] == 'private' and resource != 'variant_quality']
  if private_resources:
    warning('Private annotations are no longer created, so the following resources will be skipped: ' + ', '.join(private_resources))

  # Loop over all of the public annotations defined in the Mosaic resources json file and check that they exist
  # in Mosaic and can be imported
  missing_uids = {}
  for resource in mosaic_info['resources']:
    if mosaic_info['resources'][resource]['annotation_type'] == 'public':

      # Loop over all the annotations required for this resource
      for annotation in mosaic_info['resources'][resource]['annotations']:
        uid = mosaic_info['resources'][resource]['annotations'][annotation]['uid']

        # If the annotation uid is not in the publicAnnotations dictionary, then this annotation does not exist for
        # import. Fail and indicate that the resource file may contain errors
        if uid not in public_annotations:
          missing_annotation(args, 'Annotation with uid ' + str(uid) + ', for resource ' + str(resource) + ', is not available for import. Check that the uid in the Mosaic resources file is correct')
          missing_uids.setdefault(resource, []).append(uid)

  return project_annotations, public_annotations, private_resources, missing_uids

# Get all the annotations already in a Mosaic project
def get_project_annotations(project):
  project_annotations = {}
  for annotation in project.get_variant_annotations():
    project_annotations[annotation['uid']] = {'id': annotation['id'], 'name': annotation['name'], 'type': annotation['value_type']}

  return project_annotations

# Remove unwanted annotations from the project and import the public annotations defined in the Mosaic resources
# file. project_annotations is updated with the imported annotations
def import_project_annotations(project, mosaic_info, missing_uids, project_annotations, public_annotations):
  if 'remove' in mosaic_info:

    # Loop over the annotations to remove, get the annotation id, and remove them from the project
    for uid in mosaic_info['remove']:
      if uid in project_annotations:
        project.delete_variant_annotation(project_annotations[uid]['id'])

  # Loop over all of the resources in the Mosaic resources file and get all of the annotation uids to import.
  # Only public attributes can be imported
  for resource in mosaic_info['resources']:
    if mosaic_info['resources'][resource]['annotation_type'] == 'public':

      # Loop over all the annotations required for this resource
      for annotation in mosaic_info['resources'][resource]['annotations']:
        uid = mosaic_info['resources'][resource]['annotations'][annotation]['uid']

        # Check if the annotation is already in the target project. If not, import the annotation and update the
        # projectAnnotations dictionary. Skip annotations that are not available
        if uid in missing_uids.get(resource, []):
          continue
        if uid not in project_annotations:
          project.post_import_annotation(public_annotations[uid]['id'])
          project_annotations[uid] = {'id': public_annotations[uid]['id'], 'name': public_annotations[uid]['name'], 'type': public_annotations[uid]['type']}

  # Import any annotations specified in the resource file
  if 'import_annotations' in mosaic_info:
    for uid in mosaic_info['import_annotations']:
      if uid not in project_annotations:
        if uid not in public_annotations:
          print('WARNING: resource file requests annotation with uid ', uid, ' be imported, but this is not a public attribut and so is not imported', sep = '')
        else:
          project.post_import_annotation(public_annotations[uid]['id'])
          project_annotations[uid] = {'id': public_annotations[uid]['id'], 'name': public_annotations[uid]['name'], 'type': public_annotations[uid]['type']}

# Set the projects default annotations. The default annotations are what a new user will see in the table by default
# and all users will have the option to reset the annotations table to show only the default annotations
def set_default_annotations(project, mosaic_info, project_annotations, public_annotations):
  default_annotation_ids = []

  # Get the ids of all the default annotations
  for annotation in mosaic_info['defaultAnnotations']:
    if annotation in project_annotations:
      default_annotation_ids.append(project_annotations[annotation]['id'])
    elif annotation in public_annotations:
      project.post_import_annotation(public_annotations[annotation]['id'])
      project_annotations[annotation] = {'id': public_annotations[annotation]['id'], 'name': public_annotations[annotation]['name'], 'type': public_annotations[annotation]['type']}
      default_annotation_ids.append(public_annotations[annotation]['id'])

    # Otherwise, the annotation is not available (e.g. it was a private annotation, which are no longer created)
    else:
      warning('Default annotation ' + str(annotation) + ' is not available in the project and will not be set as a default')

  # Set the default annotations in the Mosaic project. This requires the annotation version ids, not the
  # annotation ids. Use the latest version. If latest isn't set, use default
  annotation_version_ids = []
  for annotation in project.get_variant_annotations():
    if annotation['id'] in default_annotation_ids:
      latest_annotation_version_id = annotation['latest_annotation_version_id']
      if not latest_annotation_version_id:
        for annotation_version in annotation['annotation_versions']:
          if annotation_version['version'] == 'default':
            annotation_version_ids.append(annotation_version['id'])
      else:
        annotation_version_ids.append(latest_annotation_version_id)
  project.put_project_settings(selected_variant_annotation_version_ids = annotation_version_ids)

# Get the id of the project that public annotations are uploaded to
def get_annotation_project_id(api_store, reference):
  key = 'annotations_' + str(reference).lower()
  try:
    return api_store.get('Project ids', key)
  except:
    fail('Config file does not contain the project id of project "' + key + '"')

# Write the commands to generate a tsv for each resource in the Mosaic resources file. The tsvs are generated from the
# vcf in $FILTEREDVCF. If variant_quality_sample is set, the variant quality tsv is generated for this sample. Returns the
# list of tsv files to be uploaded
def write_annotation_tsv_commands(tsv_file, mosaic_info, missing_uids, private_resources, reference, resource_info, variant_quality_sample):
  tsv_files = []
  for resource in mosaic_info['resources']:

    # The HGVS annotations require additional processing to identify the codes corresponding to the MANE transcript
    # and strip the transcript information from the annotation
    if resource == 'HGVS':

      # The HGVS tsv requires all of its annotations, so it is skipped if any are missing
      if resource in missing_uids:
        warning('Skipping resource HGVS as annotations are missing')
      else:
        generate_hgvs_tsv(tsv_file, reference)
        tsv_files.append('hgvs.tsv')

    # Extract the Variant Quality values for the semi-public variant_quality annotation
    elif resource == 'variant_quality':
      if variant_quality_sample:
        generate_variant_quality_tsv(tsv_file, 'variant_quality', variant_quality_sample)
        tsv_files.append('variant_quality.tsv')

    # Private annotations are no longer created, so these resources are skipped
    elif resource in private_resources:
      pass

    # Annotations to ignore
    elif resource == 'GQ':
      pass

    # Remaining resources. Missing annotations are excluded from the tsv, and if all are missing, the resource is skipped
    else:
      skip_uids = missing_uids.get(resource, [])
      if len(skip_uids) == len(mosaic_info['resources'][resource]['annotations']):
        warning('Skipping resource ' + str(resource) + ' as all of its annotations are missing')
      else:
        tsv_files.append(generate_annotation_tsv(tsv_file, resource, reference, skip_uids))

  # The structured MANE protein effects (transcript, residue, amino acids) used to find variants with the same protein
  # change (Mosaic #7263). GRCh38 only, as MANE is GRCh38 only. The tsv is not added to tsv_files: it is not an
  # annotation upload, and it will be uploaded once Mosaic's protein effects upload endpoint exists
  if reference == 'GRCh38':
    generate_protein_effects_tsv(tsv_file, resource_info['toolsPath'])

  return tsv_files

# Write the commands to upload the annotation tsvs. Semi-public annotations (variant quality) are posted to the case
# project, all others are posted to the annotation project. The tsv generators do not write a tsv if there are no
# annotations, so each tsv is only uploaded if it exists. The script must define $API_CLIENT, $CONFIG and $WORKINGPATH
def write_annotation_upload_commands(upload_file, tsv_files, annotation_project_id, project_id):
  print(file = upload_file)
  print('UPLOAD_SCRIPT=$API_CLIENT/variant_annotations/upload_annotations.py', sep = '', file = upload_file)
  for tsv in tsv_files:
    upload_project_id = project_id if tsv == 'variant_quality.tsv' else annotation_project_id
    print(file = upload_file)
    print('# Upload ', tsv, ' annotations', sep = '', file = upload_file)
    print('TSV=$WORKINGPATH/', tsv, sep = '', file = upload_file)
    write_upload_if_exists(upload_file, '$TSV', upload_project_id, tsv)

# Write the command to upload a tsv to Mosaic if the tsv exists, otherwise report that it was skipped. The script must
# define $UPLOAD_SCRIPT, $API_CLIENT and $CONFIG
def write_upload_if_exists(script, tsv, project_id, description):
  print('if [[ -f ', tsv, ' ]]; then', sep = '', file = script)
  print('  python3 $UPLOAD_SCRIPT -a $API_CLIENT -c $CONFIG -p ', project_id, ' -t ', tsv, sep = '', file = script)
  print('else', file = script)
  print('  echo "No ', description, ' annotations to upload"', sep = '', file = script)
  print('fi', file = script)









######
###### Following are routines for building files to be used in the data processing steps
######

# Build the toml file defining all the annotations that vcfanno should use
def buildToml(working_directory, resource_info):

  # Create a toml file
  toml_filename = 'calypso_annotations.toml'
  toml = str(working_directory) + str(toml_filename)
  try:
    toml_file = open(toml, 'w')
  except:
    fail('There was a problem opening a file (calypso_annotations.toml) to write to')

  # Get the path to the data
  datapath = resource_info['path']

  # Add each required resource to the toml file
  for resource in resource_info['resources']:
    if resource_info['resources'][resource]['toml']:
      print('[[annotation]]', file = toml_file)
      print('file="', str(datapath), str(resource_info['resources'][resource]['file']), '"', sep = '', file = toml_file)

      # Some of the annotations include "fields", "columns", and "names". Include these in the toml if they exist
      if 'fields' in resource_info['resources'][resource]:
        text, no_values = toml_info(resource_info, resource, 'fields')
        print(text, file = toml_file)
      if 'columns' in resource_info['resources'][resource]:
        text, no_values = toml_info(resource_info, resource, 'columns')
        print(text, file = toml_file)
      if 'names' in resource_info['resources'][resource]:
        text, no_values = toml_info(resource_info, resource, 'names')
        print(text, file = toml_file)

      # Write out the ops
      ops = 'ops=["'
      no_ops = len(resource_info['resources'][resource]['ops'])
      for i in range(0, no_ops - 1):
        ops += str(resource_info['resources'][resource]['ops'][i]) + '", "'
      ops += str(resource_info['resources'][resource]['ops'][-1]) + '"]'
      print(ops, file = toml_file)
      print(file = toml_file)

      # If there is post annotation information to include in the toml, include it
      if 'post_annotation' in resource_info['resources'][resource]:
        post = resource_info['resources'][resource]['post_annotation']
        print('[[postannotation]]', file = toml_file)
        if 'name' in post:
          print('name="', post['name'], '"', sep = '', file = toml_file)
        if 'fields' in post:
          fieldString = 'fields=["'
          for i in range(0, len(post['fields']) - 1):
            fieldString += str(post['fields'][i]) + '", "'
          fieldString += str(post['fields'][-1]) + '"]'
          print(fieldString, file = toml_file)
        if 'op' in post:
          print('op="', post['op'], '"', sep = '', file = toml_file)
        if 'type' in post:
          print('type="', post['type'], '"', sep = '', file = toml_file)
        print(file = toml_file)

  # Close the toml file
  toml_file.close()

  return toml_filename

# Include information in the toml file
def toml_info(resource_info, resource, infoType):
  no_values = len(resource_info['resources'][resource][infoType])

  # Define the fields to use
  text = infoType + '=['
  for index, value in enumerate(resource_info['resources'][resource][infoType]):
    if infoType == 'columns':
      text += str(value)
    else:
      text += '"' + str(value) + '"'
    if (index + 1) < no_values:
      text += ', '
  text += ']'

  return text, no_values

# Generate a lua file with required functions
def generate_lua_file(working_directory):

  # Create script file for running exomiser
  script_base = 'calypso_vcfanno_lua.lua'
  script_name = str(working_directory) + str(script_base)
  script = open(script_name, 'w')
  print('function hemi(nonpar, xy)', file = script)
  print('  if (xy)', file = script)
  print('  then', file = script)
  print('    if (nonpar == true)', file = script)
  print('    then', file = script)
  print('      return string.format("%d", xy[1])', file = script)
  print('    end', file = script)
  print('  end', file = script)
  print('end', file = script)

  # Close the exomiser script file
  script.close()

  # Return the name of the lua file
  return script_base

# Every project generates the same set of scripts, so if they are submitted to a queue (e.g. slurm, which uses the
# script name as the job name), jobs from different projects can't be distinguished. Add an identifier, unique to the
# project(s), after the numerical prefix of each script name. Multiple projects are named by all of their ids, unless there
# are too many, in which case the lowest id, the number of additional projects, and a hash of all the ids are used. The ids
# are sorted, so the same projects always give the same identifier, whatever order they were supplied in
def set_script_identifier(project_ids):
  global script_identifier
  if not isinstance(project_ids, list):
    project_ids = [project_ids]
  project_ids = sorted(set(str(x) for x in project_ids), key = int)
  if len(project_ids) <= MAX_PROJECT_IDS_IN_NAME:
    script_identifier = 'p' + '_'.join(project_ids)
  else:
    ids_hash = hashlib.sha1(','.join(project_ids).encode()).hexdigest()[:8]
    script_identifier = 'p' + project_ids[0] + '_plus' + str(len(project_ids) - 1) + '_' + ids_hash

# Build the name of a pipeline script. The numerical prefix gives the order in which the scripts are to be run
def script_filename(number, name):
  return str(number).zfill(2) + '_' + str(script_identifier) + '_' + str(name) + '.sh'

# Open a file to write a pipeline script to. The scripts are numbered in the order they are to be run
def open_script(working_directory, number, name):
  script_name = script_filename(number, name)
  filename = working_directory + script_name
  try:
    script = open(filename, 'w')
  except:
    fail('There was a problem opening a file (' + str(script_name) + ') to write to')

  # Return the file
  return filename, script

# Write all the resource file information to the bash file for the script to use. If write_header is False, the queue
# information and shell options are not written (e.g. as they have already been written to the script)
def bash_resources(use_queue, resource_info, working_directory, bash_file, vcf, chr_format, ped, lua_filename, toml_filename, write_header = True):

  # Add the queue information if requested
  if write_header:
    if use_queue:
      queue_header(bash_file, '72:00:00', 4)

    # Initial information
    print('set -eou pipefail', file = bash_file)
    print(file = bash_file)

  # Define the tools to use
  print('# Define the tools to use while executing the Calypso pipeline', file = bash_file)
  print('DATAPATH=', resource_info['path'], sep = '', file = bash_file)
  if resource_info['toolsPath']:
    print('TOOLPATH=', resource_info['toolsPath'], sep = '', file = bash_file)
    print('BCFTOOLS=$TOOLPATH/bcftools/bcftools', sep = '', file = bash_file)
    print('export BCFTOOLS_PLUGINS=$TOOLPATH/bcftools/plugins', file = bash_file)
    print('VEP=$TOOLPATH/ensembl-vep/vep', sep = '', file = bash_file)
    print('SLIVAR=$TOOLPATH/slivar', sep = '', file = bash_file)
    print('VCFANNO=$TOOLPATH/vcfanno', sep = '', file = bash_file)
  else:
    print('BCFTOOLS=bcftools', file = bash_file)
    print('VEP=vep', file = bash_file)
    print('SLIVAR=slivar', file = bash_file)
    print('VCFANNO=vcfanno', file = bash_file)
  print(file = bash_file)

  # Define the names of the input and output files
  print('# Following are the input VCF and output files created by the pipeline', file = bash_file)
  print('VCF=', vcf, sep = '', file = bash_file)
  print(file = bash_file)

  # Generate the names of the intermediate and final vcf files
  vcf_base = os.path.abspath(vcf).split('/')[-1].replace('.vcf.gz', '')
  annotated_vcf = str(vcf_base) + '_annotated.vcf.gz'
  filtered_vcf = str(vcf_base) + '_calypso_filtered.vcf.gz'
  print('FILEPATH=', working_directory, sep = '', file = bash_file)
  print('ANNOTATEDVCF=$FILEPATH/' + str(annotated_vcf), sep = '', file = bash_file)
  print('FILTEREDVCF=$FILEPATH/' + str(filtered_vcf), sep = '', file = bash_file)
  print('STDOUT=calypso_annotation_pipeline.stdout', file = bash_file)
  print('STDERR=calypso_annotation_pipeline.stderr', file = bash_file)

  # Write the ped file, if necessary
  print('PED=', ped, sep = '', file = bash_file)
  print(file = bash_file)

  # Define the required resources
  print('# Following is a list of required resources', file = bash_file)
  try:
    print('REF=$DATAPATH/', resource_info['resources']['fasta']['file'], sep = '', file = bash_file)
  except:
    fail('The resources json does not define a reference fasta file')
  try:
    print('GFF=$DATAPATH/', resource_info['resources']['gff']['file'], sep = '', file = bash_file)
  except:
    fail('The resources json does not define a gff file')
  print('TOML=$FILEPATH/', toml_filename, sep = '', file = bash_file)
  print('LUA=$FILEPATH/', lua_filename, sep = '', file = bash_file)

  # If the chr map is required, include the path to it. The chromosome format is different depending on whether this is a GRCh37
  # or GRCh38 reference. GRCh37 needs to use the '1' format, but GRCh38 uses 'chr1'. chr_format is False if in the '1' format
  if resource_info['reference'] == 'GRCh37':
    print('CHR_NOCHR_MAP=$DATAPATH/chr_nochr_map.txt', sep = '', file = bash_file)
    print('NOCHR_CHR_MAP=$DATAPATH/nochr_chr_map.txt', sep = '', file = bash_file)
  elif resource_info['reference'] == 'GRCh38':
    print('CHR_NOCHR_MAP=$DATAPATH/chr_nochr_map.txt', sep = '', file = bash_file)
    print('NOCHR_CHR_MAP=$DATAPATH/nochr_chr_map.txt', sep = '', file = bash_file)

  # The slivar js file is based on the family structure. Check that a file exists for the current family
  js_file = 'slivar-functions.js'
  print('JS=$DATAPATH/slivar/', js_file, sep = '', file = bash_file)
  print(file = bash_file)

  # Return the name of the filtered vcf file
  return annotated_vcf, filtered_vcf

# Annotate the vcf file using bcftools, vcfanno, and VEP. If sites_only is set, the vcf has no genotypes (e.g. it was built
# from the variants in a Mosaic project), so the vcf is not subset to samples, and is not normalized, so that the annotated
# variants match the input variants exactly. The genotype based FORMAT/VAF and HWE tags are not added. If include_y_mt is
# set, variants on the Y and mitochondrial chromosomes are annotated, otherwise only the autosomes and X are annotated
def annotate_vcf(resource_info, bash_file, chr_format, threads, samples, sites_only = False, include_y_mt = False):

  # Generate a comma separated list of samples to extract from the vcf file
  sample_list = ''
  for sample in samples:
    if samples[sample]['vcf_sample_name']:
      sample_list += samples[sample]['vcf_sample_name'] + ','
  sample_list = sample_list.rstrip(',')
  sample_selection = '' if sites_only else '-a -c 1 -s "' + sample_list + '" '

  # Generate the list of annotations to be output from VEP. On GRCh38, the fields needed for the MANE protein effects tsv
  # are appended after the resource json's own fields, so the positions of existing CSQ fields don't change
  vep_fields = list(resource_info['resources']['vep']['fields'])
  vep_options = list(resource_info['resources']['vep'].get('options', []))
  if resource_info['reference'] == 'GRCh38':
    vep_fields += [field for field in PROTEIN_EFFECT_VEP_FIELDS if field not in vep_fields]
    vep_options += [option for option in PROTEIN_EFFECT_VEP_OPTIONS if option not in vep_options]
  annotation_string = ','.join(vep_fields)

  # Print out status messages
  print('# Normalize, subset, and annotate original VCF', file = bash_file)
  print('echo -n "Subsetting, normalizing, and annotating input VCF..."', file = bash_file)

  # Include additional resources for VEP
  if 'export' in resource_info['resources']['vep']:
    for newPath in resource_info['resources']['vep']['export']: print(newPath, file = bash_file)

################
################
################ Limiting to autosome and X was included due to errors, but Y and MT need to be included. Y and MT are
################ included (include_y_mt) when annotating the variants in a Mosaic project
################
################
  # Start the script by extracting the required samples from the vcf, and limiting to the autosome and X chromosomes, plus
  # Y and MT if requested. Ensure the correct format is used for the chromosomes. chr_format is False if in the '1' format
  chrom_names = [str(x) for x in range(1, 23)] + ['X']
  if include_y_mt:
    chrom_names += ['Y', 'M' if chr_format else 'MT']
  chroms = ','.join(('chr' + x if chr_format else x) for x in chrom_names)

  # The chromosome format used for annotation is "1" for GRCh37 and "chr1" for GRCh38, so rename if necessary
  if resource_info['reference'] == 'GRCh37':
    rename = ' --rename-chrs $CHR_NOCHR_MAP' if chr_format else ''
  elif resource_info['reference'] == 'GRCh38':
    rename = ' --rename-chrs $NOCHR_CHR_MAP' if not chr_format else ''
  print('$BCFTOOLS view ', sample_selection, '--threads ', threads, ' -r "', chroms, '" $VCF 2>> $STDERR \\', sep = '', file = bash_file)
  print('  | $BCFTOOLS annotate -x INFO --threads ', threads, rename, ' 2>> $STDERR \\', sep = '', file = bash_file)

  # Normalize and decompose the vcf, then extract the variants present in the required samples
  if not sites_only:
    print('  | $BCFTOOLS norm -m - -w 10000 -f $REF --threads ', threads, ' 2> $STDERR \\', sep = '', file = bash_file)
    print('  | $BCFTOOLS view -a -c 1 --threads ', threads, ' -s "', sample_list, '" 2>> $STDERR \\', sep = '', file = bash_file)

  # Annotate the vcf file using both bcftools csq and vcfanno
  # A sites only vcf has no genotypes, so bcftools csq is told to ignore samples and annotate all variants
  csq_samples = '-s - ' if sites_only else ''
  print('  | $BCFTOOLS csq -f $REF --ncsq 40 -l ', csq_samples, '-g $GFF --threads ', threads, ' 2>> $STDERR \\', sep = '', file = bash_file)
  print('  | $VCFANNO -lua $LUA -p ', threads, ' $TOML /dev/stdin 2>> $STDERR \\', sep = '', file = bash_file)

  # Annotate with VEP unless it is to be ignored
  if not resource_info['resources']['vep']['ignore']:
    print('  | $VEP \\', file = bash_file)
    print('    --assembly ', resource_info['reference'], ' \\', sep = '', file = bash_file)
    print('    --fasta $REF \\', file = bash_file)
    print('    --cache \\', file = bash_file)
    print('    --dir_cache ', resource_info['resources']['vep']['cache'], ' \\', sep = '', file = bash_file)
    print('    --dir_plugins ', resource_info['resources']['vep']['plugins'], ' \\', sep = '', file = bash_file)
    print('    --offline \\', file = bash_file)
    print('    --vcf \\', file = bash_file)
    print('    --force \\', file = bash_file)
    print('    --check_existing \\', file = bash_file)
    print('    --quiet \\', file = bash_file)
    print('    --fork 40 \\', file = bash_file)
    print('    --format vcf \\', file = bash_file)
    print('    --force_overwrite \\', file = bash_file)

    # Add additional options defined in the resource json, plus those needed for the protein effects on GRCh38
    for vep_option in vep_options:
      print('    ', vep_option, ' \\', sep = '', file = bash_file)

    # Include all plugins
    if 'active_plugins' in resource_info['resources']['vep']:
      for plugin in resource_info['resources']['vep']['active_plugins']:
        if 'files' in resource_info['resources']['vep']['active_plugins'][plugin]:
          print('    --plugin ', plugin, ',', resource_info['resources']['vep']['active_plugins'][plugin]['files'], ' \\', sep = '', file = bash_file)
        else:
          print('    --plugin ', plugin, ' \\', sep = '', file = bash_file)
    print('    --fields "', annotation_string, '" \\', sep = '', file = bash_file)
    print('    --no_stats \\', file = bash_file)
    print('    --output_file STDOUT \\', file = bash_file)
    print('    2>> $STDERR \\', file = bash_file)

  # Add VAF to the FORMAT and HWE to the info field
  if not sites_only:
    print('  | $BCFTOOLS +fill-tags - -- -t FORMAT/VAF,HWE \\', file = bash_file)

  # Output the final vcf file. If the original file had the '1' format (not 'chr1') for chromosomes,
  # ensure the final vcf file is in this format
  if resource_info['reference'] == 'GRCh37':
    if chr_format:
      print('  | $BCFTOOLS annotate -O z -o $ANNOTATEDVCF --threads ' , threads, ' --rename-chrs $NOCHR_CHR_MAP - \\', sep = '', file = bash_file)
    else:
      print('  | $BCFTOOLS view -O z -o $ANNOTATEDVCF --threads ', threads, ' - \\', sep = '', file = bash_file)
  elif resource_info['reference'] == 'GRCh38':
    if not chr_format:
      print('  | $BCFTOOLS annotate -O z -o $ANNOTATEDVCF --rename-chrs $CHR_NOCHR_MAP --threads ', threads, ' - \\', sep = '', file = bash_file)
    else:
      print('  | $BCFTOOLS view -O z -o $ANNOTATEDVCF --threads ', threads, ' - \\', sep = '', file = bash_file)
  else:
    fail('Unknown reference: ' + str(resource_info['reference']))
  print('  >> $STDOUT 2>> $STDERR', file = bash_file)
  print('echo "complete"', file = bash_file)
  print(file = bash_file)

# Filter the final vcf file to only include variants present in the proband, and based on some
# basic annotations
def filter_vcf(args, bash_file, samples, proband, resource_info, threads):

  # Create a file containing the name of the proband for use in the filter. Note that there can be multiple probands, e.g.
  # if the family is two affected siblings
  print('# Create file containing the proband(s) only', file = bash_file)
  print('echo -n "Creating proband(s) file..."', file = bash_file)
  print('touch proband.txt', file = bash_file)
  print('echo ', samples[proband]['vcf_sample_name'], ' >> proband.txt', sep = '', file = bash_file)
  print('echo "complete"', file = bash_file)
  print(file = bash_file)

  # Filter the VCF file to generate variants to pass to Mosaic. This is a relatively permissive filter
  # to allow researchers to search variants. Annotate these variants with additional information with VEP
  #   1. Have PASS in the FILTER field
  #   2. Do not have * as the ALT allele
  #   3. Have a popmax AF < 0.01
  #   4. The proband has a genotype containing the alt allele
  print('# Filter the VCF file to generate variants to pass to Mosaic', file = bash_file)
  print('echo -n "Filtering final VCF file..."', file = bash_file)
  print('$BCFTOOLS view --threads ', threads, ' \\', sep = '', file = bash_file)
  print('  -i \'GT[@proband.txt]="alt" & GT[@proband.txt]!="mis"\' \\', file = bash_file)
  print('  $ANNOTATEDVCF \\', file = bash_file)
  print('  2>> $STDERR \\', file = bash_file)
  print('  | $SLIVAR expr --vcf - \\', file = bash_file)
  print('  -p $PED \\', file = bash_file)
  print('  --js $JS \\', file = bash_file)

  # The filter should return all variants that are not in, or have popmax AF < 0.01 in gnomAD. The versions depend on the reference
  if str(resource_info['reference']) == 'GRCh37':
    print('  --info \'( ( (!("ge2_1_1_AF_popmax" in INFO) || ("ge2_1_1_AF_popmax" in INFO && INFO.ge2_1_1_AF_popmax < 0.01)) && ', file = bash_file)
    print('            (  !("gg2_1_1_AF_popmax" in INFO) || ("gg2_1_1_AF_popmax" in INFO && INFO.gg2_1_1_AF_popmax < 0.01)) ) ||', file = bash_file)
  elif str(resource_info['reference']) == 'GRCh38':
    print('  --info \'( ( (!("ge4_0_0_AF" in INFO) || ("ge4_0_0_AF" in INFO && INFO.ge4_0_0_AF < 0.01)) && ', file = bash_file)
    if args.gnomad_4_1:
      print('            (  !("gg4_1_AF" in INFO) || ("gg4_1_AF" in INFO && INFO.gg4_1_AF < 0.01)) ) ||', file = bash_file)
    else:
      print('            (  !("gg4_0_0_AF" in INFO) || ("gg4_0_0_AF" in INFO && INFO.gg4_0_0_AF < 0.01)) ) ||', file = bash_file)

  # ...or that the variant is present in ClinVar...
  print('  ("CLNSIG" in INFO) ||', file = bash_file)

  # ...or that the CADD_Phred score is over 15...
  print('  ("CADD_Phred" in INFO && INFO.CADD_Phred > 15) ||', file = bash_file)

  # ...or that the REVEL, MutScores, or AlphaMissense are over 0.1...
  print('  ("REVEL" in INFO && INFO.REVEL > 0.1) ||', file = bash_file)
  print('  ("MutScore" in INFO && INFO.MutScore > 0.1) ||', file = bash_file)
  print('  ("AM_SC" in INFO && INFO.AM_SC > 0.1) ||', file = bash_file)

  # ...or that the variant has a spliceAI score > 0.1 for any of the acceptor / donor sites.
  print('  ("SpliceAI_DS_AG" in INFO && INFO.SpliceAI_DS_AG > 0.1) ||', file = bash_file)
  print('  ("SpliceAI_DS_AL" in INFO && INFO.SpliceAI_DS_AL > 0.1) ||', file = bash_file)
  print('  ("SpliceAI_DS_DG" in INFO && INFO.SpliceAI_DS_DG > 0.1) ||', file = bash_file)
  print('  ("SpliceAI_DS_DL" in INFO && INFO.SpliceAI_DS_DL > 0.1) ) &&', file = bash_file)

  # ...and that the variant does not have "*" as the alt allele
  print('  variant.FILTER == "PASS" && variant.ALT[0] != "*"\' \\', file = bash_file)

  # Then tag variants based on their quality
  print('  --sample-expr \"het_low_qual:sample.het && ', file = bash_file)
  print('    ((sample.GQ >= 8 && sample.GQ < 20 && sample.AB >= 0.1 && sample.AB <= 0.9) || ', file = bash_file)
  print('    (sample.GQ >= 20 && sample.AB >= 0.1 && sample.AB < 0.2) || ', file = bash_file)
  print('    (sample.GQ >= 20 && sample.AB > 0.8 && sample.AB <= 0.9))\" \\', file = bash_file)
  print('  --sample-expr \"het_hi_qual:sample.het && sample.GQ >= 20 && sample.AB >= 0.2 && sample.AB <= 0.8\" \\', file = bash_file)
  print('  --sample-expr \"hom_low_qual:sample.hom_alt && ', file = bash_file)
  print('    ((sample.GQ >= 8 && sample.GQ < 20 && sample.AB >= 0.7) || ', file = bash_file)
  print('    (sample.GQ >= 20 && sample.AB >= 0.7 && sample.AB < 0.8))\" \\', file = bash_file)
  print('  --sample-expr \"hom_hi_qual: sample.hom_alt && sample.GQ >= 20 && sample.AB >= 0.8\" \\', file = bash_file)

  # Include an additional filter 
  print('  --sample-expr \"fam_geno: sample.GQ > 8\" \\', file = bash_file)

  # And final compression
  print('  --pass-only \\', file = bash_file)
  print('  2>> $STDERR \\', file = bash_file)
  print('  | $BCFTOOLS view -O z -o $FILTEREDVCF --threads ', threads, ' - \\', sep = '', file = bash_file)
  print('  >> $STDOUT 2>> $STDERR', file = bash_file)
  print('echo "complete"', file = bash_file)
  print('$BCFTOOLS index -t $FILTEREDVCF', file = bash_file)
  print(file = bash_file)









#####
##### Deal with SV data
#####

# Merge the SV and CNV vcfs (removing duplicate records), then annotate and filter the merged vcf
def filter_sv_vcf(sv_output_file, working_directory, resource_info, sv_vcf, cnv_vcf, samples, proband, use_queue):
  vcf_base = str(proband) + '_sv_cnv'
  merged_vcf = vcf_base + '_merged.vcf.gz'
  annotated_vcf = vcf_base + '_annotated.vcf'
  filtered_vcf = vcf_base + '_filtered.vcf.gz'

  # Add the queue information if requested
  if use_queue:
    queue_header(sv_output_file, '10:00:00', 1, '64G')
  print('set -eou pipefail', file = sv_output_file)
  print(file = sv_output_file)

  # Define the tools and resources
  print('# Define the tools', file = sv_output_file)
  print('TOOLPATH=', resource_info['toolsPath'], sep = '', file = sv_output_file)
  print('SVAFOTATE=$TOOLPATH/svafotate', sep = '', file = sv_output_file)
  print('BCFTOOLS=$TOOLPATH/bcftools/bcftools', sep = '', file = sv_output_file)
  print('SLIVAR=$TOOLPATH/slivar', sep = '', file = sv_output_file)
  print(file = sv_output_file)
  print('# Define the resources', file = sv_output_file)
  print('DATAPATH=', resource_info['path'], sep = '', file = sv_output_file)
  print('SVAFBED=$DATAPATH/', resource_info['resources']['SVAF']['file'], sep = '', file = sv_output_file)
  print(file = sv_output_file)
  print('# Define the input and output files', file = sv_output_file)
  print('WORKINGPATH=', working_directory, sep = '', file = sv_output_file)
  inputs = []
  if sv_vcf:
    print('SV_VCF=', sv_vcf, sep = '', file = sv_output_file)
    inputs.append({'variable': 'SV_VCF', 'name': 'sv', 'options': '-a -c 1 '})
  if cnv_vcf:
    print('CNV_VCF=', cnv_vcf, sep = '', file = sv_output_file)
    inputs.append({'variable': 'CNV_VCF', 'name': 'cnv', 'options': '-a -c 1 '})
  print('SV_MERGED_VCF=$WORKINGPATH/', merged_vcf, sep = '', file = sv_output_file)
  print('SV_ANNOTATED_VCF=$WORKINGPATH/', annotated_vcf, sep = '', file = sv_output_file)
  print('SV_ANNOTATED_VCF_GZ=$WORKINGPATH/', annotated_vcf, '.gz', sep = '', file = sv_output_file)
  print('SV_FILTERED_VCF=$WORKINGPATH/', filtered_vcf, sep = '', file = sv_output_file)
  print('SV_STDOUT=$WORKINGPATH/sv_pipeline.stdout', file = sv_output_file)
  print('SV_STDERR=$WORKINGPATH/sv_pipeline.stderr', file = sv_output_file)
  print(file = sv_output_file)

  # Merge the SV and CNV vcfs, removing duplicate records, and keep only the sites present in the project samples. If only
  # one was supplied, it is still subset to the project samples
  write_vcf_merge(sv_output_file, 'SV and CNV', inputs, 'SV_MERGED_VCF', proband, 'the SV / CNV vcf files', samples)

  # svafotate needs one SVLEN per record, and fails if it reads a tuple. Some callers (e.g. DRAGEN) declare SVLEN
  # Number=A (or .), or give several values, so every SV / CNV vcf is normalised: multiallelic records are split,
  # SVLEN is declared Number=1, and any record still with several SVLEN values keeps the first. A record whose ALT is
  # its REF (DRAGEN writes some deletions as CIGAR=1M<n>I<n>D, the deleted bases inserted back) describes no change,
  # and htsjdk (Exomiser) rejects the whole vcf for it ("Duplicate allele"), so it is dropped
  print('echo -n "Splitting multiallelic SV / CNV records, one SVLEN each..."', file = sv_output_file)
  print('$BCFTOOLS norm -m -any -O v $SV_MERGED_VCF \\', file = sv_output_file)
  print("""  | awk 'BEGIN { FS = OFS = "\\t" }""", file = sv_output_file)
  print("""         !/^#/ && toupper($4) == toupper($5) { unchanged++; next }""", file = sv_output_file)
  print("""         END { if (unchanged) printf "(dropped %d record(s) whose ALT is the REF) ", unchanged > "/dev/stderr" }""", file = sv_output_file)
  print("""         /^##INFO=<ID=SVLEN,/ { sub(/Number=[^,]*,/, "Number=1,") }""", file = sv_output_file)
  print("""         !/^#/ { n = split($8, f, ";"); for (i = 1; i <= n; i++) if (f[i] ~ /^SVLEN=/) sub(/,.*/, "", f[i]); s = f[1]; for (i = 2; i <= n; i++) s = s ";" f[i]; $8 = s }""", file = sv_output_file)
  print("""         { print }' \\""", file = sv_output_file)
  print('  | $BCFTOOLS view -O z -o $WORKINGPATH/sv_svlen.vcf.gz', file = sv_output_file)
  print('mv $WORKINGPATH/sv_svlen.vcf.gz $SV_MERGED_VCF', file = sv_output_file)
  print('$BCFTOOLS index -t -f $SV_MERGED_VCF', file = sv_output_file)
  print('echo "complete"', file = sv_output_file)
  print(file = sv_output_file)

  # Annotate the merged vcf. The "mis" annotations (overlapping SVs with a different SV type) are required for the CNVs,
  # whose SV type is CNV, and add extra fields for the SVs without changing their Max_AF
  print('echo -n "Annotating merged SV / CNV VCF..."', file = sv_output_file)
  print('$SVAFOTATE annotate -v $SV_MERGED_VCF \\', file = sv_output_file)
  print('  -b $SVAFBED \\', file = sv_output_file)
  print('  -f 0.8 \\', file = sv_output_file)
  print('  -a mis \\', file = sv_output_file)
  print('  -o $SV_ANNOTATED_VCF \\', file = sv_output_file)
  print('  > $SV_STDOUT 2> $SV_STDERR', file = sv_output_file)
  print('$BCFTOOLS view -O z -o $SV_ANNOTATED_VCF_GZ $SV_ANNOTATED_VCF', file = sv_output_file)
  print('$BCFTOOLS index -t $SV_ANNOTATED_VCF_GZ', file = sv_output_file)
  print('echo "complete"', file = sv_output_file)
  print(file = sv_output_file)

  # Filter on popmax af with slivar
  print('echo -n "Filtering annotated SV / CNV VCF..."', file = sv_output_file)
  print('$SLIVAR expr \\', file = sv_output_file)
  print('  --info "INFO.Max_AF < 0.025" \\', file = sv_output_file)
  print('  --vcf $SV_ANNOTATED_VCF_GZ 2>> $SV_STDERR |', file = sv_output_file)
  print('sed \'s/##contig=<ID=chr/##contig=<ID=/g\' |', file = sv_output_file)
  print('sed \'s/chr//g\' |', file = sv_output_file)
  print('$BCFTOOLS view -O z -o $SV_FILTERED_VCF \\', file = sv_output_file)
  print('  >> $SV_STDOUT 2>> $SV_STDERR', file = sv_output_file)
  print('$BCFTOOLS index -t $SV_FILTERED_VCF', file = sv_output_file)
  print('echo "complete"', file = sv_output_file)
  print(file = sv_output_file)

  # Delete intermediate files
  print('rm -f $SV_MERGED_VCF $SV_MERGED_VCF.tbi', file = sv_output_file)
  print('rm -f $SV_ANNOTATED_VCF', file = sv_output_file)
  print('rm -f $SV_ANNOTATED_VCF_GZ $SV_ANNOTATED_VCF_GZ.tbi', file = sv_output_file)

  # Return the name of the filtered vcf file
  return filtered_vcf

# Write the commands to concatenate vcf files into a single vcf, removing duplicate records. bcftools concat requires the
# same samples in the same order, so all files are subset to the samples (in the order of the first file) that appear in
# all files, and the proband must be one of them. Where the same variant (CHROM, POS, REF, ALT) appears in more than one
# file, the record from the earliest file in the list is retained. Each input is a dictionary with the shell variable
# holding the vcf, a short name for the intermediate files, and optionally additional bcftools view options and a
# chromosome map to rename the chromosomes with. If samples (comma separated) is set, only these samples are kept. The
# script must define $BCFTOOLS and $WORKINGPATH
def write_vcf_merge(script, description, inputs, output_variable, proband, files_description, samples = False):
  samples_file = '$WORKINGPATH/merge_samples.txt'
  print('# Merge the ', description, ' vcf files', sep = '', file = script)
  print('echo -n "Merging ', description, ' vcf files..."', sep = '', file = script)

  # Find the samples common to all files and check the proband is one of them
  print('$BCFTOOLS query -l $', inputs[0]['variable'], ' > ', samples_file, sep = '', file = script)
  if samples:
    print('printf "%s\\n" ', ' '.join(samples.split(',')), ' > ', samples_file, '.keep', sep = '', file = script)
    print('grep -Fxf ', samples_file, '.keep ', samples_file, ' > ', samples_file, '.tmp || true', sep = '', file = script)
    print('mv ', samples_file, '.tmp ', samples_file, sep = '', file = script)
    print('rm -f ', samples_file, '.keep', sep = '', file = script)
  for merge_input in inputs[1:]:
    print('$BCFTOOLS query -l $', merge_input['variable'], ' > ', samples_file, '.', merge_input['name'], sep = '', file = script)
    print('grep -Fxf ', samples_file, '.', merge_input['name'], ' ', samples_file, ' > ', samples_file, '.tmp || true', sep = '', file = script)
    print('mv ', samples_file, '.tmp ', samples_file, sep = '', file = script)
    print('rm -f ', samples_file, '.', merge_input['name'], sep = '', file = script)
  print('if ! grep -Fxq "', proband, '" ', samples_file, '; then', sep = '', file = script)
  print('  echo "ERROR: The proband (', proband, ') does not appear in all of ', files_description, '"', sep = '', file = script)
  print('  exit 1', file = script)
  print('fi', file = script)

  # Subset each file to the common samples, renaming the chromosomes if required
  merge_files = []
  for merge_input in inputs:
    merge_file = '$WORKINGPATH/merge_' + merge_input['name'] + '.vcf.gz'
    options = merge_input.get('options', '')
    if merge_input.get('rename'):
      print('$BCFTOOLS view ', options, '-S ', samples_file, ' $', merge_input['variable'], ' | $BCFTOOLS annotate --rename-chrs ', merge_input['rename'], ' -O z -o ', merge_file, sep = '', file = script)
    else:
      print('$BCFTOOLS view ', options, '-S ', samples_file, ' -O z -o ', merge_file, ' $', merge_input['variable'], sep = '', file = script)
    print('$BCFTOOLS index -t ', merge_file, sep = '', file = script)
    merge_files.append(merge_file)

  # Concatenate the files, allowing overlapping records and keeping only the first of any exact duplicates
  print('$BCFTOOLS concat -a -d exact -O z -o $', output_variable, ' ', ' '.join(merge_files), sep = '', file = script)
  print('$BCFTOOLS index -t $', output_variable, sep = '', file = script)

  # Delete intermediate files
  for merge_file in merge_files:
    print('rm -f ', merge_file, ' ', merge_file, '.tbi', sep = '', file = script)
  print('rm -f ', samples_file, sep = '', file = script)
  print('echo "complete"', file = script)
  print(file = script)

# Write the slurm header for a script
def queue_header(script, time, cpus, mem = '8G'):
  print('#! /bin/bash', file = script)
  print('#SBATCH --time=', time, sep = '', file = script)
  print('#SBATCH --mem=', mem, sep = '', file = script)
  print('#SBATCH --cpus-per-task=', cpus, sep = '', file = script)
  print('#SBATCH --account=marth-rw', file = script)
  print('#SBATCH --partition=marth-rw', file = script)
  print('#SBATCH -o calypso_batch.out', file = script)
  print('#SBATCH -e calypso_batch.err', file = script)
  print(file = script)





######
###### Following are routines for annotating the variants already in a Mosaic project
######

# Annotate the variants already in the Mosaic project. This is for projects with no vcf files: all variants are downloaded
# from the project, converted into a SNV / Indel vcf and an SV vcf (only if the project has variants of that kind), and
# annotated with the standard annotation pipelines. No filtering is performed, and tsvs of the annotations are generated
# and uploaded to Mosaic. The variants themselves are already in the project, so are not uploaded, and no variant filters
# or exomiser steps are applied. Two scripts are generated:
#   01: annotate the variants and generate the tsvs, running the following steps in order and stopping if any step fails.
#       This script can be submitted to the queue
#         1. annotate the SNVs / Indels (if the project has any)
#         2. annotate the SVs / CNVs (if the project has any)
#         3. generate the annotation tsvs
#   02: upload the annotation tsvs to Mosaic. Uploads fail when run from the queue, so this script has no queue header and
#       is run directly once script 01 has completed. It will not run unless script 01 completed successfully
def project_variants_pipeline(args, root_path, projects, api_store, reference, resource_info):
  project_ids = list(projects.keys())
  project = projects[project_ids[0]]
  print('Annotating the variants in Mosaic project', 's ' if len(project_ids) > 1 else ' ', ', '.join(project_ids), sep = '')

  # Download all the variants in each project
  variants_tsvs = []
  for project_id in project_ids:
    print('Downloading the variants from project ', project_id, '...', sep = '', end = '', flush = True)
    variants_tsv = str(working_directory) + 'project_variants_' + str(project_id) + '.tsv'
    try:
      data = projects[project_id].get_download_variants_tsv()
    except Exception as e:
      fail('Failed to download the variants from project ' + str(project_id) + '. Error was: ' + str(e))

    # Older versions of the api client attempt to decode the download as json, and return None
    if data is None:
      fail('The variants tsv download from Mosaic was empty. Check that the api client (' + str(args.api_client) + ') returns the raw download from get_download_variants_tsv')
    if isinstance(data, str):
      data = data.encode('utf-8')
    with open(variants_tsv, 'wb') as tsv_file:
      tsv_file.write(data)
    variants_tsvs.append(variants_tsv)
    print('complete')

  # Convert the variants from all projects into a single SNV / Indel vcf and a single SV vcf, removing variants that
  # appear in multiple projects. Either may be False if there are no variants of that kind
  vcf_prefix = str(working_directory) + str(script_identifier) + '_project_variants'
  short_vcf, sv_vcf = project_variants.tsv_to_vcfs(variants_tsvs, vcf_prefix, reference, resource_info['tools']['bcftools'])

  # Read the Mosaic resources file and check that the SNV / Indel annotations are available. Public annotations are the
  # same for all projects, so are only checked using the first project
  if short_vcf:
    mosaic_info = read_mosaic_info(args, reference, resource_info)
    remove_variant_quality(mosaic_info)
    _, public_annotations, private_resources, missing_uids = check_annotations(args, project, mosaic_info)

  # The SV annotations are defined in the Mosaic SV json
  if sv_vcf:
    if not args.mosaic_sv_json:
      if not resource_info['sv_json']:
        fail('The project contains SVs, which requires that --mosaic_sv_json (-sm) is set')
      args.mosaic_sv_json = resource_info['sv_json']
    sv_mosaic_info = read_resources.read_mosaic_json(args.mosaic_sv_json, reference)
    _, sv_public_annotations, _, sv_missing_uids = check_annotations(args, project, sv_mosaic_info)

  # Generate the script to annotate the variants and generate the tsvs. Each step is only run once the previous steps
  # have completed: the script exits on the first error (set -eou pipefail), and the output of each annotation step is
  # checked before the next step starts. The steps are numbered in the order they are run, and only the required steps
  # are included. The upload script checks for the completion file, which is only written once every step has completed
  steps = []
  if short_vcf:
    steps.append('Annotate the SNVs / Indels')
  if sv_vcf:
    steps.append('Annotate the SVs / CNVs')
  steps.append('Generate the annotation tsvs')
  completion_file = '$WORKINGPATH/' + script_filename(1, 'calypso_annotate_project_variants').replace('.sh', '.complete')
  script_name, script = open_script(working_directory, 1, 'calypso_annotate_project_variants')

  # svafotate requires 64GB of memory. The queue header includes the bash shebang
  if args.queue:
    queue_header(script, '24:00:00', 4, '64G' if sv_vcf else '8G')
  else:
    print('#! /bin/bash', file = script)
    print(file = script)
  print('set -eou pipefail', file = script)
  print(file = script)

  # If any command fails, report the step that failed before exiting
  print('# Report the step that failed if any command fails', file = script)
  print('CURRENT_STEP="Setup"', file = script)
  print('trap \'echo; echo "ERROR: The pipeline failed during: $CURRENT_STEP. No further steps were run" >&2\' ERR', file = script)
  print(file = script)
  print('# Annotate the variants in Mosaic project', 's ' if len(project_ids) > 1 else ' ', ', '.join(project_ids), ' and generate the annotation tsvs', sep = '', file = script)
  print('WORKINGPATH=', working_directory, sep = '', file = script)
  print('cd $WORKINGPATH', file = script)
  print(file = script)
  print('# Remove the completion file of any previous run, so the upload script cannot run until this run completes', file = script)
  print('COMPLETION_FILE=', completion_file, sep = '', file = script)
  print('rm -f $COMPLETION_FILE', file = script)

  # Annotate the SNVs / Indels. The vcf uses the chromosome format of the reference ("chr1" for GRCh38, "1" for GRCh37), so
  # no chromosome renaming is needed. The vcf has no genotypes, so is annotated as sites only
  annotated_vcf = False
  if short_vcf:
    toml_filename = buildToml(working_directory, resource_info)
    lua_filename = generate_lua_file(working_directory)
    chr_format = (reference == 'GRCh38')
    write_step(script, steps, 'Annotate the SNVs / Indels')
    annotated_vcf, _ = bash_resources(args.queue, resource_info, working_directory, script, short_vcf, chr_format, '', lua_filename, toml_filename, write_header = False)
    print('rm -f $ANNOTATEDVCF', file = script)
    annotate_vcf(resource_info, script, chr_format, args.threads, {}, sites_only = True, include_y_mt = True)
    write_output_check(script, '$ANNOTATEDVCF', 'SNV / Indel annotation', '$STDERR')

  # Annotate the SVs / CNVs
  annotated_sv_vcf = False
  if sv_vcf:
    write_step(script, steps, 'Annotate the SVs / CNVs')
    annotated_sv_vcf = annotate_project_sv_vcf(script, working_directory, resource_info, sv_vcf)
    write_output_check(script, '$SV_ANNOTATED_VCF_GZ', 'SV / CNV annotation', '$SV_STDERR')

  # Generate the annotation tsvs. The tsv generators do not write a tsv if there are no annotations
  write_step(script, steps, 'Generate the annotation tsvs')
  if resource_info['toolsPath']:
    print('TOOLPATH=', resource_info['toolsPath'], sep = '', file = script)

  # The tsv commands are written to a buffer, as the names of the tsvs are only known once the commands are written,
  # and the tsvs of any previous run must be removed before the commands are run
  tsv_commands = io.StringIO()

  # SNV / Indel annotation tsvs. No filtering is performed, so the tsvs are generated from the annotated vcf. The tsv
  # commands read the vcf from $FILTEREDVCF. No variant quality tsv is generated, as there are no genotypes
  tsv_files = []
  generated_tsvs = []
  if annotated_vcf:
    print('# No filtering is performed in this mode, so the tsvs are generated from the annotated vcf', file = tsv_commands)
    print('FILTEREDVCF=$WORKINGPATH/', annotated_vcf, sep = '', file = tsv_commands)
    print('GENERATE_TSV=', root_path, '/generate_annotation_tsv.py', sep = '', file = tsv_commands)
    print('GENERATE_HGVS_TSV=', root_path, '/generate_hgvs_annotation_tsv.py', sep = '', file = tsv_commands)
    print('GENERATE_PROTEIN_EFFECTS_TSV=', root_path, '/generate_protein_effects_tsv.py', sep = '', file = tsv_commands)
    print('MOSAIC_JSON=', args.mosaic_json, sep = '', file = tsv_commands)
    print('INPUT_TOML=', args.toml, sep = '', file = tsv_commands)
    tsv_files = write_annotation_tsv_commands(tsv_commands, mosaic_info, missing_uids, private_resources, reference, resource_info, False)
    generated_tsvs += tsv_files
    if reference == 'GRCh38':
      generated_tsvs.append('protein_effects.tsv')

  # SV / CNV annotation tsv
  sv_tsv = 'SV_SVAF.tsv'
  if annotated_sv_vcf:
    generated_tsvs.append(sv_tsv)
    print(file = tsv_commands)
    print('# Resource: SV / CNV', file = tsv_commands)
    print('echo "Creating tsv file for SV / CNV..."', file = tsv_commands)
    print('GENERATE_SV_TSV=', root_path, '/generate_sv_annotation_tsv.py', sep = '', file = tsv_commands)
    print('MOSAIC_SV_JSON=', args.mosaic_sv_json, sep = '', file = tsv_commands)
    print('python3 $GENERATE_SV_TSV ', end = '', file = tsv_commands)
    print('-v $WORKINGPATH/', annotated_sv_vcf, ' ', sep = '', end = '', file = tsv_commands)
    print('-o $WORKINGPATH/', sv_tsv, ' ', sep = '', end = '', file = tsv_commands)
    print('-r ', reference, ' ', sep = '', end = '', file = tsv_commands)
    print('-m $MOSAIC_SV_JSON', end = '', file = tsv_commands)
    print(' -s $TOOLPATH' if resource_info['toolsPath'] else '', file = tsv_commands)

  # Remove the tsvs of any previous run. The tsv generators do not write a tsv if there are no annotations, so a tsv left
  # from a previous run would otherwise be uploaded as if this run had generated it
  if generated_tsvs:
    print('# Remove the tsvs of any previous run, so only the tsvs generated by this run are uploaded', file = script)
    print('rm -f', ' '.join('$WORKINGPATH/' + tsv for tsv in generated_tsvs), file = script)
  script.write(tsv_commands.getvalue())

  # Mark the run as complete, so the upload script can be run
  print(file = script)
  print('touch $COMPLETION_FILE', file = script)
  print('echo "Annotation of the project variants completed successfully. Run ', script_filename(2, 'calypso_upload_annotations'), ' to upload the annotations to Mosaic"', sep = '', file = script)
  script.close()
  os.popen('chmod +x ' + str(script_name)).read()

  # Generate the script to upload the annotation tsvs. Uploads fail when run from the queue, so no queue header is
  # included and the script is run directly. The variants are already in the project, so are not uploaded. Only the
  # tsvs that were generated are uploaded
  annotation_project_id = get_annotation_project_id(api_store, reference)
  upload_name, upload = open_script(working_directory, 2, 'calypso_upload_annotations')
  print('#! /bin/bash', file = upload)
  print(file = upload)
  print('set -eou pipefail', file = upload)
  print(file = upload)
  print('# Upload the annotations for the variants in Mosaic project', 's ' if len(project_ids) > 1 else ' ', ', '.join(project_ids), ' to Mosaic', sep = '', file = upload)
  print('WORKINGPATH=', working_directory, sep = '', file = upload)
  print('cd $WORKINGPATH', file = upload)
  print(file = upload)
  print('# Only upload the annotations once the annotation script has completed successfully', file = upload)
  print('COMPLETION_FILE=', completion_file, sep = '', file = upload)
  print('if [[ ! -f $COMPLETION_FILE ]]; then', file = upload)
  print('  echo "ERROR: ', script_filename(1, 'calypso_annotate_project_variants'), ' has not completed successfully. Run it (and check its output) before uploading the annotations" >&2', sep = '', file = upload)
  print('  exit 1', file = upload)
  print('fi', file = upload)
  print(file = upload)
  print('API_CLIENT=', args.api_client, sep = '', file = upload)
  print('CONFIG=', args.client_config, sep = '', file = upload)
  write_annotation_upload_commands(upload, tsv_files, annotation_project_id, args.project_id)
  if annotated_sv_vcf:
    print(file = upload)
    print('# Upload SV / CNV annotations', file = upload)
    print('SV_TSV=$WORKINGPATH/', sv_tsv, sep = '', file = upload)
    write_upload_if_exists(upload, '$SV_TSV', annotation_project_id, sv_tsv)
  print(file = upload)
  print('echo "Upload of the annotations completed successfully"', file = upload)
  upload.close()
  os.popen('chmod +x ' + str(upload_name)).read()

  # Prepare each project: import the annotations so they are visible in the project, and set the default annotations
  for project_id in project_ids:
    project_annotations = get_project_annotations(projects[project_id])
    if short_vcf:
      import_project_annotations(projects[project_id], mosaic_info, missing_uids, project_annotations, public_annotations)
    if sv_vcf:
      import_project_annotations(projects[project_id], sv_mosaic_info, sv_missing_uids, project_annotations, sv_public_annotations)
    if short_vcf:
      set_default_annotations(projects[project_id], mosaic_info, project_annotations, public_annotations)

  print('The scripts to annotate the project variants and upload the annotations were written to: ', working_directory, sep = '')
  print('  1. Annotate the variants and generate the tsvs (can be submitted to the queue): ', script_name, sep = '')
  print('  2. Once script 1 has completed, upload the annotations to Mosaic (run directly, not from the queue): ', upload_name, sep = '')

# The variant quality annotation is calculated from the genotypes, which the project variants do not have. Remove it from
# the Mosaic resources, so it is not checked, imported, set as a default annotation, or generated
def remove_variant_quality(mosaic_info):
  resource = mosaic_info['resources'].pop('variant_quality', None)
  uids = ['variant_quality']
  if resource:
    uids += [info['uid'] for info in resource['annotations'].values()]
  for key in ['defaultAnnotations', 'import_annotations']:
    if key in mosaic_info:
      mosaic_info[key] = [uid for uid in mosaic_info[key] if uid not in uids]

# Write the header for a step of the project variants pipeline. The step number is its position in the list of steps
def write_step(script, steps, step):
  print(file = script)
  print('#####', file = script)
  print('##### Step ', steps.index(step) + 1, ' of ', len(steps), ': ', step, sep = '', file = script)
  print('#####', file = script)
  print('CURRENT_STEP="Step ', steps.index(step) + 1, ' of ', len(steps), ': ', step, '"', sep = '', file = script)
  print('echo "$CURRENT_STEP"', file = script)

# Write a check that a step created its output file, so the following steps are not run if it did not. The stderr file
# for the step is reported to help identify the problem
def write_output_check(script, output_file, description, stderr_file):
  print('if [[ ! -s ', output_file, ' ]]; then', sep = '', file = script)
  print('  echo "ERROR: ', description, ' did not create ', output_file, '. Check ', stderr_file, '"', sep = '', file = script)
  print('  exit 1', file = script)
  print('fi', file = script)
  print('echo "', description, ' completed successfully"', sep = '', file = script)

# Write the commands to annotate the SV / CNV vcf built from the project variants with svafotate. No filtering is
# performed. Returns the name of the annotated vcf
def annotate_project_sv_vcf(script, working_directory, resource_info, sv_vcf):
  annotated_vcf = os.path.basename(sv_vcf).replace('.vcf.gz', '') + '_annotated.vcf'

  # Define the tools, resources, and files
  print('# Define the tools', file = script)
  print('TOOLPATH=', resource_info['toolsPath'], sep = '', file = script)
  print('SVAFOTATE=$TOOLPATH/svafotate', file = script)
  print('BCFTOOLS=$TOOLPATH/bcftools/bcftools', file = script)
  print(file = script)
  print('# Define the resources', file = script)
  print('DATAPATH=', resource_info['path'], sep = '', file = script)
  print('SVAFBED=$DATAPATH/', resource_info['resources']['SVAF']['file'], sep = '', file = script)
  print(file = script)
  print('# Define the input and output files', file = script)
  print('WORKINGPATH=', working_directory, sep = '', file = script)
  print('SV_VCF=', sv_vcf, sep = '', file = script)
  print('SV_ANNOTATED_VCF=$WORKINGPATH/', annotated_vcf, sep = '', file = script)
  print('SV_ANNOTATED_VCF_GZ=$WORKINGPATH/', annotated_vcf, '.gz', sep = '', file = script)
  print('SV_STDOUT=$WORKINGPATH/sv_pipeline.stdout', file = script)
  print('SV_STDERR=$WORKINGPATH/sv_pipeline.stderr', file = script)
  print(file = script)

  # Remove the output of any previous run, so it can't be mistaken for the output of this run
  print('rm -f $SV_ANNOTATED_VCF $SV_ANNOTATED_VCF_GZ $SV_ANNOTATED_VCF_GZ.tbi', file = script)

  # Annotate the vcf. The "mis" annotations (overlapping SVs with a different SV type) are required for the CNVs
  print('echo -n "Annotating SV / CNV VCF..."', file = script)
  print('$SVAFOTATE annotate -v $SV_VCF \\', file = script)
  print('  -b $SVAFBED \\', file = script)
  print('  -f 0.8 \\', file = script)
  print('  -a mis \\', file = script)
  print('  -o $SV_ANNOTATED_VCF \\', file = script)
  print('  > $SV_STDOUT 2> $SV_STDERR', file = script)
  print('$BCFTOOLS view -O z -o $SV_ANNOTATED_VCF_GZ $SV_ANNOTATED_VCF', file = script)
  print('$BCFTOOLS index -t $SV_ANNOTATED_VCF_GZ', file = script)
  print('rm -f $SV_ANNOTATED_VCF', file = script)
  print('echo "complete"', file = script)

  return annotated_vcf + '.gz'









#####
##### Following are scripts to deal with annotation tsvs
#####

# Call the command to extract the HGVS annotations from the filtered vcf into a tsv file
def generate_hgvs_tsv(bash_file, reference):
  print(file = bash_file)
  print('# Resource: HGVS', sep = '', file = bash_file)
  print('echo -n "Creating tsv file for HGVS..."', sep = '', file = bash_file)
  print('python3 $GENERATE_HGVS_TSV ', end = '', file = bash_file)
  print('-i $FILTEREDVCF ', end = '', file = bash_file)
  print('-r "', reference, '" ', sep = '', end = '', file = bash_file)
  print('-m $MOSAIC_JSON ', end = '', file = bash_file)
  print('-s $TOOLPATH ', end = '', file = bash_file)
  print('-t $INPUT_TOML ', file = bash_file)
  print('echo "complete"', file = bash_file)

# Call the command to extract the MANE protein effects
def generate_protein_effects_tsv(bash_file, tools_path):
  print(file = bash_file)
  print('# Resource: MANE protein effects', sep = '', file = bash_file)
  print('echo -n "Creating tsv file for MANE protein effects..."', sep = '', file = bash_file)
  print('python3 $GENERATE_PROTEIN_EFFECTS_TSV ', end = '', file = bash_file)
  print('-i $FILTEREDVCF ', end = '', file = bash_file)
  print('-o $WORKINGPATH/protein_effects.tsv', end = '', file = bash_file)
  print(' -s $TOOLPATH' if tools_path else '', file = bash_file)
  print('echo "complete"', file = bash_file)

# Call the command to extract the variant quality values
def generate_variant_quality_tsv(bash_file, uid, proband):
  print(file = bash_file)
  print('# Resource: Variant Quality', sep = '', file = bash_file)
  print('echo -n "Creating tsv file for Variant Quality..."', sep = '', file = bash_file)
  print('python3 $GENERATE_VARIANT_QUALITY_TSV ', end = '', file = bash_file)
  print('-i $FILTEREDVCF ', end = '', file = bash_file)
  print('-t $TOOLPATH ', end = '', file = bash_file)
  print('-p "', proband, '" ', sep = '', end = '', file = bash_file)
  print('-u "', uid, '"', sep = '', file = bash_file)
  print('echo "complete"', file = bash_file)

# Generate the command to process general annotations
def generate_annotation_tsv(bash_file, resource, reference, skip_uids):
  output_tsv = str(resource) + '.tsv'

  print(file = bash_file)
  print('# Resource: ', resource, sep = '', file = bash_file)
  print('echo -n "Creating tsv file for ', resource, '..."', sep = '', file = bash_file)
  print('python3 $GENERATE_TSV ', end = '', file = bash_file)
  print('-i $FILTEREDVCF ', sep = '', end = '', file = bash_file)
  print('-o ', output_tsv, ' ', sep = '', end = '', file = bash_file)
  print('-e ', resource, ' ', sep = '', end = '', file = bash_file)
  print('-r ', reference, ' ', sep = '', end = '', file = bash_file)
  print('-m $MOSAIC_JSON ', end = '', file = bash_file)
  if skip_uids:
    print('-k ', ','.join(skip_uids), ' ', sep = '', end = '', file = bash_file)
  print('-s $TOOLPATH', file = bash_file)
  print('echo "complete"', file = bash_file)

  # Return the name of the output file
  return output_tsv

















#####
##### Following are scripts for Exomiser
#####

# Generate the application properties file
def application_properties(working_dir, reference):

  # Create the application.properties file
  properties_file = open(str(working_dir) + 'application.properties', 'w')

  # Write the data versions to the file
  print('exomiser.data-directory=', exomiser_data_directory, sep = '', file = properties_file)
  print('remm.version=0.3.1.post1', file = properties_file)
  print('cadd.version=1.7', file = properties_file)
  if reference == 'GRCh37':
    print('exomiser.hg19.data-version=', exomiser_data_version, sep = '', file = properties_file)
  elif reference == 'GRCh38':
    print('exomiser.hg38.data-version=', exomiser_data_version, sep = '', file = properties_file)
  print('exomiser.phenotype.data-version=', exomiser_data_version, sep = '', file = properties_file)

  # Close the application properties file
  properties_file.close()

# Generate the sample yml file for an exomiser run. The run is named by the suffix of its Mosaic annotation uids
def generate_sample_yml(working_dir, proband, reference, vcf, ped, hpo, suffix):

  # Determine if exomiser should use resources for hg19 or hg38
  if reference == 'GRCh37':
    exomiser_ref = 'hg19'
  elif reference == 'GRCh38':
    exomiser_ref = 'hg38'
  else:
    fail('Unknown reference for use with exomiser: ' + str(reference))

  # Generate a list of hpo terms, with the terms contained in single quotes
  hpo_string = ''
  if hpo:
    hpo = hpo.split(',') if ',' in hpo else [hpo]
    hpo_string = '\'' + '\', \''.join(hpo) + '\''

  # Open a new yaml file
  yml_name = 'exomiser_sample' + str(suffix) + '.yml'
  yml = open(str(working_dir) + str(yml_name), 'w')

  # Write the information about this sample to the yml
  print('id: ', proband, sep = '', file = yml)
  print('genomeAssembly: ', str(exomiser_ref), sep = '', file = yml)
  print('vcf: ', vcf, sep = '', file = yml)
  print('ped: ', ped, sep = '', file = yml)
  print('proband: ', proband, sep = '', file = yml)
  print('hpoIds: [', hpo_string, ']', sep = '', file = yml)

  # Close the yml file
  yml.close()

  # Return the name of the yml file
  return yml_name

# Generate the analysis yml file for exomiser. The analysis only differs if HPO terms are used, in which case the
# hiPhive prioritiser is included
def generate_analysis_yml(working_dir, hpo):

  # Open a new yaml file
  yml_name = 'exomiser_analysis.yml' if hpo else 'exomiser_analysis_no_hpo.yml'
  yml = open(str(working_dir) + str(yml_name), 'w')

  # Include the inheritance modes to consider
  # These are the default settings, with values representing the maximum minor allele frequency in percent (%) permitted for an
  # allele to be considered as a causative candidate under that mode of inheritance.
  # If you just want to analyse a sample under a single inheritance mode, delete/comment-out the others. For AUTOSOMAL_RECESSIVE
  # or X_RECESSIVE ensure *both* relevant HOM_ALT and COMP_HET modes are present.
  # In cases where you do not want any cut-offs applied an empty map should be used e.g. inheritanceModes: {}
  print('inheritanceModes: {', file = yml)
  print('  AUTOSOMAL_DOMINANT: 0.1,', file = yml)
  print('  AUTOSOMAL_RECESSIVE_HOM_ALT: 0.1,', file = yml)
  print('  AUTOSOMAL_RECESSIVE_COMP_HET: 2.0,', file = yml)
  print('  X_DOMINANT: 0.1,', file = yml)
  print('  X_RECESSIVE_HOM_ALT: 0.1,', file = yml)
  print('  X_RECESSIVE_COMP_HET: 2.0,', file = yml)
  print('  MITOCHONDRIAL: 0.2', file = yml)
  print('}', file = yml)
  print(file = yml)

  # Use the PASS_ONLY analysis mode
  print('analysisMode: PASS_ONLY', file = yml)
  print(file = yml)

  # Define the allele frequency sources to be used
  print('frequencySources: [', file = yml)
  print('  THOUSAND_GENOMES,', file = yml)
  print('  TOPMED,', file = yml)
  print('  UK10K,', file = yml)
  print('  ESP_AFRICAN_AMERICAN,', file = yml)
  print('  ESP_EUROPEAN_AMERICAN,', file = yml)
  print('  ESP_ALL,', file = yml)
  print('  EXAC_AFRICAN_INC_AFRICAN_AMERICAN,', file = yml)
  print('  EXAC_AMERICAN,', file = yml)
  print('  EXAC_SOUTH_ASIAN,', file = yml)
  print('  EXAC_EAST_ASIAN,', file = yml)
  print('  EXAC_NON_FINNISH_EUROPEAN,', file = yml)
  print('  GNOMAD_E_AFR,', file = yml)
  print('  GNOMAD_E_AMR,', file = yml)
  print('  GNOMAD_E_EAS,', file = yml)
  print('  GNOMAD_E_FIN,', file = yml)
  print('  GNOMAD_E_NFE,', file = yml)
  print('  GNOMAD_E_SAS,', file = yml)
  print('  GNOMAD_E_OTH,', file = yml)
  print('  GNOMAD_G_AFR,', file = yml)
  print('  GNOMAD_G_AMR,', file = yml)
  print('  GNOMAD_G_EAS,', file = yml)
  print('  GNOMAD_G_FIN,', file = yml)
  print('  GNOMAD_G_NFE,', file = yml)
  print('  GNOMAD_G_SAS,', file = yml)
  print('  GNOMAD_G_OTH', file = yml)
  print(']', file = yml)
  print(file = yml)

  # Define the resources to be used for determining pathogenicity
  print('pathogenicitySources: [', file = yml)
  print('  REVEL,', file = yml)
  print('  MVP,', file = yml)
  print('  ALPHA_MISSENSE,', file = yml)
  print('  SPLICE_AI', file = yml)
  print(']', file = yml)
  print(file = yml)

  # Define the order of steps for exomiser to take
  print('steps: [', file = yml)
  print('  failedVariantFilter: { },', file = yml)
  print('  variantEffectFilter: {', file = yml)
  print('    remove: [', file = yml)
  print('      FIVE_PRIME_UTR_EXON_VARIANT,', file = yml)
  print('      FIVE_PRIME_UTR_INTRON_VARIANT,', file = yml)
  print('      THREE_PRIME_UTR_EXON_VARIANT,', file = yml)
  print('      THREE_PRIME_UTR_INTRON_VARIANT,', file = yml)
  print('      NON_CODING_TRANSCRIPT_EXON_VARIANT,', file = yml)
  print('      NON_CODING_TRANSCRIPT_INTRON_VARIANT,', file = yml)
  print('      CODING_TRANSCRIPT_INTRON_VARIANT,', file = yml)
  print('      UPSTREAM_GENE_VARIANT,', file = yml)
  print('      DOWNSTREAM_GENE_VARIANT,', file = yml)
  print('      INTERGENIC_VARIANT,', file = yml)
  print('      REGULATORY_REGION_VARIANT', file = yml)
  print('    ]', file = yml)
  print('  },', file = yml)
  print('  frequencyFilter: {maxFrequency: 2.0},', file = yml)
  print('  pathogenicityFilter: {keepNonPathogenic: true},', file = yml)
  print('  inheritanceFilter: {},', file = yml)
  print('  omimPrioritiser: {},', file = yml)
  if hpo:
    print('  hiPhivePrioritiser: {runParams: \'human\'},', file = yml)
  print(']', file = yml)

  # Close the yml file
  yml.close()

  # Return the name of the yml file
  return yml_name

# Generate the output yml file for an exomiser run. Each run writes to its own directory
def generate_output_yml(working_dir, proband, suffix):

  # Open a new yaml file
  yml_name = 'exomiser_output' + str(suffix) + '.yml'
  yml = open(str(working_dir) + str(yml_name), 'w')

  # Define the output options
  print('outputContributingVariantsOnly: false', file = yml)
  print('numGenes: 0', file = yml)
  print('outputDirectory: ', str(working_dir), 'exomiser_results', str(suffix), sep = '', file = yml)
  print('outputFileName: ', str(proband), sep = '', file = yml)
  print('outputFormats: [HTML, JSON, TSV_GENE, TSV_VARIANT, VCF]', file = yml)

  # Close the yml file
  yml.close()

  # Return the name of the yml file
  return yml_name

# Generate a script file to run exomiser. Each run is a dictionary with its sample, analysis, and output yml files and
# the suffix naming the run. If merged_vcf is set, the SV runs use this merged SNV / Indel and SV / CNV vcf, which is
# generated by script 03
def generate_exomiser_script(working_dir, tools_dir, runs, merged_vcf, use_queue):

  # Create script file for running exomiser
  script_name, script = open_script(working_dir, 5, 'calypso_exomiser')

  # Add the queue information if requested
  if use_queue:
    queue_header(script, '10:00:00', 1)

  print('set -eou pipefail', file = script)
  print(file = script)

  # Create variables for paths
  print('TOOLS_PATH=', tools_dir, sep = '', file = script)
  print('WORKINGPATH=', working_dir, sep = '', file = script)
  print('EXOMISER=$TOOLS_PATH/exomiser-cli-', exomiser_version, '/exomiser-cli-', exomiser_version, '.jar', sep = '', file = script)
  print(file = script)

  # Check the merged vcf for the SV runs exists
  if merged_vcf:
    print('if [[ ! -f ', merged_vcf, ' ]]; then', sep = '', file = script)
    print('  echo "ERROR: ', merged_vcf, ' does not exist. Run ', script_filename(3, 'calypso_merge_and_generate_tsvs'), ' before this script"', sep = '', file = script)
    print('  exit 1', file = script)
    print('fi', file = script)
    print(file = script)

#####
##### UTAH SPECIFIC REQUIREMENT
#####
  print('# Module requirement for Utah environment', file = script)
  print('module load openjdk/23.0.1', file = script)
  print(file = script)

  # Include the executable for running exomiser for each run
  for run in runs:
    run_name = run['suffix'].lstrip('_').upper()
    print('# Run exomiser: ', run['description'], sep = '', file = script)
    print('STDOUT_', run_name, '=$WORKINGPATH/exomiser', run['suffix'], '.stdout', sep = '', file = script)
    print('STDERR_', run_name, '=$WORKINGPATH/exomiser', run['suffix'], '.stderr', sep = '', file = script)
    print('echo -n "Running exomiser (', run['description'], ')..."', sep = '', file = script)
    print('if ! java -jar $EXOMISER analyse ', end = '', file = script)
    print('--sample $WORKINGPATH/', run['sample_yml'], ' ', sep = '', end = '', file = script)
    print('--analysis $WORKINGPATH/', run['analysis_yml'], ' ', sep = '', end = '', file = script)
    print('--output $WORKINGPATH/', run['output_yml'], ' ', sep = '', end = '', file = script)
    print('> $STDOUT_', run_name, ' 2> $STDERR_', run_name, '; then', sep = '', file = script)
    print('  echo "Exomiser script failed (', run['description'], '). Please check $STDERR_', run_name, '"', sep = '', file = script)
    print('  exit 1', file = script)
    print('fi', file = script)
    print('echo "complete"', file = script)
    print(file = script)

  # Close the script file and make executable
  script.close()
  make_executable = os.popen('chmod +x ' + str(script_name)).read()

  # Return the script
  return script_name, script

# Create an upload variants script to upload the exomiser variants
def upload_exomiser_variants(working_dir, api_client, client_config, project_id, proband):

  # Open a script file
  filename = working_dir + 'calypso_exomiser_upload_variants.sh'
  try:
    upload_file = open(filename, 'w')
  except:
    fail('Could not open ' + str(filename) + ' to write to')

  # Write the command to file to upload the filtered variants
  print('WORKINGPATH=', str(working_dir), sep = '', file = upload_file)
  print('API_CLIENT=', api_client, sep = '', file = upload_file)
  print('CONFIG=', client_config, sep = '', file = upload_file)
  print('VCF=$WORKINGPATH/exomiser_results/', str(proband), '.vcf.gz', sep = '', file = upload_file)
  print(file = upload_file)
  print('python3 $API_CLIENT/variants/upload_variants.py -a $API_CLIENT -c $CONFIG -p ', str(project_id), ' -m "no-validation" -v $VCF', sep = '', file = upload_file)

  # Close the file
  upload_file.close()

  # Make the annotation script executable
  make_executable = os.popen('chmod +x ' + str(filename)).read()

# Create a script to parse the exomiser outputs into tsv files and upload them to Mosaic. The exomiser annotations are
# semi-public, so their values are specific to, and are uploaded to, the case project
def exomiser_annotations(calypso_dir, working_dir, api_client, client_config, project_id, proband, filters_json, runs):

  # Open a script file
  script_name = working_dir + script_filename(6, 'calypso_exomiser_annotations')
  try:
    script = open(script_name, 'w')
  except:
    fail('Could not open ' + str(script_name) + ' to write to')

  print(file = script)
  print('CALYPSO_PATH=', calypso_dir, sep = '', file = script)
  print('WORKING_PATH=', working_dir, sep = '', file = script)
  print('API_CLIENT=', api_client, sep = '', file = script)
  print('CONFIG=', client_config, sep = '', file = script)
  print('SCRIPT=$CALYPSO_PATH/parse_exomiser_variants.py', sep = '', file = script)
  print('VERSION=', exomiser_annotation_version, sep = '', file = script)

  # Parse the output file of each exomiser run into its own tsv
  runs = [run for run in runs if run['upload']]
  for run in runs:
    print(file = script)
    print('# Parse the exomiser output: ', run['description'], sep = '', file = script)
    print('echo -n "Creating tsv file for exomiser variants (', run['description'], ')..."', sep = '', file = script)
    print('python3 $SCRIPT ', sep = '', end = '', file = script)
    print('-i $WORKING_PATH/exomiser_results', run['suffix'], '/', str(proband), '.variants.tsv ', sep = '', end = '', file = script)
    print('-o $WORKING_PATH/', run['tsv'], ' ', sep = '', end = '', file = script)
    print('-s ', run['suffix'], ' ', sep = '', end = '', file = script)
    if run['skip_fields']:
      print('-k ', ','.join(run['skip_fields']), ' ', sep = '', end = '', file = script)
    print('-v $VERSION', sep = '', file = script)
    print('echo "complete"', file = script)

  # Apply exomiser variant filters
  print(file = script)
  print('# Set exomiser variant filters', file = script)
  print('UPLOAD_SCRIPT=$API_CLIENT/project_setup/set_variant_filters.py', file = script)
  print('FILTERS_JSON=', filters_json, sep = '', file = script)
  print('python3 $UPLOAD_SCRIPT ', end = '', file = script)
  print('-a $API_CLIENT ', end = '', file = script)
  print('-c $CONFIG ', end = '', file = script)
  print('-p ', str(project_id), ' ', sep = '', end = '', file = script)
  print('-f $FILTERS_JSON', file = script)

  # Upload the exomiser annotations to the case project
  print(file = script)
  print('UPLOAD_SCRIPT=$API_CLIENT/variant_annotations/upload_annotations.py', sep = '', file = script)
  for run in runs:
    print(file = script)
    print('# Upload exomiser annotations: ', run['description'], sep = '', file = script)
    write_upload_if_exists(script, '$WORKING_PATH/' + str(run['tsv']), project_id, run['tsv'])

  # Close the exomiser script and make it executable
  script.close()
  make_executable = os.popen('chmod +x ' + script_name).read()

# Handle an annotation that is not available in Mosaic. Fail unless missing annotations are to be ignored
def missing_annotation(args, message):
  if args.ignore_missing_annotations:
    warning(message + '. This annotation will be skipped')
  else:
    fail(message + '. Use --ignore_missing_annotations (-im) to skip missing annotations')

# If the script fails, provide an error message and exit
def warning(message):
  print('WARNING: ', message, sep = '')

def fail(message):
  print('ERROR: ', message, sep = '')
  exit(1)

# Initialise global variables
date = str(date.today())

# Store the allowed references that can be specified on the command line
allowed_references = ['GRCh37', 'GRCh38']

# The maximum number of project ids to include in the script and directory names
MAX_PROJECT_IDS_IN_NAME = 4

# The VEP fields and options needed for the MANE protein effects tsv (generate_protein_effects_tsv.py), added to the VEP
# call on GRCh38 when the resource json doesn't already include them. --mane adds MANE_SELECT and MANE_PLUS_CLINICAL,
# --protein adds ENSP, --transcript_version adds the version to Feature (residue numbers can change between versions),
# and --hgvs adds HGVSc and HGVSp. Protein_position, Amino_acids and Codons are standard VEP output
PROTEIN_EFFECT_VEP_FIELDS = ['Consequence', 'Feature', 'ENSP', 'MANE_SELECT', 'MANE_PLUS_CLINICAL', 'Protein_position', 'Amino_acids', 'Codons', 'HGVSc', 'HGVSp']
PROTEIN_EFFECT_VEP_OPTIONS = ['--mane', '--protein', '--transcript_version', '--hgvs']

# The version of exomiser and the exomiser data release to use, and the Mosaic annotation version the exomiser
# results are uploaded to
exomiser_version = '15.1.0'
exomiser_data_directory = '/scratch/ucgd/lustre-core/UCGD_Research/marth_NIH/Calypso/tools/exomiser_data/'
exomiser_data_version = '2602'
exomiser_annotation_version = 'v15.1.0_data-2602_v1'

if __name__ == "__main__":
  main()
