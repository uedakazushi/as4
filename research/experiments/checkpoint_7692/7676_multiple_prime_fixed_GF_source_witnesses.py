from pathlib import Path
import json,subprocess,time,runpy,sys
primes=sys.argv[1:] or ['1000000009','2305843009213693951','2305843009213693921'];L1=json.load(open('work/7461_actual_exact_multiplier_prepass_report.json'));L2=json.load(open('work/7497_actual_second_triangular_multipliers_report.json'));verify=runpy.run_path('work/7673_check_fixed_GF_source_witnesses.py')['verify'];binding_template=Path('work/7666_independent_actual_fixed_GF_matrix_point_binding.py').read_text()
for P in primes:
 assert P.isdecimal();prefix='/tmp/as4-research/7676_fixed_kappa5_GF_p'+P;native_report='work/7676_matrix_p'+P+'_report.json';point_report='work/7676_independent_point_p'+P+'.json';start=time.monotonic()
 with open('work/7676_pipeline_p'+P+'.txt','w')as log:
  def run(args):subprocess.run(args,stdout=log,stderr=subprocess.STDOUT,check=True)
  args=['work/7663_export_fixed_kappa5_GF_univariate_matrix','work/7437_actual_nonunit_domain_row_projection_factorized.bin.gz',P,'5','work/7647_fixed_kappa5_retained142_words.txt','work/7447_actual_delta_squared_virtual_source_virtual_source.bin.gz',L1['virtual_source_raw_sha256'],'work/7487_exact_second_virtual_source.bin.gz',L2['virtual_source_raw_sha256'],'work/7461_actual_exact_multiplier_prepass_multipliers.bin.gz',L1['multipliers_raw_sha256'],'work/7497_actual_second_triangular_multipliers_multipliers.bin.gz',L2['multipliers_raw_sha256'],prefix,L1['parent_raw_sha256']]
  if not Path(prefix+'_report.json').exists():run(args)
  R=json.load(open(prefix+'_report.json'));Path(native_report).write_text(json.dumps(R,indent=2)+'\n')
  source=binding_template.replace('/tmp/as4-research/7665_fixed_kappa5_GF_p1000000007_matrix.bin.gz',prefix+'_matrix.bin.gz').replace('work/7665_actual_fixed_kappa5_GF_matrix_export_native.json',native_report).replace('work/7666_actual_fixed_GF_matrix_independent_point_binding.json',point_report)
  binder=Path('work/7676_independent_point_p'+P+'.py');binder.write_text(source);run(['.venv/bin/python',str(binder)]);assert json.load(open(point_report))['status'].startswith('PASS_')
  run(['work/7667_fixed_GF_source_image_weak_popov',prefix+'_matrix.bin.gz',prefix+'_module',R['output_raw_sha256']]);module=json.load(open(prefix+'_module_report.json'));assert all(module['target_membership_over_localized_finite_field']);Path('work/7676_module_p'+P+'_report.json').write_text(json.dumps(module,indent=2)+'\n')
  run(['work/7672_extract_fixed_GF_known_unit_witness',prefix+'_module_trace.bin.gz',prefix,module['trace_raw_sha256'],R['output_raw_sha256']]);extraction=json.load(open(prefix+'_report.json'))
  # Exporter's report and witness report use same suffix; native export already preserved above.
  Path('work/7676_extraction_p'+P+'_report.json').write_text(json.dumps(extraction,indent=2)+'\n')
  checked=verify(prefix+'_matrix.bin.gz',prefix+'_witness.bin.gz');checked['wall_seconds']=time.monotonic()-start;Path('work/7676_witness_identity_p'+P+'.json').write_text(json.dumps(checked,indent=2)+'\n');print('PRIME_PIPELINE_PASS',P,checked['identities'],checked['wall_seconds'],flush=True)
