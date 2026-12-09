from pathlib import Path
import json,subprocess,time,runpy
c=json.load(open('work/7674_GF_witness_controls.json'));assert c['status'].startswith('PASS_')
r=json.load(open('work/7670_actual_fixed_kappa5_GF_source_image_report.json'));assert all(r['target_membership_over_localized_finite_field'])
prefix='/tmp/as4-research/7675_actual_fixed_kappa5_GF_witness_p1000000007';trace='/tmp/as4-research/7670_actual_fixed_kappa5_GF_module_p1000000007_trace.bin.gz'
with open('work/7675_actual_GF_witness_extraction.txt','w')as f:q=subprocess.run(['work/7672_extract_fixed_GF_known_unit_witness',trace,prefix,r['trace_raw_sha256'],r['matrix_raw_sha256']],stdout=f,stderr=subprocess.STDOUT)
assert q.returncode==0,q.returncode
report=json.load(open(prefix+'_report.json'));Path('work/7675_actual_GF_witness_extraction_report.json').write_text(json.dumps(report,indent=2)+'\n');print('EXTRACTED',report,flush=True)
verify=runpy.run_path('work/7673_check_fixed_GF_source_witnesses.py')['verify'];out=verify('/tmp/as4-research/7665_fixed_kappa5_GF_p1000000007_matrix.bin.gz',prefix+'_witness.bin.gz');Path('work/7675_actual_GF_witness_independent_identity_certificate.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],out['identities'],out['seconds'],flush=True)
