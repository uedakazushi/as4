from pathlib import Path
import json,subprocess,time
assert json.load(open('work/7704_bounded_image_control_certificate.json'))['status'].startswith('PASS_');R=json.load(open('work/7722_actual_original_PL_fixed_GF_export_report.json'));prefix='/tmp/as4-research/7723_original_PL_root_bounded12';start=time.monotonic()
with open('work/7723_original_PL_root_bounded_image.txt','w')as f:subprocess.run(['work/7704_unprojected144_bounded_polynomial_source_image','/tmp/as4-research/7722_actual_original_PL_root_fixed5_GF_matrix.bin.gz',prefix,'12',R['output_raw_sha256']],stdout=f,stderr=subprocess.STDOUT,check=True)
N=json.load(open(prefix+'_report.json'));N['original_root_source_binding']='work/6702_fresh_global_original_L_residual_binding.json';N['wall_seconds']=time.monotonic()-start;Path('work/7723_original_PL_root_bounded12_report.json').write_text(json.dumps(N,indent=2)+'\n');print(N,flush=True)
