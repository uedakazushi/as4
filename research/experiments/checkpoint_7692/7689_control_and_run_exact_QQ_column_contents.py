from pathlib import Path
from fractions import Fraction
import json,subprocess,runpy,math
read=runpy.run_path('work/7682_exact_fixed_QQ_matrix_codec_and_controls.py')['decode_fixed_QQ_matrix'];toy='/tmp/as4-research/7682_exact_QQ_control_matrix.bin.gz';A=read(toy);out='work/7689_QQ_content_control_output.json';q=subprocess.run(['work/7688_exact_QQ_column_rational_contents',toy,out,A['raw_sha256']],capture_output=True,text=True);assert q.returncode==0,q.stderr;R=json.load(open(out))
for c,r in zip(A['columns'],R['columns']):
 nums=[abs(n)for d,N in c['values']for n in N];D=math.lcm(*(d for d,N in c['values']));G=math.gcd(*nums)if nums else 1
 if not nums:D=1
 assert Fraction(int(r['rational_content_numerator']),int(r['rational_content_denominator']))==Fraction(G,D)
cert={'status':'PASS_EXACT_QQ_COLUMN_RATIONAL_CONTENT_INDEPENDENT_TOY','columns':4,'zero_columns_use_content1':True};Path('work/7689_QQ_content_control_certificate.json').write_text(json.dumps(cert,indent=2)+'\n');print(cert['status'],flush=True)
N=json.load(open('work/7683_actual_exact_QQ_matrix_export_native.json'))
with open('work/7689_actual_exact_QQ_content.txt','w')as log:subprocess.run(['work/7688_exact_QQ_column_rational_contents','/tmp/as4-research/7683_actual_exact_fixed_kappa5_QQ_matrix.bin.gz','work/7689_actual_exact_QQ_column_contents.json',N['output_raw_sha256']],stdout=log,stderr=subprocess.STDOUT,check=True)
R=json.load(open('work/7689_actual_exact_QQ_column_contents.json'));print('ACTUAL_QQ_COLUMN_CONTENT',R['maximum_original_coefficient_bits'],R['maximum_primitive_coefficient_bits'],flush=True)
