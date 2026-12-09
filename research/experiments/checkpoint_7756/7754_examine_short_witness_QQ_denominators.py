from pathlib import Path
import runpy,math,json,sympy as S,time
read=runpy.run_path('work/7714_convert_QQ_scaled_witness_to_physical_R5.py')['read_QQ_witness'];out=[]
for path in ['/tmp/as4-research/7731_original_PL_full516_QQ_witness.bin.gz','/tmp/as4-research/7746_fresh_original_B_full495_QQ_witness.bin.gz']:
 W=read(path)
 for T in W['weights']:
  D=math.lcm(*(r['den']for r in T['weights']));initial=D;small=[]
  for p in S.primerange(2,10000):
   e=0
   while D%p==0:D//=p;e+=1
   if e:small.append([p,e])
  out.append({'family':Path(path).name,'target_key':T['key'],'LCM_bits':initial.bit_length(),'small_prime_factors':small,'remaining_bits':D.bit_length(),'remaining_is_one':D==1,'interpretation':'Diagnostic on fixed kappa5 constants only; no generic-kappa denominator or unit theorem.'})
Path('work/7754_short_QQ_denominator_diagnostic.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
