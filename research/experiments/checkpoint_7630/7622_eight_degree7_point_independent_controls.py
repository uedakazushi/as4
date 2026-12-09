from pathlib import Path
from fractions import Fraction
import json,gzip,hashlib,subprocess,sympy as S
h=Path('work/7347_exact_closed_point_independent_control.py').read_text();exec(h[:h.index('cols=[')]);raw=Path('work/7347_exact_control_input.bin').read_bytes();sha=hashlib.sha256(raw).hexdigest();prefix='work/7622_control_eight_degree7_points';args=['work/7621_eight_degree7_exact_QQ_points','work/7347_exact_control_input.bin',prefix,sha]
with open(prefix+'.txt','w')as f:subprocess.run(args,stdout=f,stderr=subprocess.STDOUT,check=True)
R=json.load(open(prefix+'.json'));cols={10:{16:(k*k+t)/(k*(k-1)),256:(k-3)*(3*k-1)*(k+t)/t**2,4096:S.Rational(-3,7)},6000:{16:(k-5)*(k+t),256:(k*t+1)/(t-2)**2}};checks=0
for c in R['points']:
 K,T,ns,nt,C,words=decodepoint(c['cache']);assert(ns,nt)==(1,1)
 for key,col in cols.items():
  for w,F in col.items():assert S.Rational(C[key].get(w,0))==S.cancel(F.subs({k:K,t:T}));checks+=1
negative=[]
for count in [1,8]:
 file=f'work/7622_missing_trailer{count}.bin.gz';Path(file).write_bytes(gzip.compress(raw)[:-count]);p=f'work/7622_reject_trailer{count}'
 with open(p+'.txt','w')as f:r=subprocess.run([args[0],file,p,sha],stdout=f,stderr=subprocess.STDOUT)
 assert r.returncode and not Path(p+'.json').exists();negative.append(f'missing_trailer{count}')
p='work/7622_reject_parent_SHA'
with open(p+'.txt','w')as f:r=subprocess.run([args[0],args[1],p,'0'*64],stdout=f,stderr=subprocess.STDOUT)
assert r.returncode and not Path(p+'.json').exists();negative.append('wrong_parent_RAW_SHA')
Path('work/7622_eight_degree7_point_independent_controls.json').write_text(json.dumps(dict(status='PASS_EIGHT_DEGREE7_EXACT_QQ_POINTS_INDEPENDENT_SYMPY_ALL_VALUES_AND_STRICT_SHA_TRAILER_NEGATIVES',exact_cell_evaluation_checks=checks,negative_controls=negative),indent=2)+'\n');print('PASS_EIGHT_DEGREE7_POINT_CONTROLS',checks,flush=True)
