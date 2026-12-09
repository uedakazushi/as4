from pathlib import Path
from fractions import Fraction
import json,gzip,hashlib,subprocess,sympy as S
exec(Path('work/7664_fixed_GF_matrix_codec.py').read_text());h=Path('work/7347_exact_closed_point_independent_control.py').read_text();exec(h[:h.index('cols=[')]);P=1009;K=5;delta=k*k-k*t+2*k+1;B1={16:(k+t)/(k*(t-2)),256:(k+t+1)/delta};B2={16:(k*t+3)/(t-4),256:(k+2*t)/((k-3)**2*t)};L1={10:(k+1)/(t-2),11:k-5,6000:k*t+2,6001:(k+t)/delta};L2={10:(k+t)/delta,11:k-5,6000:(t+3)/(k-8),6001:(k*t+1)/t};base=[(10,{16:(k*k+t)/(7*delta),256:(k*t+1)/(t-2)**2,4096:(k+t)/(k-8)}),(11,{16:(k-5)*(k+t),256:(k-5)*(t+1)}),(6000,{w:S.cancel(L1[6000]*B1[w]+L2[6000]*B2[w])for w in [16,256]}),(6001,{16:(k*t+5)/(t-4),256:(k+t)/(k-3)})];files={}
for name,cols,ns in [('parent',base,2),('B1',[(4000000000,B1)],1),('B2',[(4000000000,B2)],1),('L1',[(key,{8858374144:v})for key,v in L1.items()],0),('L2',[(key,{8590983424:v})for key,v in L2.items()],0)]:
 raw=encode(cols,ns);f=f'work/7664_{name}.bin.gz';Path(f).write_bytes(gzip.compress(raw,mtime=0));files[name]=(f,hashlib.sha256(raw).hexdigest())
rows='work/7664_control_rows.txt';Path(rows).write_text('2\n16\n256\n');prefix='work/7664_positive';args=['work/7663_export_fixed_kappa5_GF_univariate_matrix',files['parent'][0],str(P),'5',rows,files['B1'][0],files['B1'][1],files['B2'][0],files['B2'][1],files['L1'][0],files['L1'][1],files['L2'][0],files['L2'][1],prefix,files['parent'][1]]
with open(prefix+'.txt','w')as f:subprocess.run(args,stdout=f,stderr=subprocess.STDOUT,check=True)
R=json.load(open(prefix+'_report.json'));A=decode_fixed_GF_matrix(prefix+'_matrix.bin.gz');assert A['raw_sha256']==R['output_raw_sha256']and(A['prime'],A['kappa'],A['rows'],A['sources'],A['targets'])==(1009,5,2,2,2);SF=[t,t-2,t-4,36-5*t,10*t-24,26*t+24];checks=0

def qm(q):q=Fraction(q);assert q.denominator%P;return q.numerator%P*pow(q.denominator,-1,P)%P
for i,F in enumerate(SF):assert A['known_linear_factors'][i]==[qm(S.Poly(F,t).nth(j))for j in range(2)]
for c,(key,C)in zip(A['columns'],base):
 assert c['key']==key;scale=S.prod(F**e for F,e in zip(SF,c['known_unit_scale_exponents']))
 for j,w in enumerate([16,256]):
  expected=S.cancel(scale*(C.get(w,0)-L1[key]*B1[w]-L2[key]*B2[w]).subs(k,5));poly=S.Poly(expected,t,domain='QQ');terms={int(a):qm(q)for(a,),q in poly.as_dict().items()};co=[terms.get(a,0)for a in range(max(terms,default=-1)+1)]
  while co and not co[-1]:co.pop()
  assert c['polynomial_coefficients'][j]==co,(key,w);checks+=1
assert all(not F for F in A['columns'][1]['polynomial_coefficients'])and all(not F for F in A['columns'][2]['polynomial_coefficients']);negative=[]
for name,idx in [('wrong_parent_SHA',14),('wrong_B1_SHA',6),('wrong_B2_SHA',8),('wrong_L1_SHA',10),('wrong_L2_SHA',12)]:
 a=list(args);a[idx]='0'*64;a[13]='work/7664_reject_'+name
 with open(a[13]+'.txt','w')as f:p=subprocess.run(a,stdout=f,stderr=subprocess.STDOUT)
 assert p.returncode and not Path(a[13]+'_report.json').exists();negative.append(name)
for n in [1,8]:
 a=list(args);f=f'work/7664_missing_trailer{n}.bin.gz';Path(f).write_bytes(Path(files['parent'][0]).read_bytes()[:-n]);a[1]=f;a[13]=f'work/7664_reject_trailer{n}'
 with open(a[13]+'.txt','w')as out:p=subprocess.run(a,stdout=out,stderr=subprocess.STDOUT)
 assert p.returncode and not Path(a[13]+'_report.json').exists();negative.append('missing_trailer'+str(n))
a=list(args);a[2]='1000';a[13]='work/7664_reject_composite_prime'
with open(a[13]+'.txt','w')as f:p=subprocess.run(a,stdout=f,stderr=subprocess.STDOUT)
assert p.returncode and not Path(a[13]+'_report.json').exists();negative.append('composite_prime')
cert=dict(status='PASS_FIXED_KAPPA5_GF_POLYNOMIAL_EXPORT_INDEPENDENT_SYMPY_KNOWN_UNIT_COLUMN_SCALES_SOURCE_TARGET_ROLES_SPECIALIZED_ZERO_COLUMNS_ALL_RAW_PINS_TRAILERS_AND_PRIMALITY',all_independent_polynomial_cells=checks,prime=P,specialization_kappa=5,negative_controls=negative,scope='Small independent fixtures only. Full actual GF matrix still pending; no characteristic-zero source membership or AS conclusion.');Path('work/7664_fixed_GF_export_independent_control_certificate.json').write_text(json.dumps(cert,indent=2)+'\n');print(cert['status'],checks,flush=True)
