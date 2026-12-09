from pathlib import Path
from fractions import Fraction
import json,struct,gzip,subprocess
import sympy as S
s=S.symbols('s');x=S.symbols('x');records=[]
e1=[0]*13
for i,e in [(0,-2),(1,-1),(2,1),(3,-1),(4,-1),(5,2),(7,-2),(8,1),(10,-1),(11,3),(12,-2)]:e1[i]=e
e2=[0]*13;e2[0]=1;e2[1]=2;e2[4]=1;e2[7]=-1
eT=[0]*13;eT[5]=1;eT[1]=-2;eT[8]=-1
# Native unknown-numerators are integer polynomials in original (kappa,tau).
columns=[(1,[(16,'-7/11',e1,{257:4,256:3,1:-16,0:-32}),(256,'2/3',e2,{257:1,0:1})]),(2,[(16,'1',[0]*13,{1:1,0:-3}),(256,'1',[0]*13,{1:1,0:-3})]),(6000,[(16,'1',[0]*13,{2:1,0:-9}),(256,'5/13',eT,{0:1})])]
raw=bytearray(struct.pack('<IIII',0x41533456,13,2,1))
for key,col in columns:
 raw+=struct.pack('<II',key,len(col))
 for word,q,e,poly in col:
  qb=q.encode();raw+=struct.pack('<QI',word,len(qb))+qb+struct.pack('<13q',*e)+struct.pack('<I',len(poly))
  for ex,c in sorted(poly.items(),reverse=True):b=str(c).encode();raw+=struct.pack('<II',ex,len(b))+b
Path('work/7042_fixed_kappa3_fixture.bin').write_bytes(raw);prefix='work/7042_fixed_kappa3_export'
with open(prefix+'.txt','w')as log:r=subprocess.run(['work/7041_specialize_kappa3_univariate','work/7042_fixed_kappa3_fixture.bin',prefix],stdout=log,stderr=subprocess.STDOUT)
assert r.returncode==0,Path(prefix+'.txt').read_text();meta=json.load(gzip.open(prefix+'_column_units.json.gz','rt'));data=gzip.decompress(Path(prefix+'_raw_univariate.bin.gz').read_bytes());assert struct.unpack_from('<IIII',data)==(0x4153344B,0,2,1);at=16;out={}
for _ in range(3):
 key,nr=struct.unpack_from('<II',data,at);at+=8;col={}
 for _ in range(nr):
  word,nn=struct.unpack_from('<QI',data,at);at+=12;p=S.Integer(0)
  for _ in range(nn):ex,nc=struct.unpack_from('<II',data,at);at+=8;assert ex<256;c=int(data[at:at+nc]);at+=nc;p+=c*s**ex
  col[word]=p
 out[key]=col
assert at==len(data)
oldF=[S.Integer(3),s,s-2,s-4,16-3*s,S.Integer(2),S.Integer(4),8*s-12,16*s+12,S.Integer(1),S.Integer(5),S.Integer(-5),S.Integer(23)];g=[s,s-2,s-4,3*s-16,2*s-3,4*s+3];negative=False
for (key,col),m in zip(columns,meta['columns']):
 assert key==m['key'];gamma=S.Rational(m['QQscalar'])
 for f,e in zip(g,m['factor_powers']):gamma*=f**e
 for word,q,e,poly in col:
  N=sum(S.Integer(c)*S.Integer(3)**(ex&255)*s**(ex>>8)for ex,c in poly.items());old=S.Rational(q)*N
  for f,ee in zip(oldF,e):old*=f**ee
  expected=out[key].get(word,S.Integer(0));assert S.cancel(gamma*old-expected)==0,(key,word)
  if key==6000 and word==256:
   changed=old*2;assert S.cancel(gamma*changed-expected)!=0;negative=True
assert negative and out[2]=={} and meta['columns'][1]['zero_column_multiplier_one'];report=json.load(open(prefix+'_report.json'));assert report['exact_known_factor_extractions']>0 and report['zero_specialized_entry_records']==3 and report['unused_second_variable_degrees_zero']
r=dict(status='PASS_EXACT_KAPPA3_COLUMN_EXPORT_AGAINST_INDEPENDENT_FULL_ORIGINAL13_FACTOR_RATIONAL_FUNCTIONS_SIGNED_POWERS_NEW_KNOWN_FACTOR_EXTRACTION_ZERO_COLUMN_AND_ACTUAL_TARGET_CHANGE_REJECTION',all_original_entries_rational_identity_checked=6,integer_output_decoded=True,entire_zero_source_column_multiplier_one=True,actual_target_only_scalar_change_rejected=True,scope='Symbolic specialization/column-unit controls only. Not real source membership or kappa3 AS exclusion.')
Path('work/7042_fixed_kappa3_export_controls.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'])
