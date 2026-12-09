from pathlib import Path
from fractions import Fraction
import struct,gzip,json,subprocess,hashlib,sympy as S
k,t=S.symbols('k tau');g=k+5;h=2*k+1;f=k+t;z=[0]*15;et=z.copy();et[1]=1;u=z.copy();u[6]=1;ut=et.copy();ut[6]=1
cols=[(10,[(16,h,et),(256,h,z),(4096,g,z)]),(11,[(16,h,ut),(256,h,u),(4096,g,u)]),(6000,[(16,f*h,et),(256,f*h,z),(4096,f*g,z)])]
def encode(cols):
 raw=bytearray(struct.pack('<IIII',0x41533456,15,2,1))
 for key,c in cols:
  raw+=struct.pack('<II',key,len(c))
  for w,N,e in c:
   terms=S.Poly(S.expand(N),k,t).terms();raw+=struct.pack('<QI',w,1)+b'1'+struct.pack('<15q',*e)+struct.pack('<I',len(terms))
   for(a,b),v in terms:
    v=str(v).encode();raw+=struct.pack('<II',a|(b<<8),len(v))+v
 return raw
raw=encode(cols);Path('work/7228_original_domain_fixture.bin').write_bytes(raw);lines=['2','2 16','16 1 1 '+' '.join(['0']*15),'256 -1 tau '+' '.join(['0']*15),'2 256','256 1 k+5 '+' '.join(['0']*15),'4096 -1 2*k+1 '+' '.join(['0']*15)];literal=Path('work/7228_two_triangular_relations.txt');literal.write_text('\n'.join(lines)+'\n')
prefix='work/7228_domain_projection_control'
with open(prefix+'.txt','w')as log:subprocess.run(['work/7226_stream_R15_domain_row_projection','work/7228_original_domain_fixture.bin',str(literal),prefix],stdout=log,stderr=subprocess.STDOUT,check=True)
with open('work/7228_domain_inverse_control.txt','w')as log:subprocess.run(['work/7227_inverse_R15_domain_row_projection',prefix+'_factorized.bin.gz',str(literal),'work/7228_restored_parent.bin.gz','work/7228_domain_inverse_native.json'],stdout=log,stderr=subprocess.STDOUT,check=True)
assert gzip.open('work/7228_restored_parent.bin.gz','rb').read()==raw
bad=[(key,[(w,N+(1 if key==6000 and w==256 else 0),e)for w,N,e in c])for key,c in cols];Path('work/7228_actual_target_plus_one.bin').write_bytes(encode(bad))
with open('work/7228_target_negative.txt','w')as log:p=subprocess.run(['work/7226_stream_R15_domain_row_projection','work/7228_actual_target_plus_one.bin',str(literal),'work/7228_target_negative'],stdout=log,stderr=subprocess.STDOUT)
assert p.returncode!=0 and not Path('work/7228_target_negative_factorized.bin.gz').exists()
# Independent symbolic positive witness and both triangular row identities.
C=S.Matrix([t*h,h,g]);T=f*C
for V in [C,T]:assert S.expand(V[0]-t*V[1])==0 and S.expand(g*V[1]-h*V[2])==0
assert all(S.expand(v)==0 for v in T-f*C)
point={k:-5,t:7};assert T.subs(point)==f.subs(point)*C.subs(point)
# A closed-fiber converse is false even when every original polynomial row identity holds.
BadC=g*C;BadT=C
for V in [BadC,BadT]:assert S.expand(V[0]-t*V[1])==0 and S.expand(g*V[1]-h*V[2])==0
assert BadC.subs(point)==S.zeros(3,1) and BadT.subs(point)!=S.zeros(3,1);assert BadC[2].subs(point)==BadT[2].subs(point)==0
r=dict(status='PASS_TRIANGULAR_UNIT_AND_UNKNOWN_NONUNIT_DOMAIN_ROW_PROJECTION_ENTIRE_INVERSE_BYTES_ACTUAL_TARGET_NEGATIVE_AND_INDEPENDENT_POSITIVE_LIFT_FIBER_CONVERSE_COUNTEREXAMPLE',original_raw_sha256=hashlib.sha256(raw).hexdigest(),row_relations=['V16-tau*V256=0','(k+5)*V256-(2*k+1)*V4096=0'],unknown_nonunit='k+5',known_factor_set_unchanged=True,exact_quotient_reconstruction_not_unknown_localization=True,entire_inverse_parent_bytes_identical=True,actual_target_numerator_integer_plus_one_rejected=True,uniform_positive_witness='k+tau',special_fiber_converse_false_at={'k':-5,'tau':7},scope='Small independent controls only; not actualsixrow primaryprojection orASclassification.');Path('work/7228_triangular_domain_row_projection_controls.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'])
