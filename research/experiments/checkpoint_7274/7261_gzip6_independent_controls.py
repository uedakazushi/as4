from pathlib import Path
import struct,gzip,json,subprocess,hashlib,sympy as S
from functools import reduce
k,t=S.symbols('k tau');factors=[S.Poly(S.sympify(x,locals={'k':k,'tau':t}),k,t,domain='ZZ')for x in json.load(open('work/7172_fifteen_known_AS_unit_inventory.json'))['unit_factors']]
N=k*k+k*t+t*t+k+t+1;C10={16:k+2,256:S.Integer(1),4096:k+t+5,16777216:N};C11={16:2*k+1,256:S.Integer(2),4096:2*(k+t+5),65536:S.Integer(1)}
def combination(a,b,extra=False):
 return {w:S.expand(a*C10.get(w,0)+b*C11.get(w,0)+(k+t+11 if extra and w==1048576 else 0))for w in set(C10)|set(C11)|({1048576}if extra else set())}
cols=[(10,C10),(11,C11),(12,C11),(13,{}),(6000,combination(k+t,k-1,True)),(6001,combination(1,k)),(6002,{})]
def encode(cols,ns):
 raw=bytearray(struct.pack('<IIII',0x41533456,15,ns,len(cols)-ns))
 for key,c in cols:
  c={w:S.expand(p)for w,p in c.items()if p!=0};raw+=struct.pack('<II',key,len(c))
  for w,p in sorted(c.items()):
   p=S.Poly(p,k,t,domain='ZZ');q,p=p.primitive()
   if p.LC()<0:q=-q;p=-p
   ex=[0]*15
   for i,f in enumerate(factors):
    while p.total_degree()>0:
     d,r=p.div(f)
     if not r.is_zero:break
     assert all(x.q==1 for x in d.coeffs());p=S.Poly(d,k,t,domain='ZZ');ex[i]+=1
   b=str(q).encode();terms=p.terms();raw+=struct.pack('<QI',w,len(b))+b+struct.pack('<15q',*ex)+struct.pack('<I',len(terms))
   for(a,b),v in terms:
    z=str(v).encode();raw+=struct.pack('<II',a|(b<<8),len(z))+z
 return raw
raw=encode(cols,4);src=Path('work/7261_control_four_sources_three_targets_fixture.bin');src.write_bytes(raw);expected=hashlib.sha256(raw).hexdigest();weights=Path('work/7261_control_startup_completion.txt');weights.write_text('1 16 0 2\n11 -1/3 '+' '.join(['0']*15)+'\n10 2/3 '+' '.join(['0']*15)+'\n');pivots=Path('work/7261_control_two_prescribed_pivots.txt');pivots.write_text('0 2\n10 16\n11 256\n');prefix='work/7261_control_two_pivot_batch'
with open(prefix+'.txt','w')as log:subprocess.run(['work/7261_traced_R15_batch_gzip6_prefix',str(src),prefix,'100',str(pivots),'compact-only',str(weights),'-','-','-','2'],stdout=log,stderr=subprocess.STDOUT,check=True)
def decode(data):
 at=16;ns,nt=struct.unpack_from('<II',data,8);out={}
 for _ in range(ns+nt):
  key,n=struct.unpack_from('<II',data,at);at+=8;c={}
  for _ in range(n):
   w,l=struct.unpack_from('<QI',data,at);at+=12;q=S.Rational(data[at:at+l].decode());at+=l;e=struct.unpack_from('<15q',data,at);at+=120;nn,=struct.unpack_from('<I',data,at);at+=4;N=0
   for _ in range(nn):
    packed,l=struct.unpack_from('<II',data,at);at+=8;v=int(data[at:at+l]);at+=l;N+=v*k**(packed&255)*t**(packed>>8)
   c[w]=q*N*S.prod(f.as_expr()**a for f,a in zip(factors,e))
  out[key]=c
 assert at==len(data)
 return out
childbytes=gzip.open(prefix+'_factorized.bin.gz','rb').read();child=decode(childbytes);assert set(child)=={6000,6001,6002}and child[6001]==child[6002]=={};assert S.expand(child[6000][1048576]-(k+t+11))==0;assert set(child[6000])=={1048576};report=json.load(open(prefix+'_report.json'));assert report['unit_pivots']==2 and report['completion_events']==1 and report['residual_sources']==0
original=decode(raw);Cp=decode(gzip.open(prefix+'_op_0_pivot.bin.gz','rb').read())[10];D=decode(gzip.open(prefix+'_op_0_original_destination.bin.gz','rb').read())[10]
for w in set(Cp)|set(C10)|set(C11):assert S.cancel(Cp.get(w,0)-S.Rational(2,3)*C10.get(w,0)+S.Rational(1,3)*C11.get(w,0))==0
for w in C10:assert S.cancel(D[w]-C10[w])==0
# An independent literal formula reconstructs every original rational value.
ops=[]
for i in range(2):
 cp=decode(gzip.open(prefix+f'_op_{i}_pivot.bin.gz','rb').read());key=next(iter(cp));B=cp[key];lam=decode(gzip.open(prefix+f'_op_{i}_multipliers.bin.gz','rb').read());oldfile=Path(prefix+f'_op_{i}_original_destination.bin.gz');old=decode(gzip.open(oldfile,'rb').read())[key]if oldfile.exists()else B;ops.append((key,B,lam,old))
for key,col in original.items():
 removed=next((i for i,o in enumerate(ops)if o[0]==key),None);limit=2 if removed is None else removed;v=dict(child.get(key,{}))if removed is None else dict(ops[removed][3])
 for i in reversed(range(limit)):
  _,B,lam,_=ops[i];a=next(iter(lam[key].values()),S.Integer(0))
  for w,N in B.items():v[w]=v.get(w,0)+a*N
 for w in set(v)|set(col):assert S.cancel(v.get(w,0)-col.get(w,0))==0
for level in [1,3]:
 out=f'work/7261_control_restored_parent_level{level}.bin.gz'
 with open(f'work/7261_control_inverse_level{level}.txt','w')as log:subprocess.run(['work/7250_single_pass_R15_batch_inverse',prefix+'_factorized.bin.gz',prefix,out,f'work/7261_control_inverse_level{level}.json',expected,str(level)],stdout=log,stderr=subprocess.STDOUT,check=True)
 assert gzip.open(out,'rb').read()==raw
bad=child.copy();bad[6000]=dict(child[6000]);bad[6000][1048576]+=1;Path('work/7261_control_actual_retained_target_plus_one.bin').write_bytes(encode(list(bad.items()),0))
with open('work/7261_control_actual_target_negative.txt','w')as log:p=subprocess.run(['work/7250_single_pass_R15_batch_inverse','work/7261_control_actual_retained_target_plus_one.bin',prefix,'work/7261_control_bad_parent.bin.gz','work/7261_control_bad_parent_report.json',expected,'1'],stdout=log,stderr=subprocess.STDOUT)
assert p.returncode!=0 and not Path('work/7261_control_bad_parent_report.json').exists()
r=dict(status='PASS_INDEPENDENT_SYMPY_TWO_PIVOTS_SOURCE_COMPLETION_ALL_ORIGINAL_COLUMNS_SINGLE_PASS_FULL_BYTES_TWO_GZIP_LEVELS_ZERO_OMITTED_SOURCES_ZERO_TARGETS_AND_ACTUAL_TARGET_PLUS_ONE_REJECTION',original_raw_sha256=expected,child_raw_sha256=hashlib.sha256(childbytes).hexdigest(),original_sources=4,original_targets=3,unit_pivots=2,completion_events=1,nonpivot_source_collapses_to_zero_key=12,initial_zero_source_key=13,final_zero_target_keys=[6001,6002],every_original_source_target_rational_value_independently_reconstructed=True,entire_parent_raw_bytes_identical_both_gzip_levels=[1,3],actual_retained_target_integer_plus_one_rejected_by_expected_parent_sha=True,native_all_actual_Gaussian_ZZ_identities=report['batch_all_actual_Gaussian_ZZ_identities'],scope='Small multi-stage controls only. Gzip6encodingcontrols only; actualnewprimary283batchnotyetprocessed.');Path('work/7261_control_batch_inverse_independent_controls.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'])
