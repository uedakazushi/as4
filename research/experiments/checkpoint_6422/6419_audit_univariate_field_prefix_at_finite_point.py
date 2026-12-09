from pathlib import Path
import json,struct,time,sys
from fractions import Fraction
from flint import fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();rawpath,residualpath,pivotpath,reportpath,prefix=sys.argv[1:6];prime=1000000007;k=int(sys.argv[6])if len(sys.argv)>6 else 17;tau=int(sys.argv[7])if len(sys.argv)>7 else 5;ctx=fmpq_mpoly_ctx.get(('k','tau'))
def evaluate(text):
 p=fmpq_mpoly(text,ctx)
 return sum(int(c.numerator)*pow(int(c.denominator),-1,prime)*pow(k,int(e[0]),prime)*pow(tau,int(e[1]),prime)for e,c in p.to_dict().items())%prime
def read(path):
 raw=Path(path).read_bytes();magic,_,ns,nt=struct.unpack_from('<IIII',raw);assert magic in [0x4153344B,0x4153344D];pos=16;keys=[];cols={};kp={};tp={}
 for j in range(ns+nt):
  key,nr=struct.unpack_from('<II',raw,pos);pos+=8;assert key not in cols;keys.append(key);col={}
  for _ in range(nr):
   row,nn=struct.unpack_from('<QI',raw,pos);pos+=12;value=0
   for _ in range(nn):
    if magic==0x4153344B:
     ex,nc=struct.unpack_from('<II',raw,pos);pos+=8;assert ex>>16==0;a,b=ex&255,ex>>8
    else:a,b,nc=struct.unpack_from('<III',raw,pos);pos+=12
    c=int(raw[pos:pos+nc]);pos+=nc
    if a not in kp:kp[a]=pow(k,a,prime)
    if b not in tp:tp[b]=pow(tau,b,prime)
    value=(value+c*kp[a]*tp[b])%prime
   if value:col[row]=value
  cols[key]=col
 assert pos==len(raw);return ns,nt,keys,cols
ns,nt,keys,C=read(rawpath);_,rt,rkeys,expected=read(residualpath);assert rt==nt;targets=keys[ns:];meta=json.load(open(reportpath));assert len(meta['target_unit_scales'])==nt
assert all(evaluate(p)for p in meta['inverted_coefficient_k_polynomials']),'DEGENERATE_POINT_ON_LOGGED_POLE'
tokens=list(map(int,Path(pivotpath).read_text().split()));_,count=tokens[:2];assert len(tokens)==2+2*count
for step in range(count):
 key,row=tokens[2+2*step:4+2*step];assert key in C and C[key].get(row,0),'DEGENERATE_FINITE_POINT_PIVOT'
 iv=pow(C[key][row],-1,prime);pivot={r:v*iv%prime for r,v in C[key].items()};del C[key]
 for j,col in C.items():
  c=col.get(row,0)
  if not c:continue
  for r,v in pivot.items():
   q=(col.get(r,0)-c*v)%prime
   if q:col[r]=q
   elif r in col:del col[r]
 if(step+1)%25==0:print('INDEPENDENT_FINITE_FIELD_PIVOTS',step+1,'seconds',time.monotonic()-st,flush=True)
for key in rkeys:
 a,b=C[key],expected[key]
 if key in targets:
  u=next(u for u in meta['target_unit_scales']if u['key']==key);n=evaluate(u['coefficient_k_numerator']);d=evaluate(u['coefficient_k_denominator']);assert n and d;scale=n*pow(d,-1,prime)%prime
  for f,e in zip(meta['unit_factors'],u['factor_powers']):scale=scale*pow(evaluate(f),int(e),prime)%prime
  assert scale and{r:v*scale%prime for r,v in a.items()}==b,('ACTUAL_TARGET_RF_UNIT_MISMATCH',key)
 elif a or b:
  assert set(a)==set(b),('ACTUAL_SOURCE_SUPPORT_MISMATCH',key)
  r=min(a);scale=b[r]*pow(a[r],-1,prime)%prime;assert scale and all(b[r]==scale*v%prime for r,v in a.items()),('ACTUAL_SOURCE_PROJECTIVE_MISMATCH',key)
assert all(key in rkeys or not col for key,col in C.items()),'NATIVE_DROPPED_NONZERO_ACTUAL_SOURCE'
report={'status':'PASS_INDEPENDENT_ORDINARY_FINITE_GAUSS_ALL_ACTUAL_SOURCE_COLUMNS_AND_EXACT_TARGET_RF_UNITS','prime':prime,'serialized_k':k,'serialized_tau':tau,'point_scope':'For rational_tau_field pipeline serialized k is ORIGINAL tau, original k fixed2; second serialized parameter is unused.','source_pivots':count,'all_residual_columns_checked':len(rkeys),'all_target_keys_checked_with_exact_unit':targets,'all_logged_inverse_polynomials_nonzero_at_point':True,'scope':'Finite diagnostic only; characteristic-zero proof still requires native exact elementary operations, original source binding, actual target zero and closed parameter domain coverage.','seconds':time.monotonic()-st};Path(prefix+'.json').write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True)
