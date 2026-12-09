from pathlib import Path
import json,struct,time,sys
from fractions import Fraction
from flint import fmpq_mpoly_ctx,fmpq_mpoly
kctx=fmpq_mpoly_ctx.get(("k",))
def evaluate_k(text):
 p=fmpq_mpoly(text,kctx);assert all(c.denominator==1 for c in p.to_dict().values());return sum(int(c)*pow(k,int(ex[0]),prime)for ex,c in p.to_dict().items())%prime
st=time.monotonic();rawpath,residualpath,pivotpath,reportpath,prefix=sys.argv[1:6];prime=1000000007;k,tau=17,5
def read(path):
 raw=Path(path).read_bytes();magic,_,ns,nt=struct.unpack_from('<IIII',raw);assert magic==0x4153344B;pos=16;cols={};keys=[]
 for _ in range(ns+nt):
  key,nr=struct.unpack_from('<II',raw,pos);pos+=8;col={};keys.append(key)
  for _ in range(nr):
   row,nterms=struct.unpack_from('<QI',raw,pos);pos+=12;value=0
   for _ in range(nterms):
    ex,nc=struct.unpack_from('<II',raw,pos);pos+=8;co=int(raw[pos:pos+nc]);pos+=nc;assert ex>>16==0;value=(value+co*pow(k,ex&255,prime)*pow(tau,(ex>>8)&255,prime))%prime
   if value:col[row]=value
  cols[key]=col
 assert pos==len(raw);return ns,nt,keys,cols
ns,nt,keys,C=read(rawpath);_,_,rkeys,Expected=read(residualpath);tokens=list(map(int,Path(pivotpath).read_text().split()));_,count=tokens[:2];assert len(tokens)==2+2*count;targetkeys=keys[ns:];meta=json.load(open(reportpath));assert len(meta['target_unit_scales'])==nt
assert all(evaluate_k(v)for v in meta['inverted_coefficient_k_polynomials']),'DEGENERATE_FINITE_K_POINT_FOR_LOGGED_COEFFICIENT_UNIT'
for step in range(count):
 key,row=tokens[2+2*step:4+2*step];assert key in C and row in C[key],'FINITE_PIVOT_VANISHED';iv=pow(C[key][row],-1,prime);pivot={r:v*iv%prime for r,v in C[key].items()};del C[key]
 for j,col in C.items():
  c=col.get(row,0)
  if not c:continue
  for r,v in pivot.items():
   vv=(col.get(r,0)-c*v)%prime
   if vv:col[r]=vv
   elif r in col:del col[r]
 if (step+1)%100==0:print('INDEPENDENT_GF_PREFIX_REPLAY',step+1,'seconds',time.monotonic()-st,flush=True)
for key in rkeys:
 actual,expected=C[key],Expected[key]
 if key in targetkeys:
  unit=next(u for u in meta['target_unit_scales']if u['key']==key);numerator=evaluate_k(unit['coefficient_k_numerator']);denominator=evaluate_k(unit['coefficient_k_denominator']);assert numerator and denominator;scale=numerator*pow(denominator,-1,prime)%prime
  assert meta['unit_factors']==['k','tau','tau-2','tau-4','k^2-k*tau+2*k+1','k-1','k+1']
  for value,exponent in zip([k,tau,tau-2,tau-4,k*k-k*tau+2*k+1,k-1,k+1],unit['factor_powers']):scale=scale*pow(value,int(exponent),prime)%prime
  assert scale
  assert {r:v*scale%prime for r,v in actual.items()}==expected,('TARGET_UNIT_SCALE_OR_REDUCTION_MISMATCH',key)
 elif actual or expected:
  assert set(actual)==set(expected),('SOURCE_REDUCED_SUPPORT_MISMATCH',key)
  row=min(actual);scale=expected[row]*pow(actual[row],-1,prime)%prime;assert scale and all(expected[r]==scale*v%prime for r,v in actual.items()),('SOURCE_REDUCTION_NOT_PROPORTIONAL',key)
assert all(key in rkeys or not col for key,col in C.items()),'ACTIVE_SOURCE_DISAPPEARED_FROM_NATIVE_EXPORT'
out={'status':'PASS_INDEPENDENT_FINITE_AUDIT_OF_EVERY_RESIDUAL_COLUMN_AND_EXACT_TARGET_UNIT_SCALES_NOT_CHAR0_PROOF','prime':prime,'k':k,'tau':tau,'unit_pivots':count,'all_residual_columns_checked':len(rkeys),'targets_checked_with_recorded_exact_unit_scale':targetkeys,'source_columns_checked_up_to_nonzero_field_scale':True,'seconds':time.monotonic()-st,'scope':'DiagnosticindependentreplaywithordinaryGFGaussian elimination(nointegerprimitivecolumnnormalization), comparesnativefractionfreeprefixsourcecolumnsprojectivelyandtargetcolumnsEXACTafterunitcorrection. Characteristiczeroprefixproofstillnativeunitoperations; finiteauditnotlinearnecessity/genericupperrankproof.'};Path(prefix+'.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'seconds',out['seconds'],flush=True)
