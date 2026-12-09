"""Actual ALL30 necessary real Q components and Pf15 after ThreeL.
Only known baseunit contents removed; finite selections are discovery only.
100degree/40000bit/100kterms/1mproducts,120s stage/600s/2GiB.
"""
import hashlib,itertools,json,resource,signal,time
from flint import fmpq,fmpq_mpoly_ctx
from first_I_reflected_regular_points import ROOT,archive
SOURCE='research_inputs/first_I_diagonal_after_threeL_original_Q_cover_and_adapted_Pf15_integer_source.json.gz'
def build():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));data=archive(SOURCE)['records'];Q=data['verified_cover_unit_primitive'];PF=data['verified_Pf15_P'];C=fmpq_mpoly_ctx.get(('r','s'));r,s=C.gens();units=[r,s,s-1,s+1,r*r*s-1,r*r*s+3];products=0;maxbits=0;maxdeg=[0,0]
 def bound(p):
  nonlocal maxbits
  assert len(p.to_dict())<=100000
  for j,d in enumerate(p.degrees()):maxdeg[j]=max(maxdeg[j],int(d));assert d<=100
  for c in p.to_dict().values():maxbits=max(maxbits,abs(int(c.numerator)).bit_length(),int(c.denominator).bit_length());assert maxbits<=40000
  return p
 def mul(a,b):
  nonlocal products
  products+=1;assert products<=1000000;return bound(a*b)
 def normalize(row):
  row={m:p for m,p in row.items()if p};ledger=[]
  if not row:return row,ledger
  for k,U in enumerate(units):
   for repeat in range(100):
    G=U
    for p in row.values():
     G=G.gcd(p)
     if G.is_constant():break
    if G.is_constant():break
    new={}
    for m,p in row.items():assert not p%G;new[m]=bound(p//G);assert mul(new[m],G)==p
    assert not U%G and mul(U//G,G)==U;row=new;ledger.append([k,str(G)])
   else:raise AssertionError('100unitdivisions')
  pivot=next(iter(row.values()));lc=next(iter(pivot.to_dict().values()));assert lc;row={m:bound(p/lc)for m,p in row.items()};ledger.append(['rational_scalar',str(lc)]);return row,ledger
 m2=[tuple(v.count(j)for j in range(5))for v in itertools.combinations_with_replacement(range(5),2)];m4=[tuple(v.count(j)for j in range(5))for v in itertools.combinations_with_replacement(range(5),4)];idx={m:i for i,m in enumerate(m4)};quad=[];records=[]
 for i,raw in enumerate(Q['actual_original15Q_polynomial_both_y_components']):
  for part in range(2):
   row={m:C.from_dict({tuple(ab):fmpq(c)for ab,c in pair[part]})for m,pair in zip(m2,raw)};row,ledger=normalize(row);quad.append(row);records.append(['Q',i,part,ledger])
 def decode(row):return{tuple(m):C.from_dict({(a,b):fmpq(c)for a,b,c in coeff})for m,coeff in row}
 pf=[decode(row)for row in PF['actual_unit_normalized_Pf_rows']];P=decode(PF['actual_unit_normalized_mainP']);columns=[];labels=[]
 for i,row in enumerate(quad):
  for mon in m2:columns.append({idx[tuple(a+b for a,b in zip(m,mon))]:p for m,p in row.items()});labels.append(['Qreal',i,list(mon)])
 for i,row in enumerate(pf):columns.append({idx[m]:p for m,p in row.items()});labels.append(['Pf',i])
 targets=[]
 for k in [3,4]:targets.append({idx[tuple(a+int(j==k)for j,a in enumerate(m))]:p for m,p in P.items()})
 def enc(row):return[[int(m),[[int(a),int(b),str(c)]for(a,b),c in sorted(p.to_dict().items())]]for m,p in sorted(row.items())]
 result={'status':'EXACT_ACTUAL30_Q_REAL_COMPONENTS_BASEUNIT_NORMALIZED_AND_PF15','source':SOURCE,'source_sha256':hashlib.sha256((ROOT/SOURCE).read_bytes()).hexdigest(),'actual_columns':[enc(row)for row in columns],'actual_column_labels':labels,'actual_targets_P_ell_m':[enc(row)for row in targets],'phase4_monomials':m4,'quadric_baseunit_ledger':records,'quadric_r_degree_profile':[max((int(p.degrees()[0])for p in row.values()),default=-1)for row in quad],'quadric_s_degree_profile':[max((int(p.degrees()[1])for p in row.values()),default=-1)for row in quad],'native_products':products,'maximum_bits':maxbits,'maximum_degrees':maxdeg,'seconds':time.monotonic()-st};(ROOT/'work/global_real_Q_weighted_r_actual_source.json').write_text(json.dumps(result,indent=2)+'\n');signal.alarm(0);print('GLOBAL_REAL_Q_NORMALIZED',result['quadric_r_degree_profile'],'products',products,'seconds',result['seconds'],flush=True);return result
if __name__=='__main__':build()
