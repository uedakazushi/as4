"""Exact unit-pivot quadratic coefficient frame in actualphysicalh/u phases.
Only declaredworkingunits (optionallycompletedL/H/q0strata) inverted.
100degree/40000bit/100kterms/1mproducts/120sstage/600s/2GiB.
"""
import argparse,itertools,json,resource,signal,time
from flint import fmpq,fmpq_mpoly_ctx
from first_I_reflected_regular_points import ROOT

def run(open_known=False):
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));src=json.load(open(ROOT/'work/SFU_h_u_original_real_Q_source.json'));C=fmpq_mpoly_ctx.get(('h','u'));h,u=C.gens();z,o=C.constant(0),C.constant(1);Z=(z,o);O=(o,o);units=[h,u,h-1,h+1,u-1,u+1,u*u+1,h*h+h+1]
 if open_known:units +=[h-u,h+u,h*u-1,h*u+1,u**4+1,3*u*u-2,2*u*u-3]
 products=0;maxdeg=[0,0];maxbits=0;unitcache={}
 def bound(p):
  nonlocal maxbits
  dd=p.to_dict();assert len(dd)<=100000
  for j,d in enumerate(p.degrees()):maxdeg[j]=max(maxdeg[j],int(d));assert d<=100
  for q in dd.values():maxbits=max(maxbits,abs(int(q.numerator)).bit_length(),int(q.denominator).bit_length());assert maxbits<=40000
  return p
 def pmul(a,b):
  nonlocal products
  products+=1;assert products<=1000000;return bound(a*b)
 def norm(n,d):
  assert d
  if not n:return Z
  g=n.gcd(d);n=n//g;d=d//g;lc=d.leading_coefficient();return(bound(n/lc),bound(d/lc))
 def mul(A,B):
  if not A[0]or not B[0]:return Z
  a,b=A;c,d=B;g=a.gcd(d);q=c.gcd(b);return norm(pmul(a//g,c//q),pmul(b//q,d//g))
 def neg(A):return(-A[0],A[1])
 def add(A,B):
  if not A[0]:return B
  if not B[0]:return A
  a,b=A;c,d=B;g=b.gcd(d);return norm(bound(pmul(a,d//g)+pmul(c,b//g)),pmul(b,d//g))
 def inv(A):assert A[0];return norm(A[1],A[0])
 def unitpoly(p):
  if not p:return None
  key=str(p)
  if key in unitcache:return unitcache[key]
  value=p;rec=[]
  for j,f in enumerate(units):
   count=0
   while not value.is_constant()and not value%f:value=value//f;count+=1;assert count<=100
   if count:rec.append([j,count])
  answer={'workingunit_powers':rec,'nonzero_numeric_remainder':str(value)}if value.is_constant()and value else None;unitcache[key]=answer;return answer
 m2=[tuple(v.count(j)for j in range(5))for v in itertools.combinations_with_replacement(range(5),2)];original=[]
 for row in src['actual_Q_rows']:
  data={tuple(m):C.from_dict({(a,b):fmpq(c)for a,b,c in co})for m,co in row};original.append([(data.get(m,z),o)for m in m2])
 R=[[c for c in row]for row in original];W=[[O if i==j else Z for j in range(30)]for i in range(30)];piv=[];records=[];rank=0
 while rank<15:
  signal.alarm(120);candidates=[]
  for i in range(rank,30):
   for j in range(15):
    if j in piv or not R[i][j][0]:continue
    record=unitpoly(R[i][j][0])
    if record is not None:
     n,d=R[i][j];score=(max(map(int,n.degrees()))+max(map(int,d.degrees())),len(n.to_dict())+len(d.to_dict()),j,i);candidates.append((score,i,j,record))
  if not candidates:break
  _,i,j,record=min(candidates);R[rank],R[i]=R[i],R[rank];W[rank],W[i]=W[i],W[rank];value=R[rank][j];iv=inv(value);R[rank]=[mul(c,iv)for c in R[rank]];W[rank]=[mul(c,iv)for c in W[rank]]
  for i in range(30):
   if i==rank or not R[i][j][0]:continue
   factor=R[i][j];R[i]=[add(c,neg(mul(factor,q)))for c,q in zip(R[i],R[rank])];W[i]=[add(c,neg(mul(factor,q)))for c,q in zip(W[i],W[rank])]
  piv.append(j);records.append({'phase_monomial':list(m2[j]),'actual_pivot_numerator':str(value[0]),'actual_pivot_denominator':str(value[1]),'pivot_numerator_unit_ledger':record});rank+=1;print('EXACT_HU_QUADRIC_UNIT_PIVOT',rank,'monomial',m2[j],'products',products,'degrees',maxdeg,'seconds',time.monotonic()-st,flush=True);assert time.monotonic()-st<600
 remaining=[i for i in range(rank,30)if any(c[0]for c in R[i])];allspan=False
 if not remaining:
  for i,row in enumerate(original):
   for j,c in enumerate(row):
    value=Z
    for k,p in enumerate(piv):value=add(value,mul(row[p],R[k][j]))
    assert value==c,('ALL450_ORIGINAL_Q_FRAME_RECONSTRUCTION',i,j)
  for i in range(rank):
   for j in range(15):
    value=Z
    for k,c in enumerate(W[i]):value=add(value,mul(c,original[k][j]))
    assert value==R[i][j],('POSITIVE_FRAME_FROM_ORIGINAL_Q',i,j)
  allspan=True
 def enc(A):return{'real':[[list(map(int,m)),str(q)]for m,q in sorted(A[0].to_dict().items())],'imag':[],'den':[[list(map(int,m)),str(q)]for m,q in sorted(A[1].to_dict().items())]}
 out={'status':'EXACT_HU_UNIT_QUADRIC_FRAME_COMPLETE'if allspan else'PARTIAL_UNIT_QUADRIC_ELIMINATION_NOT_FULL_FRAME','open_known_strata':open_known,'unit_factor_order':list(map(str,units)),'rank':rank,'actual_phase_monomials':list(map(list,m2)),'actual_pivot_columns':piv,'actual_pivot_unit_records':records,'actual_necessary_quadric_frame':[[enc(c)for c in row]for row in R[:rank]],'actual_positive_original30Q_weights':[[enc(c)for c in row]for row in W[:rank]],'actual_unresolved_rows':[[enc(c)for c in R[i]]for i in remaining],'actual_unresolved_positive_original30Q_weights':[[enc(c)for c in W[i]]for i in remaining],'unresolved_original_row_indices':remaining,'all450_old_and_all_frame_positive_coefficients_exact':allspan,'native_polynomial_products':products,'native_max_degrees':maxdeg,'native_max_coefficient_bits':maxbits,'scope':'Nativeworkingunitrowops only,not arbitraryQQ(h,u)RREF. Baseunitskeepn1;open_knownoptionalsoinvertsONLYalreadyclassifiedL/H/q0coefficients. Recognitionnotyetclaimed.','seconds':time.monotonic()-st};signal.alarm(0);(ROOT/f'work/h_u_quadric_unit_frame_{"openLHQ"if open_known else"base"}.json').write_text(json.dumps(out,indent=2)+'\n');print('HU_QUADRIC_UNIT_FRAME_RESULT','rank',rank,'unresolved',remaining,'products',products,'seconds',out['seconds'],flush=True);return out
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--open-known',action='store_true');a=ap.parse_args();run(a.open_known)
