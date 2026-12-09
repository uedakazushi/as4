"""Exact common cover-unit extraction from original Q(y) polynomial rows.

Remove onlyy,y±1,ry±1 whose norms are known base units. Eachdivision
is polynomial inQQ[r,s]bothcomponents,verified by full multiplication.
100degree/40000bit/100kterms/1mproducts,120s/600s/2GiB.
"""
import json,resource,signal,time
from flint import fmpq,fmpq_mpoly_ctx
from first_I_reflected_regular_points import ROOT

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));src=json.load(open(ROOT/'work/after_threeL_original15Q_unit_primitive.json'));C=fmpq_mpoly_ctx.get(('r','s'));r,s=C.gens();z,o=C.constant(0),C.constant(1);units=[('y',z,o),('y-1',-o,o),('y+1',o,o),('r*y-1',-o,r),('r*y+1',o,r)];products=0;maxdegree=[0,0];maxbits=0
 def bound(p):
  nonlocal maxbits
  dd=p.to_dict();assert len(dd)<=100000
  for j,d in enumerate(p.degrees()):maxdegree[j]=max(maxdegree[j],int(d));assert d<=100
  for c in dd.values():maxbits=max(maxbits,abs(int(c.numerator)).bit_length(),int(c.denominator).bit_length());assert maxbits<=40000
  return p
 def mul(a,b):
  nonlocal products
  products+=1;assert products<=1000000;return bound(a*b)
 def enc(p):return[[list(map(int,m)),str(v)]for m,v in sorted(p.to_dict().items())]
 def dec(row):return C.from_dict({tuple(m):fmpq(c)for m,c in row})
 result=[];records=[]
 for index,row in enumerate(src['actual_two_y_component_polynomial_coefficients']):
  signal.alarm(120);pp=[tuple(map(dec,pair))for pair in row];rec=[]
  for name,a,b in units:
   norm=mul(a,a)-mul(s,mul(b,b));count=0
   for _ in range(100):
    proposed=[]
    for A,B in pp:
     ne=mul(A,a)-mul(s,mul(B,b));no=mul(B,a)-mul(A,b)
     if(ne%norm)or(no%norm):break
     proposed.append((bound(ne//norm),bound(no//norm)))
    if len(proposed)!=len(pp):break
    assert all(mul(A,a)+mul(s,mul(B,b))==old[0]and mul(A,b)+mul(B,a)==old[1]for(A,B),old in zip(proposed,pp));pp=proposed;count+=1
   else:raise AssertionError('coverunitdivisionpreset100')
   rec.append([name,count])
  result.append([[enc(poly)for poly in pair]for pair in pp]);records.append(rec);deg=[max(int(poly.degrees()[j])for pair in pp for poly in pair)for j in range(2)];print('ORIGINAL_Q_COVER_UNIT_PRIMITIVE',index,'degree',deg,'removed',rec,'seconds',time.monotonic()-st,flush=True)
 out={'status':'EXACT_ORIGINAL15Q_EQUIVALENT_AFTER_COMMON_KNOWN_COVER_UNIT_REMOVAL','actual_phase_monomial_indices':src['actual_phase_monomial_indices'],'actual_original15Q_polynomial_both_y_components':result,'actual_removed_common_cover_unit_powers':records,'all_polynomial_divisions_and_original_reconstructions_exact':True,'native_products':products,'native_max_degree':maxdegree,'native_max_coefficient_bits':maxbits,'scope':'Equivalenttooriginal15QatALLregularclosedrs/y2s;noarbitrarycomponentwisezeroassumption.','seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<600;(ROOT/'work/after_threeL_originalQ_cover_unit_primitive.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS_ORIGINAL_Q_COVER_UNIT_PRIMITIVE','products',products,'degrees',maxdegree,'seconds',time.monotonic()-st,flush=True);return out
if __name__=='__main__':run()
