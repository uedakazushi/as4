"""Exact scalar commonpoles; only physicalworkingunits removed.
Actualdivisions+degreepreservingmodularBezout1,not numeric sampling.
"""
import argparse,json,resource,signal,time
from flint import fmpq,fmpq_poly,nmod_poly
from first_I_reflected_regular_points import ROOT,archive

def run(paths):
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));records=[archive(path)for path in paths];physical=records[0]['point'].split('_conic_component')[0];assert physical in['rm1','rsm1']and all(r['point'].split('_conic_component')[0]==physical for r in records);s=fmpq_poly([0,1]);units=[s,s-1,s+1,s+3 if physical=='rm1'else 3*s+1];polys=[];ledger=[];products=0;maxbits=0
 def bound(q):
  nonlocal maxbits
  maxbits=max(maxbits,int(q.numer().height_bits()),int(q.denom()).bit_length());assert maxbits<=40000 and q.degree()<=1600 and len(q)<=100000;return q
 def mul(a,b):
  nonlocal products
  products+=1;assert products<=1000000;return bound(a*b)
 for r in records:
  Q=bound(fmpq_poly(list(map(fmpq,r['Q_in_s']))));rec=[]
  for k,U in enumerate(units):
   count=0
   while Q.degree()>0 and not Q%U:
    q,rem=divmod(Q,U);assert not rem and mul(q,U)==Q;Q=bound(q);count+=1;assert count<=1600
   rec.append([k,count])
  polys.append(Q);ledger.append(rec)
 G=bound(polys[0].gcd(polys[1]));quot=[]
 for Q in polys:q,rem=divmod(Q,G);assert not rem and mul(q,G)==Q;quot.append(bound(q))
 witness=None
 for prime in[1009,1013,1019,1021,1031,1033,1039,1049]:
  if any(int(c.denominator)%prime==0 for q in quot for c in q.coeffs()):continue
  mods=[nmod_poly([int(c.numerator)%prime*pow(int(c.denominator)%prime,-1,prime)%prime for c in q.coeffs()],prime)for q in quot]
  if any(q.degree()!=m.degree()for q,m in zip(quot,mods)):continue
  g,a,b=mods[0].xgcd(mods[1]);assert a*mods[0]+b*mods[1]==g
  if g!=1:continue
  witness={'prime':prime,'degree_preserved':True,'quotients_mod_p':[list(map(int,q.coeffs()))for q in mods],'actual_Bezout_coefficients_mod_p':[list(map(int,q.coeffs()))for q in[a,b]],'all_coefficients_exact_identity_one':True};break
 assert witness is not None;out={'status':'EXACT_POLAR_CURVE_SCALAR_COMMON_FACTOR_AFTER_ONLY_WORKINGUNITS','point':physical,'actual_working_units':list(map(str,units)),'actual_removed_unit_powers':ledger,'actual_remaining_common_factor':list(map(str,G.coeffs())),'actual_remaining_degree':int(G.degree()),'both_exact_divisions_and_reconstructions':True,'charzero_nonzero_resultant_of_quotients':witness,'native_polynomial_products':products,'maximum_coefficient_bits':maxbits,'seconds':time.monotonic()-st};signal.alarm(0);print('PASS_EXACT_POLAR_CURVE_COMMON_POLES',physical,'factor',G,'products',products,'seconds',out['seconds'],flush=True);return out
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('paths',nargs=2);a=ap.parse_args();print(json.dumps(run(a.paths),indent=2))
