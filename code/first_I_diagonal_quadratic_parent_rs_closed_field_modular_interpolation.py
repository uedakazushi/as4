"""Bounded finite-field rational interpolation candidates, not a proof.

All allocated matrices <=2m cells; formal univariate degree<=1600,
120s per matrix stage/600s whole/2GiB. Adaptive point count is bounded
in advance by512. Internal matrix products are uninstrumented; only a
later full native quadratic-field[r] coefficient replay can prove a candidate.
"""
import argparse,gc,json,resource,signal,time
from pathlib import Path
from flint import nmod_mat,nmod_poly
from first_I_diagonal_quadratic_parent_rs_closed_field_matrix import build
CASE="t2_25over6"
from first_I_reflected_regular_points import ROOT
from fixed_certificate_archive import write_new_archive

def one_prime(data,p=1000000007,M=256,outer_start=None):
 st=time.monotonic();outer_start=outer_start or st;assert 8<=M<=512;N=data['N'];assert N*N<=2000000 and M*2*N<=2000000 and M*M<=2000000;signal.alarm(120)
 inverse={};polys=[]
 for q in data['polys']:
  co=[]
  for c in q.coeffs():
   den=int(c.denominator)
   if den not in inverse:inverse[den]=pow(den%p,-1,p)
   co.append(int(c.numerator)%p*inverse[den]%p)
  polys.append(co)
 degree=max(map(len,polys),default=0)-1;assert degree<=1600
 # Matrix Horner evaluation avoids hundreds of thousands of Python-level
 # polynomial calls at each point. Each coefficient matrix is625681 cells.
 AA=[];BB=[]
 for k in range(degree+1):
  values=[co[k]if len(co)>k else 0 for co in polys]
  AA.append(nmod_mat([[values[j]for j in row]for row in data['matrixids']],p));BB.append(nmod_mat([[values[j]for j in row]for row in data['targetids']],p))
 points=[];Y=[];skipped=[];order=[3,2]+list(range(4,M+68));print('MODULAR_RS_INPUT',p,'N',N,'points',M,'coefficientdegree',degree,'seconds',time.monotonic()-st,flush=True)
 for sv in order:
  if len(points)==M:break
  signal.alarm(120);A=AA[-1];B=BB[-1]
  for k in range(degree-1,-1,-1):A=A*sv+AA[k];B=B*sv+BB[k]
  try:X=A.solve(B)
  except ZeroDivisionError:skipped.append(sv);continue
  points.append(sv);Y.append([int(X[j,h])for j in range(N)for h in range(2)])
  assert time.monotonic()-outer_start<600
  if len(points)%16==0:print('MODULAR_RS_EVALUATED',p,len(points),'seconds',time.monotonic()-st,flush=True)
 assert len(points)==M;gridpath=ROOT/f'work/quadratic_parent_rs_closed_{CASE}_modular_evaluation_grid_prime{p}_points{M}.json.gz';write_new_archive(gridpath,{'status':'FINITE_EVALUATION_GRID_ONLY','p':p,'points':points,'Y':Y,'variables':data['variables'],'pinned_inputs':data['pinned_inputs'],'seconds':time.monotonic()-st});AA.clear();BB.clear();polys.clear();gc.collect();signal.alarm(120)
 V=nmod_mat([[pow(x,k,p)for k in range(M)]for x in points],p);Vi=V.inv();Y=nmod_mat(Y,p);assert Y.nrows()*Y.ncols()<=2000000;H=nmod_poly([1],p)
 for x in points:H*=nmod_poly([-x,1],p)
 bound=(M-1)//2;common=nmod_poly([1],p);numerators=None
 def denominator(probe):
  coeff=Vi*probe;P=nmod_poly([int(coeff[k,0])for k in range(M)],p);r0,r1=H,P;t0,t1=nmod_poly([],p),nmod_poly([1],p)
  while r1 and r1.degree()>bound:q,rr=divmod(r0,r1);r0,r1=r1,rr;t0,t1=t1,t0-q*t1
  
  if not P:return nmod_poly([1],p)
  assert r1 and t1 and t1.degree()<=bound,('modularrationaldegreebound',int(P.degree()),int(r1.degree()),int(t1.degree()),bound)
  g=r1.gcd(t1);t1=t1//g;return t1*pow(int(t1[t1.degree()]),-1,p)
 for attempt in range(3):
  signal.alarm(120);probe=Y*nmod_mat([[(j%23+1)if attempt==0 else pow(j+2,attempt+1,p)]for j in range(2*N)],p);q=denominator(probe);common=(common*q)//common.gcd(q);common*=pow(int(common[common.degree()]),-1,p);assert common.degree()<=bound,'commonqdegreebound'
  D=nmod_mat([[int(common(x))if i==j else 0 for j in range(M)]for i,x in enumerate(points)],p);numerators=Vi*(D*Y)
  if all(not int(numerators[k,j])for k in range(bound+1,M)for j in range(2*N)):break
 else:raise AssertionError('threeprobesfailedtorecoveracommonrationaldenominator')
 highest=max((k for k in range(bound+1)if any(int(numerators[k,j])for j in range(2*N))),default=-1);assert highest>=0
 # Degree-bounded interpolation is a candidate for the full source identity.
 # Its matrix equations have been solved only at finite-field points.
 out={'status':'FINITE_FIELD_COMMON_RATIONAL_WEIGHT_CANDIDATE_ONLY','p':p,'points':points,'skipped_singular_points':skipped,'dimension':N,'common_denominator_degree':int(common.degree()),'numerator_degree':highest,'actual_common_q_coefficients_mod_p':[int(c)for c in common.coeffs()],'actual_numerator_coefficient_rows_mod_p':[[int(numerators[k,j])for j in range(2*N)]for k in range(highest+1)],'variables':data['variables'],'pinned_inputs':data['pinned_inputs'],'matrix_backend_product_count':'Uninstrumented;notcharzeroevidence','seconds':time.monotonic()-st};assert time.monotonic()-outer_start<600;signal.alarm(0);print('MODULAR_RS_COMMON_RATIONAL_CANDIDATE',p,'qdegree',out['common_denominator_degree'],'numdegree',highest,'seconds',out['seconds'],flush=True);return out

def run(p=1000000007,M=512,prefix_seconds=0,case='t2_25over6'):
 global CASE;CASE=case
 st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));data=build(case);out=one_prime(data,p,M,st-prefix_seconds);out['field_metadata']=data['field_metadata'];path=ROOT/f'work/quadratic_parent_rs_closed_{CASE}_modular_rational_s_prime{p}_points{M}.json.gz';write_new_archive(path,out);print('SAVED_MODULAR_CANDIDATE',path,flush=True);return out

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--prime',type=int,default=1000000007);ap.add_argument('--points',type=int,default=512);ap.add_argument('--case',default='t2_25over6');ap.add_argument('--prefix-seconds',type=float,default=0);a=ap.parse_args();run(a.prime,a.points,a.prefix_seconds,a.case)
