"""Closed t2=2: beta*PL in actualPf times linear phase weights.

Two real quadratic r fields cover the entire circle quartic. Source
indices come from a proper finite reduction,then a fresh constantQQ
solve and every field/phase coefficient replay prove the identities.
Nativepoly24000/40000bit/100kterms/1m products;2m matrixcells;
120s each meaningfulstage/600s total/2GiB.
"""
import itertools,json,resource,signal,time
from flint import fmpq,fmpq_poly,fmpq_mat,nmod_mat
from first_I_reflected_regular_points import ROOT

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));s=json.load(open(ROOT/'work/first_I_diagonal_n1_quadratic_circle_Pf_PL_source.json'));n=json.load(open(ROOT/'work/first_I_diagonal_n1_quadratic_circle_original_Q_and_pairing.json'));z=fmpq_poly([]);r=fmpq_poly([0,1]);p=1009;products=0;maxdegree=0;maxbits=0;cases=[];m1=[tuple(int(i==j)for i in range(7))for j in range(7)];m5=[tuple(w.count(i)for i in range(7))for w in itertools.combinations_with_replacement(range(7),5)]
 def bound(c):
  nonlocal maxdegree,maxbits
  maxdegree=max(maxdegree,c.degree());assert c.degree()<=24000 and len(c.coeffs())<=100000
  for v in c.coeffs():maxbits=max(maxbits,abs(int(v.numerator)).bit_length(),int(v.denominator).bit_length())
  assert maxbits<=40000;return c
 for phi,seed in[(r*r-2*r-1,440),(r*r+2*r-1,438)]:
  signal.alarm(120);assert int(phi(seed))%p==0
  def times(c,d):
   nonlocal products
   products+=1;assert products<=1000000;return bound(bound(c*d)%phi)
  def evpoly(co):
   out=z
   for c in reversed(co):out=bound((out*r+fmpq(c))%phi)
   return out
  rows=[{tuple(m):evpoly(c)for m,c in row if evpoly(c)}for row in s['actual_unit_normalized_original_Pf']];PL=[{tuple(m):evpoly(c)for m,c in row if evpoly(c)}for row in s['actual_unit_normalized_original_P_L_components']];beta={}
  for m,c in zip(m1,n['actual_beta12_div_one_minus_i_unit_cleared']):
   assert not c['imag']and c['den']==[[[0],'1']];co={a[0]:fmpq(v)for a,v in c['real']};v=evpoly([co.get(j,0)for j in range(max(co,default=-1)+1)])
   if v:beta[m]=v
  targets=[]
  for tar in PL:
   out={}
   for m,c in tar.items():
    for nn,d in beta.items():mm=tuple(a+b for a,b in zip(m,nn));out[mm]=bound(out.get(mm,z)+times(c,d))
   targets.append({m:c for m,c in out.items()if c})
  def finite(c):v=c(seed);return int(v.numerator)%p*pow(int(v.denominator)%p,-1,p)%p
  source=[{tuple(a+b for a,b in zip(m,shift)):c for m,c in row.items()}for row in rows for shift in m1];Afinite=[[finite(row.get(m,z))for m in m5]for row in source];RR,rank=nmod_mat(list(map(list,zip(*Afinite))),p).rref();ids=[next(j for j in range(len(source))if RR[i,j])for i in range(rank)];RR,rr=nmod_mat([Afinite[i]for i in ids],p).rref();assert rr==rank;cc=[next(j for j in range(len(m5))if RR[i,j])for i in range(rank)];N=2*rank;assert N*N<=2000000
  A=fmpq_mat([[(source[i].get(m5[j],z)*r**power%phi)[component]for i in ids for power in range(2)]for j in cc for component in range(2)]);B=fmpq_mat([[target.get(m5[j],z)[component]for target in targets]for j in cc for component in range(2)]);print('CLOSED_CIRCLE_BETA_PL_CONSTANTQQ_SYSTEM','phi',str(phi),'dimension',N,'seconds',time.monotonic()-st,flush=True);signal.alarm(120);X=A.solve(B,algorithm='dixon');signal.alarm(120);W=[[bound(fmpq_poly([X[2*i,h],X[2*i+1,h]]))for i in range(rank)]for h in range(len(targets))]
  for h,weights in enumerate(W):
   replay={}
   for weight,i in zip(weights,ids):
    if not weight:continue
    for m,c in source[i].items():replay[m]=bound(replay.get(m,z)+times(weight,c))
   assert all(replay.get(m,z)==targets[h].get(m,z)for m in m5);print('CLOSED_CIRCLE_BETA_PL_ALL462_REPLAY_PASS',str(phi),s['actual_L_component_labels'][h],'products',products,'seconds',time.monotonic()-st,flush=True)
  cases.append({'actual_coefficient_field_modulus':list(map(str,phi.coeffs())),'proper_finite_seed':seed,'source_field_rank':rank,'constant_QQ_matrix_dimension':N,'constant_QQ_matrix_cells':N*N,'actual_shifted_Pf_source_indices':[[i//7,i%7]for i in ids],'actual_positive_weights_in_quadratic_field':[[list(map(str,c.coeffs()))for c in row]for row in W],'all_six_times462_field_phase_coefficients_replayed_exact':True});assert time.monotonic()-st<600
 out={'status':'EXACT_N1_QUADRATIC_CIRCLE_ALL_CLOSED_T2_TWO_BETA_PL_POSITIVE_ORIGINAL_PF_IDENTITIES','identity':'beta0*T_h = sum W_hi_k(r)*z_k*unit_normalized_actual_original_Pf_i;beta=(1-i)*unit*beta0,all six real/imag PL targets','coefficient_field_cases':cases,'all_closed_circle_quartic_factors_covered':True,'actual_L_component_labels':s['actual_L_component_labels'],'native_products':products,'native_max_polynomial_degree_before_reduction':maxdegree,'native_max_coefficient_bit_length':maxbits,'backend_internal_product_count':'UninstrumentedconstantQQDixon;freshnativefullcoefficientreplayisproof','seconds':time.monotonic()-st};signal.alarm(0);(ROOT/'work/first_I_diagonal_n1_quadratic_circle_t2_two_positive_threeL.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'seconds',time.monotonic()-st,'products',products,'maxbits',maxbits,flush=True);return out

if __name__=='__main__':run()
