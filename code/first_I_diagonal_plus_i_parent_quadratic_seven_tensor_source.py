"""Physical six tensor coefficients plus one defect at the quadratic parent.

Actual84kernel/49projection identities and actual12augdet are checked.
Source100/40000bit/100k terms/1mproducts;120s/600s/2GiB.
"""
import json,resource,signal,time
import sympy as sp
from flint import fmpq,nmod_mat
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_diagonal_bounded_gaussian import Field
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT,archive


def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));old=archive('certificates/first_I_diagonal_plus_i_global_projective_parent_rank_jump_etale_three_and_full_six_phase_complement.json.gz');src=old['fresh_quadratic_jump_rank5_generic_kernel7'];phys=old['fresh_regular_actual_six_tensor_source'];K=Field(*sp.symbols('h u'));h,u=map(K,K.parameters);n=1+h+1/h;A=h/u;C=-(h+1)/u;z,o=K.zero,K.one
 def dec(c):
  p=lambda a:K.context.from_dict({tuple(m):fmpq(v)for m,v in a});return K(GaussianMultivariateFraction(K.native,p(c['real']),p(c['imag']),p(c['den'])))
 def par(c):
  def pol(a):return sum((K(v)*n**int(m[0])*u**int(m[1])*A**int(m[2])*C**int(m[3])for m,v in a),z)
  assert not c['imag'];return pol(c['real'])/pol(c['den'])
 M=[[dec(c)for c in row]for row in src['actual_parent_matrix']];B6=[[par(c)for c in row]for row in phys['actual_C_phase_from_six_tensor_coefficients']];R6=[[par(c)for c in row]for row in phys['actual_selected_tensor_projection_rows_exact']];Pi=[[K(int(i==j))-sum((B6[i][a]*R6[a][j]for a in range(6)if B6[i][a]and R6[a][j]),z)for j in range(12)]for i in range(12)];p=1009
 def ev(c):
  pp=lambda a:sum(int(v.numerator)%p*pow(int(v.denominator)%p,-1,p)*pow(2,int(m[0]),p)*pow(3,int(m[1]),p)for m,v in a.to_dict().items())%p
  dd=pp(c.den);assert dd;return(pp(c.real)+469*pp(c.imag))*pow(dd,-1,p)%p
 RREF,rank=nmod_mat([[ev(M[i][j])for i in range(12)]for j in range(12)],p).rref();assert rank==5;rows=[next(j for j in range(12)if RREF[i,j])for i in range(5)];base=[M[i]for i in rows]+R6;assert nmod_mat([[ev(c)for c in row]for row in base],p).rank()==11
 cost=lambda row:sum(len(c.real.to_dict())+len(c.den.to_dict())for c in row if c);extra=next(i for i in sorted(range(12),key=lambda i:cost(Pi[i]))if nmod_mat([[ev(c)for c in row]for row in base+[Pi[i]]],p).rank()==12);R=R6+[Pi[extra]];aa=[row+([z]*7 if i<5 else[K(int(a==i-5))for a in range(7)])for i,row in enumerate([M[j]for j in rows]+R)];order=list(range(12));det=o
 score=lambda c:(len(c.real.to_dict())+len(c.den.to_dict()),max(c.real.degrees()+c.den.degrees()))
 for k in range(12):
  _,i,col=min((score(aa[i][j]),i,j)for i in range(k,12)for j in range(k,12)if aa[i][j])
  if i!=k:aa[k],aa[i]=aa[i],aa[k];det=-det
  if col!=k:
   for row in aa:row[k],row[col]=row[col],row[k]
   order[k],order[col]=order[col],order[k];det=-det
  a=aa[k][k];det*=a;aa[k]=[c/a for c in aa[k]]
  for i in range(12):
   if i!=k and aa[i][k]:
    a=aa[i][k];aa[i]=[c-a*d for c,d in zip(aa[i],aa[k])]
  if k%3==2:print('PLUS_I_QUADRATIC_PHYSICAL7',k,'seconds',time.monotonic()-st,'degree',K.max_degrees,'products',K.multiplications,flush=True)
 B=[[z]*7 for _ in range(12)]
 for i,j in enumerate(order):B[j]=aa[i][12:]
 assert all(not sum((M[i][j]*B[j][a]for j in range(12)),z)for i in range(12)for a in range(7));assert all(sum((R[i][j]*B[j][a]for j in range(12)),z)==int(i==a)for i in range(7)for a in range(7));D=K.context.constant(1)
 for row in B:
  for c in row:D=D*(c.den//D.gcd(c.den))
 factors=lambda pol:[(str(f/f.leading_coefficient()),int(e))for f,e in pol.factor()[1]]
 out={'status':'EXACT_PLUS_I_QUADRATIC_PARENT_SEVEN_TENSOR_AND_DEFECT_PHASE_SOURCE','parameters':['h','u'],'actual_selected_parent_rows':rows,'actual_extra_defect_row_index':extra,'actual_seven_projection_rows':[[encode(c)for c in row]for row in R],'actual_C_phase_from_seven_tensor_phases':[[encode(c)for c in row]for row in B],'all84_original_kernel_coefficients_exact_zero':True,'all49_actual_projection_coefficients_exact_identity':True,'actual_augmented12det':encode(det),'actual_augdet_numerator_factors':factors(det.real),'actual_augdet_denominator_factors':factors(det.den),'actual_source_denominator_factors':factors(D),'native_max_degree':K.max_degrees,'native_products':K.multiplications,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<120;(ROOT/'work/first_I_diagonal_plus_i_parent_quadratic_seven_tensor_source.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'seconds',time.monotonic()-st,'extra',extra,'augdet',out['actual_augdet_numerator_factors'],'poles',out['actual_source_denominator_factors'],flush=True);return out


if __name__=='__main__':run()
