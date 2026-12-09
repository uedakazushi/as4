"""Positive original15Q identity with polynomial ratio weights.

Keep k polynomial and solve only over QQ(i)(n,u). All126 coefficients
are remultiplied, including zero coefficients and retained row contents.
Native100/40000bit/100k terms/1mproducts;120s/600s/2GiB.
"""
import json,resource,signal,time
import sympy as sp
from flint import fmpq,nmod_mat
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_diagonal_bounded_gaussian import Field
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));s=json.loads((ROOT/'work/first_I_diagonal_Bpoint_general_ratio_beta_product.json').read_text());K=Field(*sp.symbols('n u'));z=K.zero
 def coefficient(c,h):
  assert all(m[2]==0 for m,v in c['den'])
  p=lambda a:K.context.from_dict({tuple(m[:2]):fmpq(v)for m,v in a if m[2]==h});d=K.context.from_dict({tuple(m[:2]):fmpq(v)for m,v in c['den']});return K(GaussianMultivariateFraction(K.native,p(c['real']),p(c['imag']),d))
 Q=s['actual_original_fifteen_Q'];target=s['actual_beta_product_coefficients'];labels=[(i,h)for i in range(15)for h in range(2)];cols=[(h,j)for h in range(6)for j in range(21)];N=[[coefficient(Q[i][j],h-sh)if h>=sh else z for h,j in cols]for i,sh in labels];tar=[coefficient(target[j],h)for h,j in cols];p=1009
 def ev(c):
  pp=lambda a:sum(int(v.numerator)%p*pow(int(v.denominator)%p,-1,p)*pow(2,m[0],p)*pow(3,m[1],p)for m,v in a.to_dict().items())%p
  d=pp(c.den);assert d;return(pp(c.real)+469*pp(c.imag))*pow(d,-1,p)%p
 R,r=nmod_mat([[ev(c)for c in row]for row in zip(*N)],p).rref();rows=[next(j for j in range(30)if R[i,j])for i in range(r)];RR,rr=nmod_mat([[ev(N[i][j])for j in range(126)]for i in rows],p).rref();assert r==rr==23;cc=[next(j for j in range(126)if RR[i,j])for i in range(r)];A=[[N[i][j]for i in rows]+[tar[j]]for j in cc]
 for j in range(r):
  i=next(i for i in range(j,r)if A[i][j]);A[j],A[i]=A[i],A[j];a=A[j][j];A[j]=[c/a for c in A[j]]
  for i in range(r):
   if i!=j and A[i][j]:a=A[i][j];A[i]=[c-a*d for c,d in zip(A[i],A[j])]
 W=[z]*30
 for j,i in enumerate(rows):W[i]=A[j][-1]
 assert all(sum((W[i]*N[i][j]for i in range(30)),z)==tar[j]for j in range(126));D=K.context.constant(1)
 for c in W:D=D*(c.den//D.gcd(c.den))
 poles=[(str(f/f.leading_coefficient()),int(e))for f,e in D.factor()[1]];out={'status':'EXACT_POLYNOMIAL_RATIO_WEIGHT_BETA_PRODUCT_IN_ORIGINAL15Q','parameters':['n','u'],'identity':'betaPlus*betaMinus=sum_i(lambda_i0+k*lambda_i1)*Q_i on the actual original Bpoint six source.','actual_original_Q_ratio_shift_labels':labels,'actual_polynomial_ratio_weight_coefficients':[[encode(W[2*i+h])for h in range(2)]for i in range(15)],'all126_ratio_and_phase_coefficient_identities_exact':True,'actual_final_weight_denominator_factors':poles,'selected_shifted_original_Q_rows':rows,'selected_ratio_phase_coefficient_columns':cc,'native_products':K.multiplications,'native_max_degree':K.max_degrees,'seconds':time.monotonic()-st};signal.alarm(0);(ROOT/'work/first_I_diagonal_Bpoint_polynomial_ratio_beta_product.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'poles',poles,'seconds',time.monotonic()-st,'products',K.multiplications,flush=True);return out

if __name__=='__main__':run()
