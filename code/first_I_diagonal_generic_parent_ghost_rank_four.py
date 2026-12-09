"""Exact rank<=4 factorization of the ratio-independent common-parent ghost.

Native100/40000bit/100000terms/1mproducts;120s/600s/2GiB. Field
factorization gives polynomial minor upper bounds at all regular points.
"""
import json,resource,signal,time
import sympy as sp
from flint import fmpq,nmod_mat
from first_I_diagonal_bounded_gaussian import Field
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT


def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));s=json.load(open(ROOT/'work/first_I_diagonal_generic_parent_regular_tensor_source.json'));g=json.load(open(ROOT/'work/first_I_diagonal_generic_parent_ratio_independent_ghost.json'));K=Field(*map(sp.Symbol,s['parameters']));z,o=K.zero,K.one
 def dec(c):
  p=lambda a:K.context.from_dict({tuple(m):fmpq(v)for m,v in a});return K(GaussianMultivariateFraction(K.native,p(c['real']),p(c['imag']),p(c['den'])))
 Cb=[[[dec(c)for c in row]for row in cb]for cb in s['actual_C_basis']];ph=list(map(dec,g['actual_C_phase_ghost']));C=[[sum((cb[a][b]*ph[j]for j,cb in enumerate(Cb)if cb[a][b]and ph[j]),z)for b in range(12)]for a in range(12)];p=1009;vals=[2,3,3,5,2]
 def ev(c):
  pp=lambda a:sum(int(v.numerator)%p*pow(int(v.denominator)%p,-1,p)*__import__('math').prod(pow(v,int(e),p)for v,e in zip(vals,m))for m,v in a.to_dict().items())%p
  return(pp(c.real)+469*pp(c.imag))*pow(pp(c.den),-1,p)%p
 R,rank=nmod_mat([[ev(c)for c in row]for row in C],p).rref();assert rank==4;cols=[next(j for j in range(12)if R[i,j])for i in range(4)];R,rr=nmod_mat([[ev(C[i][j])for i in range(12)]for j in cols],p).rref();assert rr==4;rows=[next(j for j in range(12)if R[i,j])for i in range(4)];A=[[C[i][j]for j in cols]+C[i][:]for i in rows]
 for k in range(4):
  j=next(j for j in range(k,4)if A[j][k]);A[k],A[j]=A[j],A[k];a=A[k][k];A[k]=[c/a for c in A[k]]
  for j in range(4):
   if j!=k and A[j][k]:
    a=A[j][k];A[j]=[v-a*w for v,w in zip(A[j],A[k])]
 R=[row[4:]for row in A];L=[[C[i][j]for j in cols]for i in range(12)];assert all(sum((L[i][k]*R[k][j]for k in range(4)),z)==C[i][j]for i in range(12)for j in range(12));out={'status':'EXACT_RATIO_INDEPENDENT_COMMON_PARENT_GHOST_C_HAS_GLOBAL_REGULAR_RANK_UPPER4','parameters':s['parameters'],'actual_ghost_C':[[encode(c)for c in row]for row in C],'actual_rank_factorization_left12x4':[[encode(c)for c in row]for row in L],'actual_rank_factorization_right4x12':[[encode(c)for c in row]for row in R],'all144_actual_C_factorization_coefficients_exact':True,'actual_positive_rank4_rows':rows,'actual_positive_rank4_columns':cols,'all_closed_upper_bound_logic':'All5minors of the actual regular ghostC vanish identically by the exact rational factorization,so all8Pfaffians vanish at every closed point where ghostC is regular,even if the auxiliary rankfactorization has poles.','native_max_degree':K.max_degrees,'native_products':K.multiplications,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<120;(ROOT/'work/first_I_diagonal_generic_parent_ghost_rank_four.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'seconds',time.monotonic()-st,'native',K.max_degrees,'products',K.multiplications,flush=True);return out


if __name__=='__main__':run()
