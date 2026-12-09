"""Uniform polynomial four-phase kernel of the two positive Pf/P linears.

No division by t2-3 or t2-5:their difference2 proves the kernel coverage.
Actual/source100degree/40000bit/100000terms/1mproducts;120s/600s/2GiB.
"""
import functools,itertools,json,resource,signal,time
import sympy as sp
from flint import fmpq
from first_I_diagonal_bounded_gaussian import Field
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT


def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));K=Field(*sp.symbols('n s'));n,s=[K(a)for a in K.parameters];z,o=K.zero,K.one;r=json.load(open(ROOT/'work/first_I_diagonal_minus_i_parent_Bpoint_support_kernel.json'));l=json.load(open(ROOT/'work/first_I_diagonal_minus_i_Bpoint_Pf_linear_reduction.json'))
 def dec(q):
  p=lambda a:K.context.from_dict({tuple(m):fmpq(v)for m,v in a});return K(GaussianMultivariateFraction(K.native,p(q['real']),p(q['imag']),p(q['den'])))
 pol=lambda a:{tuple(m):dec(q)for m,q in a};B=[[dec(q)for q in row]for row in r['parent_kernel_basis']];T=[[s*s-5,z,z,z],[s*s-3,z,z,z],[z,o,z,z],[z,z,o,z],[-s/2,z,z,z],[z,z,z,o]];units6=[tuple(int(i==j)for i in range(6))for j in range(6)];L=[[pol(q).get(m,z)for m in units6]for q in l['Pf_over_P_linear_forms']];assert all(not sum((row[j]*T[j][h]for j in range(6)),z)for row in L for h in range(4));assert (s*s-3)-(s*s-5)==2;J=[[-o/2,o/2,z,z,z,z],[z,z,o,z,z,z],[z,z,z,o,z,z],[z,z,z,z,z,o]];D=s*s-4;U=[[-2/D,-2/(D*D)],[-2/D,-2/(D*D)],[z,z],[z,z],[-2/D,2/(D*D)],[z,z]];assert all(sum((J[i][a]*T[a][j]for a in range(6)),z)==int(i==j)for i in range(4)for j in range(4));assert all(K(int(i==j))-sum((T[i][a]*J[a][j]for a in range(4)),z)==sum((U[i][a]*L[a][j]for a in range(2)),z)for i in range(6)for j in range(6));raw=[[sum((B[i][j]*T[j][h]for j in range(6)),z)for h in range(4)]for i in range(12)];units4=[tuple(int(i==j)for i in range(4))for j in range(4)];images=[{m:c for m,c in zip(units4,row)if c}for row in T]
 def add(a,b,c=o):
  out=dict(a)
  for m,q in b.items():out[m]=out.get(m,z)+c*q
  return{m:q for m,q in out.items()if q}
 def mul(a,b):
  out={}
  for m,c in a.items():
   for nn,d in b.items():
    mm=tuple(x+y for x,y in zip(m,nn));out[mm]=out.get(mm,z)+c*d
  return{m:q for m,q in out.items()if q}
 @functools.cache
 def monomial(m):
  if not any(m):return{(0,)*4:o}
  j=next(j for j,e in enumerate(m)if e);nn=list(m);nn[j]-=1;return mul(images[j],monomial(tuple(nn)))
 def sub(q):
  out={}
  for m,c in q.items():out=add(out,monomial(m),c)
  return out
 ep=lambda q:[[list(m),encode(c)]for m,c in sorted(q.items())];P=sub(pol(r['actual_main_P']));Pf=[sub(pol(q))for q in r['actual_SchurPf8']];C=[[sub(pol(q))for q in row]for row in r['actual_C_in_six_kernel_phases']];out={**r,'status':'EXACT_UNIFORM_POLYNOMIAL_BPOINT_PUNIT_PF_LINEAR_KERNEL_REDUCED_TO_FOUR_PHASES','actual_four_phase_left_inverse':[[encode(c)for c in row]for row in J],'positive_kernel_projection_from_two_Pf_linears':[[encode(c)for c in row]for row in U],'all16_left_inverse_and36_projection_coefficients_exact':True,'positive_Pf_linear_six_by_four_kernel':[[encode(c)for c in row]for row in T],'kernel_coverage_logic':'Two actualPf/Plinears supportedinphi0,phi1,phi4.Their combination gives(t2-3)phi0=(t2-5)phi1,andphi4=-t/2*z0.Thepolynomialparametrizationphi0=(t2-5)z0,phi1=(t2-3)z0 isallclosedkernel because thecoefficients differby2;no t2-3 or t2-5is inverted.','parent_kernel_basis':[[encode(c)for c in row]for row in raw],'actual_main_P':ep(P),'actual_SchurPf8':[ep(q)for q in Pf],'actual_C_in_four_kernel_phases':[[ep(q)for q in row]for row in C],'native_max_degree':K.max_degrees,'native_products':K.multiplications,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<120;(ROOT/'work/first_I_diagonal_minus_i_parent_Bpoint_four_phase_source.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'seconds',time.monotonic()-st,'native',K.max_degrees,'products',K.multiplications,'Pterms',len(P),'nonzeroPf',sum(bool(q)for q in Pf),flush=True);return out


if __name__=='__main__':run()
