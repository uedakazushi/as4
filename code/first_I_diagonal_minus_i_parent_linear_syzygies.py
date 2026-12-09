"""Six exact polynomial-in-e parent syzygies at kappa=-i.

Actual original C frame, no Q or ThreeL. Native100degree/40000bits/
100000terms/1mproducts;120s/600s/2GiB. General rank statement only.
"""
import itertools,json,resource,signal,time
import sympy as sp
from flint import fmpq,nmod_mat
from first_I_diagonal_bounded_gaussian import Field
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT


def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));r=json.load(open(ROOT/'work/first_I_diagonal_parent_incidence_Cframe_source.json'));K=Field(*sp.symbols('n s'));z,o=K.zero,K.one
 def dec(q):
  def pol(pp,degree):
   out={}
   for m,c in pp:
    assert sum(m[2:4])<=1
    if tuple(m[2:4])==degree:out[tuple(m[:2])]=out.get(tuple(m[:2]),fmpq(0))+fmpq(c)*(-1)**int(m[4])
   return K.context.from_dict({m:c for m,c in out.items()if c})
  assert not q['imag'];den=pol(q['den'],(0,0));return[K(GaussianMultivariateFraction(K.native,pol(q['real'],a),K.native.polynomial_zero,den))for a in[(0,0),(1,0),(0,1)]]
 M=[[[c for c in dec(q)]for q in row]for row in r['original_parent_phase_matrix']];mons=list(itertools.combinations_with_replacement(range(3),2));rows=[]
 for a in range(12):
  for m in mons:
   rows.append([sum((M[a][j][h]for h in range(3)if sorted([k,h])==list(m)),z)for j in range(12)for k in range(3)])
 p=1009
 def sample(c):
  assert not c.imag
  ev=lambda a:sum(int(v.numerator)%p*pow(int(v.denominator)%p,-1,p)*pow(2,int(m[0]),p)*pow(3,int(m[1]),p)for m,v in a.to_dict().items())%p
  d=ev(c.den);assert d;return ev(c.real)*pow(d,-1,p)%p
 RR,rank=nmod_mat([[sample(c)for c in row]for row in rows],p).rref();assert rank==30;pivs=[next(j for j in range(36)if RR[i,j])for i in range(rank)];free=[j for j in range(36)if j not in pivs];TR,tr=nmod_mat([[sample(rows[i][j])for i in range(72)]for j in pivs],p).rref();assert tr==30;sel=[next(j for j in range(72)if TR[i,j])for i in range(tr)];A=[rows[i][:]for i in sel]
 for k,col in enumerate(pivs):
  j=next(j for j in range(k,30)if A[j][col]);A[k],A[j]=A[j],A[k];a=A[k][col];A[k]=[c/a for c in A[k]]
  for j in range(30):
   if j!=k and A[j][col]:
    a=A[j][col];A[j]=[v-a*w for v,w in zip(A[j],A[k])]
  if k%5==4:print('MINUS_I_E_LINEAR_SYZYGY_STEP',k,'seconds',time.monotonic()-st,'native',K.max_degrees,flush=True)
 basis=[[K(int(i==j))for j in free]for i in range(36)]
 for i,j in enumerate(pivs):basis[j]=[-A[i][k]for k in free]
 assert all(not sum((row[j]*basis[j][h]for j in range(36)),z)for row in rows for h in range(6));out={'status':'EXACT_MINUS_I_PARENT_SIX_E_LINEAR_SYZYGIES_OF_ORIGINAL_CG','parameters':['n','s'],'selected_coefficient_rows':sel,'coefficient_pivot_columns':pivs,'coefficient_free_columns':free,'phase_by_e_by_six_syzygies':[[[encode(c)for c in basis[3*j+k]]for k in range(3)]for j in range(12)],'all432_original_parent_syzygy_coefficient_identities_exact_zero':True,'native_max_degree':K.max_degrees,'native_products':K.multiplications,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<120;(ROOT/'work/first_I_diagonal_minus_i_parent_linear_syzygies.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'seconds',time.monotonic()-st,'native',K.max_degrees,'products',K.multiplications,flush=True);return out


if __name__=='__main__':run()
