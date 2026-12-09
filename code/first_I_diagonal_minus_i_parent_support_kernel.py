"""Actual original -i parent source on its linear/quadratic support.

The support follows from the separate positive radical module on its pole
open. This generator does NOT claim allclosed coverage. Native100degree/
40000bits/100000terms/1mproducts;120s/600s/2GiB.
"""
import functools,itertools,json,resource,signal,time,sys
import sympy as sp
from flint import fmpq
from first_I_diagonal_bounded_gaussian import Field
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT


def run(branch='linear'):
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));assert branch in['linear','quadratic'];K=Field(*sp.symbols('n s'if branch=='linear'else's c'));z,o=K.zero,K.one;ii=K('I')
 if branch=='linear':
  n,s=[K(a)for a in K.parameters];c=1/(s+2)
 else:
  s,c=[K(a)for a in K.parameters];D=(s*s-4)*c*c-1;n=(-(s*s-4)*(s-1)*c*c+2*(s*s-4)*c-s-1)/D
 b=(n*s-2*n-s*s+s)/2+(s-2)*(-n+s*s+s)*c-s*(s*s-4)*(n+s-1)*c*c/2
 # These formulas specialize the actual n,s endpoint coefficients.
 def dec(q):
  def pol(a):return sum((K(v)*n**int(m[0])*s**int(m[1])for m,v in a),z)
  return(pol(q['real'])+ii*pol(q['imag']))/pol(q['den'])
 r=json.load(open(ROOT/'work/first_I_diagonal_full_original_J_descended_source.json'));cr=json.load(open(ROOT/'work/first_I_diagonal_full_original_C_coefficient_frame.json'));Cb=[[[dec(q)for q in row]for row in C]for C in cr['new_C_basis']];F=[[dec(q)for q in row]for row in r['actual_descended_frame']];v=[z,s-2,z,o];e=[o,b,c,z];kap=-ii;g=[sum((((1-kap)*v[a]*e[d]-(1+kap)*e[a]*v[d])*F[4*a+d][j]for a,d in itertools.product(range(4),repeat=2)),z)/ii for j in range(12)];M=[[sum((Cb[j][a][d]*g[d]for d in range(12)if g[d]and Cb[j][a][d]),z)for j in range(12)]for a in range(12)];A=[row[:]for row in M];pivs=[];choices=[]
 def score(a):return(len(a.real.to_dict())+len(a.imag.to_dict())+len(a.den.to_dict()),max(a.real.degrees()+a.imag.degrees()+a.den.degrees()))
 for k in range(12):
  available=[(score(A[i][j]),i,j)for i in range(k,12)for j in range(12)if j not in pivs and A[i][j]]
  if not available:break
  _,i,col=min(available);A[k],A[i]=A[i],A[k];a=A[k][col];pivs.append(col);choices.append([i,col]);A[k]=[q/a for q in A[k]]
  for i in range(12):
   if i!=k and A[i][col]:
    a=A[i][col];A[i]=[q-a*w for q,w in zip(A[i],A[k])]
  print('MINUS_I_SUPPORT_KERNEL_STEP',branch,k,'seconds',time.monotonic()-st,'native',K.max_degrees,flush=True)
 rank=len(pivs);assert rank==6;free=[j for j in range(12)if j not in pivs];basis=[[K(int(i==j))for j in free]for i in range(12)]
 for i,j in enumerate(pivs):basis[j]=[-A[i][k]for k in free]
 assert all(not sum((row[j]*basis[j][h]for j in range(12)),z)for row in M for h in range(6));zm=[tuple(int(i==j)for i in range(6))for j in range(6)];Css=[[{}for i in range(6)]for j in range(6)]
 for a,d in itertools.combinations(range(6),2):
  vals=[sum((Cb[j][a][d]*basis[j][h]for j in range(12)),z)for h in range(6)];Css[a][d]={m:c for m,c in zip(zm,vals)if c};Css[d][a]={m:-c for m,c in Css[a][d].items()}
 def add(a,b,co=o):
  out=dict(a)
  for m,c in b.items():out[m]=out.get(m,z)+co*c
  return{m:c for m,c in out.items()if c}
 def mul(a,b):
  out={}
  for m,c in a.items():
   for nn,d in b.items():
    mm=tuple(a+b for a,b in zip(m,nn));out[mm]=out.get(mm,z)+c*d
  return{m:c for m,c in out.items()if c}
 @functools.cache
 def pf(ix):
  if not ix:return{(0,)*6:o}
  out={}
  for j in range(1,len(ix)):out=add(out,mul(Css[ix[0]][ix[j]],pf(ix[1:j]+ix[j+1:])),K((-1)**(j+1)))
  return out
 P=pf(tuple(range(6)));out={'status':'EXACT_MINUS_I_PARENT_SUPPORT_GENERIC_SIX_PHASE_SOURCE_NOT_AS_PROOF','branch':branch,'parameters':[str(a)for a in K.parameters],'n':encode(n),'s':encode(s),'b':encode(b),'c':encode(c),'parent_kernel_pivot_columns':pivs,'parent_kernel_free_columns':free,'parent_kernel_basis':[[encode(q)for q in row]for row in basis],'all72_original_parent_matrix_times_kernel_coefficients_exact_zero':True,'actual_P_restricted_to_kernel_identically_zero':not bool(P),'actual_main_P':[[list(m),encode(c)]for m,c in sorted(P.items())],'actual_CSS_in_six_kernel_phases':[[[[list(m),encode(q)]for m,q in sorted(poly.items())]for poly in row]for row in Css],'native_max_degree':K.max_degrees,'native_products':K.multiplications,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<120;(ROOT/f'work/first_I_diagonal_minus_i_parent_{branch}_support_kernel.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],branch,'seconds',time.monotonic()-st,'native',K.max_degrees,'products',K.multiplications,flush=True);return out


if __name__=='__main__':run(sys.argv[1]if len(sys.argv)>1 else'linear')
