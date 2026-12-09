from pathlib import Path
import sys,json,time
sys.path.insert(0,str(Path('code').resolve()))
from flint import fmpq_poly,fmpq
from exact_gaussian_number_field import Field,Wrapped,tt,ii
from exact_iterated_quadratic_algebra import IteratedQuadraticAlgebra,full_norm
from exact_gaussian_multivariate_function import NativeQuadraticFraction
from first_I_resonant_third_degree40_open import qqpoly
st=time.monotonic();data=json.load(open('work/5112_X17_exact_relations.json'));pol=qqpoly(data['u_modulus']);A=Wrapped(Field([(str(c),'0')for c in pol.coeffs()]));u=A(tt);im=A(ii)
def ae(v):return A(A.K.poly([fmpq(x)for x in v]))
F=IteratedQuadraticAlgebra(A,ae(data['eta_square']))
def ff(v):return NativeQuadraticFraction(F,ae(v[0]),ae(v[1]))
R=[[ff(v)for v in row]for row in data['relation_frame']]
r=F(sum((A(c)*u**j for j,c in enumerate(qqpoly(data['r_graph']).coeffs())),A.zero));assert r*r==F(2);uf=F(u);alpha=3+2*r;delta=3-2*r;X=alpha*uf*uf+(1+delta)*uf;Y=(1+alpha)*uf+delta
Srows=[[[1,4],[3,12],[7,13],[11,14],[15],[5]][j]for j in range(6)];Ss=[[sum((R[i][q]for i in ids),F.zero)for q in range(6)]for ids in Srows]
def echelon(rows):
 a=[list(v)for v in rows];n,m=len(a),len(a[0]);rank=0;pc=[]
 for j in range(m):
  idx=next((i for i in range(rank,n)if full_norm(a[i][j])),None)
  if idx is None:assert all(not a[i][j]for i in range(rank,n));continue
  a[rank],a[idx]=a[idx],a[rank];iv=F.one/a[rank][j];a[rank]=[v*iv for v in a[rank]]
  for i in range(n):
   if i!=rank and a[i][j]:
    co=a[i][j];a[i]=[x-co*y for x,y in zip(a[i],a[rank])]
  pc.append(j);rank+=1
  if rank==n:break
 return a[:rank],pc
red,pc=echelon(list(map(list,zip(*Ss))));assert len(pc)==5;free=next(j for j in range(6)if j not in pc);v=[F.zero]*6;v[free]=F.one
for row,j in zip(red,pc):v[j]=-row[free]
assert full_norm(v[1]);v=[x/v[1]for x in v];assert v[1]==F.one
lin=v[0]*v[4]-v[2];con=v[0]*v[3]-uf;lin5=v[0]*v[0]*v[4]-v[5];con5=v[0]*v[0]*v[3]+v[3]*v[3]+X+Y*v[3]
print('BASEPOINT_EXTRA_EQUATIONS','linear_zero',not lin,'constant_zero',not con,'q5linear_zero',not lin5,'q5constant_zero',not con5,flush=True)
if lin:
 t=-con/lin;assert t*t-v[4]*t-v[3]==F.zero;print('EXTRA_POINT_MEETS_Q5',not(lin5*t+con5),flush=True)
else:
 assert not con
 if lin5:
  t=-con5/lin5;print('EXTRA_SINGLE_ROOT',not(t*t-v[4]*t-v[3]),flush=True)
 else:
  assert not con5;dis=v[4]*v[4]+4*v[3];assert full_norm(dis);print('FOUR_DISTINCT_INDEPENDENT_BASEPOINTS',flush=True)
def enc(v):
 if hasattr(v,'p'):return[str(c)for c in A.K.vec(v.p)]
 return[enc(v.a),enc(v.b)]
Path('work/5115_X17_symmetric_projection_basepoints.json').write_text(json.dumps({'symmetric_projection_coeff_annihilator':[enc(x)for x in v],'extra_t_quadratic':'t²-v4*t-v3','linear_test_zero':[not lin,not con,not lin5,not con5],'seconds':time.monotonic()-st},indent=2)+'\n')
