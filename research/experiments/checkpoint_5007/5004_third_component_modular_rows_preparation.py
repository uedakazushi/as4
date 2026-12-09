from pathlib import Path
import sys,json,time,itertools,functools,inspect
import sympy as S
from flint import fmpq_mpoly,fmpq_mpoly_ctx
sys.path.insert(0,'code')
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction,NativeQuadraticFraction
from exact_iterated_quadratic_algebra import IteratedQuadraticAlgebra,full_norm
from first_I_resonant_full_candidates import verify_full_models
from first_I_resonant_fzero_uniform_Koszul import echelon,null,point_quadratic as template
from apolar_finite_filtration_basis_trace import certify,NonUnitPivotError
text=inspect.getsource(template).replace('NativeQuadraticFunctionField(F,disc)','IteratedQuadraticAlgebra(F,disc)')
anchor=' wedge={():{(0,0):o}}'
extra=""" print('THIRD_POINT_MATRIX_READY',time.monotonic()-st,flush=True)
 while M and M[0]:
  loc=next(((i,j)for i,row in enumerate(M)for j,v in enumerate(row)if v and set(v)=={(0,0)}),None)
  if loc is None:break
  i,j=loc;M[0],M[i]=M[i],M[0]
  for row in M:row[0],row[j]=row[j],row[0]
  pivot=M[0][0][(0,0)];lead=[scale(v,o/pivot)for v in M[0]]
  M=[[add(v,scale(mul(row[0],b),-o))for v,b in zip(row[1:],lead[1:])]for row in M[1:]]
  print('THIRD_POINT_CONSTANT_PIVOT_REDUCED',len(M),len(M[0])if M else 0,time.monotonic()-st,flush=True)
 nr=len(M);nc=len(M[0]);assert nr>0
 wedge={():{(0,0):o}}"""
assert anchor in text;text=text.replace(anchor,extra).replace('for i in range(4):\n  out={}', 'for i in range(nr):\n  out={}').replace('itertools.combinations(range(6),i+1)','itertools.combinations(range(nc),i+1)').replace('polys=list(wedge.values());', "print('THIRD_POINT_REDUCED_WEDGES_READY',time.monotonic()-st,flush=True)\n polys=list(wedge.values());")

oldrows='rows,pivs=echelon([[q.get(m,z) for m in mons] for q in polys],len(mons),F);'
newrows="""print('THIRD_POINT_POLY_COUNT',len(polys),len(mons),time.monotonic()-st,flush=True)
 def enc(v):
  if isinstance(v,GaussianMultivariateFraction):return {'real':str(v.real),'imag':str(v.imag),'den':str(v.den)}
  return [enc(v.a),enc(v.b)]
 Path('work/5004_third_point_reduced_polynomials.json').write_text(json.dumps({'polynomials':[[[list(m),enc(v)]for m,v in q.items()]for q in polys]},indent=2)+'\\n')
 def size(v):
  if isinstance(v,GaussianMultivariateFraction):return sum(pp.total_degree()+len(pp.monoms())for pp in [v.real,v.imag,v.den])
  return size(v.a)+size(v.b)
 polys.sort(key=lambda q:sum(size(v)for v in q.values()))
 p=1009;im=int(S.sqrt_mod(-1,p,all_roots=True)[0])
 def rat(c):return int(c.numerator)*pow(int(c.denominator),-1,p)%p
 def ev(v,at,roots):
  if isinstance(v,GaussianMultivariateFraction):return(rat(v.real(at))+im*rat(v.imag(at)))*pow(rat(v.den(at)),-1,p)%p
  return(ev(v.a,at,roots[:-1])+roots[-1]*ev(v.b,at,roots[:-1]))%p
 chain=[];cur=F
 while hasattr(cur,'base'):chain.append(cur.square);cur=cur.base
 chain.reverse();sample=None
 for at in range(2,40):
  try:
   roots=[]
   for sq in chain:
    vals=S.sqrt_mod(ev(sq,at,roots),p,all_roots=True)
    if not vals or vals==[0]:raise ValueError('unsplit')
    roots.append(int(vals[0]))
   matrix=[[ev(q.get(m,z),at,roots)for m in mons]for q in polys];sample=(at,roots);break
  except(ValueError,ZeroDivisionError):continue
 assert sample
 mm=list(map(list,zip(*matrix)));selected=[];pivot=0
 for col in range(len(polys)):
  pos=next((i for i in range(pivot,len(mm))if mm[i][col]),None)
  if pos is None:continue
  mm[pivot],mm[pos]=mm[pos],mm[pivot];iv=pow(mm[pivot][col],-1,p);mm[pivot]=[v*iv%p for v in mm[pivot]]
  for i in range(len(mm)):
   if i!=pivot:
    co=mm[i][col];mm[i]=[(v-co*w)%p for v,w in zip(mm[i],mm[pivot])]
  selected.append(col);pivot+=1
  if pivot==len(mm):break
 print('THIRD_MODULAR_POINT_POLY_ROWS',sample,selected,time.monotonic()-st,flush=True)
 rows,pivs=echelon([[polys[i].get(m,z)for m in mons]for i in selected],len(mons),F);
 print('THIRD_EXACT_SELECTED_POINT_ROWS_REDUCED',len(pivs),time.monotonic()-st,flush=True)
 """
assert oldrows in text;text=text.replace(oldrows,newrows)

exec(compile(text,'constant_pivot_point_quadratic','exec'))
st=time.monotonic();hs=S.Symbol('h');B=GaussianMultivariateFunctionField(hs);K=IteratedQuadraticAlgebra(B,2);h=K(B(hs));r=K.generator;alpha=3+2*r;delta=3-2*r;x=alpha*h*h+(1+delta)/h;y=(1+alpha)*h+delta/h**2;rec=verify_full_models(Path.cwd())['models'][2]
def decode(v,F):
 if isinstance(F,GaussianMultivariateFunctionField):return GaussianMultivariateFraction(F,fmpq_mpoly(v['real'],F.context),fmpq_mpoly(v['imag'],F.context),fmpq_mpoly(v['den'],F.context))
 return NativeQuadraticFraction(F,decode(v[0],F.base),decode(v[1],F.base))
Et=IteratedQuadraticAlgebra(K,decode(rec['monic_s_quadratic_discriminant'],K));af=decode(rec['f_square_in_full_rank2_s_algebra'],Et);F=IteratedQuadraticAlgebra(Et,af);V=[decode(v,F)for v in rec['V']];assert V[5]==F.generator and V[11]==F.one;Z=F.zero;family=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));pc=fmpq_mpoly_ctx.get(('x','y','t'))
@functools.cache
def par(text):return sum((F(int(c.numerator))/int(c.denominator)*F(x)**int(a)*F(y)**int(b)for(a,b,t),c in fmpq_mpoly(text,pc).to_dict().items()if not t),Z)
C=[[Z]*12 for i in range(12)]
for row,(i,j)in zip(family['global_kernel_numerator'],itertools.combinations(range(12),2)):C[i][j]=sum((par(c)*v for c,v in zip(row,V)if c!='0'),Z);C[j][i]=-C[i][j]
half=F.one/2;L=[[Z]*12 for i in range(16)];sym=[[(1,half),(4,half)],[(3,half),(12,half)],[(7,half),(13,half),(0,-F.one)],[(11,half),(14,half)],[(15,F.one),(2,-half),(8,-half)],[(5,F.one),(10,F.one),(0,F(x)),(2,F(y)/2),(8,F(y)/2)]]
for col,entries in enumerate(sym):
 for row,c in entries:L[row][col]=c
for col,(i,j)in enumerate(itertools.combinations(range(4),2),6):L[4*i+j][col]=F(S.I);L[4*j+i][col]=-F(S.I)
LC=[[sum((L[i][j]*C[j][k]for j in range(12)if L[i][j]and C[j][k]),Z)for k in range(12)]for i in range(16)];R=[[LC[i][j]for j in range(6)]for i in range(16)];W=[sum((LC[i][k]*L[j][k]for k in range(12)if LC[i][k]and L[j][k]),Z)for i in range(16)for j in range(16)];print('THIRD_COMPONENT_ORIGINAL_MODEL_READY',time.monotonic()-st,flush=True)
# Exact invariant coefficients after f=h*eta and generator weights(0,2,2,1).
us=S.Symbol('u');BU=GaussianMultivariateFunctionField(us);KU=IteratedQuadraticAlgebra(BU,2)
def descend_leaf(v):
 def dp(poly):
  d=poly.to_dict();assert all(int(e[0])%3==0 for e in d),('NONINVARIANT_LEAF',str(v));return BU.context.from_dict({(int(e[0])//3,):c for e,c in d.items()})
 return GaussianMultivariateFraction(BU,dp(v.real),dp(v.imag),dp(v.den))
def descend_K(v):return NativeQuadraticFraction(KU,descend_leaf(v.a),descend_leaf(v.b))
Hu=delta/h**2;Tnorm=Hu**2*(Hu+y)**2*(2*Hu**3-Hu**2*y+1)**2;qnorm=descend_K(Tnorm/h**4);u=KU(BU(us));ru=KU.generator;du=3-2*ru;cu=25-35*ru/2;elliptic_square=2*(4+2*ru)*u*(u*u+cu*u+du**3);assert descend_K(Et.square)==qnorm*qnorm*elliptic_square
EU=IteratedQuadraticAlgebra(KU,elliptic_square)
def descend_E(v):return NativeQuadraticFraction(EU,descend_K(v.a),qnorm*descend_K(v.b))
FU=IteratedQuadraticAlgebra(EU,descend_E(F.square/Et(h)**2))
def descend_F(v,power):return NativeQuadraticFraction(FU,descend_E(v.a*Et(h)**power),descend_E(v.b*Et(h)**(power+1)))
gw=[0,2,2,1];fw=[2,1,0,0,2,1]
WU=[descend_F(v,-sum(gw[j]for j in [i//64,(i//16)%4,(i//4)%4,i%4]))for i,v in enumerate(W)]
RU=[[descend_F(R[4*i+j][col],-gw[i]-gw[j]-fw[col])for col in range(6)]for i in range(4)for j in range(4)]
W,R,F=WU,RU,FU
print('PASS_EXACT_WHOLE_TENSOR_AND_RELATION_BASIS_U_DESCENT',time.monotonic()-st,flush=True)


def encode(v):
 if isinstance(v,GaussianMultivariateFraction):return {'real':str(v.real),'imag':str(v.imag),'den':str(v.den)}
 return [encode(v.a),encode(v.b)]
cache={'W':[encode(v)for v in W],'R':[[encode(v)for v in row]for row in R],'s_square':encode(EU.square),'f_square':encode(F.square),'seconds':time.monotonic()-st}
Path('work/5004_third_component_modular_rows_exact_u_model.json').write_text(json.dumps(cache,indent=2)+'\n');print('PASS_THIRD_ELLIPTIC_NORMALIZED_U_MODEL_CACHED',time.monotonic()-st,flush=True)
for chart in [0,3]:
 try:
  Q,psi,up,um=point_quadratic(F,R,chart)
  cache.update(chart=chart,aux_square=None if Q is F else encode(Q.square),psi=[encode(v)for v in psi]);Path('work/5004_third_component_modular_rows_exact_u_points.json').write_text(json.dumps(cache,indent=2)+'\n');print('PASS_THIRD_GENERIC_POINT_QUADRATIC',chart,Q is F,time.monotonic()-st,flush=True);break
 except(AssertionError,ZeroDivisionError,StopIteration)as exc:print('THIRD_POINT_CHART_FAILURE',chart,repr(exc),flush=True)
