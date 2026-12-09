from pathlib import Path
import sys,json,time,inspect,itertools
sys.path.insert(0,str(Path('code').resolve()))
import sympy as S
from flint import fmpq,fmpq_mpoly,fmpq_mpoly_ctx
from finite_split_fiber_product import Product
from first_I_resonant_fzero_uniform_Koszul import null,echelon,point_quadratic as template
st=time.monotonic();p=65537;ctx=fmpq_mpoly_ctx.get(('u',));data=json.load(open('work/4999_third_component_elliptic_exact_u_model.json'))
def parse(v):
 if isinstance(v,dict):return tuple(tuple((int(e[0]),int(c.numerator)*pow(int(c.denominator),-1,p)%p)for e,c in fmpq_mpoly(v[key],ctx).to_dict().items())for key in ['real','imag','den'])
 return tuple(parse(w)for w in v)
R=[[parse(v)for v in row]for row in data['R']];sqS=parse(data['s_square']);sqF=parse(data['f_square'])
def ev(v,at,im,roots):
 if len(v)==3:
  pol=lambda es:sum(c*pow(at,j,p)for j,c in es)%p
  return(pol(v[0])+im*pol(v[1]))*pow(pol(v[2]),-1,p)%p
 return(ev(v[0],at,im,roots[:-1])+roots[-1]*ev(v[1],at,im,roots[:-1]))%p
text=inspect.getsource(template);text=text.replace('up=[z,o,F(F.base(S.I)),z];um=[z,o,-F(F.base(S.I)),z]','up=[z,o,imag,z];um=[z,o,-imag,z]');text=text[:text.index(' disc=b*b-4*c;')]+" return [rho,ell0,ell1,b,c]\n";exec(compile(text,'finite_point_coefficients','exec'))
ims=list(map(int,S.sqrt_mod(-1,p,all_roots=True)));rs=list(map(int,S.sqrt_mod(2,p,all_roots=True)));basis=list(itertools.product(range(2),repeat=4));observations=[];failed=0
for at in range(2,10001):
 try:
  emb=[]
  for im in ims:
   for rr in rs:
    ys=list(map(int,S.sqrt_mod(ev(sqS,at,im,[rr]),p,all_roots=True)))
    if len(ys)!=2:raise ValueError('nonsplit_s')
    for yy in ys:
     fs=list(map(int,S.sqrt_mod(ev(sqF,at,im,[rr,yy]),p,all_roots=True)))
     if len(fs)!=2:raise ValueError('nonsplit_f')
     emb += [(im,rr,yy,ff)for ff in fs]
  assert len(emb)==16;F=Product(p,16);imag=F.vec([e[0]for e in emb]);RF=[[F.vec([ev(v,at,im,[rr,yy,ff])for im,rr,yy,ff in emb])for v in row]for row in R]
  answers=point_quadratic(F,RF,0);mat=[]
  for i,e in enumerate(emb):mat.append([pow(e[0],a,p)*pow(e[1],b,p)*pow(e[2],c,p)*pow(e[3],d,p)%p for a,b,c,d in basis]+[v.v[i]for v in answers])
  for j in range(16):
   pivot=next(i for i in range(j,16)if mat[i][j]);mat[j],mat[pivot]=mat[pivot],mat[j];iv=pow(mat[j][j],-1,p);mat[j]=[v*iv%p for v in mat[j]]
   for i in range(16):
    if i!=j:
     co=mat[i][j];mat[i]=[(v-co*w)%p for v,w in zip(mat[i],mat[j])]
  coefs=[[mat[i][16+j]for i in range(16)]for j in range(5)];observations.append({'u':at,'coefficients':coefs});print('FINITE_POINT_COEFFICIENT_SAMPLE',len(observations),at,time.monotonic()-st,flush=True)
  Path('work/5008_third_point_interpolation_samples.json').write_text(json.dumps({'status':'FINITE_FIELD_DISCOVERY_ONLY_UNVERIFIED_OVER_QQ','prime':p,'basis_exponents_i_r_Y_eta':basis,'functions':['rho','ell0','ell1','b','c'],'samples':observations,'failed_split_or_pivot_values':failed,'seconds':time.monotonic()-st},indent=2)+'\n')
  if len(observations)>=64:break
 except (ValueError,ZeroDivisionError,AssertionError,StopIteration):failed+=1
print('FINITE_DISCOVERY_COMPLETE',len(observations),'failed',failed,time.monotonic()-st,flush=True)
