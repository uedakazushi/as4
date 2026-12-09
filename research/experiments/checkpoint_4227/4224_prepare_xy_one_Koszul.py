from pathlib import Path
src=Path('code/verify_scalar_quarter_two_point_balanced_nondeg_form_I_t_axis_finite_open_and_closed_constructed_geometry.py').read_text();tail=src[src.index('def matnull'):src.index('from flint import fmpq,fmpq_poly')];tail=tail.replace('up=[zero,one,lf(lh(nn)),zero];um=[zero,one,lf(lh(1/nn)),zero]','up=[zero,one,im,zero];um=[zero,one,-im,zero]')
head='''from pathlib import Path
import sys,json,itertools,time,sympy as sp,functools,gzip
sys.path.insert(0,'code')
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,NativeQuadraticFunctionField,NativeQuadraticFraction,GaussianMultivariateFraction
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
ROOT=Path('.');begin=time.monotonic();branch=sys.argv[1];nv=sp.Symbol('n');B=GaussianMultivariateFunctionField(nv);nn=B(nv)
H=NativeQuadraticFunctionField(B,B(2))
def lh(c):return NativeQuadraticFraction(H,c,B.zero)
rows=json.load(open('work/4223_xy_one_quadratic_parameterizations.json'))['records'];rec=next(r for r in rows if r['branch']==branch and (branch=='rational'or r['s']=='-1/(hh**3 + 5)'))
def expr(q):return sp.sympify(q).subs(sp.Symbol('hh'),nv)
hb=B(expr(rec['h']));sb0=B(expr(rec['s']));fb2=B(expr(rec['f_square']));xb=1/hb if branch=='rational'else -hb*hb;yb=hb if branch=='rational'else -1/(hb*hb)
F=NativeQuadraticFunctionField(H,lh(fb2))
def lf(c):return NativeQuadraticFraction(F,c,H.zero)
def base(c):return lf(lh(B(c)))
h=lf(lh(hb));ss=lf(lh(sb0));ff=F.generator;x=lf(lh(xb));y=lf(lh(yb));t=F.zero;zero=F.zero;one=F.one;im=base(sp.I)
D=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));auxctx=fmpq_mpoly_ctx.get(('hh','v4','v5','x','y','t'))
def evq(poly,vals):
 out=zero
 for m,c in poly.to_dict().items():
  if any(m[j]and not vals[j]for j in range(len(vals))):continue
  z=base(sp.Rational(str(c)))
  for v,e in zip(vals,m):
   if e:z*=v**int(e)
  out+=z
 return out
vals=[h,ss,ff,x,y,t];den=evq(fmpq_mpoly(D['auxiliary_denominator'],auxctx),vals);assert den
uu,v7,v9=[evq(fmpq_mpoly(q,auxctx),vals)/den for q in D['auxiliary_numerators']]
V=[zero]*12;V[4]=ss;V[5]=ff;V[7]=v7;V[9]=v9;V[1]=2*h*((y-2*h)*ss-t*ff+uu);V[3]=(y-2*h)*ss-2*uu;V[6]=t*ff-uu;V[8]=h*uu;V[11]=one
pc=fmpq_mpoly_ctx.get(('x','y','t'));evalt=lambda q:evq(q,[x,y,t])
for j,row in zip(D['linear_solved_coordinates'],D['linear_rows']):
 co=[evalt(fmpq_mpoly(q,pc))for q in row];V[j]=-sum((co[k]*V[k]for k in range(12)if k!=j),zero)/co[j]
qc=fmpq_mpoly_ctx.get(('v4','v5','hh','y','t'))
for q in D['quadrics']:assert not evq(fmpq_mpoly(q,qc),[ss,ff,h,y,t])
C=[[zero]*12 for _ in range(12)]
for row,(i,j)in zip(D['global_kernel_numerator'],itertools.combinations(range(12),2)):
 co=sum((evalt(fmpq_mpoly(q,pc))*v for q,v in zip(row,V)),zero);C[i][j]=co;C[j][i]=-co
@functools.cache
def initpf(ix):
 if not ix:return one
 return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*initpf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero)
assert initpf(tuple(range(6)))
frame=[[zero]*12 for _ in range(16)]
for col,terms in enumerate([[(1,one/2),(4,one/2)],[(3,one/2),(12,one/2)],[(7,one/2),(13,one/2),(0,-one)],[(11,one/2),(14,one/2)],[(15,one),(2,-one/2),(8,-one/2)],[(5,one),(10,one),(0,x),(2,y/2),(8,y/2),(6,t/2),(9,t/2)]]):
 for row,c in terms:frame[row][col]=c
for col,(i,j)in enumerate(itertools.combinations(range(4),2),6):frame[4*i+j][col]=im;frame[4*j+i][col]=-im
R=[[sum((frame[i][j]*C[j][k]for j in range(12)),zero)for k in range(6)]for i in range(16)]
prime=1009;imod=469;dm=int(sp.sqrt_mod(2,prime));nm=0;em=0

def sb(c):
 def ev(q):return sum(int(a.numerator)*pow(int(a.denominator)%prime,-1,prime)*pow(nm,int(m[0]),prime)for m,a in q.to_dict().items())%prime
 return(ev(c.real)+imod*ev(c.imag))*pow(ev(c.den),-1,prime)%prime
def sh(c):return(sb(c.a)+dm*sb(c.b))%prime
def sample(c):return(sh(c.a)+em*sh(c.b))%prime
for nm in range(2,70):
 try:
  sq=sh(F.square);es=sp.sqrt_mod(sq,prime,all_roots=True)
  if not sq or not es:continue
  em=int(es[0])
  if not sample(initpf(tuple(range(6)))):continue
  break
 except (ValueError,ZeroDivisionError):continue
else:raise ValueError('no regular sampling point')
assert dm*dm%prime==2 and em*em%prime==sh(F.square)
print('XY_ONE_EXACT_ORIGINAL_RELATIONS_READY',branch,'sample',nm,dm,em,time.monotonic()-begin,flush=True)
inp=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_t_axis_finite_open_and_closed_constructed_geometry.json'))
'''
end='''
report={'status':'PASS_GENERIC_XY_ONE_CONSTRUCTED_BRANCH_KOSZUL_PROTOTYPE','branch':branch,'filtration':result,'norm_count':len(norms),'sample':[prime,nm,dm,em],'seconds':time.monotonic()-begin,'scope':'Constructed branch only; no ambient exhaustion or allclosed AS sufficiency.'}
Path('work/4224_'+branch+'_Koszul.json').write_text(json.dumps(report,indent=2)+'\\n')
literal={'points':[[enc4(c.a)+enc4(c.b)for c in row]for row in points],'pivot_norms':[enc4(c)for c in norms]}
Path('work/4224_'+branch+'_Koszul_literal.json.gz').write_bytes(gzip.compress(json.dumps(literal,separators=(',',':')).encode(),mtime=0));print(report,flush=True)
'''
Path('work/4224_xy_one_constructed_Koszul.py').write_text(head+tail+end)
