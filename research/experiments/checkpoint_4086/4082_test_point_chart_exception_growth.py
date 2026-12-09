from pathlib import Path
import sys,json,itertools,time,sympy as sp
sys.path.insert(0,'code')
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,NativeQuadraticFunctionField,NativeQuadraticFraction
from exact_multivariate_hilbert import hilbert
from flint import fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();B=GaussianMultivariateFunctionField(sp.Symbol('dummy'));H=NativeQuadraticFunctionField(B,2)
def lh(c):return NativeQuadraticFraction(H,c,B.zero)
F=NativeQuadraticFunctionField(H,5)
def lf(c):return NativeQuadraticFraction(F,c,H.zero)
alpha=lf(H.generator);beta=F.generator;im=lf(lh(B(sp.I)));t=alpha*(beta+im)/2;delta=alpha*(1+im*beta)/2;uu=2+im*beta;D=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));pc=fmpq_mpoly_ctx.get(('x','y','t'));Z,O=F.zero,F.one
assert not(t*t-uu)and not(delta*delta-(uu-4))
records=[]
for branch in [0,1]:
 k=alpha*(beta-5*im)/10 if branch==0 else alpha*(2*im-beta)/2;e=delta*beta/5 if branch==0 else delta*alpha;s=(e-t)/2;f=O;r=k-2*e
 assert not((t*t-7)*k*k+t*(2*t*t-5)*k+t**4-7*t*t+9)
 assert not(3*e*e-((t*t-6)+2*t*k-2*k*k))
 V=[-2*s*t+(3-t*t)*f-t*r,3*s+2*t*f+r,(6-t*t)*f,-9*s-4*t*f-r,s,f,-7*s/2-t*f-r/2,s*t+(t*t-1)*f/2+t*r/2,7*s/2+2*t*f+r/2,s*t+(t*t/2+1)*f,-6*s*t+3*(1-t*t)*f-t*r,r]
 def ev(ss):return sum((F(sp.Rational(str(c)))*t**int(m[2])for m,c in fmpq_mpoly(ss,pc).to_dict().items()if not m[0]and not m[1]),Z)
 C=[[Z]*12 for _ in range(12)]
 for row,(i,j)in zip(D['global_kernel_numerator'],itertools.combinations(range(12),2)):
  co=sum((ev(q)*v for q,v in zip(row,V)),Z);C[i][j]=co;C[j][i]=-co
 frame=[[Z]*12 for _ in range(16)]
 for col,terms in enumerate([[(1,O/2),(4,O/2)],[(3,O/2),(12,O/2)],[(7,O/2),(13,O/2),(0,-O)],[(11,O/2),(14,O/2)],[(15,O),(2,-O/2),(8,-O/2)],[(5,O),(10,O),(6,t/2),(9,t/2)]]):
  for row,c in terms:frame[row][col]=c
 for col,(i,j)in enumerate(itertools.combinations(range(4),2),6):frame[4*i+j][col]=im;frame[4*j+i][col]=-im
 R=[[sum((frame[i][j]*C[j][kk]for j in range(12)),Z)for kk in range(6)]for i in range(16)];rels=[[(j//4,j%4,R[j][kk])for j in range(16)if R[j][kk]]for kk in range(6)];dims,stages=hilbert(rels,F,4);records.append({'branch':branch,'dimensions':dims});print('EXACT_QQ_I_SQRT2_SQRT5_POINT_CHART_EXCEPTION',branch,dims,time.monotonic()-st,flush=True)
Path('work/4082_point_chart_exception_growth.json').write_text(json.dumps({'scope':'Exact lowdegreegrowth, AS exclusion if wrong; agreement is not Koszul/AS proof','u_equation':'u²-4u+9=0','records':records,'seconds':time.monotonic()-st},indent=2)+'\n')
