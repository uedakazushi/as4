from pathlib import Path
import sys,json,time,functools,itertools
import sympy as S
from flint import fmpq_mpoly_ctx,fmpq_mpoly
sys.path.insert(0,'code')
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,NativeQuadraticFunctionField
from first_I_resonant_fzero_uniform_Koszul import echelon,null,point_quadratic

def construct(root):
 st=time.monotonic();hs=S.Symbol('h');B=GaussianMultivariateFunctionField(hs);F=NativeQuadraticFunctionField(B,2);h=F(B(hs));r=F.generator;u=h**3;x=(u+4)/(3*h);y=(4*u+1)/(3*h*h);f=3*r*u/(u+1);z,o=F.zero,F.one;ii=F(B(S.I));V=[z for _ in range(12)];V[1]=2*h;V[3]=-2*o;V[5]=f;V[6]=-o;V[8]=h;V[9]=f/(h*h);V[11]=2*h*(h+y);p=2*f/h;V[7]=x*f+y*V[9]-(x*y+1)*p/4;V[0]=(x*y+3)*p/2-2*x*f-2*y*V[9]
 data=json.load(open(Path(root)/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));pc=fmpq_mpoly_ctx.get(('x','y','t'))
 @functools.cache
 def param(text):return sum((F(int(c.numerator))/int(c.denominator)*x**int(a)*y**int(b)for(a,b,t),c in fmpq_mpoly(text,pc).to_dict().items()if not t),z)
 rows=[[param(text)for text in row]for row in data['linear_rows']];V[2]=-sum((a*V[k]for k,a in enumerate(rows[1])if k!=2),z)*3/2;V[10]=-sum((a*V[k]for k,a in enumerate(rows[2])if k!=10),z);assert all(not sum((a*v for a,v in zip(row,V)),z)for row in rows)
 C=[[z for _ in range(12)]for _ in range(12)]
 for row,(a,b)in zip(data['global_kernel_numerator'],itertools.combinations(range(12),2)):C[a][b]=sum((param(c)*v for c,v in zip(row,V)),z);C[b][a]=-C[a][b]
 L=[[z for _ in range(12)]for _ in range(16)]
 for n,entries in enumerate([[(1,o/2),(4,o/2)],[(3,o/2),(12,o/2)],[(7,o/2),(13,o/2),(0,-o)],[(11,o/2),(14,o/2)],[(15,o),(2,-o/2),(8,-o/2)],[(5,o),(10,o),(0,x),(2,y/2),(8,y/2)]]):
  for at,a in entries:L[at][n]=a
 for n,(a,b)in enumerate(itertools.combinations(range(4),2)):L[4*a+b][6+n]=ii;L[4*b+a][6+n]=-ii
 LC=[[sum((L[a][k]*C[k][b]for k in range(12)),z)for b in range(12)]for a in range(16)]
 W=[sum((LC[a][k]*L[b][k]for k in range(12)),z)for a in range(16)for b in range(16)]
 # Normalize the first six coefficient columns by their nonsingular SS block.
 aug=[C[a][:6]+[o if a==b else z for b in range(6)]for a in range(6)];rr,pivs=echelon(aug,12,F);assert pivs==list(range(6));inv=[row[6:]for row in rr]
 R=[[sum((LC[a][k]*inv[k][b]for k in range(6)),z)for b in range(6)]for a in range(16)]
 print('FRESH_GENERIC_K_TENSOR_RELATIONS_READY',time.monotonic()-st,flush=True)
 return locals()
if __name__=='__main__':
 d=construct('.');F=d['F'];R=d['R'];st=time.monotonic()
 for chart in [0,3]:
  try:Q,point,up,um=point_quadratic(F,R,chart);print('POINT_CHART_SUCCESS',chart,'collapsed',Q is F,'seconds',time.monotonic()-st,flush=True);break
  except(AssertionError,StopIteration,ZeroDivisionError)as e:print('POINT_CHART_FAILURE',chart,type(e).__name__,str(e),time.monotonic()-st,flush=True)
 else:raise AssertionError('NO_POINT_CHART')
 print('POINT_PROBE_COMPLETE',time.monotonic()-st,flush=True)
