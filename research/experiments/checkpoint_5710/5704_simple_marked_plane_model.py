"""Uniform original Pfaffian nilpotence on the repeated-root marked chart.
The literal regular extension is defined at every r*(3r^3+1)!=0.
No exhaustion of all original double-root candidates is asserted.
"""
from pathlib import Path
import json,time,itertools,functools
import sympy as S
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction
from scalar_quarter_fixed_projection_kernel import RIGHT

def build_simple_marked_chart(root):
 st=time.monotonic();d=json.loads((Path(root)/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json').read_text());rs,ss,fs,ts=S.symbols('r s f t');F=GaussianMultivariateFunctionField(rs,ss,fs,ts);fc=F.context;R,s,f,t=[F(v)for v in [rs,ss,fs,ts]];zero,one=F.zero,F.one;X=R*R+2/R;Y=2*R+1/(R*R);h=1/(R*R)
 lc=fmpq_mpoly_ctx.get(('hh','v4','v5','x','y','t'));pc=fmpq_mpoly_ctx.get(('x','y','t'))
 def pull(text,ctx,images):
     return sum((F(GaussianMultivariateFraction(F,fc.constant(c),fc.constant(0),fc.constant(1),False))*functools.reduce(lambda a,b:a*b,(v**int(e)for v,e in zip(images,ex)),one)for ex,c in fmpq_mpoly(text,ctx).to_dict().items()),zero)
 sub=[h,s,f,X,Y,t];den=pull(d['auxiliary_denominator'],lc,sub);u,g,j=[pull(n,lc,sub)/den for n in d['auxiliary_numerators']];V=[zero]*12;V[4]=s;V[5]=f;V[7]=g;V[9]=j;V[11]=one;V[8]=h*u;V[6]=t*f-u;V[1]=2*h*((Y-2*h)*s-t*f+u);V[3]=(Y-2*h)*s-2*u
 for k,row in zip(d['linear_solved_coordinates'],d['linear_rows']):
     co=[pull(c,pc,[X,Y,t])for c in row];V[k]=-sum((co[i]*V[i]for i in range(12)if i!=k),zero)/co[k]
 C=[[zero]*12 for _ in range(12)]
 for row,(a,b)in zip(d['global_kernel_numerator'],itertools.combinations(range(12),2)):
     C[a][b]=sum((pull(n,pc,[X,Y,t])*v for n,v in zip(row,V)),zero);C[b][a]=-C[a][b]
 @functools.cache
 def pf(ix):
     if not ix:return one
     return sum(((-1)**(j+1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero)
 return locals()
