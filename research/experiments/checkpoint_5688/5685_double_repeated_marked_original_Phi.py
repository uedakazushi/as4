from pathlib import Path
import sys,json,time,itertools,functools
sys.path.insert(0,'code')
import sympy as S
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction
st=time.monotonic();d=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));rs,ss,fs,ts=S.symbols('r s f t');F=GaussianMultivariateFunctionField(rs,ss,fs,ts);fc=F.context;R,s,f,t=[F(v)for v in [rs,ss,fs,ts]];zero,one=F.zero,F.one;X=R*R+2/R;Y=2*R+1/(R*R);h=R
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
P=pf(tuple(range(6)));phis=[pf(tuple(range(6))+pair)for pair in itertools.combinations(range(6,12),2)];enc=lambda v:{'n':str(v.real),'d':str(v.den)};factor=lambda v:str(S.factor(F.to_sympy(v)));pp=factor(P);print('FRESH_REPEATED_ROOT_ORIGINAL_P',pp if len(pp)<1600 else 'LARGE_POLYNOMIAL_'+str(len(pp)),flush=True);facts=[]
for i,p in enumerate(phis):
    value=factor(p);facts.append(value);print('FRESH_REPEATED_ROOT_ORIGINAL_PHI',i,value if len(value)<1600 else 'LARGE_POLYNOMIAL_'+str(len(value)),flush=True)
report={'status':'EXACT_MARKED_REPEATED_ROOT_ORIGINAL_PHI_DISCOVERY_NOT_EXHAUSTION','parameterization':{'x':'r²+2/r','y':'2r+r^-2','h':'r'},'V':list(map(enc,V)),'P':enc(P),'Phi':list(map(enc,phis)),'P_factored':pp,'Phi_factored':facts,'V_denominators_factored':[str(S.factor(F.to_sympy(GaussianMultivariateFraction(F,v.den,fc.constant(0),fc.constant(1),False))))for v in V],'seconds':time.monotonic()-st};Path('work/5685_double_repeated_marked_original_Phi.json').write_text(json.dumps(report,indent=2)+'\n');print('FRESH_REPEAT_MARKED_PHI_DONE',report['seconds'],flush=True)
