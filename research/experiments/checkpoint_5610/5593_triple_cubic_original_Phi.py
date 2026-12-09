from pathlib import Path
import sys,json,time,itertools,functools
sys.path.insert(0,'code')
import sympy as S
from flint import fmpq_mpoly_ctx,fmpq_mpoly
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction
st=time.monotonic();d=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));ss,ff,tt=S.symbols('s f t');F=GaussianMultivariateFunctionField(ss,ff,tt);ctx=F.context;s,f,t=map(F,[ss,ff,tt]);z,o=F.zero,F.one
lc=fmpq_mpoly_ctx.get(('hh','v4','v5','x','y','t'));pc=fmpq_mpoly_ctx.get(('x','y','t'));sc=fmpq_mpoly_ctx.get(('v4','v5','hh','y','t'));cp=lambda x:ctx.constant(x)
sub=[cp(1),ctx.gens()[0],ctx.gens()[1],cp(3),cp(3),ctx.gens()[2]]
def pull(v,C,images):return GaussianMultivariateFraction(F,fmpq_mpoly(v,C).compose(*images),ctx.constant(0),ctx.constant(1),False)
den=pull(d['auxiliary_denominator'],lc,sub);aux=[pull(v,lc,sub)/den for v in d['auxiliary_numerators']];u,g,j=aux
V=[z]*12;V[4]=s;V[5]=f;V[7]=g;V[9]=j;V[11]=o;V[1]=2*((3-2)*s-t*f+u);V[3]=(3-2)*s-2*u;V[6]=t*f-u;V[8]=u
for k,row in zip(d['linear_solved_coordinates'],d['linear_rows']):
 co=[pull(a,pc,[cp(3),cp(3),ctx.gens()[2]])for a in row];V[k]=-sum((co[a]*V[a]for a in range(12)if a!=k),z)/co[k]
N=[[pull(v,pc,[cp(3),cp(3),ctx.gens()[2]])for v in row]for row in d['global_kernel_numerator']];C=[[z]*12 for _ in range(12)]
for row,(a,b)in enumerate(itertools.combinations(range(12),2)):C[a][b]=sum((N[row][k]*V[k]for k in range(12)),z);C[b][a]=-C[a][b]
@functools.cache
def pf(ix):
 if not ix:return o
 return sum(((-1 if a%2==0 else 1)*C[ix[0]][ix[a]]*pf(ix[1:a]+ix[a+1:])for a in range(1,len(ix))),z)
P=pf(tuple(range(6)));phis=[pf(tuple(range(6))+pair)for pair in itertools.combinations(range(6,12),2)];qs=[pull(v,sc,[ctx.gens()[0],ctx.gens()[1],cp(1),cp(3),ctx.gens()[2]])for v in d['quadrics']]
enc=lambda v:{'real':str(v.real),'imag':str(v.imag),'den':str(v.den)}
print('TRIPLE_MARKED_QS',*[str(S.factor(F.to_sympy(q)))for q in qs],sep='\n',flush=True);print('P',S.factor(F.to_sympy(P)),flush=True)
factors={}
for a,phi in enumerate(phis):
 assert not phi.imag
 val=S.factor(F.to_sympy(phi));print('ORIGINAL_PHI',a,val,flush=True);factors[a]=str(val)
report={'status':'DISCOVERY_EXACT_ORIGINAL_PHI_ON_TRIPLE_MARKED_CONSTRUCTION_NOT_EXHAUSTION','V':list(map(enc,V)),'P':enc(P),'Phi':list(map(enc,phis)),'quadrics':list(map(enc,qs)),'factored_Phi':factors,'seconds':time.monotonic()-st};Path('work/5593_triple_cubic_original_Phi.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS_FRESH_ORIGINAL_PHI',time.monotonic()-st,flush=True)
