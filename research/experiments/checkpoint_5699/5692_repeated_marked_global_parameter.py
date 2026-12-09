from pathlib import Path
import json,sys,time,itertools,functools
sys.path.insert(0,'code')
import sympy as S
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction
from first_I_double_cubic_repeated_marked_chart import build_repeated_marked_chart
st=time.monotonic();old=build_repeated_marked_chart('.');rs,us,fs,ts=S.symbols('r u f t');F=GaussianMultivariateFunctionField(rs,us,fs,ts);fc=F.context;rr,uv,fv,tv=fc.gens();R,U,f,t=[F(v)for v in [rs,us,fs,ts]];zero,one=F.zero,F.one;D=3*R**3+1;K=R**3+1;Sv=fmpq(3,2)*rr**3+(3*rr**3+1)*uv;Zv=fmpq(1,2)*rr**3+(rr**3+1)*uv;vS=F(S.Rational(3,2))*R**3+D*U;vZ=R**3/2+K*U;oldctx=fmpq_mpoly_ctx.get(('r','s','f','t'));V=[]
for v in old['V']:
    n=fmpq_mpoly(str(v.real),oldctx).compose(rr,Sv,fv,tv);d=fmpq_mpoly(str(v.den),oldctx).compose(rr,Sv,fv,tv);v=GaussianMultivariateFraction(F,n,fc.constant(0),d,True);quot,rem=divmod(rr**3,v.den);assert not rem;V.append(v)
assert V[4]==vS and V[5]==f and V[11]==one and 2*R*R*V[6]-R*R*t*f==vZ and (3*vZ-vS)/2==U
assert K*vS-R**3==D*vZ
X=R*R+2/R;Y=2*R+1/(R*R);pc=fmpq_mpoly_ctx.get(('x','y','t'));family=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'))
def pull(text):
    out=zero
    for ex,c in fmpq_mpoly(text,pc).to_dict().items():
        val=GaussianMultivariateFraction(F,fc.constant(c),fc.constant(0),fc.constant(1),False)
        for v,e in zip([X,Y,t],ex):val*=v**int(e)
        out+=val
    return out
C=[[zero]*12 for _ in range(12)]
for row,(a,b)in zip(family['global_kernel_numerator'],itertools.combinations(range(12),2)):C[a][b]=sum((pull(n)*v for n,v in zip(row,V)),zero);C[b][a]=-C[a][b]
@functools.cache
def pf(ix):
    if not ix:return one
    return sum(((-1)**(j+1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero)
P=pf(tuple(range(6)));phis=[pf(tuple(range(6))+pair)for pair in itertools.combinations(range(6,12),2)];a=t*t-4;L=t*f+2*R*vS;W=phis[0]+phis[12]
assert P==-K*a*L*vZ*vZ/R**4
assert vZ*P==2*R*R*W
assert P**3+4*K*a*L*W*W==zero
enc=lambda v:{'n':str(v.real),'d':str(v.den)}
literal={'V':list(map(enc,V)),'P':enc(P),'Phi':list(map(enc,phis))}
record={'status':'PASS_GLOBAL_RUNIT_REPEATED_MARKED_AFFINE_PLANE_CLOSURE_ALL_CLOSED_NILPOTENCE','domain':'r unit; u,f,t arbitrary; no D or K inversion','S':'3r³/2+(3r³+1)u','Z':'r³/2+(r³+1)u','inverse_parameter':'u=(3Z-S)/2; Z=2r²V6-r²tV5,S=V4','literal':literal,'denominators_divide_r_cubed':True,'original_chart_on_Dunit':'u=(s-3r³/2)/D and Z=((r³+1)s-r³)/D','D_zero_covered':True,'K_zero_covered':True,'identities':['P=-K(t²-4)(tf+2rS)Z²/r4','ZP=2r²(Phi67+Phi9,10)','P³+4K(t²-4)(tf+2rS)(Phi67+Phi9,10)²=0'],'seconds':time.monotonic()-st};Path('work/5692_repeated_marked_global_parameter.json').write_text(json.dumps(record,indent=2)+'\n');print(record['status'],record['seconds'],flush=True)
