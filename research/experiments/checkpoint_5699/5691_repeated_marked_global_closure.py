from pathlib import Path
import json,sys,time,itertools,functools
sys.path.insert(0,'code')
import sympy as S
from flint import fmpq_mpoly,fmpq_mpoly_ctx
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction
from first_I_double_cubic_repeated_marked_chart import build_repeated_marked_chart
st=time.monotonic();old=build_repeated_marked_chart('.');rs,ss,fs,ts,zs=S.symbols('r s f t z');F=GaussianMultivariateFunctionField(rs,ss,fs,ts,zs);fc=F.context;rr,sv,fv,tv,zv=fc.gens();R,s,f,t,z=[F(v)for v in [rs,ss,fs,ts,zs]];zero,one=F.zero,F.one;Dpol=3*rr**3+1;Hpol=(rr**3+1)*sv-rr**3-Dpol*zv;V=[]
for v in old['V']:
    n=fmpq_mpoly(str(v.real),fc);d=fmpq_mpoly(str(v.den),fc);q,rem=divmod(d,Dpol)
    if not rem:
        nd,nr=divmod(n,Dpol);A=nr.compose(rr,fc.constant(0),fv,tv,zv);assert nr==A*(2*sv+1);n=nd-A*(sv-1-3*zv);d=q
    assert len(d)==1 and all(not any(ex[1:])for ex in d.monoms());V.append(GaussianMultivariateFraction(F,n,fc.constant(0),d,True))
assert V[4]==s and V[5]==f and V[11]==one and 2*R*R*V[6]-R*R*t*f==z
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
P=pf(tuple(range(6)));phis=[pf(tuple(range(6))+pair)for pair in itertools.combinations(range(6,12),2)];B=(R**3+1)*s-R**3;D=3*R**3+1;H=GaussianMultivariateFraction(F,Hpol,fc.constant(0),fc.constant(1),False);a=t*t-4;L=t*f+2*R*s;W=phis[0]+phis[12];diffs=[P+(R**3+1)*a*L*z*z/R**4,z*P-2*R*R*W,P**3+4*(R**3+1)*a*L*W*W];cof=[]
for j,v in enumerate(diffs):
    assert not v.imag;quot,rem=divmod(v.real,Hpol);assert not rem;co=GaussianMultivariateFraction(F,quot,fc.constant(0),v.den,True);assert v==H*co;cof.append(co);print('GLOBAL_MARKED_CLOSURE_IDENTITY',j+1,'cofactor_terms',len(co.real),'den',str(co.den),'seconds',time.monotonic()-st,flush=True)
enc=lambda v:{'n':str(v.real),'d':str(v.den)}
literal={'V':list(map(enc,V)),'P':enc(P),'Phi':list(map(enc,phis)),'identity_cofactors':list(map(enc,cof)),'H':str(Hpol)}
record={'status':'PASS_ALL_RUNIT_REPEATED_MARKED_FLAT_CLOSURE_P_CUBED_NILPOTENCE','domain':'r unit; H=(r³+1)s-r³-(3r³+1)z=0; f,t arbitrary','literal':literal,'recoverable_coordinates':'s=V4,f=V5,z=2r²V6-r²tV5,V11=1','all_V_denominators_r_monomials':True,'covers_D_zero':'at r³=-1/3, s=-1/2; f,z free','covers_K_zero':'at r³=-1, z=-1/2; s,f free','seconds':time.monotonic()-st};Path('work/5691_repeated_marked_global_closure.json').write_text(json.dumps(record,indent=2)+'\n');print(record['status'],record['seconds'],flush=True)
