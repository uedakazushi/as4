from pathlib import Path
import json,sys,time,itertools,functools,importlib.util
sys.path.insert(0,'code')
import sympy as S
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction
st=time.monotonic();spec=importlib.util.spec_from_file_location('simple_plane','work/5704_simple_marked_plane_model.py');mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod);old=mod.build_simple_marked_chart('.');hs,qs=S.symbols('h q');F=GaussianMultivariateFunctionField(hs,qs);fc=F.context;hp,qp=fc.gens();H,Q=[F(v)for v in [hs,qs]];R=H*H;T=Q+1/Q;zero,one=F.zero,F.one;ii=F(S.I);par=fmpq_mpoly_ctx.get(('r','t'));diagonal=json.load(open('work/5703_simple_marked_conic_diagonalization.json'))
@functools.cache
def evalpoly(text):
    p=fmpq_mpoly(text,par);d=max(0,int(p.degrees()[1]));out=fc.constant(0)
    for (a,b),co in p.to_dict().items():out+=co*hp**(2*int(a))*qp**(d-int(b))*(qp*qp+1)**int(b)
    return GaussianMultivariateFraction(F,out,fc.constant(0),qp**d,True)
def pull(v):return evalpoly(v['n'])/evalpoly(v['d'])
Pmat=[[pull(v)for v in row]for row in diagonal['coordinate_matrix']];qm=R**6-R**3*T*T+2*R**3+1;qp1=R**6+R**3*T*T-6*R**3+1;e=[ii*R**4*(R**3-1)*H*(Q-1/Q),ii*R**3*qp1*(Q-1/Q)/3,qm];ratios=[pull(v)for v in diagonal['square_ratios']];assert e[0]**2==ratios[0]*e[2]**2 and e[1]**2==ratios[1]*e[2]**2
def primitive(vs):
    den=fc.constant(1)
    for v in vs:den=(den//den.gcd(v.den))*v.den
    co=[(v.real*(den//v.den),v.imag*(den//v.den))for v in vs];g=fc.constant(0)
    for a,b in co:g=g.gcd(a).gcd(b)
    return [GaussianMultivariateFraction(F,a//g,b//g,fc.constant(1),False)for a,b in co]
plane=primitive([sum((Pmat[i][j]*e[j]for j in range(3)),zero)for i in range(3)]);sig,phi,omega=plane;V=[]
def coefficient_poly(p):
    assert all(ex[1]==ex[2]==0 for ex in p.monoms());return par.from_dict({(ex[0],ex[3]):co for ex,co in p.to_dict().items()})
for v in old['V']:
    den=evalpoly(str(coefficient_poly(v.den)));groups={}
    for ex,co in v.real.to_dict().items():
        assert int(ex[1])+int(ex[2])<=1;key=(int(ex[1]),int(ex[2]));groups.setdefault(key,{})[(int(ex[0]),int(ex[3]))]=co
    cs={key:evalpoly(str(par.from_dict(dd)))/den for key,dd in groups.items()};V.append(cs.get((1,0),zero)*sig+cs.get((0,1),zero)*phi+cs.get((0,0),zero)*omega)
V=primitive(V);print('RATIONAL_SIMPLE_MARKER_PRIMITIVE_TOP_READY','terms',[len(v.real)+len(v.imag)for v in V],'degrees',[max(v.real.total_degree(),v.imag.total_degree())for v in V],time.monotonic()-st,flush=True)
pc=fmpq_mpoly_ctx.get(('x','y','t'));X=R*R+2/R;Y=2*R+1/(R*R);family=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'))
@functools.cache
def param(text):
    out=zero
    for ex,co in fmpq_mpoly(text,pc).to_dict().items():
        v=GaussianMultivariateFraction(F,fc.constant(co),fc.constant(0),fc.constant(1),False)
        for b,k in zip([X,Y,T],ex):v*=b**int(k)
        out+=v
    return out
C=[[zero]*12 for _ in range(12)]
for row,(a,b)in zip(family['global_kernel_numerator'],itertools.combinations(range(12),2)):C[a][b]=sum((param(n)*v for n,v in zip(row,V)),zero);C[b][a]=-C[a][b]
@functools.cache
def pf(ix):
    if not ix:return one
    return sum(((-1)**(j+1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero)
P=pf(tuple(range(6)));phis=[pf(tuple(range(6))+pair)for pair in itertools.combinations(range(6,12),2)];assert P and all(not v for v in phis);print('FULL_ORIGINAL15_PHI_ZERO_GENERIC_P_NONZERO',time.monotonic()-st,flush=True)
frame=[[zero]*12 for _ in range(16)]
for j,entries in enumerate([[(1,one/2),(4,one/2)],[(3,one/2),(12,one/2)],[(7,one/2),(13,one/2),(0,-one)],[(11,one/2),(14,one/2)],[(15,one),(2,-one/2),(8,-one/2)],[(5,one),(10,one),(0,X),(2,Y/2),(8,Y/2),(6,T/2),(9,T/2)]]):
    for at,v in entries:frame[at][j]=v
for j,(a,b)in enumerate(itertools.combinations(range(4),2)):frame[4*a+b][j+6]=ii;frame[4*b+a][j+6]=-ii
rels=[primitive([sum((frame[w][j]*C[j][col]for j in range(12)),zero)for w in range(16)])for col in range(6)];enc=lambda v:{'real':str(v.real),'imag':str(v.imag),'den':str(v.den)}
report={'status':'PASS_RATIONAL_SIMPLE_MARKED_DOUBLE_CANDIDATE_FAMILY_GROWTH_PENDING','parameters':['h','q'],'r':'h²','t':'q+q^-1','x':'h4+2/h²','y':'2h²+h^-4','marker':'h^-4','primitive_top':list(map(enc,V)),'original_P':enc(P),'relations':[[enc(v)for v in row]for row in rels],'all15_original_Phi_zero':True,'P_generically_nonzero':True,'relation_term_counts':[sum(len(v.real)+len(v.imag)for v in row)for row in rels],'seconds':time.monotonic()-st};Path('work/5705_simple_marked_rational_candidate_family.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['relation_term_counts'],report['seconds'],flush=True)
