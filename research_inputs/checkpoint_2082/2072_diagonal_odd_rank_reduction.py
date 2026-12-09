import sys,json
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from sympy.polys.rings import ring
from scalar_quarter_native_pfaffians import native_pfaffians
r=json.load(open('work/2028_diagonal_zero_J0_free_kernel.json'));u=s.Symbol('u',real=True);N=s.Matrix([[s.sympify(co,locals={'u':u}) for co in row] for row in r['kernel']]);N[:,5]=N[:,5]+(u+1)*N[:,2]
for j in [2,3,4,7,8,9]:N[:,j]=s.zeros(66,1)
native=native_pfaffians(N,(u,),(u,));R,*_=ring(list(s.symbols('v:12'))+[u],s.QQ)
def convert(pp):return R.from_dict({tuple(int(e) for e in mon):s.QQ.convert(co) for mon,co in pp.to_dict().items()})
g=R.gens;A,B,C,D,E,F=[g[j] for j in [0,1,5,6,10,11]];tau=g[12]+1;P=convert(native['SS']);J=tau*C*C-A*D;Q=B*F-E*C;K=P+2*E*J;targets=[E*K,F*K,Q*J];raw=[convert(pp) for ix,pp in native['sources'] if pp];lookup={tuple(pp.monic().terms()):(j,pp) for j,pp in enumerate(raw)};report={'scope':'OriginalconditionalPfscalaridentities','den':native['unit_denominator_exponents'],'identities':[],'P':str(P),'K':str(K),'Q':str(Q),'J':str(J)}
for target in targets:
 key=tuple(target.monic().terms());assert key in lookup,'TargetnotascalaroriginalPf';j,pp=lookup[key];ratio=target.terms()[0][1]/pp.terms()[0][1];assert target==ratio*pp;report['identities'].append({'target':str(target),'source':j,'coefficient':str(ratio)});print('ODD_RANK_REDUCTION_ORIGINAL_IDENTITY',j,ratio,flush=True)
assert P.degree(E)<=1 and P.degree(F)<=1
assert not P.compose(E,R.zero).compose(F,R.zero)
K0=K.compose(B,R.zero).compose(C,R.zero);assert K0==A*D*(tau*F-E)
Kn=K.compose(C,R.one).compose(F,R.one).compose(E,B);Delta=tau**3+tau*(A+B)-A*B;C0=A*(B+1)+B*(tau*tau+tau+1)+tau*tau;assert Kn==Delta*D+C0
assert (B+1)*Delta-(tau-B)*C0==(tau+1)**2*B**2
assert tau*Delta+A*C0==(A+tau*tau)*(A*B+A+B+tau*tau)
Path('work/2072_diagonal_odd_rank_reduction.json').write_text(json.dumps(report,indent=2)+'\n');print('ODD_RANK_REDUCTION_ALL_IDENTITIES_PASS',flush=True)
