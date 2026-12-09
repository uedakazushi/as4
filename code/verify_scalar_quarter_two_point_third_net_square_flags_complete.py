"""Exact plane stabilizer, five square flags, five square-free flags, and the completed square-flag classification."""
import json,sympy as s
from pathlib import Path
from itertools import product
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_two_point_third_net_square_flags_complete'
b,c,d=s.symbols('b c d');r,t,u=s.symbols('r t u');B,C,D,E,X,T=s.symbols('B C D E X T');N=[b*c,c*d,d*d]
# A square in N has vanishing b² and c² coefficients, hence only d² occurs.
Q=s.Poly((r*b+t*c+u*d)**2,b,c,d);assert Q.coeff_monomial(b*b)==r*r and Q.coeff_monomial(c*c)==t*t
# Fixing kd forces c to lie in <c,d>, because N intersect d< b,c,d > = <cd,d²>.
P=s.Matrix([[B,0,0],[E,C,0],[X,T,D]]);assert s.expand(P.det())==B*C*D
bc=s.Poly((B*b+E*c+X*d)*(C*c+T*d),b,c,d);assert bc.coeff_monomial(c*c)==E*C and bc.coeff_monomial(b*d)==B*T
P=P.subs({E:0,T:0});sub=dict(zip([b,c,d],P.T*s.Matrix([b,c,d])));basis=s.Matrix([[B*C,0,0],[C*X,C*D,0],[0,0,D*D]]);assert all(s.expand(q.subs(sub,simultaneous=True)-sum(N[j]*basis[j,k]for j in range(3)))==0 for k,q in enumerate(N));assert s.expand(basis.det())==B*C*C*D**3
# Five line orbits in the plane; each normalization is invertible on its stated chart.
lines=[]
for rv,tv,uv in [(r,0,u),(r,t,u),(0,t,0),(0,t,u),(0,0,u)]:
 if rv!=0:scale={B:1/rv,C:1/tv if tv!=0 else 1,D:1,X:-uv/rv};expected=s.Matrix([1,int(tv!=0),0])
 elif tv!=0:scale={B:1,C:1/tv,D:1/uv if uv!=0 else 1,X:0};expected=s.Matrix([0,1,int(uv!=0)])
 else:scale={B:1,C:1,D:1/uv,X:0};expected=s.Matrix([0,0,1])
 assert all(s.cancel(v)!=0 for v in[P.det().subs(scale)]);assert(P.subs(scale)*s.Matrix([rv,tv,uv])-expected).applyfunc(s.cancel)==s.zeros(3,1);lines.append(list(expected))
assert lines==[[1,0,0],[1,1,0],[0,1,0],[0,1,1],[0,0,1]]
# Five dual-line orbits are precisely the square-free two-plane flags.
Q=P.inv().T;assert(Q*s.Matrix([r,t,u])-s.Matrix([r/B-X*u/(B*D),t/C,u/D])).applyfunc(s.cancel)==s.zeros(3,1)
duals=[]
for rv,tv,uv in [(r,0,u),(r,t,u),(r,0,0),(0,t,0),(r,t,0)]:
 if uv!=0:scale={B:1,C:1 if tv==0 else tv,D:uv,X:rv};expected=s.Matrix([0,int(tv!=0),1])
 else:scale={B:rv if rv!=0 else 1,C:tv if tv!=0 else 1,D:1,X:0};expected=s.Matrix([int(rv!=0),int(tv!=0),0])
 assert s.cancel(P.det().subs(scale))!=0;assert(Q.subs(scale)*s.Matrix([rv,tv,uv])-expected).applyfunc(s.cancel)==s.zeros(3,1);duals.append(list(expected))
assert duals==[[0,0,1],[0,1,1],[1,0,0],[0,1,0],[1,1,0]]
planes=[[[1,0,0],[0,1,0]],[[1,0,0],[0,1,-1]],[[0,1,0],[0,0,1]],[[1,0,0],[0,0,1]],[[1,-1,0],[0,0,1]]]
for n,W in zip(duals,planes):assert s.Matrix(W).rank()==2 and s.Matrix(W)*s.Matrix(n)==s.zeros(2,1)
# Full graph lifts are still arbitrary in the five completed constituent theorems.
deps=['mixed_square_flag_excluded','ac_square_flag_complete','mixed_cd_square_flag_excluded','ab_square_flag_excluded','ad_square_flag_excluded'];reports=[]
for suffix in deps:
 path=ROOT/'certificates'/('scalar_quarter_two_point_third_net_'+suffix+'_certificate.json');j=json.loads(path.read_text());assert j['status']=='PASS';reports.append(path.name)
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i,c1,N3 plane restriction and dim(U intersect aV)=2;classification complete when a² belongs to U.','plane_stabilizer':'b -> B b+X d,c -> C c,d -> D d;BCD!=0','square_flag_orbits':['b','b+c','c','c+d','d'],'square_free_flag_orbits':['<b,c>','<b,c-d>','<c,d>','<b,d>','<b-c,d>'],'conclusion':'Every square-containing flag is exactly the Ore families O2(P,Q),O1(h),O0 and coefficient conjugates, with ordinary isomorphism conditions and full graded automorphism groups from329.','constituent_certificates':reports,'limitations':['Independent audit and novelty search remain pending.','The five square-free flags,restriction dimension four,and other global strata remain incomplete.']};(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: exact N3 stabilizer,ten flag orbits,and complete square-containing classification')
