"""Full stabilizer and conditional isomorphism/Aut for every regular low-open fiber."""
import json
from pathlib import Path
from itertools import permutations
import sympy as s
from scalar_quarter_finite_three_model import build_model
ROOT=Path(__file__).resolve().parents[1];D=build_model(True,'simple3_lambda3');v=D['symbols'];Z=D['frame'];piv=Z.T.rref()[1];ZI=Z[list(piv),:].inv();left=s.Matrix(12,16,lambda j,k:ZI[j,piv.index(k)]if k in piv else 0);O=[v[2]+v[7],v[10]-v[8]/2,v[5]-v[4]/2];odd={2,3,4,5,7,8,9,10,13};actions=[];ab=None
for perm in permutations(range(3)):
 for delta in(1,-1):
  G=s.zeros(4);G[3,3]=delta
  for j,k in enumerate(perm):G[k,j]=1
  T=left*s.kronecker_product(G,G)*Z;assert Z*T==s.kronecker_product(G,G)*Z;assert T[:6,6:]==s.zeros(6)and T[6:,:6]==s.zeros(6);CC=T*D['matrix']*T.T;cv=[s.expand(CC[j,k])for j,k in D['free_pairs']];su=dict(zip(v,cv));assert(CC-D['matrix'].subs(su,simultaneous=True)).applyfunc(s.expand)==s.zeros(12);newO=[s.expand(q.subs(su,simultaneous=True))for q in O];assert all(q in[delta*z for z in O]for q in newO);pss=D['ring'].from_expr(s.expand(D['pfaffian'].as_expr().subs(su,simultaneous=True)));assert pss==D['pfaffian']*T[:6,:6].det()
  if perm==(0,1,2):assert all(cv[j]==(-v[j]if delta==-1 and j in odd else v[j])for j in range(15))
  if perm==(1,0,2)and delta==1:ab=cv;assert T[:6,:6].det()==1
  actions.append({'permutation':list(perm),'d_sign':delta,'coordinates':list(map(str,cv)),'active_A_axis_preserved':newO[2]==delta*O[2]})
assert sum(q['active_A_axis_preserved']for q in actions)==4
# Necessity of the stabilizer uses the three dual coordinate base points.
# After their permutation: a->alpha*a+x*d, b->beta*b+y*d,
# c->gamma*c+z*d, d->delta*d. The quotient Sym^2/U has basis a²,b²,c²,d².
a,b,c,d=s.symbols('a b c d');al,be,ga,de,x,y,z=s.symbols('alpha beta gamma delta x y z');U=[a*b-d*d,a*c-d*d,b*c-d*d,a*d,b*d,c*d];images={a:al*a+x*d,b:be*b+y*d,c:ga*c+z*d,d:de*d}
def quotient(q):
 p=s.Poly(s.expand(q),a,b,c,d);return s.Matrix([p.coeff_monomial(a*a),p.coeff_monomial(b*b),p.coeff_monomial(c*c),sum(p.coeff_monomial(m)for m in[d*d,a*b,a*c,b*c])])
qq=[quotient(q.subs(images,simultaneous=True))for q in U];assert qq[3:]==[s.Matrix([0,0,0,x*de]),s.Matrix([0,0,0,y*de]),s.Matrix([0,0,0,z*de])];assert[qq[j].subs({x:0,y:0,z:0})for j in range(3)]==[s.Matrix([0,0,0,al*be-de*de]),s.Matrix([0,0,0,al*ga-de*de]),s.Matrix([0,0,0,be*ga-de*de])]
# Recover the exact involution on the full quadratic-cover parameters.
r,t,TT,A=s.symbols('r s T A');e=r-t-1;Uratio=(TT+e)/(4*t*(r-t)*e);Zratio=((r+1)*TT-r*r-r*t+2*r+2*t*t+t-1)/(8*t*e);Jratio=-s.Rational(1,4)-(r-t)*Uratio/2;Pratio=r*(1+2*Jratio+2*Zratio)/(t+1);assert ab is not None;axis={v[0]:1,v[1]:r,v[6]:t,v[2]:A*Uratio,v[3]:A*Pratio,v[4]:A*(2*Zratio+1),v[5]:A*Zratio};u1=s.cancel(ab[0].subs(axis,simultaneous=True));r1=s.cancel(ab[1].subs(axis,simultaneous=True)/u1);s1=s.cancel(ab[6].subs(axis,simultaneous=True)/u1);a1=s.cancel((ab[4]-2*ab[5]).subs(axis,simultaneous=True)/u1);b1=s.cancel(ab[2].subs(axis,simultaneous=True)/u1);T1=s.cancel((r1-s1-1)*(4*s1*(r1-s1)*b1/a1-1));assert(r1,s1,a1)==(1/r,-t/r,A/r);assert s.cancel(T1-TT/r)==0;A2=-8*t*t*e*e/((r-t)*(t+1));assert s.cancel(A2.subs({r:r1,t:s1},simultaneous=True)-A2/r**2)==0;assert s.cancel((r1*r1-s1*s1+1)-(r*r-t*t+1)/r**2)==0;assert s.cancel((r1-s1)-(t+1)/r)==0 and s.cancel((s1+1)-(r-t)/r)==0 and s.cancel((r1-s1-1)+e/r)==0
# On the fixed locus, nonzero s forces r=-1; then T=0 and s²=2.
assert s.factor(s1-t)==-t*(r+1)/r;assert s.cancel((T1-TT).subs(r,-1))==-2*TT;assert(r*r-t*t+1).subs(r,-1)==2-t*t
report={'status':'PASS','scope':'AllASregularfibersonthewholelambda3lowopenquadraticcover;regularityofeachfiberisnotasserted.','full_U_stabilizer':'Gm x (S3 x C2_dsign)','all_twelve_exact_actions':actions,'quotient_parameter_involution':{'r':'1/r','s':'-s/r','T':'T/r'},'isomorphism_criterion':'TwoASregularnormalizedfibersareisomorphiciffparametersagreeorareexchangedbytheinvolution;thetwosignsofaareidentifiedbyd->-d.','graded_Aut_generic':'Gm','graded_Aut_exceptional':'Gm x C2 iff r=-1,T=0,s^2=2 andthefiberisASregular','exceptional_projective_generator':'a<->b,c->c,d->-d','limitations':['ConditionalonASregularity;doesnotassertthatanyexceptionalpointisASregular.','Lowproductzerofibersandglobalclassificationremainopen;30/31finite-threecomplete.']};(ROOT/'certificates/scalar_quarter_finite_three_simple_lambda3_lowopen_isomorphism_certificate.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS:fullUstabilizerandallregularlowopenisomorphism/Autbyoneexplicitinvolution',flush=True)
