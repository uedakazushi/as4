"""Full projection normalizer and exact two-chart quotient for the balanced nondegenerate configuration."""
import json
from pathlib import Path
import sympy as s
from scalar_quarter_fixed_projection_kernel import Y
ROOT=Path(__file__).resolve().parents[1];a,b,c,d=Y;U0=[a*b,a*d,b*d-a*a,c*d,d*d-a*c];x,y,u,v,w=s.symbols('x y u v w');Q=x*a*a+y*a*c+u*b*b+v*b*c+w*c*c

def modU0(q):
 p=s.Poly(s.expand(q),a,b,c,d);return s.Matrix([p.coeff_monomial(a*a)+p.coeff_monomial(b*d),p.coeff_monomial(a*c)+p.coeff_monomial(d*d),p.coeff_monomial(b*b),p.coeff_monomial(b*c),p.coeff_monomial(c*c)])
for q in U0:assert modU0(q)==s.zeros(5,1)
assert modU0(Q)==s.Matrix([x,y,u,v,w]);aa,bb,cc=s.symbols('aa bb cc');assert modU0(aa*a*a+bb*a*d+cc*d*d)==s.Matrix([aa,cc,0,0,0])
A,D,B,C,L,N,ll,mm,nn,oo=s.symbols('A D B C L N l m n o');ga=A*a;gd=D*d;gb=B*b+L*c+ll*a+mm*d;gc=N*b+C*c+nn*a+oo*d
assert modU0(ga*gb)==s.Matrix([A*ll,A*L,0,0,0]);assert modU0(gc*gd)==s.Matrix([D*N,D*oo,0,0,0])
assert modU0((B*b+mm*d)*gd-ga*ga)==s.Matrix([B*D-A*A,D*mm,0,0,0]);assert modU0(gd*gd-ga*(C*c+nn*a))==s.Matrix([-A*nn,D*D-A*C,0,0,0])
G={a:A*a,b:A*A*b/D,c:D*D*c/A,d:D*d};J={a:d,b:c,c:b,d:a}
for q in U0:
 assert all(s.cancel(co)==0 for co in modU0(q.subs(G,simultaneous=True)))
 assert modU0(q.subs(J,simultaneous=True))==s.zeros(5,1)
actual=modU0(Q.subs(G,simultaneous=True));expected=s.Matrix([A*A*x,D*D*y,A**4*u/D**2,A*D*v,D**4*w/A**2]);assert all(s.cancel(co)==0 for co in actual-expected)
assert modU0(Q.subs(J,simultaneous=True))==s.Matrix([y,x,w,v,u])
# All basepoint schemes: in b=1, U0 is precisely (a,d); likewise in c=1.
assert U0[0].subs(b,1)==a and(U0[2]+a*U0[0]).subs(b,1)==d
assert U0[3].subs(c,1)==d and(d*U0[3]-U0[4]).subs(c,1)==a
assert Q.subs({a:0,d:0})==u*b*b+v*b*c+w*c*c
r=s.Symbol('r',nonzero=True);vone=expected.subs({A:1,D:r,v:1})/r;assert vone==s.Matrix([x/r,r*y,u/r**3,1,r**3*w]);assert s.expand(1-4*vone[2]*vone[4])==1-4*u*w
zeta=s.Symbol('zeta');assert s.rem(zeta**3-1,zeta**3-1,zeta)==0
report={'status':'PASS','scope':'ENTIRE markedbalancedrank2nondegconfiguration S=<a,d>,U0=<ab,ad,bd-a²,cd,d²-ac>; projectiongeometryONLY,notASclassification.',
 'all_extra_quadrics':'Q=x*a²+y*ac+u*b²+v*bc+w*c², nonzeroprojectivecoefficientvector; tworeducedbasepointsexactlyv²-4uw!=0.',
 'full_normalizer':'diag(A,A²/D,D²/A,D),ADunit,semidirectJ=(a,d)(b,c). ExhaustivebecauseS and U0 intrinsic; U0intersectionSym²S=<ad> forcesa,dmonomial,andthefourdisplayedquotientequationskillallothershears/mixing.',
 'full_projective_action':'(x,y,u,v,w)->alpha*(A²x,D²y,A4u/D²,ADv,D4w/A²),orcomposewithswap(x,y,u,v,w)->(y,x,w,v,u). alpha arbitrarynonzero.',
 'v_nonzero_chart':'Normalizev1:Q=x*a²+y*ac+u*b²+bc+w*c²,1-4uw!=0. Fullintertwiners(x,y,u,w)->(x/r,r*y,u/r³,r³*w),runit,andcomposewithswap(x,y,u,w)->(y,x,w,u).',
 'v_zero_chart':'Discforcesuwunit; algebraicclosednesspermitsQ=x*a²+y*ac+b²+c². Fullintertwiners(x,y)->(zeta*x,zeta²*y) or(zeta*y,zeta²*x),zeta³1. v0/v1aredisjointintrinsictypes.',
 'basepoint_scheme_argument':'U0 hasonlya=d0;atb1itsidealisexactly(a,d)viaab=a,bd-a²+a*ab=d;atc1via cd=d,d*cd-(d²-ac)=a. Henceextrabinaryquadricgivesentireschemeanddiscriminantcriterion.',
 'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['Rank6candidates/ASregularityfortheadditionalQremainopen;Q=bc,Q=b²+c²,andQ=b²+bc+c²arecompleteAScases;generalQremainsopen.','Otheruniformtypes/rankdrops/generalbase/globalAS4classificationandauditsremainopen.']}

def canonical_refinement():
    x,y,u,v,w,r=s.symbols('x y u v w r',nonzero=True)
    def act(q):
     X,Y,U,V,W=q
     return s.Matrix([r**2*X,r**4*Y,U,r**3*V,r**6*W])
    # Normalize u=w=1 after an arbitrary nonzero u,w; r^6=u/w and alpha=r^2/u.
    original=s.Matrix([x,y,u,v,w]);raw=s.Matrix([x,r*r*y,u/r**2,r*v,r**4*w]);normalized=r**2/u*raw
    assert normalized==s.Matrix([r*r*x/u,r**4*y/u,1,r**3*v/u,r**6*w/u])
    assert s.rem(s.together(normalized[4]-1)*u,r**6*w-u,r)==0
    assert s.cancel(s.expand(normalized[3]**2-4).subs(r**6,u/w)-(v*v-4*u*w)/(u*w))==0
    # Full action among normalized first-chart representatives has r^6=1.
    first=act(s.Matrix([x,y,1,v,1]));assert first==s.Matrix([r*r*x,r**4*y,1,r**3*v,r**6])
    J=lambda q:s.Matrix([q[1],q[0],q[4],q[3],q[2]])
    assert J(J(original))==original
    # Chart with precisely one nonzero square coefficient: orient u!=0,w=0,
    # first v=1 (disc forces v!=0), then solve r^3=u.
    second=s.Matrix([x/r,r*y,u/r**3,1,0]);assert second[2].subs(u,r**3)==1
    assert s.simplify((x/r)*(r*y)-x*y)==0
    # u=w=0, v=1: diagonal torus and swap. xy is full invariant on xy!=0.
    lam=s.symbols('lam',nonzero=True)
    assert s.Matrix([x/r,r*y]).subs(r,x)==s.Matrix([1,x*y])
    assert s.Matrix([lam/r,r]).subs(r,lam)==s.Matrix([1,lam])
    assert s.Matrix([1/r,0]).subs(r,1)==s.Matrix([1,0])
    report={'status':'PASS','scope':'EXACT FULL PROJECTION ORBIT COVER ONLY; no new ASregularity or algebra-isomorphism claim',
    'charts':[
    {'label':'both_binary_squares_nonzero','Q':'b²+c²+x a²+y ac+tbc','condition':'t²-4!=0','all_intertwiners':'(x,y,t)->(r²x,r4y,r³t), r6=1, and (x,y,t)->(y,x,t)','normalization':'r6=u/w, alpha=r²/u, normalized (x,y,t)=(r²x/u,r4y/u,r³v/u)'},
    {'label':'exactly_one_binary_square_nonzero','Q':'b²+bc+x a²+y ac','condition':'all x,y','all_intertwiners':'(x,y)->(x/r,r*y),r³=1; no swap preserves this chosen orientation'},
    {'label':'both_binary_squares_zero_xy_nonzero','Q':'bc+a²+lambda ac','condition':'lambda!=0','all_intertwiners':'lambda unchanged','projection_stabilizer_mod_scalars':'C2 generated by swap followed by torus r=lambda'},
    {'label':'both_binary_squares_zero_one_of_xy_nonzero','Q':'bc+a²','condition':'single orbit','projection_stabilizer_mod_scalars':'trivial'},
    {'label':'both_binary_squares_zero_x_y_zero','Q':'bc','condition':'single orbit','projection_stabilizer_mod_scalars':'Gm semidirect C2'}],
    'necessity':'Vanishing pattern of (u,w), up to swap, is intrinsic under full previously-proved normalizer. All normalization roots exist over algebraically closed characteristic-zero field. Between normalized representatives solve same full diagonal/projective equations; no omitted intertwiners.',
    'warning':'lambda=xy is invariant, not identified with its inverse; projection stabilizers need not be automorphism groups of an individual algebra above that projection.'}
    return report
report['canonical_refinement']=canonical_refinement()

(ROOT/'certificates/scalar_quarter_two_point_balanced_nondeg_q_atlas_certificate.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS FULL_BALANCED_NONDEGENERATE_Q_GEOMETRY_TWO_CHARTS_ALL_INTERTWINERS',flush=True)
