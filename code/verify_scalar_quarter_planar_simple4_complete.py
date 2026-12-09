"""Complete the scalar-quarter,c0,planarsimple4 projection classification."""
import json
from pathlib import Path
from itertools import combinations,product
import sympy as s
from sympy.polys.matrices import DomainMatrix
from scalar_quarter_nonreduced_211_model import build_model
from scalar_quarter_nonreduced_211_cas import replay
ROOT=Path(__file__).resolve().parents[1]
D=build_model(True,"planar_simple4");base=D['ring'];v=D['variables'];sv=D['symbols'];N=D['kernel'];C=D['matrix'];Z=D['frame'];weights=D['weights'];h=s.Symbol('h');reports=[]

def sym(co):return co.as_expr()if hasattr(co,'as_expr')else s.sympify(co)
def fmt(co):
    if hasattr(co,'ring'):return str(co).replace('**','^')
    terms=[]
    for mon,coefficient in s.Poly(sym(co),*sv,h,domain=s.QQ).terms():
        word='*'.join(str(var)+('^'+str(e)if e>1 else'')for var,e in zip((*sv,h),mon)if e)
        terms.append(str(coefficient)+('*'+word if word else''))
    return '+'.join(terms).replace('+-','-')or'0'
def verify_chart(name,substitutions,targets=(),unit=False):
    su={j:base.from_expr(s.sympify(co))for j,co in substitutions.items()}
    def sub(pol):
        for j,co in su.items():pol=pol.compose(v[j],co)
        return pol
    equations={}
    for pol in D['generators']:
        pp=sub(pol)
        if pp:pp=pp.monic();equations[tuple(pp.terms())]=pp
    pf=sub(D['pfaffian']);variables=[str(x)for j,x in enumerate(v)if j not in su]+['h'];su_sym={sv[j]:sym(co)for j,co in substitutions.items()}
    actual_targets=[s.expand(sym(co).subs(su_sym,simultaneous=True))for co in targets];actual_targets=[co for co in actual_targets if co!=0]
    script='ring r=0,('+','.join(variables)+'),dp;\nideal J='+','.join(fmt(pp)for pp in equations.values())+',h*('+fmt(pf)+')-1;\nideal G=slimgb(J);\n'
    if unit:script+='if(size(G)!=1){ERROR("Unit basis expected");}if(G[1]!=1){ERROR("Unit polynomial expected");}\n'
    else:
        assert actual_targets
        script+='if(size(G)<=1){ERROR("Nonunit control expected");}if(reduce(poly(1),G)!=1){ERROR("Negative membership control failed");}\nideal T='+','.join(fmt(co)for co in actual_targets)+';ideal RED=reduce(T,G);for(int j=1;j<=ncols(RED);j++){if(RED[j]!=0){ERROR("Necessary target not zero");}}\n'
    script+='ideal ORIG=reduce(J,G);for(int k=1;k<=ncols(ORIG);k++){if(ORIG[k]!=0){ERROR("Input reduction failed");}}print("PLANAR_SIMPLE4_EXACT_REPLAY_PASS");quit;\n'
    result=replay(script,name,subdir='planar_simple4_elimination',marker='PLANAR_SIMPLE4_EXACT_REPLAY_PASS');result.update({'substitutions':{str(j):str(sym(co))for j,co in substitutions.items()},'unit':unit,'targets':list(map(str,actual_targets))});reports.append(result)

B,Cc,Dd,F,H=s.symbols('B C D F H');P=s.eye(4);P[3,0]=Dd;P[3,1]=F;P[3,2]=H;QQ=s.kronecker_product(P,P);rows=Z.T.rref()[1];ZI=Z[list(rows),:].inv();L=s.Matrix(12,16,lambda a,b:ZI[a,rows.index(b)]if b in rows else 0);frame=(L*QQ*Z).applyfunc(s.expand);assert(QQ*Z-Z*frame).applyfunc(s.expand)==s.zeros(16,12);CP=frame*C*frame.T;new=s.Matrix([s.expand(CP[a,b])for a,b in D['free_pairs']]);assert(N*new-s.Matrix([CP[a,b]for a,b in combinations(range(12),2)])).applyfunc(s.expand)==s.zeros(66,1)
# Full-rank candidates have their single-d part in three pairwise-disjoint planes.
zero_targets=[sv[j]for j in(11,12,13,16)]
quad_targets=[sv[4]*sv[6],sv[5]*sv[6],sv[1]*sv[4],sv[2]*sv[4],
 sv[1]*sv[5],sv[2]*sv[5],sv[0]*sv[1],sv[0]*sv[2],
 sv[4]*(sv[0]-sv[4]),sv[5]*(sv[0]-sv[4]),
 sv[2]*(sv[2]-sv[6]),sv[1]*(sv[2]-sv[6]),sv[4]*sv[8]]
verify_chart('global_front_planes',{},zero_targets+quad_targets)
assert D['pfaffian'].as_expr().subs({sv[j]:0 for j in(0,1,2,4,5,6)})==0
la,mu=s.symbols('la mu')
frontA={0:la,4:la,5:mu}
front_images=[]
from itertools import permutations
for perm in permutations(range(3)):
    P=s.zeros(4);P[3,3]=1
    for j,k in enumerate(perm):P[k,j]=1
    QQ=s.kronecker_product(P,P);frame=L*QQ*Z
    assert QQ*Z-Z*frame==s.zeros(16,12)
    CP=frame*C*frame.T
    moved=s.Matrix([s.expand(CP[a,b])for a,b in D['free_pairs']])
    assert(N*moved-s.Matrix([CP[a,b]for a,b in combinations(range(12),2)])).applyfunc(s.expand)==s.zeros(66,1)
    image=[s.expand(moved[j].subs({var:frontA.get(k,0)for k,var in enumerate(sv)}))
           for j in(0,1,2,4,5,6,11)]
    front_images.append({'permutation':perm,'image':list(map(str,image))})
    if perm==(0,2,1):assert image==[la,0,0,0,0,-mu,0]
    if perm==(1,2,0):assert image==[0,-la,-mu,0,0,-mu,0]
    if perm==(1,0,2):assert image==[mu,0,0,mu,la,0,0]
for inds in([0],[0,17],[0,7]):
    assert s.Matrix.hstack(*[s.Matrix(D['weights'][j])for j in inds]).rank()==len(inds)

normal={0:1,4:1,1:0,2:0,6:0,11:0,12:0,13:0,16:0,8:0}
su={sv[j]:s.sympify(co)for j,co in normal.items()}
gauge=new.subs(su).applyfunc(s.expand)
assert gauge[3]==sv[3]+Dd and gauge[9]==sv[9]+2*H
assert gauge[7]==sv[7]+Dd+F*sv[5]
assert s.expand(D['pfaffian'].as_expr().subs(
    {**su,sv[3]:0,sv[9]:0,sv[7]:0})+sv[5]*sv[17])==0
generic={**normal,3:0,9:0,7:0,17:1}
verify_chart('generic',generic,[sv[10],sv[14],sv[15],sv[5]*h+1])
boundary={**normal,3:0,9:0,5:0,15:0,7:1}
verify_chart('boundary',boundary,unit=True)

# Uniform AS regularity through a quadratic-complete-intersection dual.
t,gamma=s.symbols('t gamma')
family=C.subs({var:{0:1,4:1,5:t,17:gamma}.get(j,0)for j,var in enumerate(sv)})
CC=family.subs(gamma,1)
assert s.expand(D['pfaffian'].as_expr().subs(
    {var:{0:1,4:1,5:t,17:1}.get(j,0)for j,var in enumerate(sv)}))+t==0
assert(CC[6:,6:]-CC[6:,:6]*CC[:6,:6].inv()*CC[:6,6:]).applyfunc(s.cancel)==s.zeros(6)
R=(Z*CC[:,:6]*CC[:6,:6].inv()).applyfunc(s.cancel)
mu=2*(1-t*t);nu=2*(1+t*t)
manual=s.zeros(16,6)
for j,rr in enumerate([
 {(1,0):1,(0,1):1,(2,2):-mu},
 {(1,1):1,(0,0):1,(2,2):-nu},
 {(2,0):1,(0,2):-1,(3,3):-s.I},
 {(0,3):1,(3,0):s.I},{(1,3):1,(3,1):s.I},
 {(2,3):1,(3,2):-s.I}]):
    for(a,b),co in rr.items():manual[4*a+b,j]=co
change=s.Matrix([[s.Rational(1,2),1/(2*t),0,0],
 [s.Rational(1,2),-1/(2*t),0,0],[0,0,1,0],[0,0,0,1]])
actual=(s.kronecker_product(change,change)*R).applyfunc(s.cancel)
rows=[4*a+b for a,b in[(1,0),(1,1),(2,0),(0,3),(1,3),(2,3)]]
transition=actual[rows,:]
assert(actual-manual*transition).applyfunc(s.cancel)==s.zeros(16,6)
assert s.simplify(transition.det()-(1+s.I)/(64*t**3))==0
theta=s.diag(1,1,-1,s.I)
assert(s.kronecker_product(theta,theta)*manual-
       manual*s.diag(1,1,-1,s.I,s.I,-s.I)).applyfunc(s.expand)==s.zeros(16,6)
twisted=s.kronecker_product(s.eye(4),theta.inv())*manual
dual=s.zeros(16,10)
dual_rules=[
 {(0,1):1,(1,0):-1},{(0,2):1,(2,0):-1},
 {(1,2):1},{(2,1):1},{(0,0):1,(1,1):-1},
 {(3,3):1,(0,2):1},{(3,0):1,(0,3):1},
 {(3,1):1,(1,3):1},{(3,2):1,(2,3):1},
 {(2,2):1,(0,1):-mu,(0,0):-nu}]
for j,rr in enumerate(dual_rules):
    for(a,b),co in rr.items():dual[4*a+b,j]=co
assert(twisted.T*dual).applyfunc(s.expand)==s.zeros(6,10)
assert DomainMatrix.from_Matrix(dual[:,:9]).convert_to(s.QQ).rank()==9
assert all(dual[10,j]==0 for j in range(9))and dual[10,9]==1
assert s.expand(nu+mu)==4 and s.expand(nu-mu)==4*t*t
# S has no projective common zero:YC=0, X²=Y²,and mu+nu,nu-mu are units.
# E=S[D;-Id]/(D²+XC);the last quadric is central and monic inD,so regular.
# Quadratic-CI Koszulity,Ore extension,and forward regular-quadric descent apply.

# All signed permutations give the full projective stabilizer of four planar points.
parameter_actions=[]
for perm in permutations(range(3)):
    for sa,sb in product((1,-1),repeat=2):
        P=s.zeros(4);P[3,3]=1
        for j,k in enumerate(perm):P[k,j]=(sa,sb,1)[k]
        QQ=s.kronecker_product(P,P);frame=L*QQ*Z
        assert QQ*Z-Z*frame==s.zeros(16,12)
        moved=frame*CC*frame.T
        co=[s.expand(moved[a,b])for a,b in D['free_pairs']]
        tests=[co[0]-co[4],co[1],co[2],co[6],co[11]]
        if any(tests):
            assert any(len(s.Poly(pp,t,domain=s.QQ_I).terms())==1
                       for pp in tests if pp!=0)
            continue
        aa,bb,cc=co[0],co[5],co[17]
        ratio=s.cancel(bb/aa)
        target=family.subs({t:ratio,gamma:cc/aa},simultaneous=True)
        assert(moved-aa*target).applyfunc(s.cancel)==s.zeros(12)
        parameter_actions.append(ratio)
assert len(parameter_actions)==8
assert set(parameter_actions)=={t,-t,1/t,-1/t}
gauge= new.subs({var:{0:1,4:1,5:t,17:1}.get(j,0)for j,var in enumerate(sv)})
gauge_matrix=s.Matrix([[s.diff(gauge[j],pp)for pp in(Dd,F,H)]for j in(3,9,7)])
assert s.expand(gauge_matrix.det()+2*t)==0
alpha,delta=s.symbols('alpha delta',nonzero=True)
frame=L*s.kronecker_product(s.diag(alpha,alpha,alpha,delta),
                            s.diag(alpha,alpha,alpha,delta))*Z
assert(frame*family*frame.T-alpha**3*delta*family.subs(
    gamma,gamma*delta**2/alpha**2)).applyfunc(s.cancel)==s.zeros(12)

G4=s.diag(1,1,-1,s.I)
frame=L*s.kronecker_product(G4,G4)*Z
assert(frame*CC*frame.T-s.I*CC).applyfunc(s.expand)==s.zeros(12)
assert G4**4==s.eye(4)and G4**2==s.diag(1,1,1,-1)
HH=s.Matrix([[0,1,0,0],[1,0,0,0],[0,0,t,0],[0,0,0,1]])
QQ=s.kronecker_product(HH,HH);frame=L*QQ*Z
def mod_t_matrix(matrix,pol):
    return matrix.applyfunc(lambda co:s.rem(s.expand(co),pol,t))
assert mod_t_matrix(QQ*Z-Z*frame,t*t-1)==s.zeros(16,12)
assert mod_t_matrix(frame*CC*frame.T-t*CC,t*t-1)==s.zeros(12)
assert mod_t_matrix(HH**2-s.eye(4),t*t-1)==s.zeros(4)
assert HH*G4==G4*HH
z=s.Symbol('z')
RR=s.Matrix([[0,1,0,0],[-1,0,0,0],[0,0,1,0],[0,0,0,z]])
QQ=s.kronecker_product(RR,RR);frame=L*QQ*Z
assert QQ*Z-Z*frame==s.zeros(16,12)
gb=s.groebner([z*z-t,t*t+1],z,t,domain=s.QQ_I)
reduce_special=lambda matrix:matrix.applyfunc(lambda co:gb.reduce(s.expand(co))[1])
assert reduce_special(frame*CC*frame.T-t*z*CC)==s.zeros(12)
assert reduce_special(RR**4-s.diag(1,1,1,-1))==s.zeros(4)
assert reduce_special(RR**8-s.eye(4))==s.zeros(4)
assert RR*G4==G4*RR
for value in(1,-1,s.I,-s.I):
    assert sum(s.simplify(pp.subs(t,value)-value)==0 for pp in parameter_actions)==4
assert sum(s.cancel(pp-t)==0 for pp in parameter_actions)==2
result={
 'status':'PASS',
 'scope':'Complete scalar +/-iI,c0 classification with four simple planar basepoints.',
 'exact_cas_replays':reports,'front_permutation_images':front_images,
 'canonical_family':'a²=b²=c²,[c,a+t b]=i d²,da=i ad,db=i bd,dc=-i cd;t!=0.',
 'regularity':'The explicit Zhang-twist dual is a central monic quadratic quotient of a skew-polynomial extension of a commutative quadratic complete intersection.',
 'relation_change_determinant':'(1+i)/(64t³)',
 'complete_intersection_units':['nu+mu=4','nu-mu=4t²'],
 'parameter_isomorphisms':'t_prime=+/-t or +/-1/t;class set parametrized byu=t²+t^-2 in k.',
 'graded_automorphism_groups':{
  't^4!=1':'Gm x C4','t²=1':'Gm x C4 x C2','t²=-1':'Gm x C8'},
 'limitations':['Exact elimination depends on Singular4.4.1 replay,not expanded multipliers.',
                'Independent audit,novelty search,and global classification remain open.']}
(ROOT/'certificates/scalar_quarter_planar_simple4_complete_certificate.json').write_text(
    json.dumps(result,indent=2)+'\n')
print('PASS: complete four-simple-planar classification,all-parameter AS regularity,and full isomorphism/Aut')
