"""Complete the double+simple flag at[0:1:0],zero lift:two regular classes."""
import json
from pathlib import Path
from itertools import combinations,product
import sympy as s
from sympy.polys.matrices import DomainMatrix
from scalar_quarter_finite_three_model import build_model
from scalar_quarter_nonreduced_211_cas import replay
from apolar_filtration import certify_apolar_filtration
from scalar_quarter_square_growth_front import square_growth_front
ROOT=Path(__file__).resolve().parents[1];D=build_model(True,'double3_flag_b_eps0');assert list(map(str,square_growth_front(D)['forms']))==['v1','v4','v7'];base=D['ring'];v=D['variables'];sv=D['symbols'];h=s.Symbol('h');Z=D['frame'];reports=[]
def fmt(pol):
    if hasattr(pol,'ring'):return str(pol).replace('**','^')
    terms=[]
    for mon,co in s.Poly(pol,*sv,h,domain=s.QQ).terms():
        word='*'.join(str(var)+('^'+str(e)if e>1 else'')for var,e in zip((*sv,h),mon)if e);terms.append(str(co)+('*'+word if word else''))
    return '+'.join(terms).replace('+-','-')or'0'
def chart(name,su,targets):
    substitutions={j:base.from_expr(s.sympify(co))for j,co in su.items()}
    def sub(pp):
        for j,co in substitutions.items():pp=pp.compose(v[j],co)
        return pp
    equations={}
    for pp in D['generators']:
        q=sub(pp)
        if q:q=q.monic();equations[tuple(q.terms())]=q
    pf=sub(D['pfaffian']);actual=[s.expand(pp.subs({sv[j]:co for j,co in su.items()},simultaneous=True))for pp in targets];actual=[pp for pp in actual if pp!=0];variables=[str(var)for j,var in enumerate(v)if j not in su]+['h'];script='ring r=0,('+','.join(variables)+'),dp;\nideal J='+','.join(fmt(pp)for pp in equations.values())+',h*('+fmt(pf)+')-1;\nideal G=slimgb(J);if(reduce(poly(1),G)!=1){ERROR("Nonunit control");}ideal T='+','.join(fmt(pp)for pp in actual)+';ideal RED=reduce(T,G);for(int j=1;j<=ncols(RED);j++){if(RED[j]!=0){ERROR("Necessary target");}}ideal ORIG=reduce(J,G);for(int k=1;k<=ncols(ORIG);k++){if(ORIG[k]!=0){ERROR("Original");}}print("DOUBLE_FLAG_B0_EXACT_PASS");quit;\n';report=replay(script,name,subdir='finite_three_double_flag_b0_elimination',marker='DOUBLE_FLAG_B0_EXACT_PASS');report.update({'substitutions':{str(j):str(co)for j,co in su.items()},'necessary_targets':list(map(str,actual))});reports.append(report)
chart('v1one',{1:1},[sv[j]for j in(3,4,6,7,8,13)]+[2*sv[10]-sv[11],sv[5]-sv[0]*sv[9],sv[11]**2-2*sv[9]*sv[12],2*sv[14]+sv[2]*sv[11],sv[5]*sv[12]*h-1])
chart('v4one',{1:0,4:1},[sv[j]for j in(2,3,5,8,12)]+[4*sv[7]**2+1,sv[10]+2*sv[13],sv[11]-4*sv[7]*sv[13],sv[14]+sv[6]*(sv[11]+2*sv[13]),2*sv[0]*sv[13]**2*h-sv[7]])
chart('v7one',{1:0,4:0,7:1},[sv[j]for j in(2,3,5,6,8,9,12)]+[sv[10]+sv[13],sv[11]-2*sv[13],2*sv[0]*sv[13]**2*h+1])
# Full one-dimensional additive action preserving this projection.
A=s.Symbol('A');P=s.eye(4);P[3,0]=A;rows=Z.T.rref()[1];ZI=Z[list(rows),:].inv();L=s.Matrix(12,16,lambda i,j:ZI[i,rows.index(j)]if j in rows else 0);T=(L*s.kronecker_product(P,P)*Z).applyfunc(s.expand);assert(s.kronecker_product(P,P)*Z-Z*T).applyfunc(s.expand)==s.zeros(16,12);Cnew=(T*D['matrix']*T.T).applyfunc(s.expand);new=s.Matrix([Cnew[a,b]for a,b in D['free_pairs']]);assert(D['kernel']*new-s.Matrix([Cnew[a,b]for a,b in combinations(range(12),2)])).applyfunc(s.expand)==s.zeros(66,1)
assert s.expand(new[2]-sv[2]-A*sv[1])==0 and s.expand(new[6]-sv[6]-A*sv[4])==0 and s.expand(new[14]-sv[14]-A*(sv[10]-sv[11])-A*A*sv[8])==0
delta={2:A*sv[1],5:A*sv[3],6:A*sv[4],10:A*sv[8],11:-A*sv[8],13:-A*sv[8]/2,14:A*A*sv[8]+A*(sv[10]-sv[11])}
assert all(s.expand(new[j]-sv[j]-delta.get(j,0))==0 for j in range(15))
assert D['weights'][4]==D['weights'][7]
assert s.Matrix.hstack(*[s.Matrix(D['weights'][j])for j in(1,0,9,11)]).det()==8
assert s.Matrix.hstack(*[s.Matrix(D['weights'][j])for j in(4,0,13,9)]).det()==-4
for indices in((4,0,13),(7,0,13)):assert s.Matrix.hstack(*[s.Matrix(D['weights'][j])for j in indices]).rank()==3
# Four middle orbit representatives all have degree-three dimension21.
growth=[];K=s.QQ_I
for sign in(1,-1):
    for epsilon in(0,1):
        values={0:1,4:1,7:sign*s.I/2,9:epsilon,10:-2,11:sign*2*s.I,13:1};C=D['matrix'].subs({var:values.get(j,0)for j,var in enumerate(sv)}).applyfunc(s.expand);assert C[:6,:6].det()!=0 and(C[6:,6:]-C[6:,:6]*C[:6,:6].inv()*C[:6,6:]).applyfunc(s.expand)==s.zeros(6);R=(Z*C[:,:6]).applyfunc(s.expand);M=DomainMatrix.from_Matrix(s.Matrix.hstack(s.kronecker_product(R,s.eye(4)),s.kronecker_product(s.eye(4),R)).T).convert_to(K);E,piv=M.rref();assert len(piv)==43;AA=M.extract(list(range(48)),list(piv));BB=E.extract(list(range(43)),list(range(64)));assert(M-AA*BB).is_zero_matrix;growth.append({'sign':sign,'epsilon':epsilon,'cubic_rank':43,'A3':21})
values0={0:1,1:1,5:1,9:1,10:s.Rational(1,2),11:1,12:s.Rational(1,2)};values2={0:1,7:1,10:-1,11:2,13:1};C0=D['matrix'].subs({var:values0.get(j,0)for j,var in enumerate(sv)});C2=D['matrix'].subs({var:values2.get(j,0)for j,var in enumerate(sv)})
for C in(C0,C2):assert(C[6:,6:]-C[6:,:6]*C[:6,:6].inv()*C[:6,6:]).applyfunc(s.expand)==s.zeros(6)
assert C0[:6,:6].det()==s.Rational(1,4) and C2[:6,:6].det()==4
A0=s.Matrix([[0,0,0,0,1,-2],[0,0,-s.Rational(1,2),1,0,0],[0,0,0,s.Rational(1,2),0,0],[0,s.Rational(1,2),-1,1,0,0],[0,0,0,0,0,0],[s.Rational(1,2),0,0,0,0,0]])
assert C0[6:,:6]*C0[:6,:6].inv()==A0
S0=s.zeros(6)
for i,j,co in((0,1,1),(0,2,1),(1,4,1),(2,4,1),(2,5,s.Rational(1,2)),(3,4,1),(3,5,s.Rational(1,2))):S0[i,j]=co;S0[j,i]=-co
assert C0[:6,:6]==S0
W0=(Z*C0*Z.T).applyfunc(s.expand);w=s.Matrix(list(W0))
for a,b,c,d in product(range(4),repeat=4):assert s.expand(W0[4*a+b,4*c+d]+s.I*W0[4*b+c,4*d+a])==0
# Finite apolar algebra;the written filtration proof establishes quadraticity andKoszulity.
a=s.Symbol('a');filtration={1:(0,0,1),3:(1,1,9),7:(3,2,7),9:(1,3,3),15:(7,3,15)};apolar=certify_apolar_filtration(w.xreplace({s.I:a*a}),a,filtration);assert apolar['dimensions']==[1,4,6,4,1]
# Verify the explicit six-relation presentation ofthe filtration-based point.
rels=[{(0,1):1,(1,0):-1,(3,3):s.I/2},{(2,1):1,(1,2):s.I},{(2,0):1,(0,2):-s.I,(1,2):-2*s.I},{(3,0):1,(0,3):s.I,(0,2):2*s.I,(1,2):2*s.I},{(2,3):1,(3,2):1,(3,3):1},{(2,3):1,(3,2):-1,(1,1):-2*s.I}];Rexplicit=s.zeros(16,6)
for j,rel in enumerate(rels):
    for(a,b),co in rel.items():Rexplicit[4*a+b,j]=co
R0=(Z*C0[:,:6]).applyfunc(s.expand);rp=R0.T.rref()[1];assert(Rexplicit-R0*R0[list(rp),:].inv()*Rexplicit[list(rp),:]).applyfunc(s.expand)==s.zeros(16,6)and Rexplicit[list(rp),:].det()!=0
# The second point is a quadratic PBW Ore extension ofa three-generator cyclic algebra.
R2=(Z*C2[:,:6]).applyfunc(s.expand);order=(3,1,0,2);key=lambda word:tuple(order.index(j)for j in word);leads=[word for word in product(range(4),repeat=2)if key(word)>key(word[::-1])];leadrows=[4*a+b for a,b in leads];G=(R2*R2[leadrows,:].inv()).applyfunc(s.expand);rules={lm:{word:K.from_sympy(-G[4*word[0]+word[1],j])for word in product(range(4),repeat=2)if word!=lm and G[4*word[0]+word[1],j]!=0}for j,lm in enumerate(leads)}
expected={(0,1):{(1,0):1,(1,1):1,(3,0):2*s.I},(0,3):{(3,0):1,(1,1):-s.I},(1,3):{(3,1):1,(3,3):s.I},(2,0):{(0,2):s.I},(2,1):{(1,2):s.I},(2,3):{(3,2):s.I}};assert all(rules[lm]=={word:K.from_sympy(s.sympify(co))for word,co in rr.items()}for lm,rr in expected.items());assert all(key(word)<key(lm)for lm,rr in rules.items()for word in rr)
def nf(pp):
    pp={word:co for word,co in pp.items()if co};out={}
    while pp:
        word=max(pp,key=key);co=pp.pop(word);pos=next((j for j in range(len(word)-1)if word[j:j+2]in rules),None)
        if pos is None:out[word]=out.get(word,K.zero)+co
        else:
            for rr,cc in rules[word[pos:pos+2]].items():
                ww=word[:pos]+rr+word[pos+2:];value=pp.get(ww,K.zero)+co*cc
                if value:pp[ww]=value
                else:pp.pop(ww,None)
    return{word:co for word,co in out.items()if co}
critical=[]
for a,b,c in product(range(4),repeat=3):
    if(a,b)in rules and(b,c)in rules:
        pp={}
        for word,co in rules[a,b].items():pp[word+(c,)]=pp.get(word+(c,),K.zero)+co
        for word,co in rules[b,c].items():pp[(a,)+word]=pp.get((a,)+word,K.zero)-co
        assert not nf(pp);critical.append((a,b,c))
assert len(critical)==4;W2=(Z*C2*Z.T).applyfunc(s.expand);cols=((0,1,2),(0,1,3),(0,2,3),(1,2,3));left=s.Matrix([[W2[4*a+word[0],4*word[1]+word[2]]for word in cols]for a in range(4)]);assert s.expand(left.det())==s.I/4
# Complete graded automorphism generators;necessity follows from fullprojection stabilizer.
flip=s.diag(1,1,-1,-1);TT=L*s.kronecker_product(flip,flip)*Z;assert(TT*C0*TT.T+C0).applyfunc(s.expand)==s.zeros(12)
t,z=s.symbols('t z',nonzero=True);P=s.diag(t,t,z,t);TT=L*s.kronecker_product(P,P)*Z;assert(TT*C2*TT.T-t**3*z*C2).applyfunc(s.expand)==s.zeros(12)
certificate={'status':'PASS','scope':'Complete scalar +/-iI,c0,double+simple containing-d flag U=<b²,bc,ac,ad,cd,d²>:exactlytwo regular isomorphism classes per Nakayama sign.','exact_necessary_replays':reports,'additive_action':'v2+=A v1,v6+=A v4,v14+=A(v10-v11)+A²v8','normalizations':'Fulltorusdet8,-4 andrank3;middle freev9 retained andnormalized0/1','excluded_middle_points':growth,'class0':{'coordinates':{str(j):str(co)for j,co in values0.items()},'regularity':'Finiteapolar Frobenius algebra,Koszulfiltration thenquadraticity;no finiteHilbert inference','apolar_certificate':apolar,'Aut_gr':'Gm x C2,diag(t,t,epsilon t,epsilon t)'},'class2':{'coordinates':values2,'regularity':'PBW4 with d<b<a<c,topminor i/4','critical_words':critical,'Aut_gr':'Gm²,diag(t,t,z,t)'},'isomorphism_separation':'v1zero/nonzero invariant under full projection stabilizer','limitations':['Independent audit,novelty search,andglobal classification remain open.']}
(ROOT/'certificates/scalar_quarter_finite_three_double_flag_b0_complete_certificate.json').write_text(json.dumps(certificate,indent=2,default=str)+'\n');print('PASS:complete doubleflagB0,two ASregular classes,fullcoverage/Aut,apolarKoszulfiltration andPBW')
