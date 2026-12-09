"""Complete the scalar-quarter,c0,planardouble211 projection classification."""
import json
from pathlib import Path
from itertools import combinations,product
import sympy as s
from sympy.polys.matrices import DomainMatrix
from scalar_quarter_nonreduced_211_model import build_model
from scalar_quarter_nonreduced_211_cas import replay
ROOT=Path(__file__).resolve().parents[1]
D=build_model(True,"planar_double211");base=D['ring'];v=D['variables'];sv=D['symbols'];N=D['kernel'];C=D['matrix'];Z=D['frame'];weights=D['weights'];h=s.Symbol('h');reports=[]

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
    script+='ideal ORIG=reduce(J,G);for(int k=1;k<=ncols(ORIG);k++){if(ORIG[k]!=0){ERROR("Input reduction failed");}}print("PLANAR_DOUBLE211_EXACT_REPLAY_PASS");quit;\n'
    result=replay(script,name,subdir='planar_double211_elimination',marker='PLANAR_DOUBLE211_EXACT_REPLAY_PASS');result.update({'substitutions':{str(j):str(sym(co))for j,co in substitutions.items()},'unit':unit,'targets':list(map(str,actual_targets))});reports.append(result)

B,Cc,Dd,F,H=s.symbols('B C D F H');P=s.eye(4);P[3,0]=Dd;P[3,1]=F;P[3,2]=H;QQ=s.kronecker_product(P,P);rows=Z.T.rref()[1];ZI=Z[list(rows),:].inv();L=s.Matrix(12,16,lambda a,b:ZI[a,rows.index(b)]if b in rows else 0);frame=(L*QQ*Z).applyfunc(s.expand);assert(QQ*Z-Z*frame).applyfunc(s.expand)==s.zeros(16,12);CP=frame*C*frame.T;new=s.Matrix([s.expand(CP[a,b])for a,b in D['free_pairs']]);assert(N*new-s.Matrix([CP[a,b]for a,b in combinations(range(12),2)])).applyfunc(s.expand)==s.zeros(66,1)
Lcoord=sv[1]+sv[2]+sv[11]
rho=-sv[12]-sv[13]+(sv[8]+sv[9])/2
assert s.expand(-new[12]-new[13]+(new[8]+new[9])/2-rho-F*(Lcoord-sv[4]/2)+H*(Lcoord+sv[4]/2))==0
assert C[6,:6]+C[7,:6]==s.Matrix([[0,0,0,Lcoord-sv[4]/2,-Lcoord-sv[4]/2,rho]])
assert new[4]==sv[4] and s.expand(new[1]+new[2]+new[11]-Lcoord)==0
for inds in ([4],[11],[8],[4,17],[4,6,17]):
    assert s.Matrix.hstack(*[s.Matrix(D['weights'][j])for j in inds]).rank()==len(inds)
A,beta,gamma=s.symbols('A beta gamma')
first={4:1,7:0,13:(sv[8]+sv[9])/2-sv[12]}
verify_chart('v4one',first,[sv[j]for j in(0,8,9,11,14,16)]+[
    2*sv[1]+1,2*sv[2]-1,sv[3]+2*sv[12],sv[5]+sv[6],
    sv[10]+4*sv[12]**2,sv[15]-sv[17]+8*sv[6]*sv[12]**2,
    (sv[15]+sv[17])*h+2])
verify_chart('Lone',{4:0,11:1-sv[1]-sv[2],13:(sv[8]+sv[9])/2-sv[12]},unit=True)
verify_chart('rhoone',{4:0,11:-sv[1]-sv[2],13:(sv[8]+sv[9])/2-sv[12]-1},unit=True)
vals={1:-s.Rational(1,2),2:s.Rational(1,2),3:-2*A,4:1,5:-beta,6:beta,
      10:-4*A*A,12:A,13:-A,15:gamma-8*beta*A*A,17:gamma}
image=new.subs({var:vals.get(j,0)for j,var in enumerate(sv)},simultaneous=True).subs(
    {Dd:-4*beta*A,F:-2*A,H:2*A}).applyfunc(s.expand)
canonical={1:-s.Rational(1,2),2:s.Rational(1,2),4:1,5:-beta,6:beta,
           15:gamma-4*beta*A*A,17:gamma-4*beta*A*A}
assert image==s.Matrix([canonical.get(j,0)for j in range(18)])

# Uniform PBW regularity, including beta=0.
values={1:-s.Rational(1,2),2:s.Rational(1,2),4:1,5:-beta,6:beta,15:1,17:1}
CC=C.subs({var:values.get(j,0)for j,var in enumerate(sv)})
assert CC[:6,:6].det()==1
assert(CC[6:,6:]-CC[6:,:6]*CC[:6,:6].inv()*CC[:6,6:]).applyfunc(s.expand)==s.zeros(6)
R=(Z*CC[:,:6]*CC[:6,:6].inv()).applyfunc(s.cancel)
order=(3,1,2,0)
words2=list(product(range(4),repeat=2))
leads=[ww for ww in words2 if order.index(ww[0])>order.index(ww[1])]
rows=[4*a+b for a,b in leads]
leadmat=R[rows,:]
assert s.simplify(leadmat.det()-s.I*(1-s.I)/32)==0
G=(R*leadmat.inv()).applyfunc(s.cancel)
field=s.QQ_I.frac_field(beta)
key=lambda ww:tuple(order.index(a)for a in ww)
rules={lm:{ww:field.from_sympy(-G[4*ww[0]+ww[1],j])for ww in words2
           if ww!=lm and G[4*ww[0]+ww[1],j]!=0}for j,lm in enumerate(leads)}
expected={
 (0,1):{(2,0):1,(1,2):2*beta,(3,3):2*s.I},
 (0,2):{(1,0):1,(1,2):2*beta,(3,3):2*s.I},
 (0,3):{(3,0):-s.I},(1,3):{(3,2):s.I},
 (2,1):{(1,2):-1},(2,3):{(3,1):s.I}}
assert all({ww:field.from_sympy(co)for ww,co in rr.items()}==rules[lm]
           for lm,rr in expected.items())
assert all(key(ww)<key(lm)for lm,rr in rules.items()for ww in rr)
def nf(pp):
    pp={ww:co for ww,co in pp.items()if co}
    out={}
    while pp:
        ww=max(pp,key=key);co=pp.pop(ww)
        pos=next((j for j in range(len(ww)-1)if ww[j:j+2]in rules),None)
        if pos is None:
            out[ww]=out.get(ww,field.zero)+co
        else:
            for rr,c in rules[ww[pos:pos+2]].items():
                word=ww[:pos]+rr+ww[pos+2:]
                cc=pp.get(word,field.zero)+co*c
                if cc:pp[word]=cc
                else:pp.pop(word,None)
    return {ww:co for ww,co in out.items()if co}
critical=[]
for a,b,c in product(range(4),repeat=3):
    if(a,b)in rules and(b,c)in rules:
        pp={}
        for ww,co in rules[a,b].items():
            pp[ww+(c,)]=pp.get(ww+(c,),field.zero)+co
        for ww,co in rules[b,c].items():
            pp[(a,)+ww]=pp.get((a,)+ww,field.zero)-co
        assert not nf(pp)
        critical.append((a,b,c))
assert len(critical)==4
W=(Z*CC*Z.T).applyfunc(s.expand)
cols=[(0,1,2),(0,1,3),(0,2,3),(1,2,3)]
top=s.Matrix([[W[4*a+ww[0],4*ww[1]+ww[2]]for ww in cols]for a in range(4)])
assert s.simplify(top.det()+s.I/64)==0

# Full torus and component-exchange actions on canonical top lines.
alpha,bb,delta=s.symbols('alpha bb delta',nonzero=True)
PP=s.diag(alpha,bb,bb,delta)
TT=L*s.kronecker_product(PP,PP)*Z
family=C.subs({var:{1:-s.Rational(1,2),2:s.Rational(1,2),4:1,5:-beta,
                   6:beta,15:gamma,17:gamma}.get(j,0)for j,var in enumerate(sv)})
target=family.subs({beta:bb*beta/alpha,gamma:delta**2*gamma/(alpha*bb)},simultaneous=True)
assert(TT*family*TT.T-alpha*bb**2*delta*target).applyfunc(s.cancel)==s.zeros(12)
swap=s.eye(4);swap[1,1]=swap[2,2]=0;swap[1,2]=swap[2,1]=1
TT=L*s.kronecker_product(swap,swap)*Z
assert(TT*family*TT.T-family.subs(beta,-beta)).applyfunc(s.expand)==s.zeros(12)
residual=new.subs({var:values.get(j,0)for j,var in enumerate(sv)},simultaneous=True).subs(
    {H:-F,Dd:2*beta*F}).applyfunc(s.expand)
assert residual[12]==F/2
G4=s.Matrix([[-1,0,0,0],[0,0,1,0],[0,1,0,0],[0,0,0,s.I]])
assert G4**4==s.eye(4) and G4**2==s.diag(1,1,1,-1)
TT=L*s.kronecker_product(G4,G4)*Z
point=CC.subs(beta,1)
assert(TT*point*TT.T+s.I*point).applyfunc(s.expand)==s.zeros(12)
result={
 'status':'PASS',
 'scope':'Complete scalar +/-iI,c0 classification for a planar doublepoint plus two simplepoints.',
 'exact_cas_replays':reports,
 'canonical_family':'ab=ca+2beta bc+2i d²,ac=ba+2beta bc+2i d²,ad=-i da,bd=i dc,cb=-bc,cd=i db.',
 'AS_regular_all_beta':True,'PBW_order':'d<b<c<a',
 'allfour_critical_words':list(map(list,critical)),
 'top_left_minor':'-i/64',
 'ordinary_isomorphism_classes':'Exactly beta=0 and beta=1;all nonzero beta equivalent.',
 'graded_automorphism_groups':{'beta0':'Gm² x C2','beta1':'Gm x C4'},
 'limitations':['Exact elimination depends on Singular4.4.1 replay,not expanded multipliers.',
                'Independent audit,novelty search,and global classification remain open.']}
(ROOT/'certificates/scalar_quarter_planar_double211_complete_certificate.json').write_text(
    json.dumps(result,indent=2)+'\n')
print('PASS: complete planar double-plus-two-simple classification,uniform regularity,and full isomorphism/Aut')
