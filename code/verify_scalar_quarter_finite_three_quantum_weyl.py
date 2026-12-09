"""Uniform existence and full within-family isomorphisms; NOT full length-three coverage."""
import json
from pathlib import Path
from itertools import combinations, product
import sympy as s
from scalar_quarter_finite_three_model import build_model
ROOT=Path(__file__).resolve().parents[1]
p,q=s.symbols('p q',nonzero=True)

def relations(p,q,lam):
    R=s.zeros(16,6)
    data=[{(1,0):1,(0,1):-p,(3,3):p-1},
          {(2,0):1,(0,2):-q,(3,3):q-1 if lam==2 else 0},
          {(2,1):1,(1,2):1/q},
          {(3,0):1,(0,3):-s.I/(p*q)},
          {(3,1):1,(1,3):s.I*p*q},
          {(3,2):1,(2,3):s.I}]
    for j,rr in enumerate(data):
        for (a,b),co in rr.items():R[4*a+b,j]=co
    return R

def same_space(A,B):
    rows=B.T.rref()[1];Q=B[list(rows),:]
    assert Q.det()!=0
    assert (A-B*Q.inv()*A[list(rows),:]).applyfunc(s.cancel)==s.zeros(16,6)
    assert A[list(rows),:].det()!=0

reports=[]
for lam in (1,2):
    qq=q if lam==1 else 1/p
    R=relations(p,qq,lam);D=build_model(True,'simple3_lambda'+str(lam));Z=D['frame']
    S=s.zeros(6)
    for a,b,co in ((0,5,1),(1,4,1/qq),(2,3,p*qq)):S[a,b]=co;S[b,a]=-co
    W=(R*S*R.T).applyfunc(s.cancel)
    for a,b,c,d in product(range(4),repeat=4):
        assert s.cancel(W[4*a+b,4*c+d]+s.I*W[4*b+c,4*d+a])==0
    assert s.cancel(S.det()-p*p)==0
    cols=((1,2,3),(0,2,3),(0,1,3),(0,1,2))
    L=s.Matrix([[W[4*a+ww[0],4*ww[1]+ww[2]]for ww in cols]for a in range(4)])
    assert s.cancel(L.det()+s.I*p**3)==0
    rows=Z.T.rref()[1];ZI=Z[list(rows),:].inv()
    T=(ZI*R[list(rows),:]).applyfunc(s.cancel)
    assert (Z*T-R).applyfunc(s.cancel)==s.zeros(16,6)
    CC=(T*S*T.T).applyfunc(s.cancel)
    coords=s.Matrix([CC[a,b]for a,b in D['free_pairs']])
    assert(D['kernel']*coords-s.Matrix([CC[a,b]for a,b in combinations(range(12),2)])).applyfunc(s.cancel)==s.zeros(66,1)
    expect=-2*s.I*(p-1)**2*(qq-1)**2*(qq+1)**2*(p*qq-s.I)**4/qq**4 if lam==1 else 8*s.I*(p-1)**4*(p+1)**2
    assert s.cancel(CC[:6,:6].det()-expect)==0
    order=(3,0,1,2);key=lambda word:tuple(order.index(j)for j in word)
    leads=[word for word in product(range(4),repeat=2)if key(word)>key(word[::-1])]
    # The order is d<a<b<c; every descending pair is a leading monomial.
    leadrows=[4*a+b for a,b in leads];LM=R[leadrows,:]
    assert LM.det()!=0
    G=(R*LM.inv()).applyfunc(s.cancel)
    field=s.QQ_I.frac_field(p,q) if lam==1 else s.QQ_I.frac_field(p)
    rules={lm:{word:field.from_sympy(-G[4*word[0]+word[1],j])for word in product(range(4),repeat=2)if word!=lm and G[4*word[0]+word[1],j]!=0}for j,lm in enumerate(leads)}
    assert all(key(word)<key(lm)for lm,rr in rules.items()for word in rr)
    def nf(pp):
        pp={word:co for word,co in pp.items()if co};out={}
        while pp:
            word=max(pp,key=key);co=pp.pop(word)
            pos=next((j for j in range(len(word)-1)if word[j:j+2]in rules),None)
            if pos is None:out[word]=out.get(word,field.zero)+co
            else:
                for rr,cc in rules[word[pos:pos+2]].items():
                    ww=word[:pos]+rr+word[pos+2:];new=pp.get(ww,field.zero)+co*cc
                    if new:pp[ww]=new
                    else:pp.pop(ww,None)
        return{word:co for word,co in out.items()if co}
    critical=[]
    for a,b,c in product(range(4),repeat=3):
        if(a,b)in rules and(b,c)in rules:
            pp={}
            for word,co in rules[a,b].items():pp[word+(c,)]=pp.get(word+(c,),field.zero)+co
            for word,co in rules[b,c].items():pp[(a,)+word]=pp.get((a,)+word,field.zero)-co
            assert not nf(pp);critical.append((a,b,c))
    assert len(critical)==4
    P=s.eye(4)
    if lam==1:
        P[0,0]=P[1,1]=0;P[0,1]=P[1,0]=1
        target=relations(1/p,-1/q,1)
    else:
        P[1,1]=P[2,2]=0;P[1,2]=P[2,1]=1
        target=relations(1/p,p,2)
    same_space(s.kronecker_product(P,P)*R,target)
    alpha,bb,gamma,delta=s.symbols('alpha bb gamma delta',nonzero=True)
    diag=s.diag(alpha,delta**2/alpha,gamma,delta)if lam==1 else s.diag(alpha,delta**2/alpha,delta**2/alpha,delta)
    same_space(s.kronecker_product(diag,diag)*R,R)
    reports.append({'lambda_support':lam,'kernel_dimension':15,'input_pfaffians':len(D['generators']),
        'PBW_order':'d<a<b<c','critical_words':critical,'middle_det':'p^2','left_minor':'-i*p^3',
        'symmetric_det':str(s.factor(expect)),
        'isomorphism': '(p,q)~(1/p,-1/q)'if lam==1 else'p~1/p',
        'Aut': 'Gm^3;at(-1,i),Gm^3 semidirect C2'if lam==1 else'Gm^2'})
certificate={'status':'PASS','scope':'Two uniform AS4 families with finite three-simple-point projections;full within-family graded isomorphism/Aut. No full length-three coverage assertion.','families':reports,'proof_status':'proof_written;independent audit pending;novelty unsearched','limitations':['No full historical make verify replay.','The remaining cyclic rank-six components are not classified here.']}
(ROOT/'certificates/scalar_quarter_finite_three_quantum_weyl_certificate.json').write_text(json.dumps(certificate,indent=2)+'\n')
print('PASS: two uniform quantum-Weyl families,full cyclic kernels,all four PBW overlaps,top minors,and explicit isomorphisms')
