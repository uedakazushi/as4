"""Complete double+simple complement lambda001:an affine family of AS4 algebras."""
import json
from pathlib import Path
from itertools import product
import sympy as s
from scalar_quarter_finite_three_model import build_model
from scalar_quarter_nonreduced_211_cas import replay
ROOT=Path(__file__).resolve().parents[1];D=build_model(True,'double3_lambda001');v=D['symbols'];h=s.Symbol('h')
def fmt(pol):
    terms=[]
    for mon,co in s.Poly(pol,*v,h,domain=s.QQ).terms():
        word='*'.join(str(var)+('^'+str(e)if e>1 else'')for var,e in zip((*v,h),mon)if e);terms.append(str(co)+('*'+word if word else''))
    return '+'.join(terms).replace('+-','-')or'0'
targets=[v[j]for j in range(15)if j not in(4,5,7,8,10)]+[v[4]+2*v[5],v[7]-2*v[10],8*v[5]*v[10]**2*h+1]
script='ring r=0,('+','.join(map(str,v))+',h),dp;\nideal J='+','.join(str(pp).replace('**','^')for pp in D['generators'])+',h*('+str(D['pfaffian']).replace('**','^')+')-1;\nideal G=slimgb(J);if(reduce(poly(1),G)!=1){ERROR("Nonunit control");}ideal T='+','.join(fmt(pp)for pp in targets)+';ideal RED=reduce(T,G);for(int j=1;j<=ncols(RED);j++){if(RED[j]!=0){ERROR("Target");}}ideal ORIG=reduce(J,G);for(int k=1;k<=ncols(ORIG);k++){if(ORIG[k]!=0){ERROR("Original");}}print("DOUBLE3_LAMBDA001_EXACT_PASS");quit;\n'
report=replay(script,'global_normal_form',subdir='finite_three_double_lambda001_elimination',marker='DOUBLE3_LAMBDA001_EXACT_PASS')
assert s.Matrix.hstack(*[s.Matrix(D['weights'][j])for j in(5,10)]).rank()==2
T,S,eta=s.symbols('T S eta');values={4:-2*T,5:T,7:2*S,8:eta,10:S}
assert s.expand(D['pfaffian'].as_expr().subs({var:values.get(j,0)for j,var in enumerate(v)},simultaneous=True)+8*T*S*S)==0
C=D['matrix'].subs({var:{4:-2,5:1,7:2,8:eta,10:1}.get(j,0)for j,var in enumerate(v)});assert C[:6,:6].det()==64
assert(C[6:,6:]-C[6:,:6]*C[:6,:6].inv()*C[:6,6:]).applyfunc(s.expand)==s.zeros(6)
Z=D['frame'];R=Z*C[:,:6];order=(1,0,3,2);key=lambda word:tuple(order.index(j)for j in word);leads=[word for word in product(range(4),repeat=2)if key(word)>key(word[::-1])];rows=[4*a+b for a,b in leads];lead=R[rows,:];assert lead.det()!=0 and not s.expand(lead.det()).has(eta);G=(R*lead.inv()).applyfunc(s.expand);K=s.QQ_I.frac_field(eta)
rules={lm:{word:K.from_sympy(-G[4*word[0]+word[1],j])for word in product(range(4),repeat=2)if word!=lm and G[4*word[0]+word[1],j]!=0}for j,lm in enumerate(leads)}
expected={(0,1):{(1,0):1,(1,1):2*s.I},(2,0):{(0,2):-1,(1,2):-(4+eta)*s.I,(3,3):2},(2,1):{(1,2):-1},(2,3):{(3,2):-s.I},(3,0):{(0,3):-s.I,(1,3):-eta},(3,1):{(1,3):-s.I}}
assert all(rules[lm]=={word:K.from_sympy(s.sympify(co))for word,co in rr.items()}for lm,rr in expected.items());assert all(key(word)<key(lm)for lm,rr in rules.items()for word in rr)
def nf(pp):
    pp={word:co for word,co in pp.items()if co};out={}
    while pp:
        word=max(pp,key=key);co=pp.pop(word);pos=next((j for j in range(len(word)-1)if word[j:j+2]in rules),None)
        if pos is None:out[word]=out.get(word,K.zero)+co
        else:
            for rr,cc in rules[word[pos:pos+2]].items():
                ww=word[:pos]+rr+word[pos+2:];new=pp.get(ww,K.zero)+co*cc
                if new:pp[ww]=new
                else:pp.pop(ww,None)
    return {word:co for word,co in out.items()if co}
critical=[]
for a,b,c in product(range(4),repeat=3):
    if(a,b)in rules and(b,c)in rules:
        pp={}
        for word,co in rules[a,b].items():pp[word+(c,)]=pp.get(word+(c,),K.zero)+co
        for word,co in rules[b,c].items():pp[(a,)+word]=pp.get((a,)+word,K.zero)-co
        assert not nf(pp);critical.append((a,b,c))
assert len(critical)==4
W=(Z*C*Z.T).applyfunc(s.expand);cols=((0,1,2),(0,1,3),(0,2,3),(1,2,3));left=s.Matrix([[W[4*a+word[0],4*word[1]+word[2]]for word in cols]for a in range(4)]);leftdet=s.expand(left.det());assert leftdet==-s.I/4
alpha,delta=s.symbols('alpha delta',nonzero=True);tau=s.Symbol('tau');P=s.diag(alpha,alpha,delta**2/alpha,delta);P[1,0]=alpha*tau;image=s.kronecker_product(P,P)*R;Q=R[rows,:];assert(image-R*Q.inv()*image[rows,:]).applyfunc(s.cancel)==s.zeros(16,6);assert s.cancel(image[rows,:].det())!=0
certificate={'status':'PASS','scope':'Complete scalar +/-iI,c0 classification for U=<b²,bc,ac-d²,ad,bd,cd>:Exactly the affine family D3_eta,all eta in k;eta is an isomorphism invariant.','exact_replay':report,'all_necessary_targets':list(map(str,targets)),'normalization':'v5=v10=1,independent torus weights;v8=eta arbitrary;all others prescribed','PBW_order':'b<a<d<c','allfour_critical_words':critical,'symmetric_det':64,'left_top_minor':str(leftdet),'Aut_gr':'Gm² x Ga; a->alpha(a+tau b),b->alpha b,c->delta²/alpha c,d->delta d','limitations':['Independent audit,novelty search,andother finite-three projections remain open.']}
(ROOT/'certificates/scalar_quarter_finite_three_double_lambda001_complete_certificate.json').write_text(json.dumps(certificate,indent=2)+'\n');print('PASS: affine double-plus-simple lambda001,complete coverage,PBW4,top,andfull Aut;leftminor',leftdet)
