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
ROOT=Path(__file__).resolve().parents[1];D=build_model(True,'double3_lambda100');assert list(map(str,square_growth_front(D)['forms']))==['v1','v13 + v7','-2*v13 + v9'];base=D['ring'];v=D['variables'];sv=D['symbols'];h=s.Symbol('h');Z=D['frame'];reports=[]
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
    pf=sub(D['pfaffian']);actual=[s.expand(s.sympify(pp).subs({sv[j]:co for j,co in su.items()},simultaneous=True))for pp in targets];actual=[pp for pp in actual if pp!=0];variables=[str(var)for j,var in enumerate(v)if j not in su]+['h'];script='ring r=0,('+','.join(variables)+'),dp;\nideal J='+','.join(fmt(pp)for pp in equations.values())+',h*('+fmt(pf)+')-1;\nideal G=slimgb(J);if(reduce(poly(1),G)!='+('0' if targets==[1] else '1')+'){ERROR("Unit control");}ideal T='+','.join(fmt(pp)for pp in actual)+';ideal RED=reduce(T,G);for(int j=1;j<=ncols(RED);j++){if(RED[j]!=0){ERROR("Necessary target");}}ideal ORIG=reduce(J,G);for(int k=1;k<=ncols(ORIG);k++){if(ORIG[k]!=0){ERROR("Original");}}print("DOUBLE_LAMBDA100_EXACT_PASS");quit;\n';report=replay(script,name,subdir='finite_three_double_lambda100_elimination',marker='DOUBLE_LAMBDA100_EXACT_PASS');report.update({'substitutions':{str(j):str(co)for j,co in su.items()},'necessary_targets':list(map(str,actual))});reports.append(report)

chart('core_v8zero',{1:1,0:0,8:0},[sv[j]for j in(6,7,10,11,14)]+[sv[12]+2,sv[9]-2*sv[13],sv[4]+2*sv[13],2*sv[2]+sv[5],4*sv[5]*h+1,sv[13]**2-1])
chart('core_v8one',{1:1,0:0,8:1},[sv[j]for j in(6,10,11,14)]+[sv[12]+2,sv[9]-2*sv[13],sv[4]+2*sv[13],sv[5]-sv[2]*(sv[2]-2),4*sv[13]**2-(sv[2]-2)**2,2*(sv[2]-2)*sv[7]+2*sv[13]*sv[2],2*(sv[2]-2)*sv[5]*h-1])
chart('boundary',{1:0,7:1-sv[13]},[sv[j]for j in(0,3,6,8,10,11,12,14)]+[sv[13]-1,sv[9]-2,sv[4]+2,4*sv[2]*h-1])
case=square_growth_front(D)['cases'][2];chart('lastunit',case['substitutions'],[1])


# Full additive stabilizer a->a+A*b, checked on the complete cyclic kernel.
A=s.Symbol('A');P=s.eye(4);P[1,0]=A;rows=Z.T.rref()[1];ZI=Z[list(rows),:].inv();L=s.Matrix(12,16,lambda i,j:ZI[i,rows.index(j)]if j in rows else 0);T=(L*s.kronecker_product(P,P)*Z).applyfunc(s.expand);assert(s.kronecker_product(P,P)*Z-Z*T).applyfunc(s.expand)==s.zeros(16,12);CN=(T*D['matrix']*T.T).applyfunc(s.expand);nv=[CN[a,b]for a,b in D['free_pairs']];delta={0:A*sv[1],4:A*sv[8],5:A**2*sv[8]+A*sv[4]+A*sv[9],6:A*sv[10],7:-A*sv[8]/2,9:A*sv[8],13:A*sv[8]/2,14:A*sv[12]};assert all(s.expand(nv[j]-sv[j]-delta.get(j,0))==0 for j in range(15))
weights=D['weights'];assert s.Matrix.hstack(*[s.Matrix(weights[j])for j in(1,2,3)]).det()==4;assert s.Matrix.hstack(*[s.Matrix(weights[j])for j in(1,8,3)]).det()==-4;assert s.Matrix.hstack(*[s.Matrix(weights[j])for j in(13,2)]).rank()==2 and weights[2]==weights[5]
# Polynomial matrices of all core candidates;generic rank bounds exclude every specialization.
x=s.Symbol('x');K=s.QQ_I.frac_field(x);bad=[]
for sign in(1,-1):
 for epsilon in(0,1):
  for axis in(0,1):
   if axis==0:values={1:1,2:1,3:epsilon,4:-2*sign,5:-2,9:2*sign,12:-2,13:sign}
   else:values={1:1,2:x,3:epsilon,4:-sign*(x-2),5:x*(x-2),7:-sign*x/2,8:1,9:sign*(x-2),12:-2,13:sign*(x-2)/2}
   C=D['matrix'].subs({var:values.get(j,0)for j,var in enumerate(sv)}).applyfunc(s.expand);assert(C[6:,6:]-C[6:,:6]*C[:6,:6].inv()*C[:6,6:]).applyfunc(s.cancel)==s.zeros(6);R=(Z*C[:,:6]).applyfunc(s.expand);M=DomainMatrix.from_Matrix(s.Matrix.hstack(s.kronecker_product(R,s.eye(4)),s.kronecker_product(s.eye(4),R)).T).convert_to(K);E,piv=M.rref();rank=len(piv);assert rank<=43;assert(M-M.extract(list(range(48)),list(piv))*E.extract(list(range(rank)),list(range(64)))).is_zero_matrix;bad.append({'axis':axis,'sign':sign,'epsilon':epsilon,'generic_cubic_rank':rank,'all_specializations_A3_at_least':64-rank})
u=s.Symbol('u');values={2:1,4:-2,5:u,9:2,13:1};C2=D['matrix'].subs({var:values.get(j,0)for j,var in enumerate(sv)});assert C2[:6,:6].det()==16;assert(C2[6:,6:]-C2[6:,:6]*C2[:6,:6].inv()*C2[:6,6:]).applyfunc(s.expand)==s.zeros(6);K=s.QQ_I.frac_field(u)
R2=(Z*C2[:,:6]).applyfunc(s.expand);order=(1,2,3,0);key=lambda word:tuple(order.index(j)for j in word);leads=[word for word in product(range(4),repeat=2)if key(word)>key(word[::-1])];leadrows=[4*a+b for a,b in leads];G=(R2*R2[leadrows,:].inv()).applyfunc(s.expand);rules={lm:{word:K.from_sympy(-G[4*word[0]+word[1],j])for word in product(range(4),repeat=2)if word!=lm and G[4*word[0]+word[1],j]!=0}for j,lm in enumerate(leads)}
expected={(0,1):{(1,0):1,(1,1):s.I,(3,3):-s.I},(0,2):{(1,2):s.I*u,(2,0):s.I},(0,3):{(1,3):-s.I*(u+2),(3,0):-1},(2,1):{(1,2):-s.I},(3,1):{(1,3):-1},(3,2):{(2,3):-s.I}};assert all(rules[lm]=={word:K.from_sympy(s.sympify(co))for word,co in rr.items()}for lm,rr in expected.items());assert all(key(word)<key(lm)for lm,rr in rules.items()for word in rr)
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

assert s.expand(R2[leadrows,:].det())==1+s.I
for a,b,c,d in product(range(4),repeat=4):assert s.expand(W2[4*a+b,4*c+d]+s.I*W2[4*b+c,4*d+a])==0
assert(T*C2*T.T-C2).applyfunc(s.expand)==s.zeros(12)
P=s.diag(1,1,1,-1);TT=L*s.kronecker_product(P,P)*Z;assert(TT*C2*TT.T+C2).applyfunc(s.expand)==s.zeros(12)
t,z=s.symbols('t z',nonzero=True);P=s.diag(t,t,z,t);TT=L*s.kronecker_product(P,P)*Z;assert(TT*C2*TT.T-t**3*z*C2).applyfunc(s.expand)==s.zeros(12)
certificate={'status':'PASS','scope':'Complete scalar +/-iI c0 double3_lambda100:one ASregular class per u in k.','exact_necessary_replays':reports,'core_exclusions':bad,'boundary_coordinates':{str(j):str(co)for j,co in values.items()},'PBW_order':'b<c<d<a','critical_words':critical,'PBW_constant_lead_minor':'1+i','top_minor':'i/4','parameter_invariant':'u=v5/v2;fullprojectionstabilizer anddflip preserve it','Aut_gr':'Gm² x Ga x C2:a->t(a+tau*b),b->t*b,c->z*c,d->epsilon*t*d','limitations':['Independent audit,novelty search,andglobal classification remain open.']};(ROOT/'certificates/scalar_quarter_finite_three_double_lambda100_complete_certificate.json').write_text(json.dumps(certificate,indent=2,default=str)+'\n');print('PASS:complete doublelambda100,allparameter PBW family,allcore excluded,fulliso/Aut')
