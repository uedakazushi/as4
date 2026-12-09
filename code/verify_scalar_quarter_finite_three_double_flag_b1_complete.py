"""Complete the double+simple flag at[0:1:0],nonzero lift:a punctured affine-line family."""
import json
from pathlib import Path
from itertools import combinations,product
import sympy as s
from sympy.polys.matrices import DomainMatrix
from scalar_quarter_finite_three_model import build_model
from scalar_quarter_nonreduced_211_cas import replay
from apolar_filtration import certify_apolar_filtration
from scalar_quarter_square_growth_front import square_growth_front
ROOT=Path(__file__).resolve().parents[1];D=build_model(True,'double3_flag_b_eps1');assert list(map(str,square_growth_front(D)['forms']))==['v1','v3','v5','v8'];base=D['ring'];v=D['variables'];sv=D['symbols'];h=s.Symbol('h');Z=D['frame'];reports=[]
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
    pf=sub(D['pfaffian']);actual=[s.expand(s.sympify(pp).subs({sv[j]:co for j,co in su.items()},simultaneous=True))for pp in targets];actual=[pp for pp in actual if pp!=0];variables=[str(var)for j,var in enumerate(v)if j not in su]+['h'];script='ring r=0,('+','.join(variables)+'),dp;\nideal J='+','.join(fmt(pp)for pp in equations.values())+',h*('+fmt(pf)+')-1;\nideal G=slimgb(J);if(reduce(poly(1),G)!='+('0' if targets==[1] else '1')+'){ERROR("Unit control");}ideal T='+','.join(fmt(pp)for pp in actual)+';ideal RED=reduce(T,G);for(int j=1;j<=ncols(RED);j++){if(RED[j]!=0){ERROR("Necessary target");}}ideal ORIG=reduce(J,G);for(int k=1;k<=ncols(ORIG);k++){if(ORIG[k]!=0){ERROR("Original");}}print("DOUBLE_FLAG_B1_EXACT_PASS");quit;\n';report=replay(script,name,subdir='finite_three_double_flag_b1_elimination',marker='DOUBLE_FLAG_B1_EXACT_PASS');report.update({'substitutions':{str(j):str(co)for j,co in su.items()},'necessary_targets':list(map(str,actual))});reports.append(report)
chart('v1one',{1:1},[sv[j]for j in(3,5,8,13)]+[2*sv[10]-sv[11],sv[7]+sv[9],sv[2]-2*sv[4],sv[14]+sv[4]*sv[11],sv[6]-sv[0]*sv[9],sv[11]**2-2*sv[9]*sv[12],(sv[9]*sv[11]+sv[6]*sv[12])*h-1])


for index,case in enumerate(square_growth_front(D)["cases"]):
 if index==0:continue
 chart(case["name"],case["substitutions"],[1])

# The geometric stabilizer is a+d shear and diagonal alpha*gamma=beta*delta.
AA=s.Symbol('A');PP=s.eye(4);PP[3,0]=AA;rows=Z.T.rref()[1];ZI=Z[list(rows),:].inv();L=s.Matrix(12,16,lambda i,j:ZI[i,rows.index(j)]if j in rows else 0);T=(L*s.kronecker_product(PP,PP)*Z).applyfunc(s.expand);assert(s.kronecker_product(PP,PP)*Z-Z*T).applyfunc(s.expand)==s.zeros(16,12);Cn=(T*D['matrix']*T.T).applyfunc(s.expand);nv=[Cn[a,b]for a,b in D['free_pairs']];delta={2:AA*sv[1],4:AA*sv[1]/2,6:-AA*sv[2]/2+AA*sv[4],7:AA*sv[5],10:AA*sv[8],11:-AA*sv[8],13:-AA*sv[8]/2,14:AA**2*sv[8]+AA*(sv[10]-sv[11])};assert all(s.expand(nv[j]-sv[j]-delta.get(j,0))==0 for j in range(15))
weights=D['weights'];assert abs(s.Matrix.hstack(*[s.Matrix(weights[j])for j in(1,9,11)]).det())==8;assert s.Matrix(weights[0])+s.Matrix(weights[11])-s.Matrix(weights[1])-s.Matrix(weights[9])==s.zeros(3,1)
u=s.Symbol('u');values={0:2*u,1:1,6:2*u,7:-1,9:1,10:s.Rational(1,2),11:1,12:s.Rational(1,2)};C=D['matrix'].subs({var:values.get(j,0)for j,var in enumerate(sv)});pf=s.factor(D['pfaffian'].as_expr().subs({var:values.get(j,0)for j,var in enumerate(sv)}));assert pf==u+1;assert(C[6:,6:]-C[6:,:6]*C[:6,:6].inv()*C[:6,6:]).applyfunc(s.cancel)==s.zeros(6)
# Explicit presentation, with a constant nonzero relation minor.
rels=[{(0,1):1,(1,0):-1,(3,3):s.I*(u+1)},{(2,1):1,(1,2):s.I},{(2,0):1,(0,2):-s.I,(1,2):-4*s.I*u,(1,3):s.I,(3,1):-1},{(3,0):1,(0,3):s.I,(0,2):2*s.I,(1,2):4*s.I*u,(1,3):-2*s.I},{(2,3):1,(3,2):1,(3,3):1},{(2,3):1,(3,2):-1,(1,1):-2*s.I}];RE=s.zeros(16,6)
for j,rel in enumerate(rels):
 for(a,b),co in rel.items():RE[4*a+b,j]=co
rr=[1,9,8,12,11,14];assert s.expand(RE[rr,:].det())==-2
RG=(Z*C[:,:6]).applyfunc(s.expand);assert(RG-RE*RE[rr,:].inv()*RG[rr,:]).applyfunc(s.expand)==s.zeros(16,6)
W=(Z*C*Z.T).applyfunc(s.expand)
for a,b,c,d in product(range(4),repeat=4):assert s.expand(W[4*a+b,4*c+d]+s.I*W[4*b+c,4*d+a])==0
from apolar_polynomial_filtration import certify_apolar_polynomial_filtration
filtration={1:(0,0,1),3:(1,1,9),7:(3,2,7),9:(1,3,3),15:(7,3,15)};apolar=certify_apolar_polynomial_filtration(list(W),u,filtration)
flip=s.diag(1,1,-1,-1);TT=L*s.kronecker_product(flip,flip)*Z;assert(TT*C*TT.T+C).applyfunc(s.expand)==s.zeros(12)
certificate={'status':'PASS','scope':'Complete scalar +/-iI c0 double3_flag_b_eps1:one class per u in k minus {-1}.','exact_necessary_replays':reports,'free_pairs':D['free_pairs'],'coordinates':{str(j):str(co)for j,co in values.items()},'pfaffian':str(pf),'full_stabilizer':'a->alpha*a+A*d,b->beta*b,c->gamma*c,d->delta*d,alpha*gamma=beta*delta','invariant':'u=v0*v11/(2*v1*v9)','normalization':'Ga kills v2,v4,v14;torus[v1,v9,v11] determinant8','regularity':apolar,'Aut_gr':'Gm x C2,diag(t,t,epsilon*t,epsilon*t)','limitations':['Independent audit,novelty search,andglobal classification remain open.']};(ROOT/'certificates/scalar_quarter_finite_three_double_flag_b1_complete_certificate.json').write_text(json.dumps(certificate,indent=2,default=str)+'\n');print('PASS:complete B1 flag,punctured affine-line family,uniformallvalue Koszulfiltration,fulliso/Aut')
