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
ROOT=Path(__file__).resolve().parents[1];D=build_model(True,'double3_lambda101');assert list(map(str,square_growth_front(D)['forms']))==['v1','v2','v13 + v3 + v7/2','v10 + v13'];base=D['ring'];v=D['variables'];sv=D['symbols'];h=s.Symbol('h');Z=D['frame'];reports=[]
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
    pf=sub(D['pfaffian']);actual=[s.expand(s.sympify(pp).subs({sv[j]:co for j,co in su.items()},simultaneous=True))for pp in targets];actual=[pp for pp in actual if pp!=0];variables=[str(var)for j,var in enumerate(v)if j not in su]+['h'];script='ring r=0,('+','.join(variables)+'),dp;\nideal J='+','.join(fmt(pp)for pp in equations.values())+',h*('+fmt(pf)+')-1;\nideal G=slimgb(J);if(reduce(poly(1),G)!='+('0' if targets==[1] else '1')+'){ERROR("Unit control");}ideal T='+','.join(fmt(pp)for pp in actual)+';ideal RED=reduce(T,G);for(int j=1;j<=ncols(RED);j++){if(RED[j]!=0){ERROR("Necessary target");}}ideal ORIG=reduce(J,G);for(int k=1;k<=ncols(ORIG);k++){if(ORIG[k]!=0){ERROR("Original");}}print("DOUBLE_LAMBDA101_EXACT_PASS");quit;\n';report=replay(script,name,subdir='finite_three_double_lambda101_elimination',marker='DOUBLE_LAMBDA101_EXACT_PASS');report.update({'substitutions':{str(j):str(co)for j,co in su.items()},'necessary_targets':list(map(str,actual))});reports.append(report)

chart('core_v2zero',{1:1,0:0,2:0},[sv[11],sv[7]+2*sv[13],sv[3]+sv[13],sv[12]+2,sv[10],sv[13]**2-1,sv[6]+sv[14],sv[4]-10*sv[5]-2*sv[8],sv[14],4*sv[5]+sv[8],4*sv[8]*h+1,sv[9]])
chart('core_v2one',{1:1,0:0,2:1},[sv[7]+2*sv[13],sv[6]-sv[10]-sv[11]+3*sv[13],3*sv[4]+4,sv[14],sv[12]+2,sv[11]-sv[13],sv[10]-2*sv[13],sv[9],9*sv[8]-8,14*sv[5]-3*sv[8]+12,sv[3]+3*sv[13],32*h+27,9*sv[13]**2-1])
for case in square_growth_front(D)['cases'][1:]:chart(case['name'],case['substitutions'],[1])
A=s.Symbol('A');P=s.eye(4);P[1,0]=A;rows=Z.T.rref()[1];ZI=Z[list(rows),:].inv();L=s.Matrix(12,16,lambda i,j:ZI[i,rows.index(j)]if j in rows else 0);T=(L*s.kronecker_product(P,P)*Z).applyfunc(s.expand);assert(s.kronecker_product(P,P)*Z-Z*T).applyfunc(s.expand)==s.zeros(16,12);CN=(T*D['matrix']*T.T).applyfunc(s.expand);nv=[CN[a,b]for a,b in D['free_pairs']];delta={0:A*sv[1],3:A*sv[2],7:-A*sv[2],8:-A**2*sv[2]-A*sv[10]-A*sv[3]+A*sv[7]/2,9:-A*sv[4]/2+A*sv[5],10:A*sv[2]/2,13:-A*sv[2]/2,14:A*sv[12]};assert all(s.expand(nv[j]-sv[j]-delta.get(j,0))==0 for j in range(15))
for inds in((1,2),(1,5)):assert abs(s.Matrix.hstack(*[s.Matrix(D['weights'][j])for j in inds]).det())==8
from exact_multivariate_hilbert import hilbert
bad=[];K=s.QQ_I
for sign in(1,-1):
 for axis in(0,1):
  if axis==0:values={1:1,3:-sign,4:2,5:1,7:-2*sign,8:-4,12:-2,13:sign}
  else:values={1:1,2:1,3:-sign,4:-s.Rational(4,3),5:-s.Rational(2,3),7:-2*sign/s.Integer(3),8:s.Rational(8,9),10:2*sign/s.Integer(3),11:sign/s.Integer(3),12:-2,13:sign/s.Integer(3)}
  C=D['matrix'].subs({var:values.get(j,0)for j,var in enumerate(sv)}).applyfunc(s.expand);assert C[:6,:6].det()!=0 and(C[6:,6:]-C[6:,:6]*C[:6,:6].inv()*C[:6,6:]).applyfunc(s.expand)==s.zeros(6);R=(Z*C[:,:6]).applyfunc(s.expand);M=DomainMatrix.from_Matrix(s.Matrix.hstack(s.kronecker_product(R,s.eye(4)),s.kronecker_product(s.eye(4),R)).T).convert_to(K);rank=len(M.rref()[1]);report={'sign':sign,'axis':axis,'cubic_rank':rank,'coordinates':{str(j):str(co)for j,co in values.items()}}
  if axis==0:assert rank==42
  else:
   assert rank==44;relations=[[(a,b,K.from_sympy(R[4*a+b,j]))for a,b in product(range(4),repeat=2)if R[4*a+b,j]!=0]for j in range(6)];dims,stages=hilbert(relations,K,5);assert dims==[1,4,10,20,35,59];report['growth']={'dimensions':dims,'stages':stages}
  bad.append(report)
certificate={'status':'PASS','scope':'Entire scalar +/-iI c0 double3_lambda101 projection excluded.','exact_necessary_replays':reports,'normalizations':'Fulla+b shear killsv0;two independent character determinants8 normalizev2 orv5','excluded_points':bad,'limitations':['Independent audit,novelty search,andglobal classification remain open.']};(ROOT/'certificates/scalar_quarter_finite_three_double_lambda101_excluded_certificate.json').write_text(json.dumps(certificate,indent=2,default=str)+'\n');print('PASS:entire doublelambda101 excluded,fourpoints,cubic22 orquintic59')
