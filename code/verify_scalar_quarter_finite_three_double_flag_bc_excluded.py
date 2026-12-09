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
ROOT=Path(__file__).resolve().parents[1];D=build_model(True,'double3_flag_bc');assert list(map(str,square_growth_front(D)['forms']))==['v1','v2','v7 - v9','v11 + 2*v13'];base=D['ring'];v=D['variables'];sv=D['symbols'];h=s.Symbol('h');Z=D['frame'];reports=[]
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
    pf=sub(D['pfaffian']);actual=[s.expand(s.sympify(pp).subs({sv[j]:co for j,co in su.items()},simultaneous=True))for pp in targets];actual=[pp for pp in actual if pp!=0];variables=[str(var)for j,var in enumerate(v)if j not in su]+['h'];script='ring r=0,('+','.join(variables)+'),dp;\nideal J='+','.join(fmt(pp)for pp in equations.values())+',h*('+fmt(pf)+')-1;\nideal G=slimgb(J);if(reduce(poly(1),G)!='+('0' if targets==[1] else '1')+'){ERROR("Unit control");}ideal T='+','.join(fmt(pp)for pp in actual)+';ideal RED=reduce(T,G);for(int j=1;j<=ncols(RED);j++){if(RED[j]!=0){ERROR("Necessary target");}}ideal ORIG=reduce(J,G);for(int k=1;k<=ncols(ORIG);k++){if(ORIG[k]!=0){ERROR("Original");}}print("DOUBLE_FLAG_BC_EXACT_PASS");quit;\n';report=replay(script,name,subdir='finite_three_double_flag_bc_elimination',marker='DOUBLE_FLAG_BC_EXACT_PASS');report.update({'substitutions':{str(j):str(co)for j,co in su.items()},'necessary_targets':list(map(str,actual))});reports.append(report)
chart('radical',{1:1},[sv[8]**2,sv[9]**2])
chart('reduced',{1:1,8:0,9:0},[sv[13],2*sv[10]+sv[11],sv[7],sv[6]-2,sv[3]-2*sv[5],sv[4],2*sv[2]**2+sv[11],sv[12]+sv[2]**3,4*sv[5]+sv[0]*sv[2],2*sv[3]+sv[0]*sv[2],2*sv[14]+sv[0]*sv[2]**3,-4*sv[0]*sv[2]**4*h-1])
for index,case in enumerate(square_growth_front(D)["cases"]):
 if index==0:continue
 chart(case["name"],case["substitutions"],[1])

# The three independent torus characters normalize v0,v1,v2 to 1.
assert s.Matrix.hstack(*[s.Matrix(D['weights'][j])for j in(0,1,2)]).det()==-4
values={0:1,1:1,2:1,3:-s.Rational(1,2),5:-s.Rational(1,4),6:2,10:1,11:-2,12:-1,14:-s.Rational(1,2)};C=D['matrix'].subs({var:values.get(j,0)for j,var in enumerate(sv)});assert C[:6,:6].det()==16;assert(C[6:,6:]-C[6:,:6]*C[:6,:6].inv()*C[:6,6:]).applyfunc(s.expand)==s.zeros(6);R=(Z*C[:,:6]).applyfunc(s.expand);K=s.QQ_I;relations=[[(a,b,K.from_sympy(R[4*a+b,j]))for a,b in product(range(4),repeat=2)if R[4*a+b,j]!=0]for j in range(6)]
from exact_multivariate_hilbert import hilbert
dimensions,stages=hilbert(relations,K,5);assert dimensions==[1,4,10,20,35,57];growth={'dimensions':dimensions,'stages':stages}
certificate={'status':'PASS','scope':'Entire scalar +/-iI c0 double3_flag_bc projection excluded.','exact_necessary_replays':reports,'torus_normalization_determinant':-4,'candidate_coordinates':{str(j):str(co)for j,co in values.items()},'candidate_SS_determinant':16,'growth':growth,'obstruction':'Degree5 has57,required56;remaining3frontsunit;zerofront exponentialquotient.','limitations':['Independent audit,novelty search,andglobal classification remain open.']};(ROOT/'certificates/scalar_quarter_finite_three_double_flag_bc_excluded_certificate.json').write_text(json.dumps(certificate,indent=2,default=str)+'\n');print('PASS:entire BC flag excluded,five strictprimitiveQQreplays,onlycandidate A5=57')
