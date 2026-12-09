"""Complete the scalar-quarter,c0,planarcurvilinear3+1 projection classification."""
import json
from pathlib import Path
from itertools import combinations,product
import sympy as s
from sympy.polys.matrices import DomainMatrix
from scalar_quarter_nonreduced_211_model import build_model
from scalar_quarter_nonreduced_211_cas import replay
ROOT=Path(__file__).resolve().parents[1]
D=build_model(True,"planar_curvilinear31");base=D['ring'];v=D['variables'];sv=D['symbols'];N=D['kernel'];C=D['matrix'];Z=D['frame'];weights=D['weights'];h=s.Symbol('h');reports=[]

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
    script+='ideal ORIG=reduce(J,G);for(int k=1;k<=ncols(ORIG);k++){if(ORIG[k]!=0){ERROR("Input reduction failed");}}print("PLANAR_CURV31_EXACT_REPLAY_PASS");quit;\n'
    result=replay(script,name,subdir='planar_curvilinear31_elimination',marker='PLANAR_CURV31_EXACT_REPLAY_PASS');result.update({'substitutions':{str(j):str(sym(co))for j,co in substitutions.items()},'unit':unit,'targets':list(map(str,actual_targets))});reports.append(result)

B,Cc,Dd,F,H=s.symbols('B C D F H');P=s.eye(4);P[1,0]=B;P[3,0]=Dd;P[3,1]=F;P[3,2]=H;QQ=s.kronecker_product(P,P);rows=Z.T.rref()[1];ZI=Z[list(rows),:].inv();L=s.Matrix(12,16,lambda a,b:ZI[a,rows.index(b)]if b in rows else 0);frame=(L*QQ*Z).applyfunc(s.expand);assert(QQ*Z-Z*frame).applyfunc(s.expand)==s.zeros(16,12);CP=frame*C*frame.T;new=s.Matrix([s.expand(CP[a,b])for a,b in D['free_pairs']]);assert(N*new-s.Matrix([CP[a,b]for a,b in combinations(range(12),2)])).applyfunc(s.expand)==s.zeros(66,1)

assert new[0]==sv[0]and new[1]==sv[1]+B*sv[0]
def elem(param,su):return new.subs({pp:0 for pp in(B,Cc,Dd,F,H)if pp!=param}).subs(su).applyfunc(s.expand)
assert elem(F,{sv[0]:1,sv[1]:0})[8]==sv[8]+2*F
assert elem(Dd,{sv[0]:1})[3]==sv[3]+Dd
assert elem(F,{sv[0]:0,sv[1]:1})[3]==sv[3]+F
assert elem(Dd,{sv[0]:0,sv[1]:1})[14]==sv[14]-Dd
for j in(0,1):assert any(D['weights'][j])
verify_chart('v0one',{0:1,1:0,3:0,8:0},unit=True)
verify_chart('v0zero_v1one',{0:0,1:1,3:0,14:0},unit=True)
verify_chart('v0v1zero',{0:0,1:0},[sv[11],sv[4]**2,(sv[8]-2*sv[12])**2])
assert C[6,:6]==s.Matrix([[0,0,0,sv[0],sv[1]-sv[11]-sv[4]/2,-sv[12]+sv[8]/2]])
result={'status':'PASS','scope':'Every scalar +/-iI,c0 algebra with planar curvilinear3+1 base excluded.','primitive_kernel_dimension':18,'distinct_nonzero_pfaffian_generators':len(D['generators']),'exact_cas_replays':reports,'growth_obstruction':'The last flag has KabSSzero;quotient k<a,b>/(b²) grows exponentially.','limitations':['Exact elimination depends on Singular4.4.1 replay,not expanded multipliers.','Other planarfinite,empty,andpositivebase geometries,independent audit,novelty search,andglobal classification remain open.']}
(ROOT/'certificates/scalar_quarter_planar_curvilinear31_excluded_certificate.json').write_text(json.dumps(result,indent=2)+'\n');print('PASS: every scalar-quarter planar curvilinear3+1 projection excluded')
