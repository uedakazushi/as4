"""Complete the scalar-quarter,c0,curvilinear4 projection classification."""
import json
from pathlib import Path
from itertools import combinations,product
import sympy as s
from sympy.polys.matrices import DomainMatrix
from scalar_quarter_nonreduced_211_model import build_model
from scalar_quarter_nonreduced_211_cas import replay
ROOT=Path(__file__).resolve().parents[1]
D=build_model(True,"curvilinear4");base=D['ring'];v=D['variables'];sv=D['symbols'];N=D['kernel'];C=D['matrix'];Z=D['frame'];weights=D['weights'];h=s.Symbol('h');reports=[]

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
    script+='ideal ORIG=reduce(J,G);for(int k=1;k<=ncols(ORIG);k++){if(ORIG[k]!=0){ERROR("Input reduction failed");}}print("CURVILINEAR4_EXACT_REPLAY_PASS");quit;\n'
    result=replay(script,name,subdir='curvilinear4_elimination',marker='CURVILINEAR4_EXACT_REPLAY_PASS');result.update({'substitutions':{str(j):str(sym(co))for j,co in substitutions.items()},'unit':unit,'targets':list(map(str,actual_targets))});reports.append(result)

# Verify the full five-dimensional unipotent scheme-stabilizer action against all66 coordinates.
B,Cc,Dd,Q,F=s.symbols('B C D Q F');P=s.eye(4);P[1,0]=B;P[2,0]=Cc;P[3,0]=Dd;P[2,1]=Q;P[3,1]=F;P[3,2]=2*Q-B;QQ=s.kronecker_product(P,P);rows=Z.T.rref()[1];ZI=Z[list(rows),:].inv();left=s.Matrix(12,16,lambda a,b:ZI[a,rows.index(b)]if b in rows else 0);frame=(left*QQ*Z).applyfunc(s.expand);assert(QQ*Z-Z*frame).applyfunc(s.expand)==s.zeros(16,12);CP=frame*C*frame.T;new=s.Matrix([s.expand(CP[a,b])for a,b in D['free_pairs']]);assert(N*new-s.Matrix([CP[a,b]for a,b in combinations(range(12),2)])).applyfunc(s.expand)==s.zeros(66,1)
assert new[0]==sv[0]
assert s.expand(new[1]-sv[1]-2*(B-Q)*sv[0])==0
assert s.expand(new[2]-sv[2]+Q*sv[0])==0
# Each following elementary move preserves the previously imposed coordinates.
def elementary(param,subs):
 return new.subs({pp:0 for pp in(B,Cc,Dd,Q,F)if pp!=param}).subs(subs).applyfunc(s.expand)
first={sv[0]:1,sv[1]:0,sv[2]:0};ff=elementary(F,first)
assert ff[6]==sv[6]+2*F and ff[3]==sv[3]-F
cc=elementary(Cc,{**first,sv[6]:0});assert cc[3]==sv[3]+Cc and cc[6]==0
dd=elementary(Dd,{**first,sv[6]:0,sv[3]:0});assert dd[4]==sv[4]+Dd and all(dd[j]==0 for j in(1,2,3,6))
second={sv[0]:0,sv[1]:1};tt=s.symbols('tt');reduced=new.subs(second).subs(B,2*Q-tt).applyfunc(s.expand)
assert reduced[6]==sv[6]+tt and reduced[3]==sv[3]+2*tt*sv[2]+Q
ff=elementary(F,{**second,sv[3]:0,sv[6]:0});assert ff[4]==sv[4]+F
cc=elementary(Cc,{**second,sv[3]:0,sv[6]:0,sv[4]:0});assert cc[11]==sv[11]-Cc and all(cc[j]==0 for j in(0,3,4,6))
dd=elementary(Dd,{**second,sv[3]:0,sv[6]:0,sv[4]:0,sv[11]:0});assert dd[12]==sv[12]-Dd and all(dd[j]==0 for j in(0,3,4,6,11))
third={sv[0]:0,sv[1]:0,sv[2]:1};reduced=new.subs(third).subs(B,2*Q-tt).applyfunc(s.expand);assert reduced[3]==sv[3]+2*tt
ff=elementary(F,{**third,sv[3]:0});assert ff[11]==sv[11]-2*F and ff[3]==0
dd=elementary(Dd,{**third,sv[3]:0,sv[11]:0});assert dd[14]==sv[14]-Dd and dd[3]==dd[11]==0
for j in(0,1,2,3,5,6):assert any(D['weights'][j])
ell=sv[3]/2+sv[5]+sv[6];assert C[6,:6]==s.Matrix([[0,0,sv[0],-sv[0],sv[1]+sv[2],ell]])
for name,su in{
 'firstflag':{0:1,1:0,2:0,3:0,4:0,6:0},
 'secondflag':{0:0,1:1,3:0,6:0,4:0,11:0,12:0},
 'thirdflag':{0:0,1:0,2:1,3:0,11:0,14:0},
 'last_ellone':{0:0,1:0,2:0,5:1-sv[3]/2-sv[6]}}.items():verify_chart(name,su,unit=True)
result={'status':'PASS','scope':'All scalar +/-iI,c0,nondegenerate curvilinear length4 base candidates excluded.','primitive_cyclic_kernel_dimension':18,'distinct_nonzero_pfaffian_generators':len(D['generators']),'exact_cas_replays':reports,'normalizations':'Five unipotent parameters checked against the full66-coordinate primitive kernel;four exhaustive unit charts.','remaining_zero_flag':'v0=v1=v2=ell=0 makes KabSSzero;quotient k<a,b>/(b²) has exponential growth.','limitations':['Exact elimination depends on Singular4.4.1 replay,not expanded multiplier certificates.','Other two fat4 models,degenerate/empty/positivebase geometries,independent audit,novelty search,and global classification remain open.']}
(ROOT/'certificates/scalar_quarter_curvilinear4_excluded_certificate.json').write_text(json.dumps(result,indent=2)+'\n');print('PASS: every scalar-quarter nondegenerate curvilinear length4 projection excluded')
