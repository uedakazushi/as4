import sys;sys.path.insert(0,'code')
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
print('ALL_NECESSARY_PASS',flush=True)
