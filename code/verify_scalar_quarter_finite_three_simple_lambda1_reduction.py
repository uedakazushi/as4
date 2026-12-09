"""Strict necessary reductions for U=<ab-d²,ac,bc,ad,bd,cd>;coverage still open."""
import json
from pathlib import Path
from itertools import combinations,product
import sympy as s
from sympy.polys.matrices import DomainMatrix
from scalar_quarter_finite_three_model import build_model
from scalar_quarter_nonreduced_211_cas import replay
ROOT=Path(__file__).resolve().parents[1];D=build_model(True);base=D['ring'];v=D['variables'];sv=D['symbols'];h=s.Symbol('h');reports=[]
def fmt(pol):
    if hasattr(pol,'ring'):return str(pol).replace('**','^')
    terms=[]
    for mon,co in s.Poly(pol,*sv,h,domain=s.QQ).terms():
        word='*'.join(str(var)+('^'+str(e)if e>1 else'')for var,e in zip((*sv,h),mon)if e)
        terms.append(str(co)+('*'+word if word else''))
    return '+'.join(terms).replace('+-','-')or'0'
def chart(name,su,targets):
    substitutions={j:base.from_expr(s.sympify(co))for j,co in su.items()}
    def sub(pp):
        for j,co in substitutions.items():pp=pp.compose(v[j],co)
        return pp
    equations={}
    for pp in D['generators']:
        qq=sub(pp)
        if qq:qq=qq.monic();equations[tuple(qq.terms())]=qq
    pf=sub(D['pfaffian']);variables=[str(a)for j,a in enumerate(sv)if j not in su]+['h']
    targets=[s.expand(s.sympify(pp).subs({sv[j]:co for j,co in su.items()},simultaneous=True))for pp in targets];targets=[pp for pp in targets if pp!=0]
    script='ring r=0,('+','.join(variables)+'),dp;\nideal J='+','.join(fmt(pp)for pp in equations.values())+',h*('+fmt(pf)+')-1;\nideal G=slimgb(J);if(reduce(poly(1),G)!=1){ERROR("Nonunit control");}\nideal T='+','.join(fmt(pp)for pp in targets)+';ideal RED=reduce(T,G);for(int j=1;j<=ncols(RED);j++){if(RED[j]!=0){ERROR("Target");}}ideal ORIG=reduce(J,G);for(int k=1;k<=ncols(ORIG);k++){if(ORIG[k]!=0){ERROR("Original");}}print("FINITE3_LAMBDA1_EXACT_PASS");quit;\n'
    report=replay(script,name,subdir='finite_three_simple_lambda1_elimination',marker='FINITE3_LAMBDA1_EXACT_PASS');report.update({'substitutions':{str(j):str(co)for j,co in su.items()},'targets':list(map(str,targets))});reports.append(report)
chart('global_targets',{},[sv[5]-2*sv[13],sv[6],sv[10],2*sv[0]+sv[12],2*sv[1]+sv[14]]+[sv[11]*sv[j]for j in(12,14,3,4,9)])
common={0:0,1:0,5:2*sv[13],6:0,10:0,11:0,12:0,14:0}
u,m,x,n,t=sv[2],sv[7],sv[8],sv[13],sv[4]
G=m*x-2*u*n-2*m*n-x*n-2*n*n
chart('core',common,[sv[4],sv[9],G,2*u*x*n*h-1,sv[3]*(x*x+4*n*n)])
chart('v11one',{0:0,1:0,3:0,4:0,5:2,6:0,9:0,10:0,11:1,12:0,13:1,14:0},[m*m+1,2*u-((m-1)*x-2*(m+1)),2*u*x*h-1])
chart('v14one',{0:0,1:-s.Rational(1,2),4:0,5:2*sv[13],6:0,10:0,11:0,12:0,14:1},[G,x*x+4*n*n,4*u*n*n*h+8*m*n*n*h+4*x*n*n*h+1,(2*u*m-2*u*n-4*m*n-2*x*n)*sv[9]-m])
y=u+2*m+x
chart('both_axes_one',{0:-s.Rational(1,2),1:-s.Rational(1,2),5:2*sv[13],6:0,10:0,11:0,12:1,14:1},[sv[9]-t,u*u+y*y+1,2*m-t*(2*u*(y-u)-1),2*n-2*t*u*u-2*t*u*y-t+u+y])
# Full a/b exchange preserves U and exchanges v12,v14; no axis is omitted.
Z=D['frame'];P=s.eye(4);P[0,0]=P[1,1]=0;P[0,1]=P[1,0]=1;rows=Z.T.rref()[1];T=Z[list(rows),:].inv()*(s.kronecker_product(P,P)*Z)[list(rows),:];assert(s.kronecker_product(P,P)*Z-Z*T)==s.zeros(16,12)
CC=T*D['matrix']*T.T;assert CC[D['free_pairs'][12]]==sv[14]and CC[D['free_pairs'][14]]==sv[12]
# Polynomial-family rank bounds give a closed upper bound at every specialization.
a,b,c=s.symbols('a b c');rank_reports=[]
for kind in('v11','core','v14'):
    for eps in(1,-1):
        if kind=='v11':
            mm=eps*s.I;vals={2:((mm-1)*a-2*(mm+1))/2,5:2,7:mm,8:a,11:b,13:1};params=(a,b)
        else:
            xx=2*eps*s.I;uu=(a*xx-2*a-xx-2)/2;vals={2:uu,3:b,5:2,7:a,8:xx,13:1};params=(a,b)
            if kind=='v14':vals.update({1:-s.Rational(1,2),9:s.cancel(a/(2*uu*a-2*uu-4*a-2*xx)),14:1})
        image=D['matrix'].subs({var:vals.get(j,0)for j,var in enumerate(sv)}).applyfunc(s.cancel)
        R=(Z*image[:,:6]).applyfunc(s.cancel);M=s.Matrix.hstack(s.kronecker_product(R,s.eye(4)),s.kronecker_product(s.eye(4),R));K=s.QQ_I.frac_field(*params);DM=DomainMatrix.from_Matrix(M).convert_to(K);ech,piv=DM.rref();assert len(piv)==43
        A=DM.extract(list(range(64)),list(piv));B=ech.extract(list(range(43)),list(range(48)));assert(DM-A*B).is_zero_matrix
        rank_reports.append({'kind':kind,'epsilon':eps,'rank_upper_bound':43,'dim_A3_lower_bound':21})
# All torus normalizations used above are surjective on the algebraically closed field.
for indices in ((11,13),(13,),(14,13),(12,14)):
    assert s.Matrix.hstack(*[s.Matrix(D['weights'][j])for j in indices]).rank()==len(indices)
U,Y,T=s.symbols('U Y T');mm=T*(2*U*(Y-U)-1)/2;xx=Y-U-2*mm;nn=T*U*U+T*U*Y+T/2-(U+Y)/2
values={0:-s.Rational(1,2),1:-s.Rational(1,2),2:U,4:T,5:2*nn,7:mm,8:xx,9:T,12:1,13:nn,14:1}
pol=s.expand(D['pfaffian'].as_expr().subs({var:values.get(j,0)for j,var in enumerate(sv)},simultaneous=True)-2*U*(U*U+1)*(2*T*U-1)**2)
assert s.groebner([U*U+Y*Y+1],Y,U,T).reduce(pol)[1]==0
certificate={'status':'PASS','scope':'Strict necessary lambda1 charts and six uniform growth exclusions;both-axes component and complete classification remain pending.','exact_replays':reports,'growth_bounds':rank_reports,'limitations':['No complete length-three or lambda1 classification asserted.','Independent audit pending.']}
(ROOT/'certificates/scalar_quarter_finite_three_simple_lambda1_reduction_certificate.json').write_text(json.dumps(certificate,indent=2)+'\n');print('PASS: five strict lambda1 reductions and six uniform cubic growth bounds;both-axes component pending')
