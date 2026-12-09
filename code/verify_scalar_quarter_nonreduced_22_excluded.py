"""Exclude all scalar-quarter,c0,nondegenerate two-double-point projections."""
import json
from pathlib import Path
from itertools import combinations,product
import sympy as s
from sympy.polys.matrices import DomainMatrix
from scalar_quarter_nonreduced_211_model import build_model
from scalar_quarter_nonreduced_211_cas import replay
ROOT=Path(__file__).resolve().parents[1];D=build_model(True,'curvilinear22');base=D['ring'];v=D['variables'];sv=D['symbols'];N=D['kernel'];C=D['matrix'];Z=D['frame'];h=s.Symbol('h');reports=[]

def fmt(co):
    if hasattr(co,'ring'):return str(co).replace('**','^')
    terms=[]
    for mon,coefficient in s.Poly(co,*sv,h,domain=s.QQ).terms():
        word='*'.join(str(var)+('^'+str(e)if e>1 else'')for var,e in zip((*sv,h),mon)if e);terms.append(str(coefficient)+('*'+word if word else''))
    return '+'.join(terms).replace('+-','-')or'0'

def chart(name,substitutions,targets):
    su={j:base.from_expr(s.sympify(co))for j,co in substitutions.items()}
    def sub(pol):
        for j,co in su.items():pol=pol.compose(v[j],co)
        return pol
    equations={}
    for pol in D['generators']:
        pp=sub(pol)
        if pp:pp=pp.monic();equations[tuple(pp.terms())]=pp
    pf=sub(D['pfaffian']);variables=[str(x)for j,x in enumerate(v)if j not in su]+['h'];su_sym={sv[j]:s.sympify(co)for j,co in substitutions.items()};targets=[s.expand(co.subs(su_sym,simultaneous=True))for co in targets];targets=[co for co in targets if co!=0]
    script='ring r=0,('+','.join(variables)+'),dp;\nideal J='+','.join(fmt(pp)for pp in equations.values())+',h*('+fmt(pf)+')-1;\nideal G=slimgb(J);if(size(G)<=1){ERROR("Nonunit control expected");}if(reduce(poly(1),G)!=1){ERROR("Negative membership control failed");}\nideal T='+','.join(fmt(co)for co in targets)+';ideal RED=reduce(T,G);for(int j=1;j<=ncols(RED);j++){if(RED[j]!=0){ERROR("Necessary target failed");}}\nideal ORIG=reduce(J,G);for(int k=1;k<=ncols(ORIG);k++){if(ORIG[k]!=0){ERROR("Input reduction failed");}}print("NONREDUCED_22_EXACT_REPLAY_PASS");quit;\n'
    report=replay(script,name,subdir='nonreduced_22_elimination',marker='NONREDUCED_22_EXACT_REPLAY_PASS');report.update({'substitutions':{str(j):str(co)for j,co in substitutions.items()},'targets':list(map(str,targets))});reports.append(report)

# The two independent shears preserve the entire primitive kernel and projection.
rows=Z.T.rref()[1];LI=Z[list(rows),:].inv();left=s.Matrix(12,16,lambda a,b:LI[a,rows.index(b)]if b in rows else 0);lam,mu=s.symbols('lam mu');P=s.eye(4);P[1,0]=lam;P[3,2]=mu;Q=s.kronecker_product(P,P);P12=(left*Q*Z).applyfunc(s.expand);assert Q*Z==Z*P12;CP=(P12*C*P12.T).applyfunc(s.expand);pairs=list(combinations(range(12),2));new=s.Matrix([CP[a,b]for a,b in D['free_pairs']]);assert(N*new-s.Matrix([CP[a,b]for a,b in pairs])).applyfunc(s.expand)==s.zeros(66,1);assert new[1]==sv[1]and new[6]==sv[6]and new[2]==sv[2]+mu*sv[1]and new[3]==sv[3]+lam*sv[1]
P=s.Matrix([[0,0,1,0],[0,0,0,1],[1,0,0,0],[0,1,0,0]]);Q=s.kronecker_product(P,P);P12=(left*Q*Z).applyfunc(s.expand);assert Q*Z==Z*P12;CP=P12*C*P12.T;new=s.Matrix([s.expand(CP[a,b])for a,b in D['free_pairs']]);assert new[1]==sv[6]and new[6]==sv[1]
A,B,T=s.symbols('A B T');expected={0:sv[0],1:1,4:sv[4],6:-sv[15]**2/2,9:sv[4]*sv[15]**2/2-sv[0]*sv[15],15:sv[15]}
chart('v1one',{1:1,2:0,3:0},[(sv[j]-expected.get(j,0))**4 for j in range(18)])
values={0:A,1:1,4:B,6:-T*T/2,9:B*T*T/2-A*T,15:T};CC=C.subs({var:values.get(j,0)for j,var in enumerate(sv)});pf=T*T*(A-B*T);assert s.factor(CC[:6,:6].det())==pf**2;assert(CC[6:,6:]-CC[6:,:6]*CC[:6,:6].inv()*CC[:6,6:]).applyfunc(s.cancel)==s.zeros(6);R=(Z*CC[:,:6]*CC[:6,:6].inv()).applyfunc(s.cancel);field=s.QQ_I.frac_field(A,B,T);matrix=[]
for side in(0,1):
    for j in range(6):
        for a in range(4):
            row=[field.zero]*64
            for b,c in product(range(4),repeat=2):
                co=R[4*b+c,j]
                if co:
                    word=(a,b,c)if side==0 else(b,c,a);row[16*word[0]+4*word[1]+word[2]]=field.from_sympy(co)
            matrix.append(row)
DM=DomainMatrix(matrix,(48,64),field);echelon,cols=DM.rref();assert len(cols)==42;BB=echelon.extract(list(range(42)),list(range(64)));AA=DM.extract(list(range(48)),list(cols));assert(DM-AA*BB).is_zero_matrix;print('CURV22_UNIFORM_CUBIC_DIMENSION_AT_LEAST22_PASS',flush=True)
# If these rows vanish, the indicated two-generator quotient has just one square relation.
assert C[6,:6]==s.Matrix([[0,-sv[10],0,0,-sv[1],-sv[2]]]);assert C[11,:6]==s.Matrix([[-sv[5],0,0,-sv[6],0,-sv[8]]])
chart('v2one',{1:0,6:0,2:1},[sv[5],sv[8]])
chart('v2zero_v10one',{1:0,6:0,2:0,10:1},[sv[5],sv[8]])
result={'status':'PASS','scope':'All scalar +/-iI,c0 AS-regular candidates with nondegenerate finite base scheme2+2 are excluded.','primitive_cyclic_kernel_dimension':18,'principal_8_pfaffians':495,'distinct_nonzero_pfaffian_generators':len(D['generators']),'exact_cas_replays':reports,'v1_nonzero_uniform_cubic_obstruction':{'necessary_family':{str(j):str(co)for j,co in values.items()},'Pfaffian':str(pf),'function_field':'QQ(i)(A,B,T)','actual_relation_matrix_factorization':'M=A0*B0 exactly,withB0 ofsize42x64','uniform_cubic_dimension_lower_bound':22,'required_cubic_dimension':20,'specialization_reason':'All43-minors vanish identically as rational functions;clearing only original relation denominators extends the rank upper bound to every point wherePfaffian is nonzero.'},'remaining_obstruction':'EitherK_ab rowvanishes,giving quotientk<a,b>/(b^2),or one ofthetwoexactcharts forcesK_cd rowzero,givingquotientk<c,d>/(d^2).Bothgrowexponentially.','limitations':['Exact elimination depends explicitly on Singular4.4.1 replay,not an expanded multiplier certificate.','Other base geometries,independent audit,novelty search,and global classification remain open.']}
(ROOT/'certificates/scalar_quarter_nonreduced_22_excluded_certificate.json').write_text(json.dumps(result,indent=2)+'\n');print('PASS: full nonreduced2+2 scalar-quarter projection excluded')
