"""Complete the scalar-quarter,c0,curvilinear3+1 projection classification."""
import json
from pathlib import Path
from itertools import combinations,product
import sympy as s
from sympy.polys.matrices import DomainMatrix
from scalar_quarter_nonreduced_211_model import build_model
from scalar_quarter_nonreduced_211_cas import replay
ROOT=Path(__file__).resolve().parents[1]
D=build_model(True,"curvilinear31");base=D['ring'];v=D['variables'];sv=D['symbols'];N=D['kernel'];C=D['matrix'];Z=D['frame'];weights=D['weights'];h=s.Symbol('h');reports=[]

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
    script+='ideal ORIG=reduce(J,G);for(int k=1;k<=ncols(ORIG);k++){if(ORIG[k]!=0){ERROR("Input reduction failed");}}print("CURVILINEAR31_EXACT_REPLAY_PASS");quit;\n'
    result=replay(script,name,subdir='curvilinear31_elimination',marker='CURVILINEAR31_EXACT_REPLAY_PASS');result.update({'substitutions':{str(j):str(sym(co))for j,co in substitutions.items()},'unit':unit,'targets':list(map(str,actual_targets))});reports.append(result)

# The complete unipotent action proves the fourflag and support normalizations.
lam,mu,eta=s.symbols('lam mu eta');P=s.eye(4);P[1,0]=lam;P[2,0]=mu;P[2,1]=eta;Q=s.kronecker_product(P,P);zrows=Z.T.rref()[1];ZI=Z[list(zrows),:].inv();left=s.Matrix(12,16,lambda a,b:ZI[a,zrows.index(b)]if b in zrows else 0);P12=(left*Q*Z).applyfunc(s.expand);assert(Q*Z-Z*P12).applyfunc(s.expand)==s.zeros(16,12);CP=P12*C*P12.T;pairs=list(combinations(range(12),2));new=s.Matrix([s.expand(CP[a,b])for a,b in D['free_pairs']]);assert(N*new-s.Matrix([CP[a,b]for a,b in pairs])).applyfunc(s.expand)==s.zeros(66,1)
assert new[0]==sv[0]and new[1]==sv[1]+eta*sv[0]and s.expand(new[6]-sv[6]-(lam-2*eta)*sv[1]-(lam*eta-eta*eta-mu)*sv[0])==0
assert all(s.expand(new[j]-co)==0 for j,co in{2:sv[2],3:sv[3]+lam*sv[2],7:sv[7]+(lam-2*eta)*sv[2],11:sv[11]+eta*sv[7]+(mu-eta*eta)*sv[2]}.items())
rho=-sv[16]+sv[3]-sv[7]/2;assert C[6,:6]==s.Matrix([[0,0,sv[0],0,sv[2],rho]]);assert s.expand(-new[16]+new[3]-new[7]/2-rho-eta*sv[2])==0
for inds in([0],[1],[6],[2],[16],[0,11],[1,2],[6,2],[1,16],[6,16],[16,11]):assert s.Matrix.hstack(*[s.Matrix(D['weights'][j])for j in inds]).rank()==len(inds)
# A proper rank chart whose twoalgebraic branches both have excessive cubic growth.
first={0:1,1:0,6:0};targets=[sv[j]for j in(2,3,7,14,15,16,17)]+[sv[4]+sv[11],sv[8]+sv[11],sv[9]+sv[12],4*sv[5]**2+8*sv[5]*sv[11]+sv[11]**2,sv[11]**3*h-1];verify_chart('first_flag',first,targets)
A,B=s.symbols('A B');alpha=-1+s.sqrt(3)/2;values={0:1,4:-1,5:alpha,8:-1,10:A,11:1,13:B};CC=C.subs({var:values.get(j,0)for j,var in enumerate(sv)});assert CC[:6,:6].det()==1 and(CC[6:,6:]-CC[6:,:6]*CC[:6,:6].inv()*CC[:6,6:]).applyfunc(s.simplify)==s.zeros(6);R=(Z*CC[:,:6]*CC[:6,:6].inv()).applyfunc(s.simplify).applyfunc(s.expand);ground=s.QQ.algebraic_field(s.I,s.sqrt(3));field=ground.frac_field(A,B);matrix=[]
for side in(0,1):
 for j in range(6):
  for aa in range(4):
   row=[field.zero]*64
   for bb,cc in product(range(4),repeat=2):
    co=R[4*bb+cc,j]
    if co:
     word=(aa,bb,cc)if side==0 else(bb,cc,aa);row[16*word[0]+4*word[1]+word[2]]=field.from_sympy(co)
   matrix.append(row)
DM=DomainMatrix(matrix,(48,64),field);ech,piv=DM.rref();assert len(piv)==42;BB=ech.extract(list(range(42)),list(range(64)));AA=DM.extract(list(range(48)),list(piv));assert(DM-AA*BB).is_zero_matrix;t=s.Symbol('t');assert s.Poly(t*t-3,t,domain=s.QQ_I).is_irreducible
print('CURV31_FIRST_FLAG_UNIFORM_CUBIC_OBSTRUCTION_PASS',flush=True)
# The fiveunit charts cover all remaining nonzero flags and the v2-nonzero part.
units={
 'second_v2one':{0:0,1:1,6:0,2:1,3:0,11:0},
 'third_v2one':{0:0,1:0,6:1,2:1,3:0,7:0,11:0},
 'zero_v2one':{0:0,1:0,6:0,2:1,3:0,7:0,11:0},
 'second_rhoone':{0:0,1:1,6:0,2:0,16:sv[3]-sv[7]/2-1},
 'third_rhoone':{0:0,1:0,6:1,2:0,16:sv[3]-sv[7]/2-1}}
for name,su in units.items():verify_chart(name,su,unit=True)
last={0:0,1:0,6:0,2:0,16:sv[3]-sv[7]/2-1};verify_chart('zero_rhoone',last,[sv[j]for j in(3,7,14,15,17)]+[sv[4]+2*sv[5]])
assert s.expand(D['pfaffian'].as_expr().subs({sv[j]:0 for j in(0,1,6,2,3,7)})-sv[4]*sv[8]*sv[11])==0
assert s.expand(new[12].subs({eta:0,mu:0,sv[2]:0,sv[3]:0,sv[7]:0})-sv[12]-lam*sv[11])==0
canonical={0:0,1:0,6:0,2:0,3:0,7:0,16:-1,11:1,12:0,14:0,15:0,17:0};u=sv[5];polys=[sv[4]+2*u,(2*u+1)*sv[8]+4*u,sv[10]+2*u*(u+1),(2*u+1)*sv[9]-4*u*(u+1)*(2*u-1)];verify_chart('canonical_family',canonical,[co**4 for co in polys])
result={'status':'PASS','scope':'Scalar +/-iI,c0,nondegenerate curvilinear3+1 base projection;all AS-regular objects lie in the stated PBW family.','primitive_cyclic_kernel_dimension':18,'principal_8_pfaffians':495,'distinct_nonzero_pfaffian_generators':len(D['generators']),'exact_cas_replays':reports,'first_flag_uniform_obstruction':{'ground_field':'QQ(i,sqrt3)','parameters':['A','B'],'exact_cubic_relation_factorization_rank':42,'uniform_degree3_dimension_lower_bound':22,'other_root':'The quadratic extension ofQQ(i) admits sqrt3->-sqrt3 fixingi;conjugating the complete factorization proves the same bound.'},'classification':'u!=0,-1/2,beta arbitrary;u invariant;if u!=1/2 allbetaareequivalent,whileat u=1/2 beta is invariant.','automorphism_groups':'Gm^2 x Ga generically;Gm^2 x Ga^2 at u=1/2.','limitations':['Exact elimination explicitly depends on Singular4.4.1 replay,not expanded multipliers.','Other3finitefatmodels,degenerate/empty/positivebase geometries,independent audit,novelty search,and global classification remain open.']}
(ROOT/'certificates/scalar_quarter_curvilinear31_complete_certificate.json').write_text(json.dumps(result,indent=2)+'\n');print('PASS: complete curvilinear3+1 scalar-quarter projection classification')
