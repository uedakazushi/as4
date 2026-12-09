"""Complete the scalar-quarter,c0,fat4nonGorenstein projection classification."""
import json
from pathlib import Path
from itertools import combinations,product
import sympy as s
from sympy.polys.matrices import DomainMatrix
from scalar_quarter_nonreduced_211_model import build_model
from scalar_quarter_nonreduced_211_cas import replay
ROOT=Path(__file__).resolve().parents[1]
D=build_model(True,"fat4_edim2_nongor");base=D['ring'];v=D['variables'];sv=D['symbols'];N=D['kernel'];C=D['matrix'];Z=D['frame'];weights=D['weights'];h=s.Symbol('h');reports=[]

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
    script+='ideal ORIG=reduce(J,G);for(int k=1;k<=ncols(ORIG);k++){if(ORIG[k]!=0){ERROR("Input reduction failed");}}print("FAT4_NONGOR_EXACT_REPLAY_PASS");quit;\n'
    result=replay(script,name,subdir='fat4_edim2_nongor_elimination',marker='FAT4_NONGOR_EXACT_REPLAY_PASS');result.update({'substitutions':{str(j):str(sym(co))for j,co in substitutions.items()},'unit':unit,'targets':list(map(str,actual_targets))});reports.append(result)

B,Cc,Dd,E,J,G=s.symbols('B C D E J G');P=s.eye(4);P[1,0]=B;P[2,0]=Cc;P[3,0]=Dd;P[3,1]=J;P[1,2]=E;P[3,2]=G;QQ=s.kronecker_product(P,P);rows=Z.T.rref()[1];LI=Z[list(rows),:].inv();L=s.Matrix(12,16,lambda a,b:LI[a,rows.index(b)]if b in rows else 0);P12=(L*QQ*Z).applyfunc(s.expand);assert(QQ*Z-Z*P12).applyfunc(s.expand)==s.zeros(16,12);CP=(P12*C*P12.T).applyfunc(s.expand);new=s.Matrix([CP[a,b]for a,b in D['free_pairs']]);assert(N*new-s.Matrix([CP[a,b]for a,b in combinations(range(12),2)])).applyfunc(s.expand)==s.zeros(66,1)

assert new[6]==sv[6] and new[1]==sv[1]+E*sv[6]
def elem(param,su):return new.subs({pp:0 for pp in(B,Cc,Dd,E,J,G)if pp!=param}).subs(su).applyfunc(s.expand)
first={sv[6]:1,sv[1]:0}
assert elem(J,first)[12]==sv[12]-J
su={**first,sv[12]:0};assert elem(G,su)[11]==sv[11]-G
su[sv[11]]=0;assert elem(Cc,su)[8]==sv[8]+Cc
su[sv[8]]=0;assert elem(B,su)[7]==sv[7]+B
su[sv[7]]=0;assert elem(Dd,su)[9]==sv[9]+Dd
# The five normalizing moves for the v6zero,v1nonzero flag.
second={sv[6]:0,sv[1]:1};assert elem(E,second)[0]==sv[0]-2*E
second[sv[0]]=0;assert elem(J,second)[10]==sv[10]-J
second[sv[10]]=0;assert elem(Cc,second)[3]==sv[3]+Cc
second[sv[3]]=0;assert elem(B,second)[2]==sv[2]+B
second[sv[2]]=0;assert elem(Dd,second)[4]==sv[4]+Dd
rho=-sv[10]+sv[11]-sv[8]/2
assert C[6,:6]==s.Matrix([[0,0,0,-sv[1],0,rho]]) and C[7,:6]==s.Matrix([[0,0,0,-sv[6],0,sv[12]]])
assert s.expand((-new[10]+new[11]-new[8]/2).subs({sv[1]:0,sv[6]:0,J:0})-rho-E*sv[12])==0
for inds in([6],[1],[1,14]):assert s.Matrix.hstack(*[s.Matrix(D['weights'][j])for j in inds]).rank()==len(inds)
verify_chart('v6one',{6:1,1:0,12:0,11:0,8:0,7:0,9:0},unit=True)
basechart={6:0,1:1,0:0,10:0,3:0,2:0,4:0};targets=[sv[j]for j in(12,8,13,17,16,11,7)]+[2*sv[9]-sv[14],sv[14]**2*h+2];verify_chart('v6zero_v1one',basechart,targets)
# After v14 is normalized to1,the residual shear kills v5 without changing any earlier conditions.
A,beta=s.symbols('A beta');values={1:1,5:A,9:s.Rational(1,2),14:1,15:beta};coords=s.Matrix([values.get(j,0)for j in range(18)]);image=new.subs(dict(zip(sv,coords)),simultaneous=True).subs({B:0,E:0,J:0,Cc:2*A,Dd:A*A,G:A}).applyfunc(s.expand);target=coords.copy();target[5]=0;target[15]=beta+3*A/2;assert image==target
values.pop(5);CC=C.subs({var:values.get(j,0)for j,var in enumerate(sv)});assert CC[:6,:6].det()==s.Rational(1,4) and(CC[6:,6:]-CC[6:,:6]*CC[:6,:6].inv()*CC[:6,6:]).applyfunc(s.expand)==s.zeros(6);R=(Z*CC[:,:6]*CC[:6,:6].inv()).applyfunc(s.expand);field=s.QQ_I.frac_field(beta);matrix=[]
for side in(0,1):
 for j in range(6):
  for aa in range(4):
   row=[field.zero]*64
   for bb,cc in product(range(4),repeat=2):
    co=R[4*bb+cc,j]
    if co:
     word=(aa,bb,cc)if side==0 else(bb,cc,aa);row[16*word[0]+4*word[1]+word[2]]=field.from_sympy(co)
   matrix.append(row)
DM=DomainMatrix(matrix,(48,64),field);ech,piv=DM.rref();assert len(piv)==42;BB=ech.extract(list(range(42)),list(range(64)));AA=DM.extract(list(range(48)),list(piv));assert(DM-AA*BB).is_zero_matrix
result={'status':'PASS','scope':'Every scalar +/-iI,c0,nondegenerate nonGorenstein embeddingdimension2 length4 base candidate excluded.','primitive_kernel_dimension':18,'distinct_nonzero_pfaffian_generators':len(D['generators']),'exact_cas_replays':reports,'last_family':{'canonical_coordinates':{str(j):str(co)for j,co in values.items()},'exact_function_field_cubic_rank':42,'uniform_degree3_dimension_lower_bound':22,'coefficient_field':'QQ(i)(beta)'},'zero_flag':'v1=v6=0:if v12zero,KacSSzero;otherwise shearE killsKabSSrho.Both give exponential squarequotients.','limitations':['Exact elimination depends on Singular4.4.1 replay,not expanded multipliers.','Gorenstein fat4,degenerate/empty/positivebase geometries,independent audit,novelty search,and global classification remain open.']}
(ROOT/'certificates/scalar_quarter_fat4_nongor_excluded_certificate.json').write_text(json.dumps(result,indent=2)+'\n');print('PASS: every scalar-quarter nondegenerate nonGorenstein fat4 projection excluded')
