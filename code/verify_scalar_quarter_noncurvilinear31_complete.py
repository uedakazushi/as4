"""Complete the scalar-quarter,c0,noncurvilinear3+1 base projection."""
import json
from pathlib import Path
from itertools import combinations,product
import sympy as s
from sympy.polys.matrices import DomainMatrix
from scalar_quarter_nonreduced_211_model import build_model
from scalar_quarter_nonreduced_211_cas import replay
ROOT=Path(__file__).resolve().parents[1];D=build_model(True,'noncurvilinear31');base=D['ring'];v=D['variables'];sv=D['symbols'];N=D['kernel'];C=D['matrix'];Z=D['frame'];h=s.Symbol('h');reports=[]
def fmt(co):
 if hasattr(co,'ring'):return str(co).replace('**','^')
 terms=[]
 for mon,cc in s.Poly(co,*sv,h,domain=s.QQ).terms():
  word='*'.join(str(var)+('^'+str(e)if e>1 else'')for var,e in zip((*sv,h),mon)if e);terms.append(str(cc)+('*'+word if word else''))
 return '+'.join(terms).replace('+-','-')or'0'
def chart(name,su,targets):
 conv={j:base.from_expr(s.sympify(co))for j,co in su.items()}
 def sub(pol):
  for j,co in conv.items():pol=pol.compose(v[j],co)
  return pol
 equations={}
 for pol in D['generators']:
  pp=sub(pol)
  if pp:pp=pp.monic();equations[tuple(pp.terms())]=pp
 pf=sub(D['pfaffian']);variables=[str(x)for j,x in enumerate(v)if j not in su]+['h'];ss={sv[j]:s.sympify(co)for j,co in su.items()};targets=[s.expand(co.subs(ss,simultaneous=True))for co in targets];targets=[co for co in targets if co!=0]
 script='ring r=0,('+','.join(variables)+'),dp;\nideal J='+','.join(fmt(pp)for pp in equations.values())+',h*('+fmt(pf)+')-1;\nideal G=slimgb(J);if(size(G)<=1){ERROR("Nonunit control expected");}if(reduce(poly(1),G)!=1){ERROR("Negative membership control failed");}\nideal T='+','.join(fmt(co)for co in targets)+';ideal RED=reduce(T,G);for(int j=1;j<=ncols(RED);j++){if(RED[j]!=0){ERROR("Necessary target failed");}}\nideal ORIG=reduce(J,G);for(int k=1;k<=ncols(ORIG);k++){if(ORIG[k]!=0){ERROR("Input reduction failed");}}print("NONCURVILINEAR31_EXACT_REPLAY_PASS");quit;\n'
 result=replay(script,name,subdir='noncurvilinear31_elimination',marker='NONCURVILINEAR31_EXACT_REPLAY_PASS');result.update({'substitutions':{str(j):str(co)for j,co in su.items()},'targets':list(map(str,targets))});reports.append(result)
# Full GL2 action on the two binary quadratic forms,including its determinant twist.
rows=Z.T.rref()[1];LI=Z[list(rows),:].inv();left=s.Matrix(12,16,lambda a,b:LI[a,rows.index(b)]if b in rows else 0);a,b,c,d=s.symbols('a b c d');M=s.Matrix([[a,b],[c,d]]);P=s.diag(1,M,1);Q=s.kronecker_product(P,P);P12=(left*Q*Z).applyfunc(s.expand);assert(Q*Z-Z*P12).applyfunc(s.expand)==s.zeros(16,12);CP=(P12*C*P12.T).applyfunc(s.expand);pairs=list(combinations(range(12),2));new=s.Matrix([CP[i,j]for i,j in D['free_pairs']]);assert(N*new-s.Matrix([CP[i,j]for i,j in pairs])).applyfunc(s.expand)==s.zeros(66,1)
F=s.Matrix([[sv[0],sv[1]],[sv[1],sv[6]]]);QF=s.Matrix([[sv[2],sv[7]/2],[sv[7]/2,sv[11]]]);Fn=s.Matrix([[new[0],new[1]],[new[1],new[6]]]);Qn=s.Matrix([[new[2],new[7]/2],[new[7]/2,new[11]]]);assert(Fn-M.det()*M*F*M.T).applyfunc(s.expand)==s.zeros(2);assert(Qn-M*QF*M.T).applyfunc(s.expand)==s.zeros(2);assert s.expand(new[16]-M.det()*sv[16])==0
lam,mu=s.symbols('lam mu');P=s.eye(4);P[1,0]=lam;P[2,0]=mu;Q=s.kronecker_product(P,P);P12=(left*Q*Z).applyfunc(s.expand);assert(Q*Z-Z*P12).applyfunc(s.expand)==s.zeros(16,12);CP=P12*C*P12.T;new=s.Matrix([s.expand(CP[i,j])for i,j in D['free_pairs']]);assert new[3]==sv[3]+lam*sv[2]and new[4]==sv[4]+mu*sv[2]and new[8]==sv[8]+lam*sv[7]and new[9]==sv[9]+mu*sv[7]and new[16]==sv[16]
assert C[7,:6]==s.Matrix([[0,0,0,0,sv[16]-sv[7]/2,-sv[11]]])
disc=sv[7]**2-4*sv[2]*sv[11]
chart('binary_rank1',{0:1,1:0,6:0},[sv[16],disc])
chart('binary_rank2',{0:0,1:1,6:0},[sv[16],disc])
assert D['pfaffian'].as_expr().subs({sv[j]:0 for j in(0,1,6,2,7,11)})==0
rank1={0:0,1:0,6:0,2:1,7:0,11:0,3:0,4:0};chart('zero_rank1_base',rank1,[2*sv[12]**2*h+1])
for inds in([2,12,16],[7,4,12],[7,4,12,17]):assert s.Matrix.hstack(*[s.Matrix(D['weights'][j])for j in inds]).rank()==len(inds)
good={2:1,5:2,8:-2,9:-2,10:1,12:1,16:1};chart('zero_rank1_normalized',{**rank1,12:1,16:1},[(sv[j]-good.get(j,0))**4 for j in range(18)])
rank2={0:0,1:0,6:0,2:0,7:1,11:0,8:0,9:0};m=sv[16];badpoints=[]
chart('zero_rank2_base',rank2,[sv[3],sv[13],sv[4]*sv[12]*h+1])
for cc in(0,1):
 expected={4:1,5:-m,7:1,10:-m-s.Rational(1,2),12:1,16:m,17:cc};chart('zero_rank2_normalized_C'+str(cc),{**rank2,4:1,12:1,17:cc},[(sv[j]-expected.get(j,0))**4 for j in range(18)]+[(4*m*m+1)**4])
 for sign in(1,-1):
  values={j:s.sympify(co).subs(m,sign*s.I/2)for j,co in expected.items()};CC=C.subs({var:values.get(j,0)for j,var in enumerate(sv)});assert CC[:6,:6].det()!=0 and(CC[6:,6:]-CC[6:,:6]*CC[:6,:6].inv()*CC[:6,6:]).applyfunc(s.simplify)==s.zeros(6);R=(Z*CC[:,:6]*CC[:6,:6].inv()).applyfunc(s.simplify).applyfunc(s.expand);K=s.QQ_I;matrix=[]
  for side in(0,1):
   for j in range(6):
    for aa in range(4):
     row=[K.zero]*64
     for bb,dd in product(range(4),repeat=2):
      co=R[4*bb+dd,j]
      if co:
       word=(aa,bb,dd)if side==0 else(bb,dd,aa);row[16*word[0]+4*word[1]+word[2]]=K.from_sympy(co)
     matrix.append(row)
  rank=DomainMatrix(matrix,(48,64),K).rank();assert rank==42;badpoints.append({'v16':str(sign*s.I/2),'v17':cc,'exact_cubic_relation_rank':rank,'degree3_dimension':22})
print('FOUR_CANONICAL_NONCURV31_CUBIC_OBSTRUCTIONS_PASS',flush=True)
result={'status':'PASS','scope':'Scalar +/-iI,c0,nondegenerate noncurvilinear3+1 base;exactly one isomorphism class per sign,represented by the stated Jordan3D normal Ore extension.','primitive_cyclic_kernel_dimension':18,'principal_8_pfaffians':495,'distinct_nonzero_pfaffian_generators':len(D['generators']),'exact_cas_replays':reports,'bad_canonical_points':badpoints,'canonical_regular_coordinates':{str(j):str(co)for j,co in good.items()},'graded_automorphism_group':'Gm^2 x Ga','coverage_method':'GL2 binary quadratic-form ranks;two Ga shears;independent torus characters;rank1 square quotient obstruction;four exact degree3 obstructions.','limitations':['Exact elimination explicitly depends on Singular4.4.1 replay,not expanded multipliers.','Other4finitefatmodels,degenerate/empty/positivebase geometries,independent audit,novelty search,and global classification remain open.']}
(ROOT/'certificates/scalar_quarter_noncurvilinear31_complete_certificate.json').write_text(json.dumps(result,indent=2)+'\n');print('PASS: complete noncurvilinear3+1 scalar-quarter projection classification')
