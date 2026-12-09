"""Exclude all three full-six matching diagonals, including every boundary."""
import json,sympy as s
from pathlib import Path
from itertools import combinations
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_six_matching_diagonals_excluded'
src=json.loads((ROOT/'certificates/scalar_quarter_four_point_projection_kernels_certificate.json').read_text());assert src['status']=='PASS';pairs=list(combinations(range(12),2));N=s.Matrix(src['squarefree_full_cyclic_kernel']).T;cc=s.symbols('c:18');B=s.zeros(12)
for val,(i,j)in zip(N*s.Matrix(cc),pairs):B[i,j]=val;B[j,i]=-val
spairs=list(combinations(range(1,6),2));SS=s.Matrix([B[i,j]for i,j in spairs]).jacobian(cc);piv=list(SS.rref()[1]);free=[j for j in range(18)if j not in piv];assert len(piv)==10 and len(free)==8
z=s.symbols('z:10');vv=s.symbols('v:8');CV=s.zeros(18,1);sol=SS[:,piv].inv()*(s.Matrix(z)-SS[:,free]*s.Matrix(vv))
for i,j in enumerate(piv):CV[j]=sol[i]
for i,j in enumerate(free):CV[j]=vv[i]
B0=B.subs(dict(zip(cc,CV)),simultaneous=True);y=s.symbols('y');h=[1,1,1,1,1,y]+[0]*6;eq=s.Matrix(list(s.Matrix([h])*B0));L=eq.jacobian(vv);rows=list(L.subs(y,1).T.rref()[1]);assert len(rows)==8;Q=L[rows,:];det=s.factor(Q.det());rhs=-eq.subs(dict.fromkeys(vv,0));values=(Q.inv()*rhs[rows,:]).applyfunc(s.cancel);B1=B0.subs(dict(zip(vv,values)),simultaneous=True).applyfunc(s.cancel);cons=s.Matrix(list(s.Matrix([h])*B1)).applyfunc(s.cancel);print('8minor',det,flush=True)
lin=s.Matrix([z[4]+z[1]+z[2]+z[5]+y*z[3]-y*z[9],z[6]+z[9],z[8]+z[3]]);coef=cons.jacobian([z[4],z[6],z[8]]);assert(cons-coef*lin).applyfunc(s.cancel)==s.zeros(12,1);rows3=list(coef.subs(y,2).T.rref()[1]);det3=s.factor(coef[rows3,:].det());print('3minor',det3,flush=True)
sub={z[4]:-z[1]-z[2]-z[5]-y*z[3]+y*z[9],z[6]:-z[9],z[8]:-z[3]};B12=B1.subs(sub,simultaneous=True).applyfunc(s.cancel);B11=B12[1:,1:];E=s.Matrix.vstack(s.Matrix([[-1,-1,-1,-1,-y]]),s.eye(5));T=s.diag(E,s.eye(6));assert(B12-T*B11*T.T).applyfunc(s.cancel)==s.zeros(12);D=s.diag(*([1]*5+[-s.I]*6));C=(4*(y-1)*D*B11*D).applyfunc(s.cancel);assert all(s.denom(v)==1 for v in C)
from functools import lru_cache
from sympy.polys.rings import ring
from sympy.polys.matrices import DomainMatrix
from itertools import permutations
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
assert det==-2048*y**2 and det3==-s.I*(y-1)**3/y
vs=[z[j]for j in [0,1,2,3,5,7,9]];a,b,c,d=Y;Z=s.Matrix.hstack(*map(tensor_quad,[a*c-a*b,a*d-a*b,b*c-a*b,b*d-a*b,c*d-y*a*b]),*K);assert cyclic(s.Matrix(list(Z*B11*Z.T)),s.I).applyfunc(s.cancel)==s.zeros(256,1)
rr,*_=ring([y]+vs,s.QQ);CC=[[rr.from_expr(v)for v in row]for row in C.tolist()]
@lru_cache(None)
def pf(ix):
 if not ix:return rr.one
 return sum(((-1)**j*CC[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),rr.zero)
indices=[ix for ix in combinations(range(11),8)if pf(ix)];assert len(indices)==165;rad=[(-1)**j*pf(tuple(k for k in range(5)if k!=j))for j in range(5)];rawH=[sum((rad[j]*CC[j][5+k]for j in range(5)),rr.zero)for k in range(6)]
proof=json.loads((ROOT/'research_inputs'/f'{SLUG}_witness.json').read_text());assert proof['variables']==list(map(str,vs))and proof['pf_indices']==[list(ix)for ix in indices];pp=[rr.from_expr(s.sympify(p))for p in proof['pfaffians']];H=[rr.from_expr(s.sympify(p))for p in proof['H']]
for actual,p,div in zip([pf(ix)for ix in indices],pp,proof['pf_divisors']):assert actual==p*rr.from_expr(s.sympify(div))
for actual,p,div in zip(rawH,H,proof['H_divisors']):assert actual==p*rr.from_expr(s.sympify(div))
for div in proof['pf_divisors']+proof['H_divisors']:
 assert s.sympify(div)!=0 and all(s.Poly(f,y).monic().as_expr()in[y,y-1]for f,e in s.factor_list(s.sympify(div))[1])
W=proof['witness'];assert len(W)==165 and all(len(row)==2 for row in W);assert proof['powers']==[2,2]
for k in range(2):
 mult=s.sympify(proof['multipliers'][k]);assert s.expand(mult-y*(y-2)*(3*y-4)/3)==0;assert sum((p*rr.from_expr(s.sympify(row[k]))for p,row in zip(pp,W)),rr.zero)==rr.from_expr(mult)*H[k]**2
print('TWO_GENERIC_DIAGONAL_POLYNOMIAL_IDENTITIES_PASS',flush=True)
def at(poly,value):return poly.compose({rr.gens[0]:rr.from_expr(value)})
for name,value in [('fourthirds',s.Rational(4,3)),('two',s.S(2))]:
 data=proof['boundary_'+name];WW=data['witness'];targets=[at(H[0],value)**2]
 if name=='fourthirds':targets.append(at(H[1],value)**2)
 else:
  assert data['linear_powers']==[2,1,2,2];targets += [rr.from_expr(s.sympify(f))*at(H[1],value)**e for f,e in zip(data['linear_generators'],data['linear_powers'])]
 assert len(WW)==165 and all(len(row)==len(targets)for row in WW)
 for k,target in enumerate(targets):assert sum((at(p,value)*rr.from_expr(s.sympify(row[k]))for p,row in zip(pp,WW)),rr.zero)==target
 print('ALL_SPECIAL_VALUE_IDENTITIES_PASS',name,flush=True)
# All six nonzero cubics are covered by two orbits of actual projection symmetries.
edges=list(combinations(range(4),2));E=s.Matrix.vstack(s.Matrix([[-1,-1,-1,-1,-y]]),s.eye(5));actions=[];pairs5=list(combinations(range(5),2))
for perm,scales,rep,target in [([1,0,2,3],[1]*4,1,3),([0,1,3,2],[1]*4,1,2),([1,0,3,2],[1]*4,1,4),([2,3,0,1],[1,1,y,y],0,5)]:
 PQ=s.zeros(6);PK=s.zeros(6)
 for k,(aa,bb)in enumerate(edges):
  ab=(perm[aa],perm[bb]);n=edges.index(tuple(sorted(ab)));PQ[n,k]=scales[aa]*scales[bb];PK[n,k]=(1 if ab[0]<ab[1]else -1)*PQ[n,k]
 PS=(PQ*E)[1:,:];assert PQ*E==E*PS;dd=s.factor(PS.det());assert dd!=0 and all(s.Poly(f,y).monic().as_expr()==y for f,e in s.factor_list(dd)[1]);Tact=s.diag(PS,PK);Cp=(Tact*C*Tact.T).applyfunc(s.expand);zu={z[j]:s.cancel(Cp[pairs5[j][0],pairs5[j][1]]/(4*(y-1)))for j in [0,1,2,3,5,7,9]};assert(C.subs(zu,simultaneous=True)-Cp).applyfunc(s.cancel)==s.zeros(11)
 scale=s.factor(dd*PK[rep,target]);hnew=rawH[rep].compose({rr.from_expr(v):rr.from_expr(q)for v,q in zu.items()});assert hnew==rr.from_expr(scale)*rawH[target];actions.append({'permutation':perm,'column_scales':list(map(str,scales)),'representative':rep,'target':target,'raw_cubic_scale':str(scale)})
print('BOTH_CUBIC_ORBITS_COVER_ALL_SIX_COMPONENTS_PASS',flush=True)
# At y=2 the only possible H_ac chart is a whole three-dimensional linear space.
branch={z[0]:z[7]+2*z[9],z[1]:z[5]-2*z[9],z[2]:-z[5]-z[7],z[3]:z[9]};L=s.Matrix([s.sympify(p)for p in proof['boundary_two']['linear_generators']]);assert L.jacobian(vs).rank()==4 and L.subs(branch,simultaneous=True)==s.zeros(4,1)
BB=B11.subs(y,2).subs(branch,simultaneous=True).applyfunc(s.expand);Fmat=(Z.subs(y,2)*BB).applyfunc(s.expand);T3=s.kronecker_product(s.eye(4),Fmat).row_join(s.kronecker_product(Fmat,s.eye(4)));field=s.QQ_I.frac_field(z[5],z[7],z[9]);assert len(DomainMatrix.from_Matrix(BB).convert_to(field).rref()[1])==6;assert len(DomainMatrix.from_Matrix(T3).convert_to(field).rref()[1])==42
assert json.loads((ROOT/'certificates/scalar_quarter_five_point_frame_exclusion_certificate.json').read_text())['status']=='PASS'
# S4 surjects onto permutations of the three perfect matchings.
matchings=[frozenset([edges.index((0,1)),edges.index((2,3))]),frozenset([edges.index((0,2)),edges.index((1,3))]),frozenset([edges.index((0,3)),edges.index((1,2))])];match_actions=set()
for perm in permutations(range(4)):
 ep=[edges.index(tuple(sorted((perm[aa],perm[bb]))))for aa,bb in edges];match_actions.add(tuple(matchings.index(frozenset(ep[k]for k in m))for m in matchings))
assert len(match_actions)==6
print('Y2_WHOLE_LINEAR_BRANCH_EXCLUDED_AND_ALL_MATCHING_DIAGONALS_COVERED_PASS',flush=True)
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'All full-six-edge matching diagonals x=1, y=1 or x=y, including their triple intersection, are excluded for scalar Nakayama +/-i c1.','full_kernel_dimension':7,'eight_variable_minor':str(det),'three_constraint_minor':str(det3),'SS_constraints':list(map(str,lin)),'C':C.tolist(),'pf_divisors':proof['pf_divisors'],'H_divisors':proof['H_divisors'],'generic_multiplier':str(y*(y-2)*(3*y-4)/3),'generic_cubic_powers':[2,2],'exceptional_values':[0,1,2,'4/3'],'boundary_fourthirds':'Both representative cubic squares lie in the original Pfaffian ideal.','boundary_two':'H_ab^2 lies in I; four stated linears times H_ac^[2,1,2,2] lie in I; resulting full three-variable linear branch has degree3 rank42 and dim A3>=22 at every point.','boundary_one':'Full ten-dimensional kernel excluded by five-point projective frame theorem285.','all_cubic_orbit_actions':actions,'all_matching_permutations':sorted(match_actions),'limitations':['General six-edge parameters off the matching diagonals remain open; the additive-line family is constructed but full coefficient coverage is unproved.','Other base configurations, c0 and global strata remain open.','Independent audit and novelty search remain pending.']}
(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2,default=str)+'\n');print('PASS: complete exclusion of all three six-edge matching diagonals')
