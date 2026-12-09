"""Classify all coefficients on the three additive six-edge loci."""
import json,sympy as s
from pathlib import Path
from itertools import combinations
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_six_additive_locus_complete'
src=json.loads((ROOT/'certificates/scalar_quarter_four_point_projection_kernels_certificate.json').read_text());assert src['status']=='PASS';pairs=list(combinations(range(12),2));N=s.Matrix(src['squarefree_full_cyclic_kernel']).T;cc=s.symbols('c:18');B=s.zeros(12)
for val,(i,j)in zip(N*s.Matrix(cc),pairs):B[i,j]=val;B[j,i]=-val
spairs=list(combinations(range(1,6),2));SS=s.Matrix([B[i,j]for i,j in spairs]).jacobian(cc);piv=list(SS.rref()[1]);free=[j for j in range(18)if j not in piv];assert len(piv)==10 and len(free)==8
z=s.symbols('z:10');vv=s.symbols('v:8');CV=s.zeros(18,1);sol=SS[:,piv].inv()*(s.Matrix(z)-SS[:,free]*s.Matrix(vv))
for i,j in enumerate(piv):CV[j]=sol[i]
for i,j in enumerate(free):CV[j]=vv[i]
B0=B.subs(dict(zip(cc,CV)),simultaneous=True);x=s.symbols('x');h=[1,1,1,1,x,x+1]+[0]*6;eq=s.Matrix(list(s.Matrix([h])*B0));L=eq.jacobian(vv);rows=list(L.subs(x,1).T.rref()[1]);assert len(rows)==8;Q=L[rows,:];det=s.factor(Q.det());rhs=-eq.subs(dict.fromkeys(vv,0));values=(Q.inv()*rhs[rows,:]).applyfunc(s.cancel);B1=B0.subs(dict(zip(vv,values)),simultaneous=True).applyfunc(s.cancel);cons=s.Matrix(list(s.Matrix([h])*B1)).applyfunc(s.cancel);print('8minor',det,flush=True)
lin=s.Matrix([z[4]+(-(x+1)*z[9]+z[2]+z[5]+(x+1)*z[3]/x+z[1]/x)/x,z[6]+((x-1)*z[5]+z[9])/x,z[8]-((x-1)*z[1]-z[3])/x**2]);coef=cons.jacobian([z[4],z[6],z[8]]);assert(cons-coef*lin).applyfunc(s.cancel)==s.zeros(12,1);rows3=list(coef.subs(x,2).T.rref()[1]);det3=s.factor(coef[rows3,:].det());print('3minor',det3,flush=True)
sub={z[4]:-(-(x+1)*z[9]+z[2]+z[5]+(x+1)*z[3]/x+z[1]/x)/x,z[6]:-((x-1)*z[5]+z[9])/x,z[8]:((x-1)*z[1]-z[3])/x**2};B12=B1.subs(sub,simultaneous=True).applyfunc(s.cancel);B11=B12[1:,1:];E=s.Matrix.vstack(s.Matrix([[-1,-1,-1,-x,-x-1]]),s.eye(5));T=s.diag(E,s.eye(6));assert(B12-T*B11*T.T).applyfunc(s.cancel)==s.zeros(12);D=s.diag(*([1]*5+[-s.I]*6));C=(4*x**2*D*B11*D).applyfunc(s.cancel);assert all(s.denom(v)==1 for v in C)
from functools import lru_cache
from sympy.polys.rings import ring
from sympy.polys.matrices import DomainMatrix
from itertools import permutations
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
assert det==-2048*x*(x+1)**2
assert det3==-s.I*x**3/(x+1)
vs=[z[j]for j in [0,1,2,3,5,7,9]];a,b,c,d=Y;Z=s.Matrix.hstack(*map(tensor_quad,[a*c-a*b,a*d-a*b,b*c-a*b,b*d-x*a*b,c*d-(x+1)*a*b]),*K);assert cyclic(s.Matrix(list(Z*B11*Z.T)),s.I).applyfunc(s.cancel)==s.zeros(256,1)
rr,*_=ring([x]+vs,s.QQ);CC=[[rr.from_expr(v)for v in row]for row in C.tolist()]
@lru_cache(None)
def pf(ix):
 if not ix:return rr.one
 return sum(((-1)**j*CC[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),rr.zero)
indices=[ix for ix in combinations(range(11),8)if pf(ix)];assert len(indices)==165;rad=[(-1)**j*pf(tuple(k for k in range(5)if k!=j))for j in range(5)];rawH=[sum((rad[j]*CC[j][5+k]for j in range(5)),rr.zero)for k in range(6)]
proof=json.loads((ROOT/'research_inputs'/f'{SLUG}_witness.json').read_text());assert proof['variables']==list(map(str,vs))and proof['pf_indices']==[list(ix)for ix in indices];pp=[rr.from_expr(s.sympify(p))for p in proof['pfaffians']];H=[rr.from_expr(s.sympify(p))for p in proof['H']]
for actual,p,div in zip([pf(ix)for ix in indices],pp,proof['pf_contents']):assert actual==p*rr.from_expr(s.sympify(div))
for actual,p,div in zip(rawH,H,proof['H_contents']):assert actual==p*rr.from_expr(s.sympify(div))
for div in proof['pf_contents']+proof['H_contents']:
 assert s.sympify(div)!=0 and all(s.Poly(f,x).monic().as_expr()==x for f,e in s.factor_list(s.sympify(div))[1])
ann=proof['annihilators'];mult=s.sympify(ann['multiplier']);Delta=x**5*(x-1)**5*(x+1)**2*(x*x-x+1)*(2*x*x-2*x+1)*(2*x*x-x-2)/4;assert s.expand(mult-Delta)==0
expected=[[0,str(f)]for f in [z[1],z[2],z[3],z[5],z[9]]]+[[1,str(f)]for f in [-x*x*z[9]+(x+1)*z[3]+z[1],z[2],z[5]-z[9],z[7]+z[9]]]+[[2,str(f)]for f in [z[1]-x*z[7],z[2],z[3]+x*z[7],z[5]-x*z[7]-(x+1)*z[9]]]
assert len(ann['labels'])==13
for (a,f),(b,g)in zip(ann['labels'],expected):assert a==b and s.expand(s.sympify(f)-s.sympify(g))==0
W=ann['witness'];assert len(W)==165 and all(len(row)==13 for row in W)
for k,(a,f)in enumerate(ann['labels']):assert sum((p*rr.from_expr(s.sympify(row[k]))for p,row in zip(pp,W)),rr.zero)==rr.from_expr(mult*s.sympify(f))*H[a]
print('THIRTEEN_GENERIC_QUARTIC_IDENTITIES_PASS',flush=True)
phi1={z[1]:x*x*z[9]-(x+1)*z[3],z[2]:0,z[5]:z[9],z[7]:-z[9]};phi2={z[1]:x*z[7],z[2]:0,z[3]:-x*z[7],z[5]:x*z[7]+(x+1)*z[9]}
def image(poly,sub):return poly.compose({rr.from_expr(a):rr.from_expr(s.sympify(b))for a,b in sub.items()})
assert image(H[0],dict.fromkeys([z[1],z[2],z[3],z[5],z[9]],0))==0
restricted_factors=[]
for k,phi in enumerate([phi1,phi2],1):
 data=proof['restrictions'][k-1];WW=data['witness'];div=s.sympify(data['multiplier']);assert s.expand(div-([x**4,x**7*(x-1)][k-1]))==0
 targets=[(z[3]-x*z[9])*z[9]**3,(z[0]-x*z[9])*z[9]**3] if k==1 else [z[7]**3*z[9]+z[7]**2*z[9]**2,z[7]**4-z[7]**2*z[9]**2,z[0]*z[7]**3+x*z[7]**2*z[9]**2]
 assert len(WW)==165 and all(len(row)==len(targets)for row in WW);restricted=[image(p,phi)for p in pp]
 for j,t in enumerate(targets):assert sum((p*rr.from_expr(s.sympify(row[j]))for p,row in zip(restricted,WW)),rr.zero)==rr.from_expr(div*t)
 fac=s.factor(image(H[k],phi).as_expr());factor=z[9] if k==1 else z[7];assert s.rem(s.Poly(fac,vs),s.Poly(factor,vs))==0;restricted_factors.append(str(fac))
print('FIVE_RESTRICTED_QUARTIC_IDENTITIES_PASS',flush=True)
# The sole common denominator locus for x and its reciprocal is the quadratic boundary.
assert s.Poly(s.gcd(s.numer(Delta),s.cancel(x**18*Delta.subs(x,1/x))),x).monic().as_expr()==s.expand((x-1)**5*(x+1)**2*(x*x-x+1))
aa=s.symbols('aa');ra,*_=ring([aa]+vs,s.QQ);minimal=ra.from_expr(aa*aa-aa+1)
def residue(expr):return ra.from_expr(expr).rem(minimal)
pa=[residue(p.as_expr().subs(x,aa))for p in pp];ha=[residue(p.as_expr().subs(x,aa))for p in H];bound=proof['quadratic_boundary'];powers=[2,2,2,1,2,1,1,2,2,1,2,2,2];assert bound['powers']==powers
line=[z[0]-aa*z[9],z[1]+aa*z[9],z[2],z[3]-aa*z[9],z[5]-z[9],z[7]+z[9]];targets=[ha[0]**2]+[residue(f)*ha[k]**powers[1+(k-1)*6+j]for k in [1,2]for j,f in enumerate(line)];WW=bound['witness'];assert len(WW)==165 and all(len(row)==13 for row in WW)
for k,t in enumerate(targets):
 assert(sum((p*residue(s.sympify(row[k]))for p,row in zip(pa,WW)),ra.zero)-t).rem(minimal)==0
 print('QUADRATIC_BOUNDARY_IDENTITY_PASS',k,flush=True)
# Projection symmetries are valid on the complete coefficient space, not only on the model.
family=json.loads((ROOT/'certificates/scalar_quarter_six_edge_line_family_certificate.json').read_text());assert family['status']=='PASS';edges=list(combinations(range(4),2));pairs5=list(combinations(range(5),2));covered=set();actions=[]
for ac in family['monomial_isomorphism_actions']:
 perm=ac['permutation'];scales=list(map(s.sympify,ac['column_scales']));xp=s.sympify(ac['target_parameter']);PQ=s.zeros(6);PK=s.zeros(6)
 for k,(aa0,bb)in enumerate(edges):
  ab=(perm[aa0],perm[bb]);n=edges.index(tuple(sorted(ab)));PQ[n,k]=scales[aa0]*scales[bb];PK[n,k]=(1 if ab[0]<ab[1]else -1)*PQ[n,k]
 Et=E.subs(x,xp);PS=(PQ*E)[1:,:];assert(PQ*E-Et*PS).applyfunc(s.cancel)==s.zeros(6,5);dd=s.factor(PS.det());assert dd!=0
 for f,e in s.factor_list(s.numer(dd))[1]:assert s.Poly(f,x).monic().as_expr()in[x,x+1]
 for f,e in s.factor_list(s.denom(dd))[1]:assert s.Poly(f,x).monic().as_expr()in[x,x+1]
 if xp==x:
  Tact=s.diag(PS,PK);Cp=(Tact*C*Tact.T).applyfunc(s.expand);zu={z[j]:s.cancel(Cp[pairs5[j][0],pairs5[j][1]]/(4*x*x))for j in [0,1,2,3,5,7,9]};assert(C.subs(zu,simultaneous=True)-Cp).applyfunc(s.cancel)==s.zeros(11)
  for rep in range(3):
   target=next(j for j in range(6)if PK[rep,j]!=0);scale=s.factor(dd*PK[rep,target]);assert image(rawH[rep],zu)==rr.from_expr(scale)*rawH[target];covered.add(target)
 actions.append(ac)
assert covered==set(range(6));print('ALL_SIX_CUBICS_AND_RECIPROCAL_PROJECTION_COVERAGE_PASS',flush=True)
model_sub=dict(zip(vs,[x*z[9],-x*z[9],0,x*z[9],z[9],-z[9],z[9]]));BB=B11.subs(model_sub,simultaneous=True).applyfunc(s.cancel);model=s.Matrix(family['B']);assert(BB-x*z[9]*model).applyfunc(s.cancel)==s.zeros(11)
assert [s.factor(image(H[k],model_sub).as_expr())for k in [1,2]]==[4*x**5*z[9]**3,-4*x**4*z[9]**3]
assert json.loads((ROOT/'certificates/scalar_quarter_six_matching_diagonals_excluded_certificate.json').read_text())['status']=='PASS'
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'All seven coefficients on all three full-six additive loci y=x+1, x=y+1, x+y=1 are classified for scalar Nakayama +/-i c1.','full_kernel_dimension':7,'eight_variable_minor':str(det),'three_constraint_minor':str(det3),'SS_constraints':list(map(str,lin)),'generic_multiplier':str(s.factor(Delta)),'annihilator_labels':ann['labels'],'restricted_cubic_factors':restricted_factors,'quadratic_boundary_powers':powers,'projection_actions':actions,'unique_coefficient_line':list(map(str,[x,-x,0,x,1,-1,1])),'regular_parameters':'x != 0,1,-1; x=1 excluded by matching diagonal theorem292','ordinary_isomorphism':'xprime=x or 1/x; u=x+1/x in k minus {-2,2}','graded_automorphisms':'Identity component Gm and four components for every full-six regular member, inherited from284.','limitations':['General six-edge parameters off the additive loci and matching diagonals remain open.','Other base configurations, c0 and global strata remain open.','Independent audit and novelty search remain pending.']}
(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2,default=str)+'\n');print('PASS: complete coefficient coverage on all three additive six-edge loci')
