"""Classify the full six-edge support, including all coefficient and parameter boundaries."""
import json,sympy as s
from pathlib import Path
from itertools import combinations
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_six_support_complete'
src=json.loads((ROOT/'certificates/scalar_quarter_four_point_projection_kernels_certificate.json').read_text());assert src['status']=='PASS';pairs=list(combinations(range(12),2));N=s.Matrix(src['squarefree_full_cyclic_kernel']).T;cc=s.symbols('c:18');B=s.zeros(12)
for val,(i,j)in zip(N*s.Matrix(cc),pairs):B[i,j]=val;B[j,i]=-val
spairs=list(combinations(range(1,6),2));SS=s.Matrix([B[i,j]for i,j in spairs]).jacobian(cc);piv=list(SS.rref()[1]);free=[j for j in range(18)if j not in piv];assert len(piv)==10 and len(free)==8
z=s.symbols('z:10');vv=s.symbols('v:8');CV=s.zeros(18,1);sol=SS[:,piv].inv()*(s.Matrix(z)-SS[:,free]*s.Matrix(vv))
for i,j in enumerate(piv):CV[j]=sol[i]
for i,j in enumerate(free):CV[j]=vv[i]
B0=B.subs(dict(zip(cc,CV)),simultaneous=True);x,y=s.symbols('x y');h=[1,1,1,1,x,y]+[0]*6;eq=s.Matrix(list(s.Matrix([h])*B0));L=eq.jacobian(vv);rows=list(L.subs({x:1,y:1}).T.rref()[1]);assert len(rows)==8;Q=L[rows,:];det=s.factor(Q.det());rhs=-eq.subs(dict.fromkeys(vv,0));values=(Q.inv()*rhs[rows,:]).applyfunc(s.cancel);B1=B0.subs(dict(zip(vv,values)),simultaneous=True).applyfunc(s.cancel);cons=s.Matrix(list(s.Matrix([h])*B1)).applyfunc(s.cancel);print('8minor',det,flush=True)
Q=s.Matrix([(y-x)*(z[1]+x*z[2]+y*z[3])+x*(y-1)*(z[4]+x*z[5]+y*z[6]),(y-1)*(z[1]+z[4]-y*z[8])+(y-x)*(z[2]+z[5]-y*z[9]),(1-x)*z[1]+(y-x)*z[3]+x*(y-1)*z[8]]);dep=[z[4],z[6],z[8]];Qmat=Q.jacobian(dep);values=(-Qmat.inv()*Q.subs(dict.fromkeys(dep,0))).applyfunc(s.cancel);lin=s.Matrix(dep)-values;coef=cons.jacobian(dep);assert(cons-coef*lin).applyfunc(s.cancel)==s.zeros(12,1);rows3=list(coef.subs({x:2,y:7}).T.rref()[1]);det3=s.factor(coef[rows3,:].det());print('3minor',det3,flush=True)
sub=dict(zip(dep,values));B12=B1.subs(sub,simultaneous=True).applyfunc(s.cancel);B11=B12[1:,1:];E=s.Matrix.vstack(s.Matrix([[-1,-1,-1,-x,-y]]),s.eye(5));T=s.diag(E,s.eye(6));assert(B12-T*B11*T.T).applyfunc(s.cancel)==s.zeros(12);D=s.diag(*([1]*5+[-s.I]*6));C=(4*x*(y-1)*D*B11*D).applyfunc(s.cancel);assert all(s.denom(v)==1 for v in C)
from functools import lru_cache
from sympy.polys.rings import ring
from sympy.polys.matrices import DomainMatrix
from itertools import permutations
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
assert det==-2048*x*y**2
assert det3!=0
for term in s.fraction(det3):
 for f,e in s.factor_list(term)[1]:assert s.Poly(f,x,y).monic().as_expr()in[x,y,y-1]
vs=[z[j]for j in [0,1,2,3,5,7,9]];a,b,c,d=Y;Z=s.Matrix.hstack(*map(tensor_quad,[a*c-a*b,a*d-a*b,b*c-a*b,b*d-x*a*b,c*d-y*a*b]),*K);assert cyclic(s.Matrix(list(Z*B11*Z.T)),s.I).applyfunc(s.cancel)==s.zeros(256,1)
rr,*_=ring([x,y]+vs,s.QQ);CC=[[rr.from_expr(v)for v in row]for row in C.tolist()]
@lru_cache(None)
def pf(ix):
 if not ix:return rr.one
 return sum(((-1)**j*CC[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),rr.zero)
indices=[ix for ix in combinations(range(11),8)if pf(ix)];assert len(indices)==165;rad=[(-1)**j*pf(tuple(k for k in range(5)if k!=j))for j in range(5)];rawH=[sum((rad[j]*CC[j][5+k]for j in range(5)),rr.zero)for k in range(6)]
proof=json.loads((ROOT/'research_inputs'/f'{SLUG}_witness.json').read_text());assert proof['variables']==list(map(str,vs))and proof['pf_indices']==[list(ix)for ix in indices];pp=[rr.from_expr(s.sympify(p))for p in proof['pfaffians']];H=[rr.from_expr(s.sympify(p))for p in proof['H']]
for actual,p,div in zip([pf(ix)for ix in indices],pp,proof['pf_contents']):assert actual==p*rr.from_expr(s.sympify(div))
for actual,p,div in zip(rawH,H,proof['H_contents']):assert actual==p*rr.from_expr(s.sympify(div))
for div in proof['pf_contents']+proof['H_contents']:
 assert s.sympify(div)!=0 and all(s.Poly(f,x,y).monic().as_expr()in[x,y-1,x-y] for f,e in s.factor_list(s.sympify(div))[1])
# Independently multiply the saved certificates in the original polynomial ring.
import flint,re
fc=flint.fmpq_mpoly_ctx.get(list(map(str,[x,y]+vs)));fg=fc.gens();loc=dict(zip(map(str,[x,y]+vs),fg));loc['Q']=flint.fmpq

def fp(text):
 text=re.sub(r'(?<![A-Za-z0-9_*])(\d+)/(\d+)',r'Q(\1,\2)',str(text).replace('^','**'));v=eval(text,{'__builtins__':{}},loc);return v if isinstance(v,flint.fmpq_mpoly)else fc.constant(v)
PI=[fp(v)for v in proof['pfaffians']];HI=fp(proof['H'][0]);assert HI.subs({j:0 for j in [3,4,5,6,8]})==0
P=x*y*(x-1)*(y-1)*(x-y);L1=x-y-1;L2=x+y-1
multipliers=[y*x**2*(y-1)**2*(x-y)**3*(x-1)**4*L1*L2,y*x**2*(y-1)**3*(x-y)**3*(x-1)**3*L1*L2/3,x**2*(y-1)**3*(x-y)**2*(x-1)**3*L1*L2/32];extras=[]
assert len(proof['charts'])==3
for q,chart in enumerate(proof['charts']):
 Dp=fp(chart['multiplier']);F=fp(chart['extra_factor']);A=fp(chart['known_multiplier']);assert A==fp(str(multipliers[q])) and Dp==A*F;assert F.total_degree()==[6,6,20][q];extras.append(F);W=chart['witness'];assert len(W)==165 and all(len(row)==5 for row in W)
 for k,v in enumerate(['z1','z2','z3','z5','z9']):
  assert sum((p*fp(row[k])for p,row in zip(PI,W)),fc.constant(0))==Dp*loc[v]*HI
 print('FIVE_ORIGINAL_RING_IDENTITIES_PASS',q,flush=True)
assert s.expand(s.sympify(proof['localizer'])-P)==0 and proof['cover_exponent']==2
assert sum((fp(q)*F for q,F in zip(proof['parameter_cover_witness'],extras)),fc.constant(0))==fp(str(P))**2
print('PARAMETER_COVER_BEZOUT_IDENTITY_PASS',flush=True)
# Every nonzero raw cubic can be sent to H_ab, while the complement of all six curves is invariant.
edges=list(combinations(range(4),2));hh=[s.S(1)]*4+[x,y];Omega=P*(y-x-1)*L1*L2;actions=[]
for source in range(6):
 aa0,bb=edges[source];tail=[j for j in range(4)if j not in[aa0,bb]];perm=[0]*4;perm[aa0]=0;perm[bb]=1;perm[tail[0]]=2;perm[tail[1]]=3
 hp=[0]*6
 for k,(a0,b0)in enumerate(edges):hp[edges.index(tuple(sorted((perm[a0],perm[b0]))))]=hh[k]
 lam=s.cancel(hp[3]/(hp[0]*hp[1]));out=[s.S(1),s.cancel(lam*hp[0]),s.cancel(lam*hp[1]),s.cancel(lam*hp[2])];target=[s.cancel(lam*hp[k]/(out[a0]*out[b0]))for k,(a0,b0)in enumerate(edges)];assert target[:4]==[1]*4;X,Yp=target[4:];scales=[out[perm[j]]for j in range(4)];PQ=s.zeros(6);PK=s.zeros(6)
 for k,(a0,b0)in enumerate(edges):
  ab=(perm[a0],perm[b0]);n=edges.index(tuple(sorted(ab)));PQ[n,k]=scales[a0]*scales[b0];PK[n,k]=(1 if ab[0]<ab[1]else -1)*PQ[n,k]
 Et=E.subs({x:X,y:Yp},simultaneous=True);PS=(PQ*E)[1:,:];assert(PQ*E-Et*PS).applyfunc(s.cancel)==s.zeros(6,5);dd=s.factor(PS.det());assert dd!=0 and PK[0,source]!=0 and all(PK[0,k]==0 for k in range(6)if k!=source)
 ratio=s.factor(Omega.subs({x:X,y:Yp},simultaneous=True)/Omega)
 for v in [dd,ratio,*scales]:
  assert v!=0
  for term in s.fraction(v):
   for f,e in s.factor_list(term)[1]:assert s.Poly(f,x,y).monic().as_expr()in[x,y]
 actions.append({'source_cubic':source,'permutation':perm,'column_scales':list(map(str,scales)),'target_parameters':list(map(str,[X,Yp])),'projection_determinant':str(dd),'open_locus_ratio':str(ratio)})
print('ALL_NONZERO_CUBICS_COVERED_WITH_INVARIANT_PARAMETER_OPEN_SET_PASS',flush=True)
for dep in ['scalar_quarter_six_matching_diagonals_excluded','scalar_quarter_six_additive_locus_complete','scalar_quarter_six_edge_line_family']:
 assert json.loads((ROOT/'certificates'/f'{dep}_certificate.json').read_text())['status']=='PASS'
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Complete classification of the full six-edge support for scalar Nakayama +/-i and c1 with four independent base points; all seven coefficients and every parameter value.','eight_variable_minor':str(det),'three_constraint_minor':str(det3),'full_kernel_constraints':list(map(str,Q)),'pfaffian_count':165,'identity_count':15,'linear_annihilators':['z1','z2','z3','z5','z9'],'known_multipliers':list(map(str,multipliers)),'extra_factor_degrees':[6,6,20],'parameter_cover_identity':'P^2 = A1 F1 + A2 F2 + A3 F3, P=x*y*(x-1)*(y-1)*(x-y)','all_cubic_projection_actions':actions,'necessary_parameter_locus':'(y-x-1)*(x-y-1)*(x+y-1)=0; matching diagonals excluded separately','classification':'Exactly A_x from284/293 with x!=0,1,-1, transported across the three additive loci.','ordinary_isomorphism':'xprime=x or 1/x; u=x+1/x in k minus {-2,2}','graded_automorphisms':'Identity component Gm and four components for every full-six regular member.','limitations':['Other c1 base configurations, c0 and the remaining global spectra remain open.','Independent audit and novelty search remain pending.']}
(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2,default=str)+'\n');print('PASS: complete full-six-edge classification')
