"""Complete the c1 stratum whose symmetric base contains a double planar conic."""
import json,sympy as s
from pathlib import Path
from itertools import combinations
from functools import lru_cache
from sympy.polys.rings import ring
from sympy.polys.matrices import DomainMatrix
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_double_conic_excluded';proof=json.loads((ROOT/'research_inputs'/f'{SLUG}_witness.json').read_text());a,b,c,d=Y;U=[a*a,a*b,a*c,a*d,b*b];Zs=s.Matrix.hstack(*map(tensor_quad,U));Km=s.Matrix.hstack(*K);Z=Zs.row_join(Km);ij=list(combinations(range(11),2));u=s.symbols('u:14');C=s.Matrix(proof['C']);Dinv=s.diag(*([1]*5+[s.I]*6));B=Dinv*C*Dinv
M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j]),s.I)for j,k in ij]);rank=len(DomainMatrix.from_Matrix(M).convert_to(s.QQ_I).rref()[1]);assert rank==41
selected=proof['selected_coordinates'];assert len(selected)==14 and [C[j,k]for j,k in selected]==list(u);assert cyclic(s.Matrix(list(Z*B*Z.T)),s.I).applyfunc(s.expand)==s.zeros(256,1)
print('FULL_FOURTEEN_DIMENSIONAL_CYCLIC_KERNEL_PASS',flush=True)
rr,*_=ring(u,s.QQ);CC=[[rr.from_expr(v)for v in row]for row in C.tolist()]
@lru_cache(None)
def pf(ix):
 if not ix:return rr.one
 return sum(((-1)**j*CC[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),rr.zero)
indices=[ix for ix in combinations(range(11),8)if pf(ix)];assert len(indices)==142 and [list(ix)for ix in indices]==proof['pf_indices'];pp=[pf(ix).primitive()[1]for ix in indices];rad=[(-1)**j*pf(tuple(k for k in range(5)if k!=j))for j in range(5)];HH=[sum((rad[j]*CC[j][5+k]for j in range(5)),rr.zero).primitive()[1]for k in range(6)];assert pp==[rr.from_expr(s.sympify(p))for p in proof['pfaffians']] and HH==[rr.from_expr(s.sympify(p))for p in proof['H']]
def image(poly,sub):return poly.compose({rr.from_expr(k):rr.from_expr(s.sympify(v))for k,v in sub.items()})
# Complete beta=0 branch: the q column is a multiple of the square relation a^2.
zero={u[9]:0,u[10]:0,u[11]:0};assert C.subs(zero,simultaneous=True)[:,4]==s.Matrix([u[3]]+[0]*10)
# On the two nonzero beta orbits a shear makes u3=0.
zsrows=list(Zs.T.rref()[1]);edges=list(combinations(range(4),2));krows=[4*j+k for j,k in edges]
def action(G):
 G2=s.kronecker_product(G,G);PS=Zs[zsrows,:].inv()*(G2*Zs)[zsrows,:];PK=(G2*Km)[krows,:];assert (G2*Zs-Zs*PS).applyfunc(s.expand)==s.zeros(16,5);assert(G2*Km-Km*PK).applyfunc(s.expand)==s.zeros(16,6);return s.diag(PS,PK)
vb,vc,vd=s.symbols('vb vc vd');G=s.eye(4);G[0,1]=vb;G[0,2]=vc;G[0,3]=vd;T=action(G);Ct=(T*C*T.T).applyfunc(s.expand);assert s.expand(Ct[0,4]-u[3]-vb*u[9]-vc*u[10]-vd*u[11])==0;assert [Ct[1,4],Ct[2,4],Ct[3,4]]==[u[9],u[10],u[11]]
# These coordinates differ from the smooth/reduced conics: beta=(u9,u10,u11).
subs=[{u[3]:0,u[9]:0,u[10]:0,u[11]:1},{u[3]:0,u[9]:1,u[10]:0,u[11]:0}]
pi=s.Matrix([[0,0,1,0],[0,0,0,1]])
for case,sub,exponents,record in zip(['transverse','axis'],subs,[[1,1,2,1,1,1],[3,2,2,1,1,1]],proof['normalized_charts']):
 assert record['case']==case and record['H_exponents']==exponents and all(s.sympify(record['substitution'][str(k)])==v for k,v in sub.items());P=[image(p,sub)for p in pp];H=[image(h,sub)for h in HH];assert P==[rr.from_expr(s.sympify(p))for p in record['pfaffians']] and H==[rr.from_expr(s.sympify(h))for h in record['H']]
 targets=[rr.from_expr(u[12])*h**e for h,e in zip(H,exponents)];W=record['witness'];assert len(W)==142 and all(len(row)==6 for row in W)
 for k,target in enumerate(targets):assert sum((p*rr.from_expr(s.sympify(row[k]))for p,row in zip(P,W)),rr.zero)==target
 F=(Z*B.subs(sub|{u[12]:0},simultaneous=True)).applyfunc(s.expand);assert F[:,10]==s.I*u[6]*tensor_quad(a*a);assert s.kronecker_product(pi,pi)*F.subs(u[6],0)==s.zeros(4,11)
 print('SIX_UNIVERSAL_IDENTITIES_SQUARE_OR_FREE_QUOTIENT_PASS',case,flush=True)
assert 2**7==128>s.binomial(10,3)==120
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'All coefficients of scalar Nakayama +/-i c1 with symmetric projection GL-equivalent to span(a^2,ab,ac,ad,b^2).','full_cyclic_kernel_dimension':14,'selected_coordinates':selected,'beta':['u9','u10','u11'],'pfaffian_count':142,'normalized_chart_identity_counts':[6,6],'identities':'u12 H_j^e_j in I for all six j; exponents T=(1,1,2,1,1,1), A=(3,2,2,1,1,1)','consequence':'Some H_j nonzero forces u12=0. If u6 is nonzero the actual relation space contains a^2; otherwise all relations vanish after killing a,b.','quotient':'free<c,d>, degree7 dimension128 > target120','conclusion':'No target AS-regular algebra exists with this symmetric projection.','corollary':'Every c1 projection containing aV is one of the smooth/reduced conic cases already classified; each has two ordinary classes per scalar Nakayama sign.','limitations':['This is not the classification of all projections whose reduced base is a line.','General line-supported projections, finite base without four independent points, c0, other global strata, independent audit and novelty search remain open.']}
(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: double-conic c1 projection excluded completely')
