"""Exclude the nonreduced transverse coordinate flag, including all special values."""
import json,gzip,re,sympy as s,flint
from pathlib import Path
from itertools import combinations
from functools import lru_cache
from sympy.polys.rings import ring
from sympy.polys.matrices import DomainMatrix
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_three_point_transverse_coordinate_flag_excluded';proof=json.loads(gzip.decompress((ROOT/'research_inputs'/f'{SLUG}_witness.json.gz').read_bytes()));a,b,c,d=Y;l=s.symbols('l');ij=list(combinations(range(11),2));D=s.diag(*([1]*5+[-s.I]*6));Di=s.diag(*([1]*5+[s.I]*6));cases={}
def full_kernel(rec,U,pars,n):
 assert list(map(s.sympify,rec['U']))==U;Z=s.Matrix.hstack(*map(tensor_quad,U),*K);M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j]),s.I)for j,k in ij]);N=s.Matrix(rec['N']);assert N.shape==(n,55)and(M*N.T).applyfunc(s.expand)==s.zeros(256,n);kd=s.expand(N[:,rec['kernel_pivot']].det());assert kd!=0 and not kd.free_symbols;assert s.expand(kd-s.sympify(rec['kernel_determinant']))==0;assert len(rec['constraint_rows'])==len(rec['constraint_cols'])==55-n;dom=s.QQ_I.poly_ring(*pars)if pars else s.QQ_I;md=dom.to_sympy(DomainMatrix.from_Matrix(M[rec['constraint_rows'],rec['constraint_cols']]).convert_to(dom).det());assert md!=0 and not md.free_symbols;assert s.expand(md-s.sympify(rec['constraint_determinant']))==0;z=s.symbols('z:'+str(n));B=s.zeros(11)
 for co,(j,k)in zip(N.T*s.Matrix(z),ij):B[j,k]=co;B[k,j]=-co
 C=(D*B*D).applyfunc(s.expand);assert C==s.Matrix(rec['C']);return Z,C,z
expected=[('x1_e0',[a*c,a*d,b*c+a*b,b*d+l*a*b,c*d+a*a],[l],7,163),('x1_e1',[a*c,a*d,b*c+a*b,b*d+a*a+l*a*b,c*d+a*a],[l],7,165),('x1_one',[a*c,a*d,b*c+a*a,b*d,c*d+a*a],[],7,150),('x1_two',[a*c,a*d,b*c+a*a,b*d+a*a,c*d+a*a],[],7,155),('x0_delta_w0',[a*c,a*d,b*c+a*b,b*d+a*a,c*d],[],7,124),('x0_delta_w1',[a*c,a*d,b*c+a*b,b*d+a*a+a*b,c*d],[],7,145),('x0_zero_one',[a*c,a*d,b*c+a*a,b*d,c*d],[],10,143),('x0_zero_two',[a*c,a*d,b*c+a*a,b*d+a*a,c*d],[],10,165)]
for rec,(name,U,pars,n,npf)in zip(proof['generic']+proof['constants'],expected):
 assert rec['name']==name;Z,C0,z=full_kernel(rec,U,pars,n);A=s.Matrix(rec['coordinate_matrix']);det=s.expand(A.det());assert det!=0 and not det.free_symbols and s.expand(det-s.sympify(rec['coordinate_determinant']))==0;assert[C0[j,k]for j,k in rec['selected_coordinates']]==list(A*s.Matrix(z));den=s.sympify(rec['common_denominator']);assert den in[1,4];u=s.symbols('u:'+str(n));C=(den*C0.subs(dict(zip(z,A.inv()*s.Matrix(u))),simultaneous=True)).applyfunc(s.cancel);assert C==s.Matrix(rec['Cr']);vs=pars+list(u);rr,*_=ring(vs,s.QQ);CC=[[rr.from_expr(v)for v in row]for row in C.tolist()]
 @lru_cache(None)
 def pf(ix):
  if not ix:return rr.one
  return sum(((-1)**j*CC[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),rr.zero)
 indices=[ix for ix in combinations(range(11),8)if pf(ix)];assert len(indices)==npf and[list(ix)for ix in indices]==rec['pf_indices'];P=[pf(ix).primitive()[1]for ix in indices];rad=[(-1)**j*pf(tuple(k for k in range(5)if k!=j))for j in range(5)];H=[sum((rad[j]*CC[j][5+k]for j in range(5)),rr.zero).primitive()[1]for k in range(6)];assert P==[rr.from_expr(s.sympify(v))for v in rec['pfaffians']]and H==[rr.from_expr(s.sympify(v))for v in rec['H']];cases[name]={'rec':rec,'u':u,'C':C,'F':(Z*Di*C*Di).applyfunc(s.expand),'H':H,'vars':vs};print('FULL_KERNEL_AND_ORIGINAL_PFAFFIANS_PASS',name,n,npf,flush=True)
# The seventh constant has identically zero cubic tests on its full kernel.
rec=proof['zero_constant'];Z,C,z=full_kernel(rec,[a*c,a*d,b*c,b*d,c*d+a*a],[],7)
def pf4(ix):
 j,k,l0,m=ix;return s.expand(C[j,k]*C[l0,m]-C[j,l0]*C[k,m]+C[j,m]*C[k,l0])
rad=[(-1)**j*pf4(tuple(k for k in range(5)if k!=j))for j in range(5)];assert all(s.expand(sum(rad[j]*C[j,5+k]for j in range(5)))==0 for k in range(6))
# Parse saved flat rational polynomials directly into FLINT, avoiding symbolic expansion of large witnesses.
identity_count=0
for name,case in cases.items():
 rec=case['rec'];u=case['u'];vs=case['vars'];fc=flint.fmpq_mpoly_ctx.get(list(map(str,vs)));zero=fc.constant(0);positions={str(v):j for j,v in enumerate(vs)}
 def fp(expr):
  expr=str(expr).replace('**','^').replace(' ','');terms={}
  if expr=='0':return zero
  for term in re.findall(r'[+-]?[^+-]+',expr):
   co=flint.fmpq(-1 if term.startswith('-')else 1);term=term.lstrip('+-');mon=[0]*len(vs)
   for token in term.split('*'):
    match=re.fullmatch(r'([A-Za-z][A-Za-z0-9]*)(?:\^(\d+))?',token)
    if match:mon[positions[match[1]]]+=int(match[2]or 1)
    else:co*=flint.fmpq(token)
   mon=tuple(mon);terms[mon]=terms.get(mon,flint.fmpq(0))+co
  return fc.from_dict(terms)
 P=list(map(fp,rec['pfaffians']));H=list(map(fp,rec['H']))
 if name=='x1_e0':sets=[([u[5]+u[6],u[2]-u[3],u[1]-u[3],u[0],l+1],[3,4])];nil=[(j,2)for j in[0,1,2,5]]
 elif name=='x1_e1':sets=[([u[5]+u[6],u[4],u[3],u[2],u[1]-u[6],u[0],l+1],[1,3,4]),([u[4]-u[5]-u[6],u[3],u[2],u[1]+u[6],u[0],(u[5]+u[6])**2,(l-1)**2],[5])];nil=[(0,2),(2,2)]
 elif name=='x1_one':sets=[([u[6],2*u[3]-u[4],u[1]],[2])];nil=[(j,2)for j in[0,1,3,4,5]]
 elif name=='x1_two':sets=[([u[4],u[2]+2*u[3]+2*u[5]+2*u[6],u[1]-u[6]],[1,2])];nil=[(j,2)for j in[0,3,4,5]]
 elif name=='x0_zero_one':sets=[([u[6],u[3],u[1]-2*u[8],u[8]**2,u[7]**2,u[4]**2],[5])];nil=[(j,2)for j in range(5)]
 elif name=='x0_zero_two':sets=[([u[4],7*u[2]+6*u[6]+2*u[7],7*u[1]+2*u[6]-4*u[7],u[7]**2,u[6]**2],[5])];nil=[(0,2),(1,4),(2,4),(3,2),(4,2)]
 else:sets=[];nil=[(j,2)for j in range(6)]
 targets=[];ix=0
 for L,hs in sets:
  for k in hs:
   for j,v in enumerate(L):
    kk,jj,e=rec['powers'][ix];assert(kk,jj)==(k+1,j+1)and 1<=e<=6;targets.append(fp(s.expand(v))*H[k]**e);ix+=1
 assert ix==len(rec['powers']);targets +=[H[j]**e for j,e in nil];assert len(targets)==rec['target_count']
 if 'factored'in rec:
  fact=rec['factored'];G={int(k):fp(v)for k,v in fact['G'].items()};actual={k:zero for k in G}
  for j,k,v in fact['A']:assert 0<=j<len(P)and k in G;actual[k]+=P[j]*fp(v)
  assert actual==G;actual=[zero for _ in targets]
  for j,k,v in fact['V']:assert j in G and 0<=k<len(targets);actual[k]+=G[j]*fp(v)
  assert actual==targets;print('FACTORED_MEMBERSHIP_INTERMEDIATE_IDENTITIES_PASS',len(G),flush=True)
 else:
  actual=[zero for _ in targets]
  for j,k,v in rec['witness']:assert 0<=j<len(P)and 0<=k<len(targets);actual[k]+=P[j]*fp(v)
  assert actual==targets
 identity_count+=len(targets);print('UNIVERSAL_IDEAL_MEMBERSHIPS_PASS',name,len(targets),flush=True)
assert identity_count==95
# The four remaining constant families map onto k<a,b>/(a^2), without imposing their residual conics.
for name in ['x1_one','x1_two','x0_zero_one','x0_zero_two']:
 case=cases[name];u=case['u']
 if name=='x1_one':sub={u[6]:0,u[3]:u[4]/2,u[1]:0}
 elif name=='x1_two':sub={u[4]:0,u[2]:-2*u[3]-2*u[5]-2*u[6],u[1]:u[6]}
 elif name=='x0_zero_one':sub=dict.fromkeys([u[j]for j in[1,3,4,6,7,8]],0)
 else:sub=dict.fromkeys([u[j]for j in[1,2,4,6,7]],0)
 assert case['F'][[1,4,5],:].subs(sub,simultaneous=True).applyfunc(s.expand)==s.zeros(3,11)
print('FOUR_FULL_SOURCE_FREE_QUOTIENTS_PASS',flush=True)
# First one-parameter family: all residual coefficient values have A3>=22.
case=cases['x1_e0'];u=case['u'];sub={l:-1,u[5]:-u[6],u[2]:u[3],u[1]:u[3],u[0]:0};F=case['F'].subs(sub,simultaneous=True).applyfunc(s.expand);T=s.kronecker_product(s.eye(4),F).row_join(s.kronecker_product(F,s.eye(4)));assert len(DomainMatrix.from_Matrix(T).convert_to(s.QQ_I.frac_field(u[3],u[4],u[6])).rref()[1])==42
# Second family: two constant nonzero-top candidates fail in degrees5 and4.
case=cases['x1_e1'];u=case['u'];failures=[]
for sign,n,expected_dim in[(-1,5,59),(1,4,37)]:
 sub={l:sign,u[0]:0,u[2]:0,u[3]:0,u[4]:0,u[1]:-sign*u[6],u[5]:-u[6]};hh=[s.expand(h.as_expr().subs(sub,simultaneous=True))for h in case['H']];assert any(h!=0 for h in hh)and all(h==0 or s.Poly(h,u[6]).monoms()==[(3,)]for h in hh);F=case['F'].subs(sub,simultaneous=True).subs(u[6],1).applyfunc(s.expand);cols=F.rref()[1];assert len(cols)==6;R=F[:,cols];T=s.Matrix.hstack(*[s.kronecker_product(s.eye(4**j),R,s.eye(4**(n-2-j)))for j in range(n-1)]);dim=4**n-len(DomainMatrix.from_Matrix(T).convert_to(s.QQ_I).rref()[1]);assert dim==expected_dim>s.binomial(n+3,3);failures.append([sign,n,dim]);print('SPECIAL_VALUE_HILBERT_OBSTRUCTION_PASS',sign,n,dim,flush=True)
h0,h1=1,2
for n in range(2,14):h0,h1=h1,h0+h1
assert h1==610>s.binomial(16,3)==560
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i c1 finite three-point support b,c,d in a=0 with U intersect aV=<ac,ad>, including all nonreduced cases.','conclusion':'The transverse coordinate-flag stratum is empty, combining this nonreduced-boundary theorem with the reduced theorem311.','coverage':'Two one-parameter families with global seven-dimensional kernels and constant nonzero minors, plus seven constant projection types.','identity_count':95,'compressed_witness':'Exact rational polynomial coefficients; one difficult membership family is stored in factored form and both intermediate equalities are independently checked.','remaining_obstructions':'Four full-source exponential-growth quotients; one full polynomial family with A3>=22; special values-1 and1 failing in degrees5 and4.','special_value_dimensions':failures,'limitations':['The other two square-free three-point flags, finite supports of size2 or1, and other global strata remain.','Independent audit and novelty search remain pending.']};(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: all transverse coordinate three-point flags excluded')
