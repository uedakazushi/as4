"""Exact full-kernel and membership certificates for two-point plane pencils."""
import json,gzip,re,sympy as s,flint
from pathlib import Path
from itertools import combinations
from functools import lru_cache
from sympy.polys.rings import ring
from sympy.polys.matrices import DomainMatrix
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_two_point_plane_pencil_excluded';proof=json.loads(gzip.decompress((ROOT/'research_inputs'/f'{SLUG}_witness.json.gz').read_bytes()));a,b,c,d=Y;ij=list(combinations(range(11),2));Dinv=s.diag(*([1]*5+[s.I]*6));models=[]
for t0,s0 in [(1,0),(0,1),(1,1)]:models.append(('22_out'+str(t0)+str(s0),[a*b,a*c,a*d,d*d+t0*a*a,b*c+s0*a*a]))
for t0,s0 in [(1,0),(0,1)]:models.append(('31_out'+str(t0)+str(s0),[a*b,a*c,a*d,b*d+t0*a*a,b*c+d*d+s0*a*a]))
directions=[('22_111',[1,1,1],d*d,b*c,None),('22_101',[1,0,1],d*d,b*c,None),('22_110',[1,1,0],d*d,b*c,0),('22_100',[1,0,0],d*d,b*c,0),('22_001',[0,0,1],d*d,b*c,1),('31_101',[1,0,1],b*d,b*c+d*d,None),('31_001',[0,0,1],b*d,b*c+d*d,None),('31_110',[1,1,0],b*d,b*c+d*d,None),('31_100',[1,0,0],b*d,b*c+d*d,None),('31_010',[0,1,0],b*d,b*c+d*d,0)]
for name,p,q1,q2,res in directions:
 pivot=next(j for j,x in enumerate(p)if x);ell=[b,c,d][pivot];W=[a*a]+[a*([b,c,d][j]-p[j]*ell)for j in range(3)if j!=pivot]
 for z0 in ([0,1]if res is not None else[0]):
  qs=[q1,q2]
  if res is not None:qs[res]+=z0*a*ell
  models.append((name+'_g'+str(z0),W+qs))
assert len(models)==19 and len(proof['cases'])==19;cases={};identity_count=0;zero_count=0
npfs=[30,29,51,30,30,51,26,0,21,78,112,0,15,51,21,26,126,78,112]
for rec,(name,U),npf in zip(proof['cases'],models,npfs):
 assert rec['name']==name and all(s.expand(s.sympify(q)-v)==0 for q,v in zip(rec['U'],U));n=rec['kernel_dimension'];assert n==(10 if name in ['22_100_g0','22_100_g1','31_100_g0','31_010_g0','31_010_g1']else 7);u=s.symbols('u:'+str(n));Z=s.Matrix.hstack(*map(tensor_quad,U),*K);C=s.Matrix(rec['C']);B=Dinv*C*Dinv
 M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j]),s.I)for j,k in ij]);assert DomainMatrix.from_Matrix(M).convert_to(s.QQ_I).rank()==55-n
 assert len(rec['selected_coordinates'])==n and [C[j,k]for j,k in rec['selected_coordinates']]==list(u);assert cyclic(s.Matrix(list(Z*B*Z.T)),s.I).applyfunc(s.expand)==s.zeros(256,1)
 rr,*_=ring(u,s.QQ);CC=[[rr.from_expr(v)for v in row]for row in C.tolist()]
 @lru_cache(None)
 def pf(ix):
  if not ix:return rr.one
  return sum(((-1)**j*CC[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),rr.zero)
 indices=[ix for ix in combinations(range(11),8)if pf(ix)];assert len(indices)==npf and[list(ix)for ix in indices]==rec['pf_indices'];Ps=[pf(ix).primitive()[1]for ix in indices];rad=[(-1)**j*pf(tuple(k for k in range(5)if k!=j))for j in range(5)];Hs=[sum((rad[j]*CC[j][5+k]for j in range(5)),rr.zero).primitive()[1]for k in range(6)];assert Ps==[rr.from_expr(s.sympify(q))for q in rec['pfaffians']]and Hs==[rr.from_expr(s.sympify(q))for q in rec['H']]
 if 'targets'not in rec:assert all(h==0 for h in Hs);zero_count+=1
 else:
  fc=flint.fmpq_mpoly_ctx.get(list(map(str,u)));pos={str(q):j for j,q in enumerate(u)};zero=fc.constant(0)
  def fp(expr):
   expr=str(expr).replace('**','^').replace(' ','');terms={}
   if expr=='0':return zero
   for term in re.findall(r'[+-]?[^+-]+',expr):
    co=flint.fmpq(-1 if term.startswith('-')else 1);term=term.lstrip('+-');mon=[0]*len(u)
    for tok in term.split('*'):
     mt=re.fullmatch(r'([A-Za-z][A-Za-z0-9]*)(?:\^(\d+))?',tok)
     if mt:mon[pos[mt[1]]]+=int(mt[2]or 1)
     else:co*=flint.fmpq(tok)
    mon=tuple(mon);terms[mon]=terms.get(mon,flint.fmpq(0))+co
   return fc.from_dict(terms)
  def cv(poly):return fc.from_dict({mon:flint.fmpq(str(co))for mon,co in poly.items()})
  PP=list(map(cv,Ps));HH=list(map(cv,Hs));targets=[fp(q['factor'])*HH[q['h']]**q['exponent']for q in rec['targets']];actual=[zero for _ in targets]
  for j,k,q in rec['witness']:assert 0<=j<len(PP)and 0<=k<len(targets);actual[k]+=PP[j]*fp(q)
  assert actual==targets;identity_count+=len(targets)
 cases[name]={'F':(Z*B).applyfunc(s.expand),'H':list(map(lambda h:h.as_expr(),Hs)),'u':u,'targets':rec.get('targets',[])};print('FULL_KERNEL_AND_PFAFFIAN_IDENTITIES_PASS',name,n,len(rec.get('targets',[])),flush=True)
assert identity_count==40 and zero_count==14
# Check the exact meaning of all membership targets, independently of saved coefficients.
required={'22_100_g0':[(j,'u8')for j in[0,1,2,5]]+[(j,'1')for j in[3,4]],'22_100_g1':[(j,f)for j in[0,2]for f in['u9','u8','u7','u3+2*u4']]+[(j,'1')for j in[1,3,4,5]],'31_100_g0':[(j,'1')for j in range(6)],'31_010_g0':[(0,f)for f in['u8','2*u7-u9','u1^2','u3^2','u4^2']]+[(j,'1')for j in range(1,6)],'31_010_g1':[(j,'1')for j in range(6)]}
for name,expected in required.items():assert [(q['h'],q['factor'])for q in cases[name]['targets']]==expected and all(1<=q['exponent']<=4 for q in cases[name]['targets'])
# Full eleven-column quotient and square obstructions, including every zero coefficient.
case=cases['22_100_g0'];u=case['u'];assert case['F'][[5,7,13],:].subs(u[8],0)==s.zeros(3,11)
case=cases['22_100_g1'];u=case['u'];sub={u[9]:0,u[8]:0,u[7]:0,u[3]:-2*u[4]};F=case['F'].subs(sub,simultaneous=True).applyfunc(s.expand);H=[s.factor(h.subs(sub,simultaneous=True))for h in case['H']];assert H==[8*u[4]**2*u[5],0,-4*u[4]*u[5]*u[6],0,0,0];assert F[:,4]==-2*u[4]*tensor_quad(a*a)
case=cases['31_010_g0'];u=case['u'];sub={u[8]:0,u[9]:2*u[7],u[1]:0,u[3]:0,u[4]:0};assert case['F'][[2,8,10],:].subs(sub,simultaneous=True).applyfunc(s.expand)==s.zeros(3,11)
h0,h1=1,2
for n in range(2,14):h0,h1=h1,h0+h1
assert h1==610>s.binomial(16,3)==560
print('FULL_SOURCE_QUOTIENTS_AND_SQUARE_OBSTRUCTION_PASS',flush=True)
# All graph shears act by the Jacobian at the annihilator direction; check the full five-column identity.
vb,vc,vd,t0,s0=s.symbols('vb vc vd t0 s0');vs=s.Matrix([vb,vc,vd]);ga={b:b+vb*a,c:c+vc*a,d:d+vd*a}
for name,p,q1,q2,res in directions:
 pivot=next(j for j,x in enumerate(p)if x);ell=[b,c,d][pivot];W=[a*a]+[a*([b,c,d][j]-p[j]*ell)for j in range(3)if j!=pivot];J=s.Matrix([[s.diff(q,x).subs(dict(zip([b,c,d],p)))for x in[b,c,d]]for q in[q1,q2]]);assert J.rank()==(2 if res is None else 1)
 if res is not None:assert J[res,:]==s.zeros(1,3)and J[1-res,:]!=s.zeros(1,3)
 shift=J*vs;U=W+[q1+t0*a*ell,q2+s0*a*ell];V=W+[q1+(t0+shift[0])*a*ell,q2+(s0+shift[1])*a*ell];ZS=s.Matrix.hstack(*map(tensor_quad,V));ZT=s.Matrix.hstack(*[tensor_quad(s.expand(q.subs(ga,simultaneous=True)))for q in U]);rows=list(ZS.subs(dict.fromkeys([vb,vc,vd,t0,s0],0)).T.rref()[1]);T=ZS[rows,:].inv()*ZT[rows,:];assert(ZS*T-ZT).applyfunc(s.expand)==s.zeros(16,5)and s.expand(T.det())==1
# Local intersection lengths of the two plane pencils and absence of an extra support point.
assert list(s.groebner([d*d,c],c,d).polys)[0].as_expr()==c
assert list(s.groebner([b*d,b+d*d],b,d).polys)==[s.Poly(b+d*d,b,d),s.Poly(d**3,b,d)]
# The complete stabilizer used for the 3+1 direction reduction preserves its pencil.
BB,DD,YY=s.symbols('BB DD YY',nonzero=True);g={b:BB*b,c:DD**2/BB*c+YY*d,d:DD*d};assert s.expand((b*d).subs(g,simultaneous=True)-BB*DD*b*d)==0;assert s.expand((b*c+d*d).subs(g,simultaneous=True)-DD**2*(b*c+d*d)-BB*YY*b*d)==0
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i, c1, finite support of exactly two points, with a plane a=0 through both points such that dim(U intersect aV)=3.','conclusion':'The entire plane-pencil stratum is empty. Every plane through the two support points has intersection dimension1 or2.','constant_kernel_count':19,'identically_deficient_kernels':14,'identity_count':40,'coverage':'Both plane complete-intersection types2+2 and3+1, all annihilator directions, all outside graphs and all zero/nonzero residual graphs.','growth_obstruction':'Two full-source quotients by a single square have degree13 dimension610>560; the remaining non-nilpotent case has an actual square relation.','limitations':['Independent audit and novelty search remain pending.','Two-point plane intersections of dimension1 or2, one-point support, c0, and other global spectra remain incomplete.']};(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: all two-point plane pencils excluded')
