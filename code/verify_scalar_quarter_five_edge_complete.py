"""Complete the five-edge marked projection for scalar Nakayama +/-i."""
from pathlib import Path
from itertools import combinations,permutations
from functools import lru_cache
import json,sympy as s
from sympy.polys.rings import ring
from sympy.polys.matrices import DomainMatrix
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_five_edge_complete'
x=s.Symbol('x');t=s.symbols('t:7');field=s.QQ_I.frac_field(x)
ANN=[[1,2,3,5,6],[1,2,3,4,5,6],[1,2,3,4,5,6],[0,1,2,3,5,6],[0,1,2,3,5,6],[0,2,4,5,6]]

def allowed_den(v):
 den=s.Poly(s.denom(s.cancel(v)),x,extension=s.I)
 for q in[x,x-1,x+1]:
  P=s.Poly(q,x,extension=s.I)
  while den.degree()>0 and den.rem(P).is_zero:den=den.exquo(P)
 return den.degree()==0

def main():
 src=json.loads((ROOT/'certificates/scalar_quarter_four_point_projection_kernels_certificate.json').read_text());assert src['status']=='PASS'
 assert json.loads((ROOT/'certificates/scalar_quarter_symmetric_rank_exact_certificate.json').read_text())['status']=='PASS'
 B=s.Matrix(next(q['B']for q in src['all10_support_charts']if q['case']=='five'));sub={t[2]:(x-2)*t[2],t[3]:x*t[3],t[5]:(x-1)*t[5]-t[1],t[6]:(x-1)*t[6]-t[3]};B=B.subs(sub,simultaneous=True).applyfunc(s.cancel)
 assert B+B.T==s.zeros(11)and all(not s.denom(q).free_symbols for q in B)
 a,b,c,d=Y;Z=s.Matrix.hstack(*map(tensor_quad,[a*c-a*b,a*d-a*b,b*c-a*b,b*d-x*a*b,c*d]),*K)
 for v in t:assert cyclic(s.Matrix(list(Z*B.diff(v)*Z.T)),s.I).applyfunc(s.expand)==s.zeros(256,1)
 recover=[B[0,1]/4,-B[0,4]/4,-B[1,2]/(4*x),B[1,4]/(4*x),B[2,3]/4,B[0,2]/(4*x),B[1,3]/(4*x)];assert list(map(s.cancel,recover))==list(t)
 rr,*_=ring(t,field);BB=[[rr.from_expr(v)for v in row]for row in B.tolist()]
 @lru_cache(None)
 def pf(ix):
  if not ix:return rr.one
  return sum(((-1)**j*BB[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),rr.zero)
 pp=[pf(ix)for ix in combinations(range(11),8)]
 rad=[(-1)**j*pf(tuple(k for k in range(5)if k!=j))for j in range(5)]
 for row in range(5):assert sum((BB[row][j]*rad[j]for j in range(5)),rr.zero)==0
 hh=[sum((rad[j]*BB[j][5+k]for j in range(5)),rr.zero)for k in range(6)]
 witness=json.loads((ROOT/'research_inputs/scalar_quarter_five_edge_quartic_witness.json').read_text());labels=[(j,k)for j in range(6)for k in ANN[j]];assert list(map(tuple,witness['target_labels']))==labels and len(witness['targets'])==len(labels)
 common=s.Poly(s.sympify(witness['common_denominator']),x,domain=s.QQ);assert allowed_den(1/common.as_expr())
 # Clear the common denominator and fixed real/imaginary parity before verification.
 # This avoids repeated rational-function gcd computations inside the 34 identities.
 poly_domain=s.QQ.poly_ring(x);pr,*_=ring(t,poly_domain);pexpr=[q.as_expr()for q in pp]
 units=[s.I if any(s.im(c)!=0 for c in s.Poly(q,*t,x).coeffs())else s.S.One for q in pexpr]
 ppoly=[pr.from_expr(s.expand(q/unit))for q,unit in zip(pexpr,units)]
 for (j,k),rec in zip(labels,witness['targets']):
  target=rr.from_expr(t[k])*hh[j];assert rr.from_expr(s.sympify(rec['target']))==target
  assert len(rec['combination'])==165;cleared=[]
  for value,unit in zip(rec['combination'],units):
   num,den=s.fraction(s.sympify(value));NP=s.Poly(s.expand(num*unit/s.I),x,domain=s.QQ);DP=s.Poly(den,x,domain=s.QQ)
   cleared.append(poly_domain.from_sympy((NP*common.exquo(DP)).as_expr()))
  assert sum((q*c for q,c in zip(ppoly,cleared)),pr.zero)==pr.from_expr(s.expand(target.as_expr()/s.I))*poly_domain.from_sympy(common.as_expr())
 for j,h in enumerate(hh):assert s.expand(h.as_expr().subs({t[k]:0 for k in ANN[j]}))==0
 print('GLOBAL_KERNEL_AND_ALL_GENERIC_ANNIHILATORS_PASS',flush=True)
 # x=1: all six cubic squares vanish modulo the original Pf8 ideal.
 expr=[q.as_expr()for q in pp];hp=[q.as_expr()for q in hh];boundary=[]
 GP=s.groebner([s.expand(q.subs(x,1))for q in expr],*t,extension=s.I)
 assert all(GP.reduce(s.expand(h.subs(x,1)**2))[1]==0 for h in hp)
 boundary.append({'x':1,'pf8_groebner_basis':list(map(str,GP)),'all_six_cubic_squares_in_ideal':True})
 print('PLUS_ONE_EXCLUDED',flush=True)
 # At x=-1 any surviving cubic forces t2=0. A square forces t1*t6=t3*t5.
 aa,bb,ppar,dd,ee,ff,gg=t;minus=[s.expand(q.subs(x,-1))for q in expr];hm=[s.expand(q.subs(x,-1))for q in hp]
 GM=s.groebner(minus,*t,extension=s.I)
 assert all(GM.reduce(s.expand(ppar*h))[1]==0 for h in hm)
 assert GM.reduce(s.expand((bb*gg-dd*ff)**2))[1]==0
 cases=[('f1',{ppar:0,ff:1,dd:bb*gg}),('g1',{ppar:0,ff:0,gg:1,bb:0}),('fg0',{ppar:0,ff:0,gg:0})];branches=[]
 for name,su in cases:
  vv=[v for v in t if v not in su];GB=s.groebner([s.expand(q.subs(su,simultaneous=True))for q in minus],*vv,extension=s.I);H=[s.expand(h.subs(su,simultaneous=True))for h in hm]
  if name=='f1':
   Q=bb*ee-bb-2;expected=[aa*bb+2*aa+bb*ee-bb*gg-bb-2,aa*ee-gg,(bb+1)*Q,(ee-1)*Q,(gg-1)*Q]
   assert list(GB)==list(map(s.expand,expected));GQ=s.groebner(list(GB)+[Q],*vv,extension=s.I);assert all(GQ.reduce(h)[1]==0 for h in H)
   assert all(s.expand(q.subs({aa:1,bb:-1,ee:1,gg:1}))==0 for q in GB)
  elif name=='g1':
   assert list(GB)==[aa*dd+2*aa-dd,aa*ee,dd*ee];assert all(GB.reduce(h)[1]==0 for h in H)
  else:assert all(GB.reduce(s.expand(h*h))[1]==0 for h in H)
  branches.append({'case':name,'substitution':{str(k):str(v)for k,v in su.items()},'groebner_basis':list(map(str,GB))})
 boundary.append({'x':-1,'pf8_groebner_basis':list(map(str,GM)),'all_t2_times_cubics_in_ideal':True,'square_relation':str(bb*gg-dd*ff),'exhaustive_branches':branches})
 print('MINUS_ONE_FULL_COVERAGE_PASS',flush=True)
 # The unique surviving top has a finite apolar algebra with an explicit Koszul filtration.
 BP=B.subs({x:-1,**dict(zip(t,[1,-1,0,-1,1,1,1]))});assert BP.rank()==6 and BP[:5,:].rank()==5;Zm=Z.subs(x,-1);w=s.Matrix(list(Zm*BP*Zm.T));assert cyclic(w,s.I).applyfunc(s.expand)==s.zeros(256,1)
 def basis(M):
  if M.rows==0:return M
  piv=DomainMatrix.from_Matrix(M.T).convert_to(s.QQ_I).rref()[1];return M[list(piv),:]
 def kernel(M):return DomainMatrix.from_Matrix(M).convert_to(s.QQ_I).nullspace().to_Matrix().T
 coord={0:s.ones(1)};words={0:[0]};dims=[1]
 for n in range(1,5):
  M=s.Matrix(4**n,4**(4-n),list(w));rows=DomainMatrix.from_Matrix(M.T).convert_to(s.QQ_I).rref()[1];cols=DomainMatrix.from_Matrix(M[list(rows),:]).convert_to(s.QQ_I).rref()[1];C=(M[:,cols]*M.extract(rows,cols).inv()).applyfunc(s.expand);assert (C*M[list(rows),:]-M).applyfunc(s.expand)==s.zeros(*M.shape);coord[n]=C;words[n]=list(rows);dims.append(len(rows))
 assert dims==[1,4,6,4,1];steps={1:(0,0,1),3:(1,1,3),7:(3,2,7),15:(7,3,15)};ideals={}
 for mask in[0,1,3,7,15]:
  ideals[mask]={0:s.zeros(0,1)}
  for n in range(1,5):
   rows=[4*word+j for word in words[n-1]for j in range(4)if mask>>j&1];ideals[mask][n]=basis(coord[n][rows,:])if rows else s.zeros(0,dims[n])
 for mask,(smaller,letter,target)in steps.items():
  assert ideals[mask][1].rows==ideals[smaller][1].rows+1
  for n in range(4):
   E=(coord[n+1][[4*word+letter for word in words[n]],:]*kernel(ideals[smaller][n+1])).applyfunc(s.expand);rank=len(DomainMatrix.from_Matrix(E).convert_to(s.QQ_I).rref()[1]);T=ideals[target][n];assert T.rows==dims[n]-rank and (T*E).applyfunc(s.expand)==s.zeros(T.rows,E.cols)
  assert ideals[target][4].rows==1
 print('UNIQUE_POINT_APOLAR_KOSZUL_FILTRATION_PASS',flush=True)
 # Intrinsic reduced four-point base forces every graded automorphism to be monomial.
 qs=[a*c-a*b,a*d-a*b,b*c-a*b,b*d+a*b,c*d]
 for i in range(4):
  jac=s.Matrix(qs).jacobian(Y).subs({v:int(j==i)for j,v in enumerate(Y)});assert jac[:,[j for j in range(4)if j!=i]].rank()==3
 h=[1,1,1,1,-1,0];edges=list(combinations(range(4),2));T=s.zeros(12,11)
 for j in range(11):T[j+1,j]=1
 for j in range(5):T[0,j]=-h[j+1]
 B12=T*BP*T.T;actions=[]
 for perm in permutations(range(4)):
  emap=[edges.index(tuple(sorted((perm[i],perm[j]))))for i,j in edges]
  if emap[5]!=5:continue
  r=[h[k]for k in emap];kap=s.Rational(r[0]*r[1],r[3]);ll=[s.S.One,kap/r[0],kap/r[1],kap/r[2]]
  assert all(ll[i]*ll[j]*r[k]==kap*h[k]for k,(i,j)in enumerate(edges))
  P=s.zeros(12)
  for k,(i,j)in enumerate(edges):P[emap[k],k]=ll[i]*ll[j];P[6+emap[k],6+k]=(1 if perm[i]<perm[j]else -1)*ll[i]*ll[j]
  D=P*B12*P.T;scale=next(s.cancel(D[i,j]/B12[i,j])for i in range(12)for j in range(12)if B12[i,j]);assert D==scale*B12
  actions.append({'permutation':perm,'column_scales':ll,'top_scale':scale})
 assert len(actions)==4
 relations=(Zm*BP[:,BP.rref()[1]]).T.rref()[0]
 explicit=[{1:2,4:2,8:-1,9:-1,12:-1,13:1},{2:2,9:-1+s.I,12:-1-s.I,14:1+s.I},{3:2,8:-1-s.I,13:1-s.I,14:1+s.I},{6:2,8:-1+s.I,13:1+s.I,14:-1-s.I},{7:2,9:1+s.I,12:1-s.I,14:1+s.I},{11:1,14:1}]
 ER=s.Matrix([[row.get(j,0)for j in range(16)]for row in explicit]);assert ER.rank()==6 and ER.rref()[0]==relations
 report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Complete five-edge marked four-independent-point c1 projection for scalar +/-i: only x=-1, exactly one ordinary isomorphism class for each sign.','B':B.tolist(),'old_coefficient_substitution':{str(k):str(v)for k,v in sub.items()},'full_kernel_basis_uniform_for_all_nonzero_x':True,'SS_radical':[str(q.as_expr())for q in rad],'six_commutator_cubics':list(map(str,hp)),'generic_annihilator_indices':ANN,'generic_witness_path':'research_inputs/scalar_quarter_five_edge_quartic_witness.json','generic_exceptional_values':[0,1,-1],'boundary_checks':boundary,'unique_point_coefficients':[1,-1,0,-1,1,1,1],'relations_rows':relations.tolist(),'apolar_dimensions':dims,'apolar_basis_words':words,'apolar_coordinates':{n:C.tolist()for n,C in coord.items()},'left_koszul_filtration_steps':steps,'full_graded_automorphism_actions_up_to_common_scalar':actions,'limitations':['The remaining five marked graph supports, other base schemes, c0 and global strata remain open.','This gives one additional class per Nakayama sign, without asserting deformation rigidity.','Independent audit and novelty search remain pending.']}
 (ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2,default=str)+'\n')
 print('PASS: complete five-edge projection, all nonzero parameters and coefficient boundaries; one AS4 class per sign and full graded automorphisms.')
if __name__=='__main__':main()
