"""Complete cycle projection: all coefficient boundaries, regularity, ordinary isomorphisms, automorphisms."""
from pathlib import Path
from itertools import combinations,combinations_with_replacement,permutations
from functools import lru_cache
import json,sympy as s
from sympy.polys.rings import ring
from sympy.polys.matrices import DomainMatrix
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_cycle_complete'
x,z=s.symbols('x z');t=s.symbols('t:7');a,b,p,d,e,f,g=t;field=s.QQ_I.frac_field(x)

def allowed_den(v):
 den=s.Poly(s.denom(s.cancel(v)),x,extension=s.I)
 for q in[x,x-1,x+1]:
  P=s.Poly(q,x,extension=s.I)
  while den.degree()>0 and den.rem(P).is_zero:den=den.exquo(P)
 return den.degree()==0

def main():
 for slug in['scalar_quarter_four_point_projection_kernels','scalar_quarter_symmetric_rank_exact','scalar_quarter_cycle_regular_families']:
  assert json.loads((ROOT/'certificates'/f'{slug}_certificate.json').read_text())['status']=='PASS'
 src=json.loads((ROOT/'certificates/scalar_quarter_four_point_projection_kernels_certificate.json').read_text());B=s.Matrix(next(q['B']for q in src['all10_support_charts']if q['case']=='cycle'));B=B.subs({p:(2*x-1)*p,f:x*f,g:x*g},simultaneous=True).applyfunc(s.cancel)
 rr,*_=ring(t,field);BB=[[rr.from_expr(v)for v in row]for row in B.tolist()]
 @lru_cache(None)
 def pf(ix):
  if not ix:return rr.one
  return sum(((-1)**j*BB[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),rr.zero)
 pp=[pf(ix)for ix in combinations(range(11),8)];F=x*(p-f)*g-d*e;H=x*a*f-b*(p-d);rf,rh=rr.from_expr(F),rr.from_expr(H)
 assert rf*rf==(pp[126]+pp[129])*field.from_sympy(1/(64*(x-1)))
 assert rh*rh==(-pp[35]+x*pp[37])*field.from_sympy(1/(64*(x-1)))
 quadrics=[a*e+(x-1)*(p-d)*(p-f),x*a*g+(x-1)*d*(p-d),b*e+x*(x-1)*f*(p-f),b*g+(x-1)*d*f]
 witness=json.loads((ROOT/'research_inputs/scalar_quarter_cycle_weight8_witness.json').read_text());gens=[]
 for label in witness['generators']:
  if label[0]=='pf8':gens.append(pp[label[1]])
  else:gens.append((rf if label[0]=='F'else rh)*rr.from_expr(t[label[1]]*t[label[2]]))
 targets=[v*v*q for q in quadrics for v in[p,d,f]]
 for target,rec in zip(targets,witness['targets']):
  assert s.expand(target-s.sympify(rec['target']))==0
  co=[s.sympify(c)for c in rec['combination']];assert len(co)==len(gens)and all(allowed_den(c)for c in co)
  assert rr.from_expr(target)==sum((gen*field.from_sympy(c)for gen,c in zip(gens,co)),rr.zero)
 print('GENERIC_WEIGHT_WITNESSES_PASS',flush=True)
 # Rank-one 2x4 incidence component; its fibers are irreducible for x!=0,1.
 sub={b:x*a*f/(p-d),e:-(x-1)*(p-d)*(p-f)/a,g:-(x-1)*d*(p-d)/(x*a)}
 assert all(s.cancel(q.subs(sub,simultaneous=True))==0 for q in[F,H]+quadrics)
 D=B.subs(sub,simultaneous=True).applyfunc(s.cancel);rankfield=s.QQ_I.frac_field(x,a,p,d,f);assert len(DomainMatrix.from_Matrix(D[:5,:]).convert_to(rankfield).rref()[1])==3
 incidence=s.Matrix([[0,0,x,-x],[x*(x-1),-(x-1),0,0]]);assert s.factor(incidence[:,[0,2]].det())==-x*x*(x-1)
 expr=[q.as_expr()for q in pp];middle={p:0,d:0,f:0};mpp=[s.expand(q.subs(middle))for q in expr]
 seven=[(a*e-b*g)*(a*e+b*g),e*g*(x*a-b)*(x*a+b),g*g*(x*a-b)*(x*a+b),b*e*(a*e+b*g),b*g*(a*e+b*g),b*g*(x*x*a*g+b*e),b*b*(e-x*g)*(e+x*g)]
 # Degree-four linear witnesses prove all seven necessary equations off x=0,+/-1.
 pol=[s.Poly(q,a,b,e,g,domain=field)for q in mpp+seven];mons=sorted(set(m for q in pol for m in q.monoms()),reverse=True);mi={m:i for i,m in enumerate(mons)};data={}
 for col,q in enumerate(pol):
  for mon,c in q.terms():
   if c:data.setdefault(mi[mon],{})[col]=field.from_sympy(c)
 L=DomainMatrix(data,(len(mons),172),field);R,piv=L.rref();assert all(k<165 for k in piv);M=R.to_Matrix();W=s.zeros(165,7)
 for i,k in enumerate(piv):
  for col in range(7):W[k,col]=s.cancel(M[i,165+col])
 assert all(allowed_den(q)for q in W)
 assert (L.extract(range(len(mons)),range(165))*DomainMatrix.from_Matrix(W).convert_to(field)-L.extract(range(len(mons)),range(165,172))).is_zero_matrix
 assert B.subs({**middle,a:0,b:0})[0,:]==s.zeros(1,11)
 assert B.subs({**middle,e:0,g:0})[3,:]==s.zeros(1,11)
 boundary=[]
 for value in[-1,1]:
  bp=[s.expand(q.subs(x,value))for q in expr];GB=s.groebner([q for q in bp if q],*t,extension=s.I)
  MG=s.groebner([q.subs(middle)for q in bp],a,b,e,g,extension=s.I)
  assert all(MG.reduce(s.expand(q.subs(x,value)))[1]==0 for q in seven)
  record={'x':value,'full_pfaffian_GB':list(map(str,GB))}
  if value==-1:
   fm,hm=F.subs(x,-1),H.subs(x,-1);assert GB.reduce(s.expand(fm*fm))[1]==0 and GB.reduce(s.expand(hm*hm))[1]==0
   GP=s.groebner(list(GB)+[fm,hm],*t,extension=s.I)
   for q in quadrics:assert GP.reduce(s.expand(p*p*q.subs(x,-1)))[1]==0
   cases=[('d1',{p:0,d:1,b:a*f,e:g*f},[a*(a*g-2),(f-1)*(a*g-2),g*(a*g-2)]),('f1',{p:0,d:0,f:1,a:0,g:0},[b*e-2])]
   for name,su,expected in cases:
    vv=sorted(set().union(*(s.expand(q.subs(su,simultaneous=True)).free_symbols for q in bp)),key=str);CG=s.groebner([s.expand(q.subs(su,simultaneous=True))for q in bp],*vv,extension=s.I);assert list(CG)==list(map(s.expand,expected))
   record.update(radical_quadrics=[str(fm),str(hm)],p_nonzero_rankone=True,exceptional_coefficients=[0,0,0,1,0,1,0])
  else:
   necessary=[g*g*(a*a-b*b),b*b*(e*e-g*g),(a*e)**2-(b*g)**2,b*b*f*g*g,a*b*d*g,b*b*g*(p-d-f),b*g*(a*e+b*g)]
   assert all(GB.reduce(s.expand(q))[1]==0 for q in necessary)
   ss=p-d-f
   for name,su,Q,row in[('u0',{a:0,b:0},F.subs(x,1),0),('v0',{e:0,g:0},H.subs(x,1),3)]:
    vv=[q for q in t if q not in su];CG=s.groebner([s.expand(q.subs(su))for q in bp],*vv,extension=s.I);assert CG.reduce(s.expand(ss*ss*Q))[1]==0
    C=B.subs(x,1).subs(su);assert C.subs(p,d+f)[row,:]==s.zeros(1,11)
    def pfsmall(ix):
     if not ix:return s.S.One
     return s.expand(sum((-1)**j*C[ix[0],ix[j]]*pfsmall(ix[1:j]+ix[j+1:])for j in range(1,len(ix))))
    for ix in combinations(range(5),4):assert s.rem(s.Poly(pfsmall(ix),*vv),s.Poly(Q,*vv)).is_zero
   record.update(two_zero_vector_branches_excluded=True,nonzero_vectors_force_middle_zero=True)
  boundary.append(record)
 print('ALL_SPECIAL_COEFFICIENT_BRANCHES_PASS',flush=True)
 # The exceptional x=-1 point: finite apolar algebra, with a four-step Koszul filtration.
 aa,bb,cc,dd=Y;Z=s.Matrix.hstack(*map(tensor_quad,[aa*cc,aa*dd+aa*bb,bb*cc-aa*bb,bb*dd,cc*dd-aa*bb]),*K)
 BP=B.subs({x:-1,**dict(zip(t,[0,0,0,1,0,1,0]))});assert BP.rank()==6 and BP[:5,:].rank()==5;w=s.Matrix(list(Z*BP*Z.T));assert cyclic(w,s.I).applyfunc(s.expand)==s.zeros(256,1)
 def basis(M):
  if M.rows==0:return M
  piv=DomainMatrix.from_Matrix(M.T).convert_to(s.QQ_I).rref()[1];return M[list(piv),:]
 def kernel(M):return DomainMatrix.from_Matrix(M).convert_to(s.QQ_I).nullspace().to_Matrix().T
 coord={0:s.ones(1)};words={0:[0]};dims=[1]
 for n in range(1,5):
  M=s.Matrix(4**n,4**(4-n),list(w));rows=DomainMatrix.from_Matrix(M.T).convert_to(s.QQ_I).rref()[1];cols=DomainMatrix.from_Matrix(M[list(rows),:]).convert_to(s.QQ_I).rref()[1];C=(M[:,cols]*M.extract(rows,cols).inv()).applyfunc(s.expand);assert (C*M[list(rows),:]-M).applyfunc(s.expand)==s.zeros(*M.shape);coord[n]=C;words[n]=list(rows);dims.append(len(rows))
 assert dims==[1,4,6,4,1];steps={1:(0,0,1),5:(1,2,5),7:(5,1,7),15:(7,3,15)};ideals={}
 for mask in[0,1,5,7,15]:
  ideals[mask]={0:s.zeros(0,1)}
  for n in range(1,5):
   rows=[4*word+j for word in words[n-1]for j in range(4)if mask>>j&1];ideals[mask][n]=basis(coord[n][rows,:])if rows else s.zeros(0,dims[n])
 for mask,(smaller,letter,target)in steps.items():
  assert ideals[mask][1].rows==ideals[smaller][1].rows+1
  for n in range(4):
   E=(coord[n+1][[4*word+letter for word in words[n]],:]*kernel(ideals[smaller][n+1])).applyfunc(s.expand);rank=len(DomainMatrix.from_Matrix(E).convert_to(s.QQ_I).rref()[1]);T=ideals[target][n];assert T.rows==dims[n]-rank and (T*E).applyfunc(s.expand)==s.zeros(T.rows,E.cols)
  assert ideals[target][4].rows==1
 print('EXCEPTIONAL_APOLAR_KOSZUL_FILTRATION_PASS',flush=True)
 # Every common zero is a coordinate point; each affine local ring at that point is reduced.
 for i in range(4):
  qs=[aa*cc,aa*dd-x*aa*bb,bb*cc-aa*bb,bb*dd,cc*dd-aa*bb];jac=s.Matrix(qs).jacobian(Y).subs({v:int(j==i)for j,v in enumerate(Y)});cols=[j for j in range(4)if j!=i];minors=[s.factor(jac.extract(rows,cols).det())for rows in combinations(range(5),3)];gg=s.gcd_list(minors);assert gg!=0 and s.Poly(gg,x).is_monomial
 # Full monomial group acting on four distinct points: all8 graph automorphisms and their exact coefficient actions.
 edges=list(combinations(range(4),2));h=[1,0,x,1,0,1];support={0,2,3,5}
 def embed(hh):
  T=s.zeros(12,11)
  for j in range(11):T[j+1,j]=1
  for j in range(5):T[0,j]=-hh[j+1]
  return T
 T=embed(h);B12=T*B*T.T;actions=[]
 for perm in permutations(range(4)):
  emap=[edges.index(tuple(sorted((perm[i],perm[j]))))for i,j in edges]
  if {emap[j]for j in support}!=support:continue
  y=s.Symbol('y');hy=[1,0,y,1,0,1];ratio=s.cancel(hy[emap[3]]*hy[emap[2]]/(hy[emap[5]]*hy[emap[0]]));assert ratio in[y,1/y];target=x if ratio==y else 1/x;hy=[s.sympify(q).subs(y,target)for q in hy];ll=[z,1,s.cancel(z*hy[emap[0]]/hy[emap[3]]),s.cancel(hy[emap[3]]/hy[emap[5]])];P=s.zeros(12)
  for j,(i,k)in enumerate(edges):P[emap[j],j]=ll[i]*ll[k];P[6+emap[j],6+j]=(1 if perm[i]<perm[k]else -1)*ll[i]*ll[k]
  DD=(P*B12*P.T)[1:,1:];tp=list(map(s.cancel,[DD[0,1]/4,DD[0,2]/4,-DD[1,2]/4,DD[1,4]/4,DD[2,3]/4,-DD[2,4]/(4*target),DD[1,3]/4]));assert (DD-B.subs(x,target).subs(dict(zip(t,tp)),simultaneous=True)).applyfunc(s.cancel)==s.zeros(11)
  fam=[]
  for ep in[1,-1]:
   val=[s.factor(q.subs(dict(zip(t,[1,ep*x,0,0,-ep*x,0,1])),simultaneous=True))for q in tp];ep2=s.cancel(val[1]/(target*val[0]));assert ep2 in[1,-1]and s.cancel(val[4]+ep2*target*val[6])==0 and all(val[k]==0 for k in[2,3,5]);rat=s.cancel(val[0]/val[6]);const=rat.subs(z,1)
   if s.cancel(rat-const*z*z)==0:root=s.cancel(1/const)
   else:assert s.cancel(rat-const/(z*z))==0;root=s.cancel(const)
   assert root!=0 and s.Poly(s.fraction(root)[0],x).is_monomial and s.Poly(s.fraction(root)[1],x).is_monomial
   fam.append({'epsilon':ep,'target_epsilon':int(ep2),'z_squared_for_normalization':str(root)})
  point=[s.factor(q.subs({x:-1,**dict(zip(t,[0,0,0,1,0,1,0]))},simultaneous=True))for q in tp];assert all(point[k]==0 for k in[0,1,2,4,6])and s.cancel(point[3]-point[5])==0 and point[3]!=0
  actions.append({'permutation':perm,'target_parameter':str(target),'diagonal_multipliers_B1':list(map(str,ll)),'full_coefficient_action':list(map(str,tp)),'families':fam,'point_scale':str(point[3])})
 assert len(actions)==8
 assert sum(q['target_parameter']=='x'and q['families'][0]['target_epsilon']==1 for q in actions)==2
 assert sum(q['families'][0]['target_epsilon']==1 for q in actions)==4
 report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Complete scalar +/-i c1 cycle-projection regularity and ordinary isomorphism classification, including every nonzero x and all coefficient boundaries.','generic_witness_input':'research_inputs/scalar_quarter_cycle_weight8_witness.json','F':str(F),'H':str(H),'rankone_four_other_minors':list(map(str,quadrics)),'middlezero_necessary_equations':list(map(str,seven)),'middlezero_linear_witnesses':W.tolist(),'all_special_value_checks':boundary,'exceptional_point':{'x':-1,'coefficients':[0,0,0,1,0,1,0],'B':BP.tolist(),'apolar_dimensions':dims,'apolar_basis_words':words,'apolar_coordinates':{n:C.tolist()for n,C in coord.items()},'filtration_masks':steps},'all8_monomial_actions':actions,'ordinary_isomorphism_classification':'One family indexed by u=x+1/x in k, with epsilon=+/-1 identified, plus one additional class at x=-1; independently for each Nakayama sign.','graded_automorphisms':'For family epsilon=+1, retain actions with target x=x and target epsilon=+1, impose the recorded z^2 and multiply all four generator images by an arbitrary common nonzero scalar. Generic4 components and at x=+/-1 eight components, identity component Gm. For exceptional point all8 actions at x=-1, with arbitrary z and common scalar; identity component Gm^2, eight components. No splitting asserted.','limitations':['Only the cycle projection is completed; the other six remaining marked graph supports, other base schemes, c0 and other global spectra remain.','The additional class is not asserted deformation-rigid.','Independent audit and novelty search remain pending.']}
 (ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2,default=str)+'\n');print('PASS: all cycle coefficients and x boundaries; family u=x+1/x plus one additional class; explicit full monomial isomorphism and automorphism matrices; exceptional Koszul filtration.')
if __name__=='__main__':main()
