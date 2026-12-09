"""A scalar quarter-turn family on y=x+1: regularity, all parameters, ordinary isomorphisms and graded automorphisms."""
from pathlib import Path
from itertools import combinations,permutations
from functools import lru_cache
import json,sympy as s
from sympy.polys.matrices import DomainMatrix
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_six_edge_line_family'
x,y=s.symbols('x y');t=s.symbols('t:7');field=s.QQ_I.frac_field(x)

def certify_filtration(B,Z,special=None):
 if special is not None:B=B.subs(x,special);Z=Z.subs(x,special)
 w=s.Matrix(list(Z*B*Z.T)).applyfunc(s.cancel);records=[];flats=[]
 def reduced(M):return M.applyfunc(s.cancel)
 @lru_cache(None)
 def unit_factor(poly):
  P=s.Poly(poly,x,extension=s.I)
  if P.is_zero:return False
  for q in[x,x-1,x+1,x-s.I]:
   Q=s.Poly(q,x,extension=s.I)
   while P.degree()>0 and P.rem(Q).is_zero:P=P.exquo(Q)
  return P.degree()==0
 def unit(value):
  n,d=s.fraction(s.cancel(value));assert unit_factor(n)and unit_factor(d)
 def dm(M):return DomainMatrix.from_Matrix(reduced(M)).convert_to(field)
 def rank_data(M):
  M=reduced(M);assert all(unit_factor(s.denom(q))for q in M)
  R,piv=dm(M).rref();rows=list(dm(M[:,piv].T).rref()[1])if piv else [];det=s.factor(M.extract(rows,piv).det());unit(det);records.append({'shape':M.shape,'rows':rows,'cols':list(piv),'minor':str(det)});return R.to_Matrix(),list(piv),rows
 def basis(M):
  if M.rows==0:return M
  _,_,rows=rank_data(M);return M[rows,:]
 def kernel(M):
  R,piv,_=rank_data(M);free=[i for i in range(M.cols)if i not in piv];N=s.zeros(M.cols,len(free))
  for k,j in enumerate(free):
   N[j,k]=1
   for r,i in enumerate(piv):N[i,k]=-R[r,j]
  assert all(unit_factor(s.denom(q))for q in N)and reduced(M*N)==s.zeros(M.rows,len(free));return N
 coords={0:s.ones(1)};words={0:[0]};dims=[1]
 for n in range(1,5):
  M=s.Matrix(4**n,4**(4-n),list(w));sample=M.subs(x,2).applyfunc(s.expand);rows=list(DomainMatrix.from_Matrix(sample.T).convert_to(s.QQ_I).rref()[1]);cols=list(DomainMatrix.from_Matrix(sample[rows,:]).convert_to(s.QQ_I).rref()[1]);det=s.factor(M.extract(rows,cols).det());unit(det);C=reduced(M[:,cols]*M.extract(rows,cols).inv());assert reduced(C*M[rows,:]-M)==s.zeros(*M.shape);coords[n]=C;words[n]=rows;dims.append(len(rows));flats.append({'degree':n,'rows':rows,'cols':cols,'minor':str(det)})
 assert dims==[1,4,6,4,1]
 a,b,c,d=[s.eye(4)[i,:]for i in range(4)];u=s.Matrix([[1,0,1,x]]);v=s.Matrix([[0,1,1,1]]);q=s.Matrix([[1,1,1-s.I,0]]);ww=s.Matrix([[0,1,s.I,s.I]])
 spaces={'0':s.zeros(0,4),'C':c,'D':d,'CD':c.col_join(d),'ACD':a.col_join(c).col_join(d),'ALL':s.eye(4),'L':q.col_join(d),'UV':u.col_join(v),'U':u,'V':v,'UW':u.col_join(ww),'M':s.Matrix([[1,0,0,0],[0,1,0,1-x],[0,0,1,x]])}
 if special is not None:spaces={k:S.subs(x,special)for k,S in spaces.items()}
 ideals={}
 for name,S in spaces.items():
  ideals[name]={0:s.zeros(0,1)}
  for n in range(1,5):
   products=[sum((S[row,k]*coords[n][4*word+k,:]for k in range(4)),s.zeros(1,dims[n]))for word in words[n-1]for row in range(S.rows)];ideals[name][n]=basis(reduced(s.Matrix.vstack(*products)))if products else s.zeros(0,dims[n])
 steps=[('C','0',c,'C'),('D','0',d,'D'),('CD','C',d,'L'),('ACD','CD',a,'M'),('ALL','ACD',b,'ALL'),('L','D',q,'UV'),('UV','U',v,'UW'),('U','0',u,'V'),('V','0',v,'U'),('UW','U',ww,'CD'),('M','UV',a,'ACD')]
 if special is not None:steps=[(I,J,ell.subs(x,special),KK)for I,J,ell,KK in steps]
 for I,J,ell,KK in steps:
  assert spaces[I].rows==spaces[J].rows+1 and reduced(spaces[J]*kernel(spaces[I]))==s.zeros(spaces[J].rows,4-spaces[I].rows)
  assert len(rank_data(spaces[J].col_join(ell))[1])==spaces[I].rows and reduced(ell*kernel(spaces[I]))==s.zeros(1,4-spaces[I].rows)
  for n in range(4):
   mul=s.Matrix.vstack(*[sum((ell[k]*coords[n+1][4*word+k,:]for k in range(4)),s.zeros(1,dims[n+1]))for word in words[n]]);E=reduced(mul*kernel(ideals[J][n+1]));rank=len(rank_data(E)[1]);T=ideals[KK][n];assert T.rows==dims[n]-rank and reduced(T*E)==s.zeros(T.rows,E.cols)
  assert ideals[KK][4].rows==1
 return {'specialization':str(special),'dimensions':dims,'flattening_unit_minors':flats,'basis_words':words,'coordinates':{n:C.tolist()for n,C in coords.items()},'spaces':{k:S.tolist()for k,S in spaces.items()},'steps':[{'I':I,'J':J,'ell':list(ell),'K':KK}for I,J,ell,KK in steps],'unit_minors':records,'generic_excluded_values':['0','1','-1','I']if special is None else []}

def main():
 src=json.loads((ROOT/'certificates/scalar_quarter_four_point_projection_kernels_certificate.json').read_text());five=json.loads((ROOT/'certificates/scalar_quarter_five_edge_complete_certificate.json').read_text());assert src['status']==five['status']=='PASS'
 coeff=[s.Rational(1,4),-s.Rational(1,4),0,-1/(4*x),-1/(4*x),1/(4*x),1/(4*x)];B=s.Matrix(next(r['B']for r in src['all10_support_charts']if r['case']=='six')).subs(y,x+1).subs(dict(zip(t,coeff)),simultaneous=True).applyfunc(s.cancel)
 assert all(s.Poly(s.denom(q),x,extension=s.I).is_monomial for q in B)
 a,b,c,d=Y;qs=[a*c-a*b,a*d-a*b,b*c-a*b,b*d-x*a*b,c*d-(x+1)*a*b];Z=s.Matrix.hstack(*map(tensor_quad,qs),*K);w=s.Matrix(list(Z*B*Z.T));assert cyclic(w,s.I).applyfunc(s.cancel)==s.zeros(256,1)
 @lru_cache(None)
 def pf(ix):
  if not ix:return field.one
  return sum(((-1)**j*field.from_sympy(B[ix[0],ix[j]])*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),field.zero)
 assert all(pf(ix)==0 for ix in combinations(range(11),8))
 rad=[(-1)**j*pf(tuple(k for k in range(5)if k!=j))for j in range(5)];assert [field.to_sympy(q)for q in rad]==[2/x**2,2/x,2/x,2/x,0]
 H=[sum((rad[j]*field.from_sympy(B[j,5+k])for j in range(5)),field.zero)for k in range(6)];assert [field.to_sympy(q)for q in H]==[0,4*s.I/x,-4*s.I/x**2,-4*s.I/x**2,4*s.I/x**2,0]
 assert pf((0,1,2,3,4,6))!=0
 gen=certify_filtration(B,Z);print('GENERIC_UNIFORM_KOSZUL_FILTRATION_PASS',flush=True)
 special_i=certify_filtration(B,Z,s.I);print('X_I_KOSZUL_FILTRATION_PASS',flush=True)
 F5=s.Matrix(five['B']).subs({x:-1,**dict(zip(t,[1,-1,0,-1,1,1,1]))});assert B.subs(x,-1)==F5/4
 R1=Z.subs(x,1)*B.subs(x,1)[:,[0,1,2,3,4,6]];M=s.kronecker_product(s.eye(4),R1).row_join(s.kronecker_product(R1,s.eye(4)));rank=len(DomainMatrix.from_Matrix(M.applyfunc(s.expand)).convert_to(s.QQ_I).rref()[1]);assert rank==42
 print('FIVE_EDGE_BOUNDARY_AND_NONREGULAR_X1_PASS',flush=True)
 # All coordinate points are reduced, with constant nonzero Jacobian minors.
 jacobian=[]
 for k in range(4):
  J=s.Matrix(qs).jacobian(Y).subs({v:int(j==k)for j,v in enumerate(Y)});cols=[j for j in range(4)if j!=k];mins=[s.factor(J.extract(rows,cols).det())for rows in combinations(range(5),3)];assert any(v!=0 and not v.free_symbols for v in mins);jacobian.append(list(map(str,mins)))
 edges=list(combinations(range(4),2));h=[1,1,1,1,x,x+1]
 def embed(hh):
  T=s.zeros(12,11)
  for j in range(11):T[j+1,j]=1
  for j in range(5):T[0,j]=-hh[j+1]
  return T
 T=embed(h);B12=T*B*T.T;actions=[]
 for perm in permutations(range(4)):
  emap=[edges.index(tuple(sorted((perm[i],perm[j]))))for i,j in edges]
  for target in[x,1/x]:
   hy=[1,1,1,1,target,target+1];r=[s.sympify(hy[k])for k in emap];kap=s.cancel(r[0]*r[1]/r[3]);ll=list(map(s.cancel,[1,kap/r[0],kap/r[1],kap/r[2]]))
   if any(s.cancel(ll[i]*ll[j]*r[k]-kap*h[k])!=0 for k,(i,j)in enumerate(edges)):continue
   P=s.zeros(12)
   for j,(i,k)in enumerate(edges):P[emap[j],j]=ll[i]*ll[k];P[6+emap[j],6+j]=(1 if perm[i]<perm[k]else -1)*ll[i]*ll[k]
   DD=(P*B12*P.T).applyfunc(s.cancel);TT=embed(hy);targetB=(TT*B.subs(x,target)*TT.T).applyfunc(s.cancel);scale=s.cancel(DD[1,2]);assert scale!=0 and(DD-scale*targetB).applyfunc(s.cancel)==s.zeros(12)
   actions.append({'permutation':perm,'target_parameter':str(target),'column_scales':list(map(str,ll)),'top_scale':str(s.factor(scale))})
 assert len(actions)==8 and sum(r['target_parameter']=='x'for r in actions)==4
 report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Constructed y=x+1 family only: AS4 exactly for x nonzero and x!=1, with x=-1 equal to the five-edge class; complete ordinary isomorphisms and graded automorphisms within this family. Not full six-edge coefficient coverage.','old_six_kernel_coefficients':list(map(str,coeff)),'B':B.tolist(),'Z':Z.tolist(),'SS_radical':[str(field.to_sympy(q))for q in rad],'six_commutator_cubics':[str(field.to_sympy(q))for q in H],'all_pf8_zero':True,'generic_filtration':gen,'exceptional_i_filtration':special_i,'x_minus1_F5_top_ratio':'1/4','x1_cubic_relation_matrix_rank':42,'x1_A3_dimension':22,'coordinate_point_jacobian_minors':jacobian,'monomial_isomorphism_actions':actions,'ordinary_isomorphism':'xprime=x or 1/x; equivalent to equality of u=x+1/x in k minus {2}.','graded_automorphisms':'Identity component Gm and four components for every regular member; use target=x actions away from x=-1 and formal283 at x=-1.','limitations':['All other six-edge coefficients and parameter loci, including projection x=y=1, remain open.','The remaining marked supports, other base schemes, c0 and global strata remain open.','Independent audit and novelty search remain pending.']}
 (ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2,default=str)+'\n');print('PASS: whole constructed family, all special values, finite Koszul filtrations, cubic obstruction at x1, complete within-family ordinary isomorphisms and graded automorphisms.')
if __name__=='__main__':main()
