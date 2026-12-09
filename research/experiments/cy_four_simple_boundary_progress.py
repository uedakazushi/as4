"""Task235 checkpoint. Reproduce the candidate, its twist, normal quadrics and PBW quotient.
This is a partial calculation, NOT a completed regularity or classification proof.
Run from repository root: SYMPY_GROUND_TYPES=python .venv/bin/python research/experiments/cy_four_simple_boundary_progress.py
"""
from pathlib import Path
import sys,json,itertools
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'code'))
import sympy as s
from sympy.polys.matrices import DomainMatrix
from verify_cy_rankthree_secant_jordan_regular import UnitLinear
from verify_cy_zero_commutators_four_simple_diagonal_open_complete import setup
from verify_triple31_subregular import normalizer,add,scale
from verify_cy_zero_commutators_four_simple_imaginary_boundary_complete import custom_filtration

def data(t):
 R=s.zeros(16,6)
 def put(j,terms):
  for word,v in terms.items():R[4*'abcd'.index(word[0])+'abcd'.index(word[1]),j]=v
 put(0,{'aa':1,'bb':1,'cd':t/16,'dc':t/16})
 put(1,{'ab':1,'ba':1,'cc':-s.Rational(1,16),'dd':-s.Rational(1,16)})
 put(2,{'ac':1,'ca':1});put(3,{'ad':1,'da':-1})
 put(4,{'bc':1,'cb':1,'da':-2*t});put(5,{'bd':1,'db':1})
 Q=s.zeros(16,4);Q[0,0]=Q[15,1]=1;Q[10,2]=1;Q[4,2]=-16*(1+s.I);Q[14,3]=1;Q[11,3]=s.I
 return R,Q

def main():
 t=s.symbols('t');R,Q=data(t);K=s.QQ_I.frac_field(t);linear=UnitLinear(K,[1-t,1+t]);normal=[]
 for stage,rel,indices,sigmas,expected in [(0,R,[0,1],[[1]*4]*2,20),(2,R.row_join(Q[:,:2]),[2,3],[[s.I,-s.I,1,-1],[-1,1,s.I,-s.I]],12)]:
  M=s.Matrix.hstack(s.kronecker_product(rel,s.eye(4)),s.kronecker_product(s.eye(4),rel)).T
  C,free,rep=linear.quotient(DomainMatrix.from_Matrix(M).convert_to(K));assert len(free)==expected
  for j,sigma in zip(indices,sigmas):
   for k in range(4):
    w=s.kronecker_product(Q[:,j],s.eye(4)[:,k])-sigma[k]*s.kronecker_product(s.eye(4)[:,k],Q[:,j]);assert (DomainMatrix.from_Matrix(w.T).convert_to(K)*C).is_zero_matrix
   P=s.diag(*sigma);assert s.Matrix.hstack(rel,s.kronecker_product(P,P)*rel).rank()==rel.rank()
  normal.append({'stage':stage,'cubic_quotient_dimension':len(free),'unit_elimination':rep})
 F=R.row_join(Q);S=s.Matrix.hstack(*F.T.nullspace());pbw={}
 for name,rel in [('finite_quotient',F),('dual',S)]:
  perm=(0,2,1,3);cols=[4*i+j for i in perm for j in perm];rr,piv=rel.T[:,cols].rref();rules={}
  for n,p in enumerate(piv):rules[(cols[p]//4,cols[p]%4)]={(cols[j]//4,cols[j]%4):s.cancel(-rr[n,j]) for j in range(16) if j!=p and rr[n,j]}
  norm,red=normalizer(rules);diamonds=[w for w in itertools.product(range(4),repeat=3) if w[:2] in rules and w[1:] in rules]
  assert all(add(red(w,0),scale(red(w,1),-1))=={} for w in diamonds)
  for rule in rules.values():
   for co in rule.values():assert s.Poly(s.together(co).as_numer_denom()[1],t).degree()==0
  counts=[sum(all(w[j:j+2] not in rules for j in range(n-1)) for w in itertools.product(range(4),repeat=n)) for n in range(6)]
  assert counts==([1,4,6,4,1,0] if name=='finite_quotient' else [1,4,10,20,35,56])
  pbw[name]={'order':perm,'leading_words':[''.join('abcd'[i] for i in w) for w in rules],'diamond_count':len(diamonds),'first_dimensions':counts,'rules':{''.join('abcd'[i] for i in w):{''.join('abcd'[i] for i in v):str(c) for v,c in rr.items()} for w,rr in rules.items()}}
 lam,x,g,U,Km,A,B,C,J,D,original=setup();vals={**dict.fromkeys(x,0),g:s.Rational(1,8),x[0]:1,x[1]:1,x[2]:1,x[5]:1,x[9]:(lam**2-1)/16,x[10]:-s.I*lam**2/(4*(lam+1)),x[16]:-s.I/(4*(lam+1)),x[15]:s.I*lam/(4*(lam+1)),x[11]:s.I*lam/(4*(lam+1)),x[14]:lam**4/(16*(lam+1)**2),x[19]:lam**2/(16*(lam+1)**2),x[20]:1/(16*(lam+1)**2)}
 assert all(s.cancel(v.subs(vals,simultaneous=True))==0 for v in D)
 RR=original.subs(vals,simultaneous=True).applyfunc(s.cancel);k=lam/(4*(lam+1));phi=s.Matrix([[0,0,0,1],[0,0,lam*k,0],[0,k/lam,0,0],[-k*k,0,0,0]]);P=s.Matrix([[1,1,0,0],[0,0,lam,-lam],[0,0,1,1],[s.I*k,-s.I*k,0,0]])
 lu=(U.T*U).inv()*U.T;assert ((s.eye(16)-RR*lu)*s.kronecker_product(phi,phi)*RR).applyfunc(s.cancel)==s.zeros(16,6)
 twisted=s.kronecker_product(P.inv(),P.inv())*s.kronecker_product(s.eye(4),phi)*RR
 assert s.Matrix.hstack(twisted,R.subs(t,(lam-1)/(lam+1))).rank()==6
 flat=custom_filtration(R,K,[1-t,1+t],{})
 for pairing in flat['Frobenius_pairings']:assert linear.isunit(K.from_sympy(s.factor(s.sympify(pairing['determinant']))))
 out={'finite_dual_flat_Frobenius_all_t':flat,'status':'PARTIAL_CALCULATION_PASS_REGULARITY_UNPROVED','domain':'lambda !=0,-1; t=(lambda-1)/(lambda+1), hence t !=1,-1','candidate':{str(k):str(v) for k,v in vals.items()},'twist_automorphism':str(phi),'basis_change':str(P),'normal_quadrics':['a^2','d^2','c^2-16(1+i)ba','dc+i cd'],'normality_checks':normal,'PBW':pbw,'remaining':['Verify finite dual flatness and Frobenius over t^2-1 localization.','Prove t0 dual Koszul via normalizing quadrics in a PBW algebra.','Then generic deformation, Hilbert bounds, primal normal regular sequence, dual normal regular sequence, and Koszul descent.','Write all ordinary isomorphisms and determinant-boundary coverage; independent audit pending.']}
 Path('research/experiments/CY_FOUR_SIMPLE_BOUNDARY_PROGRESS.json').write_text(json.dumps(out,ensure_ascii=False,indent=2)+'\n');print('PARTIAL PASS: normal quadrics, PBW finite quotient and dual, twist identity; regularity still pending')
if __name__=='__main__':main()
