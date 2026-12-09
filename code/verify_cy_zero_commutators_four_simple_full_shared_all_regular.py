"""All-specialization P regularity via a cyclic apolar Koszul filtration."""
from pathlib import Path
import sys,json,itertools,sympy as s
from exact_gaussian_hilbert import GaussianField
from exact_multivariate_hilbert import quotient
from cy_four_simple_rank_two_exact import to_sympy,strip_known_units
from verify_cy_zero_commutators_four_simple_diagonal_open_complete import setup
from verify_cy_zero_commutators_four_simple_full_shared_invertible_reduction import normal
la,x,g,U,Km,A,B,C,J,D,R=setup();r=s.symbols('r');ap=2*la**2+2*la+1;bp=2*la+1;dp=ap-bp*r;ep=(la+1)*r-ap;fp=ap*r-2*la*ap-1
RR=R.subs(normal(la,r,x,g,1),simultaneous=True).applyfunc(s.cancel);K=GaussianField([la,r]);allowed=[la,la+1,r-1,ap,dp];up=[K.base.from_sympy(v).n for v in allowed]
rr=[[K.from_sympy(RR[i,j]) for j in range(6)] for i in range(16)]
def unit(v):
 if not v:return False
 norm=v.a*v.a+v.b*v.b;small=strip_known_units(norm,up)
 return small.n.is_constant() and small.d.is_constant()
def regular(v):
    for f in [v.a,v.b]:
        denominator=f.d
        for u in up:
            while not (common:=denominator.gcd(u)).is_constant():denominator=denominator//common
        if not denominator.is_constant():return False
    return True
assert all(regular(v) for row in rr for v in row)
def transpose(m):return [list(row) for row in zip(*m)]
def mul(a,b):return [[sum((a[i][k]*b[k][j] for k in range(len(b))),K.zero) for j in range(len(b[0]))] for i in range(len(a))]
def det(matrix):
 rows=[list(row) for row in matrix];n=len(rows);value=K.one
 for col in range(n):
  indices=[j for j in range(col,n) if rows[j][col]]
  if not indices:return K.zero
  j=indices[0]
  if j!=col:rows[j],rows[col]=rows[col],rows[j];value=-value
  pivot=rows[col][col];value=value*pivot
  for j in range(col+1,n):
   if not rows[j][col]:continue
   ratio=rows[j][col]/pivot
   for k in range(col+1,n):rows[j][k]=rows[j][k]-ratio*rows[col][k]
   rows[j][col]=K.zero
 return value

SELECTED_MINORS={
 '0True':([1,2,3],[0,1,2]),'0False':([1,2,3],[0,1,2]),
 '1True':([0,2,3],[0,1,3]),'1False':([0,2,3],[0,1,3]),
 '2True':([0,1,3],[0,1,2]),'2False':([0,1,3],[0,1,2]),
 '3True':([0,1,2],[0,1,2]),'3False':([0,1,2],[0,1,2]),
 'A':([1,2,3,4,6],[0,1,2,3,5]),'B':([0,1,3,4,5],[0,1,2,3,5]),
 'C':([0,1,2,3,4],[0,1,2,3,4]),'D':([0,1,2,3,4],[0,1,2,3,5])}

def universal_rank(matrix,rank,label):
    assert all(regular(v) for row in matrix for v in row)
    data={i:{j:v for j,v in enumerate(row) if v} for i,row in enumerate(matrix)}
    coord,free,piv=quotient(data,len(matrix[0]),K);assert len(piv)==rank
    rows,cols=SELECTED_MINORS[label]
    value=det([[matrix[i][j] for j in cols] for i in rows]);assert unit(value)
    norm=value.a*value.a+value.b*value.b
    print('UNIFORM_RANK',label,rank,'PASS',flush=True)
    return {'rank':rank,'rows':rows,'columns':cols,'determinant_norm':str(to_sympy(norm,K.base.variables))}

axes=[[K.one if i==j else K.zero for j in range(4)] for i in range(4)]
w=[1,0,8*la*(-1+s.I)/(2*la+1+s.I),-8*(1+s.I)*(la+1)/(2*la+1+s.I)]
z=[1,-8*s.I*(2*la+1+s.I)/(2*la+1-s.I),8*la*(1+s.I)/(2*la+1-s.I),0]
w=[K.from_sympy(s.sympify(v)) for v in w];z=[K.from_sympy(s.sympify(v)) for v in z]
AA=[axes[0],axes[1]];BB=[axes[2],axes[3]];CC=[w,axes[1]];DD=[z,axes[3]]
def product(v,left=True):return [[sum((v[i]*rr[4*i+j if left else 4*j+i][k] for i in range(4)),K.zero) for k in range(6)] for j in range(4)]
def ideal2(W):return [row for v in W for row in product(v)]
report={}
for i,v in enumerate(axes):
 for left in [True,False]:report[str(i)+str(left)]=universal_rank(product(v,left),3,str(i)+str(left))
for tag,W in [('A',AA),('B',BB),('C',CC),('D',DD)]:report[tag]=universal_rank(ideal2(W),5,tag)
assert all(regular(v) for row in [w,z] for v in row)
for tag,Jv,v,plane in [('A',axes[0],axes[1],CC),('C',axes[1],w,BB),('B',axes[2],axes[3],DD),('D',axes[3],z,AA)]:
 matrix=product(Jv)+mul(plane,product(v));data={i:{j:a for j,a in enumerate(row) if a} for i,row in enumerate(matrix)}
 _,_,piv=quotient(data,6,K);assert len(piv)==3
 print('COLON_INCLUSION',tag,'PASS',flush=True)
qA=s.Matrix([[0,0,0,0],[0,0,0,0],[-16*la*(la+1)/dp,2*s.I*la*(la+1)/dp,0,0],[-8*s.I,1,0,0]])
qB=s.Matrix([[0,0,16*la*(la+1)/dp,-8*s.I],[0,0,-2*s.I*la*(la+1)/dp,1],[0,0,0,0],[0,0,0,0]])
LU=(U.T*U).inv()*U.T
for q in [qA,qB]:
 vv=q.reshape(16,1);co=LU*vv;assert (RR*co-vv).applyfunc(s.cancel)==s.zeros(16,1)
assert s.cancel(qA[[2,3],[0,1]].det()+32*la*(la+1)/dp)==0
assert s.cancel(qB[[0,1],[2,3]].det()-32*la*(la+1)/dp)==0
print('P_RANK_TWO_FORMS_PASS',flush=True)
# Concise cyclic quartic -> apolar Frobenius algebra14641 at every parameter.
assert (LU*RR).applyfunc(s.cancel)==s.eye(6)
assert all(s.cancel((RR[4*i+j,k]+RR[4*j+i,k])/2-U[4*i+j,k])==0 for i in range(4) for j in range(4) for k in range(6))
aa=[[K.from_sympy(A[i,j]) for j in range(6)] for i in range(6)];W=mul(mul(rr,aa),transpose(rr))
for i,j,k,l in itertools.product(range(4),repeat=4):assert W[4*i+j][4*k+l]==-W[4*l+i][4*j+k]
contractions=s.Matrix([[U[4*i+j,k] for i in range(4)] for j in range(4) for k in range(6)]);assert contractions.rank()==4
print('P_CYCLIC_APOLAR_CONCISENESS_PASS',flush=True)

assert all(RR[5*i,j]==0 for i in range(4) for j in range(6))
assert s.factor(A.det())==-la**2*(la+1)**2/64
negative=R.subs(normal(la,r,x,g,-1),simultaneous=True)
assert all(s.cancel(v.xreplace({s.I:-s.I})-q)==0 for v,q in zip(RR,negative))
root=Path(__file__).resolve().parents[1]
for slug in ['full_shared_invertible_reduction','singular_rank_one_excluded','singular_rank_two_excluded','adjacent_shared_all_regular']:
    assert json.loads((root/'certificates'/('cy_zero_commutators_four_simple_'+slug+'_certificate.json')).read_text())['status']=='PASS'
out={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched',
 'scope':'Every P normal form with lambda*(lambda+1)*(r-1)*a*d!=0, including e=0/f=0 boundary values; both signs and every algebraic parameter.',
 'parameter_units':list(map(str,allowed)),'additional_full_shared_units':[str(ep),str(fp)],
 'universal_ranks':report,
 'new_linear_generators':{'w':['1','0','8*lambda*(-1+i)/(2*lambda+1+i)','-8*(1+i)*(lambda+1)/(2*lambda+1+i)'],
                          'z':['1','-8*i*(2*lambda+1+i)/(2*lambda+1-i)','8*lambda*(1+i)/(2*lambda+1-i)','0']},
 'plane_colon_cycle':['(aE:b)=C','(bE:w)=B','(cE:d)=D','(dE:z)=A'],
 'rank_two_forms':{'A':str(qA),'B':str(qB)},
 'rank_two_determinants':[str(-32*la*(la+1)/dp),str(32*la*(la+1)/dp)],
 'apolar_algebra':{'two_plus_two_rank':6,'one_plus_three_rank':4,'three_plus_one_rank':4,
                  'dimensions':[1,4,6,4,1],
                  'conciseness_argument':'A first-slot contraction kernel of cyclic W also kills the second slot. Since im(W_22)=im(R), it kills both slots of R, hence Sym(R)=U. The common contraction matrix of U has constant rank4.',
                  'no_quadraticity_assumed':'The full tensor annihilator defines the finite Frobenius apolar algebra. Its bilinear products match R. The verified filtration proves it Koszul, hence quadratic, identifying it with the quadratic dual.'},
 'filtration':'Four coordinate principal ideals; A=ab,B=cd,C=bw,D=dz; all hyperplane ideals containing A1 or B1;0 and E_plus.',
 'uniform_minor_method':'The displayed symbolic minor has norm under i->-i a unit in the real-coefficient parameter localization. No numerical or finite-field specialization is used by this verifier.',
 'conclusion':'Every allowed P is Koszul four-dimensional CY AS-regular with Hilbert series(1-t)^-4. Together with244,247,248, this completes the full-shared-support stratum.',
 'isomorphism_and_automorphisms':'Exactly the four ordinary parameter transformations of244; graded automorphisms are scalars at every allowed value.',
 'limitations':['Other supports/geometric/Nakayama strata, independent audit, novelty and complete global classification remain open.']}
(root/'certificates/cy_zero_commutators_four_simple_full_shared_all_regular_certificate.json').write_text(json.dumps(out,ensure_ascii=False,indent=2)+'\n')
print('PASS: all P parameters are Koszul CY AS4; full-shared stratum completely classified')
