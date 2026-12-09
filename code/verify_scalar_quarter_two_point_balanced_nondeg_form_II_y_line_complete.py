"""Complete ac-correction line: exact original candidates and uniform degree-six exclusion.

The dependency replays all original Pfaffian identities and both zero-chart branches.
A monomial generator change descends the remaining curve to its rational conic.
Generic H6=88 gives the all-closed lower bound by the written finite relation-matrix
specialization proof. No closed-fiber Koszul inference or modular rank is used.
"""
import hashlib,json,sys,time
from pathlib import Path
import sympy as s
sys.path.insert(0,str(Path(__file__).resolve().parent))
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField
from exact_multivariate_hilbert import hilbert
ROOT=Path(__file__).resolve().parents[1]
SLUG='scalar_quarter_two_point_balanced_nondeg_form_II_y_line_complete'
start=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');literal=json.loads(ip.read_text())
assert hashlib.sha256((ROOT/literal['zero_candidate_input']).read_bytes()).hexdigest()==literal['zero_candidate_input_sha256']
import verify_scalar_quarter_two_point_balanced_nondeg_form_II_y_v11_zero_candidates as zero
r,B,F,R=zero.r,zero.B,zero.F,zero.R
u=s.Symbol('u',real=True);T=s.Symbol('T',real=True);Q=s.QQ_I.frac_field(r);QT=s.QQ_I.frac_field(T);Qu=s.QQ_I.frac_field(u);base=GaussianMultivariateFunctionField(u)
powers=literal['generator_powers'];columns=literal['column_powers'];assert powers==[0,1,1,2]and columns==[1,2,3,3,4,2]
def descend(co):
 value=B.to_fraction_field(Q,co)
 def polynomial(pp):
  terms=pp.terms();assert all(int(mon[0])%3==0 for mon,c in terms)
  return sum((s.QQ_I.to_sympy(c)*T**(int(mon[0])//3)for mon,c in terms),s.Integer(0))
 return QT.from_sympy(polynomial(value.numer)/polynomial(value.denom))
Tvalue=16/(1+u*u);hvalue=16*u/(1+u*u);D=s.Poly((u*u-1)*(u*u+1),u,domain=s.QQ_I);newR=[]
for row in range(16):
 i,j=divmod(row,4);newrow=[]
 for k in range(6):
  original=R.data[row][k]*F(B.from_sympy(r**(columns[k]-powers[i]-powers[j])))
  a,b=descend(original.a),descend(original.b)
  expression=s.cancel(QT.to_sympy(a).subs(T,Tvalue)+hvalue*QT.to_sympy(b).subs(T,Tvalue))
  value=Qu.from_sympy(expression);assert value==Qu.from_sympy(s.sympify(literal['rationalized_relations'][row][k],locals={'u':u,'I':s.I}))
  denominator=s.Poly(value.denom.as_expr(),u,domain=s.QQ_I)
  while denominator.degree()>0:
   common=denominator.gcd(D);assert common.degree()>0;denominator=denominator.exquo(common)
  newrow.append(base.from_fraction_field(Qu,value))
 newR.append(newrow)
assert s.cancel(hvalue**2-Tvalue*(16-Tvalue))==0
assert s.cancel((1+u*u)*Tvalue-16)==0
print('PASS_EXACT_GENERATOR_DESCENT_CONIC_RATIONALIZATION_AND_ALL_CLOSED_REGULARITY',flush=True)
primal=[[(i,j,newR[4*i+j][k])for i in range(4)for j in range(4)if newR[4*i+j][k]]for k in range(6)]
H,steps=hilbert(primal,base,6);assert H==[1,4,10,20,35,56,88]
# A6 is the cokernel of the original7680x4096 degree6 relation matrix.
# Its entries are regular on D!=0. Generic rank4008 implies all4009 minors
# vanish identically there. Therefore every closed fiber has dimension>=88.
expected=int(s.binomial(9,3));assert expected==84 and H[6]>expected
report={
 'status':'PASS_COMPLETE_AC_CORRECTION_LINE_ALL_CLOSED_AS4_CLASSIFICATION',
 'scope':literal['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),
 'original_zero_chart_candidate_replay':'Fresh46 original QQ necessities,297 source lifts, all closed curve C/R/W, actual P norm, generic actual dual Frobenius',
 'exact_generator_scaling_powers':powers,'exact_relation_column_scaling_powers':columns,
 'rational_parameter':'u=h/r³; r³=16/(1+u²)',
 'all_closed_rational_relation_open':'(u²-1)*(u²+1)!=0',
 'actual_generic_H_through_6':H,'steps':steps,
 'original_degree6_relation_matrix_shape':[7680,4096],'original_generic_relation_matrix_rank':4008,
 'all_closed_degree6_dimension_lower_bound':88,'target_degree6_dimension':84,
 'all_closed_exclusion_reason':'All original relation entries are regular on the stated open; generic rank is an upper bound for every specialization. This is a lower dimension bound, not an all-fiber pivot or Koszul claim.',
 'complete_AS_families':['A_z for every z','B_r with z=-r²/4 and r(r³-8)(3r³+8)!=0'],
 'fixed_nonzero_z_AS_classes_per_sign':'3 if z³ not in {-1,-1/9}; 2 otherwise',
 'z_zero_AS_classes_per_sign':1,
 'full_isomorphisms':'A_z~A_zprime iff zprime³=z³; B_r~B_rprime iff rprime³=r³; A and B disjoint by original compact u11.',
 'full_graded_automorphisms':'A_0:Gm×mu3; all other allowed A and B:Gm',
 'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched',
 'limitations':['Only the complete ac-correction line in the stated balanced nondegenerate second form; other simultaneous/general corrections and global classification remain open.','Independent mathematical audit and novelty research remain pending.'],
 'elapsed_seconds':time.monotonic()-start,
}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n')
print('PASS_COMPLETE_AC_CORRECTION_LINE_ALL_CLOSED',time.monotonic()-start,flush=True)
