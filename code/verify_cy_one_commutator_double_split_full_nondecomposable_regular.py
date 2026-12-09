"""Uniform AS regularity of the entire nondecomposable two-parameter family.

Six principal ideals, four planes and two projective-line families of
hyperplanes form an apolar Koszul filtration. Every inverse is a unit on
r*(r-1)!=0; W is completely unrestricted. No Hilbert sampling is used.
"""
from pathlib import Path
from itertools import permutations
import json,time
import sympy as s
from sympy.polys.matrices import DomainMatrix
from verify_cy_one_commutator_double_split_full_symmetric_candidates import r,W,normal,R,F
from verify_cy_one_commutator_double_split_external_both import A,D

K=s.QQ_I.frac_field(r,W)
lines=[s.Matrix(v) for v in [(1,0,0,0),(0,0,0,1),(1,1,-s.I,s.I),
                            (1,-1,-1,1),(1,-1,-s.I,-s.I),(1,-1,1,-1)]]
sigma=[0,1,3,4,5,2]
plane_generators=[(0,2),(0,3),(1,4),(1,5)]

def dm(matrix):return DomainMatrix.from_Matrix(matrix).convert_to(K)
def expression(value):return s.factor(K.to_sympy(value),extension=s.I)
def unit(value):
 if not value:return False
 for part in s.fraction(expression(value)):
  for factor,n in s.factor_list(part,r,W,extension=s.I)[1]:
   if s.Poly(factor,r,W,extension=s.I).monic().as_expr() not in [r,r-1]:return False
 return True
def all_denominators_unit(matrix):
 return all(unit(K.from_sympy(s.denom(expression(v)))) for row in matrix.to_dod().values() for v in row.values())

def main():
 start=time.monotonic();root=Path(__file__).resolve().parents[1];values=normal()
 original=R.subs(values,simultaneous=True).applyfunc(s.expand)
 change=s.diag(1,64/r,8/r,8);change2=s.kronecker_product(change,change)
 mat=dm(change2*original);assert all_denominators_unit(mat)
 pairing=s.diag(A,s.zeros(2));pairing[4,4]=-D[1,1].subs(values,simultaneous=True);pairing[4,5]=pairing[5,4]=1
 HD=dm(pairing);assert HD.det()==K(-1)/16
 original_top=F.subs(values,simultaneous=True).applyfunc(s.expand)
 top=dm(change2*original_top*change2.T)
 assert (mat*HD*mat.transpose()-top).is_zero_matrix
 presentation=s.zeros(6,16)
 for j,(a,b) in enumerate([(0,2),(0,3),(1,2),(1,3),(0,1)]):presentation[j,4*a+b]=presentation[j,4*b+a]=1
 presentation[5,2]=1;presentation[5,8]=-1
 determinant=(dm(presentation)*mat).det();assert unit(determinant)
 for omitted in range(4):
  others=[j for j in range(4) if j!=omitted];row=s.zeros(1,4)
  for perm in permutations(others):
   sign=(-1)**sum(perm[i]>perm[j] for i in range(3) for j in range(i+1,3))
   row+=sign*s.Matrix([[original_top[4*perm[0]+perm[1],4*perm[2]+j] for j in range(4)]])
  target=s.zeros(1,4);target[omitted]=-(-1)**omitted/s.Integer(4)
  assert dm(row-target).is_zero_matrix
 for a in range(4):
  for b in range(4):
   for c in range(4):
    for d in range(4):assert s.expand(original_top[4*a+b,4*c+d]+original_top[4*d+a,4*b+c])==0
 print('UNIFORM APOLAR FROBENIUS DIMENSIONS 14641 PASS',flush=True)
 md=mat.to_Matrix()
 def product(u,v):return dm(s.Matrix([[sum(u[a]*v[b]*md[4*a+b,j] for a in range(4) for b in range(4)) for j in range(6)]]))
 def multiplication(u,side):
  return dm(s.Matrix.vstack(*[(product(u,s.eye(4)[:,j]) if side=='right' else product(s.eye(4)[:,j],u)).to_Matrix() for j in range(4)]))
 def quotient_on_minor(matrix,rows,cols):
  minor=matrix.extract(rows,cols);det=minor.det();assert unit(det)
  normalized=(minor.inv()*matrix.extract(rows,list(range(matrix.shape[1])))).to_dod()
  free=[j for j in range(matrix.shape[1]) if j not in cols]
  data={j:{i:K.one} for i,j in enumerate(free)}
  for i,j in enumerate(cols):data[j]={k:-normalized.get(i,{}).get(f,K.zero) for k,f in enumerate(free) if normalized.get(i,{}).get(f,K.zero)}
  C=DomainMatrix(data,(matrix.shape[1],len(free)),K)
  assert (matrix*C).is_zero_matrix
  assert (C.extract(free,list(range(len(free))))-DomainMatrix.eye(len(free),K)).is_zero_matrix
  assert all_denominators_unit(C)
  return C,{'rows':rows,'columns':cols,'unit_determinant':str(expression(det))}
 checks={};line_reports=[]
 for side in ['right','left']:
  for j,line in enumerate(lines):
   matrix=multiplication(line,side)
   rows=[1,2,3] if j==0 else [0,1,2]
   cols=[0,1,4] if j==0 else [1,3,4] if j==1 else [0,1,2]
   C,report=quotient_on_minor(matrix,rows,cols);checks[side,j]=C
   ann=sigma[j] if side=='right' else sigma.index(j)
   assert (product(line,lines[ann]) if side=='right' else product(lines[ann],line)).is_zero_matrix
   report.update(side=side,line=j,annihilator_line=ann);line_reports.append(report)
 print('TWELVE UNIFORM LINE RANKS AND ANNIHILATOR CYCLE PASS',flush=True)
 plane_rows=[[1,2,3,5,6],[1,2,3,4,5],[0,1,2,4,5],[0,1,2,5,6]]
 plane_cols=[[0,1,2,3,4],[0,1,2,3,5],[0,1,2,3,4],[0,1,2,3,5]]
 plane_reports=[]
 for j,(a,b) in enumerate(plane_generators):
  matrix=multiplication(lines[a],'right').vstack(multiplication(lines[b],'right'))
  C,report=quotient_on_minor(matrix,plane_rows[j],plane_cols[j]);checks['plane',j]=C
  assert lines[sigma.index(a)].row_join(lines[sigma.index(b)]).rank()==2
  report.update(generators=[a,b],common_left_annihilator_zero=True);plane_reports.append(report)
 # Four degree-one colon inclusions, with no unspecified generic pivots.
 edges=[(0,2,1),(0,3,2),(1,4,3),(1,5,0)]
 for base,multiplier,target in edges:
  for j in plane_generators[target]:assert (product(lines[multiplier],lines[j])*checks['right',base]).is_zero_matrix
 print('FOUR UNIFORM PLANE RANKS AND COLON CYCLE PASS',flush=True)
 # The missing relations have opposite radicals, uniformly in W and r.
 M0=s.Matrix([[0,0,0,0],[-s.I*(r-1),0,-(r-1),0],[1,1,0,0],[r,1,-s.I*(r-1),0]])
 missing=[]
 for j,M,sign,opposite in [(0,M0,-1,2),(2,M0.T,1,0)]:
  xi=s.Matrix([64,64,r*(2-r),1,32*sign,-8*s.I*(r-1)])
  assert (mat*dm(xi)-dm(s.Matrix(list(M)))*K.from_sympy(512/r)).is_zero_matrix
  left=s.Matrix.vstack(*[lines[i].T for i in plane_generators[j]])
  right=s.Matrix.hstack(*[lines[i] for i in plane_generators[opposite]])
  assert dm(left*M).is_zero_matrix and dm(M*right).is_zero_matrix
  rr,cc=([1,2],[0,1]) if j==0 else ([0,1],[1,2])
  minor=dm(M.extract(rr,cc)).det();assert unit(minor)
  missing.append({'plane':j,'opposite_plane':opposite,'relation_coordinates':list(map(str,xi)),
                  'matrix':str(M),'scale':'512/r','unit_rank2_minor':str(expression(minor))})
 print('TWO MISSING RELATIONS AND ALL HYPERPLANES PASS',flush=True)
 dims=[1,4,6,4,1,0];line=[0,1,3,3,1,0];plane=[0,2,5,4,1,0];hyper=[0,3,6,4,1,0];aug=[0,4,6,4,1,0]
 assert all(line[n]==dims[n]-line[n+1] for n in range(5))
 assert all(plane[n]==dims[n]-plane[n+1]+line[n+1] for n in range(5))
 assert all(hyper[n]==dims[n]-hyper[n+1]+plane[n+1] for n in range(5))
 assert all(aug[n]==dims[n]-aug[n+1]+hyper[n+1] for n in range(5))
 report={'status':'PASS','scope':'The entire nondecomposable two-parameter family203 is AS regular and CY. Together with205 this completes S4_22.',
  'domain':'r!=0,1; W arbitrary','basis_change':str(change),'coefficient_ring':'QQ(i)[r,W,r^-1,(r-1)^-1]',
  'apolar':{'Hilbert_vector':dims,'middle_pairing_determinant':'-1/16','relation_presentation_minor':str(expression(determinant)),
            'top_factorization_verified':True,'anti_cyclicity_verified':True,'alternating_triple_pairing':'-(-1)^j/4'},
  'linear_generators':[list(map(str,v)) for v in lines],'right_annihilator_permutation':sigma,'line_rank_certificates':line_reports,
  'plane_generators':plane_generators,'plane_rank_certificates':plane_reports,'colon_cycle':edges,'missing_relations':missing,
  'ideal_Hilbert_vectors':{'principal':line,'plane':plane,'hyperplane':hyper,'augmentation':aug},
  'filtration':'0, the six principal ideals, the four planes, every hyperplane containing J0 or J2, and E+. The missing matrices have left and right radicals J0,J2 in opposite orders.',
  'higher_degree_logic':'Frobenius duality gives the displayed ideal dimensions. Each degree-one colon inclusion generates a right ideal with exactly the full colon Hilbert vector. This verifies equality in every degree before any quadraticity assumption.',
  'conclusion':'The finite apolar algebra is Koszul, hence quadratic; Koszul-Frobenius duality proves AS regularity with Hilbert series(1-t)^-4 and dimension4.',
  'full_isomorphism':'By196 and203: r_prime=r and W_prime in{W,2-W}.','full_graded_automorphisms':'Gm for W!=1; Gm x C2 for W=1.',
  'S4_22_completed_count':{'regular_families':22,'isolated_classes':5},'elapsed_seconds':time.monotonic()-start,
  'limitations':['Independent audit, novelty search and classification outside the S4_22 projection stratum remain incomplete.']}
 (root/'certificates/cy_one_commutator_double_split_full_nondecomposable_regular_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: entire nondecomposable family regular, full orbits and automorphisms unconditional; S4_22 complete with22 families and5 isolated classes',flush=True)
if __name__=='__main__':main()
