from pathlib import Path
import re
old=Path('work/4743_universal_quadric_linear_syzygies.py').read_text();start=old.index(' rows=[{j:c for j,c in r.items() if c}');tail=old[start:];tail=re.sub(r'\b180\b','225',tail);tail=re.sub(r'\b15\b','3',tail)
a=tail.index('  polynomials=[pc.from_dict');b=tail.index('solutions.append(',a)
verify='''  polynomials=[pc.from_dict(d) for d in data];matrix=[polynomials[15*i:15*i+15] for i in range(15)]
  for k in range(12):
   for i in range(15):
    for l in range(i,15):
     value=sum((matrix[i][a]*Sco[k][a][l]+matrix[l][a]*Sco[k][a][i] for a in range(15)),pc.constant(0));assert not value,('SELF_DUALITY_POLYNOMIAL_NONZERO',c,k,i,l)
  '''
tail=tail[:a]+verify+tail[b:]
tail=tail.replace('4743_','4744_').replace('PASS_FIFTEEN_UNIVERSAL_QQ_XYT_POLYNOMIAL_LINEAR_SYZYGIES_GENERICALLY_INDEPENDENT','PASS_THREE_UNIVERSAL_QQ_XYT_SELF_DUAL_PAIRINGS_GENERICALLY_INDEPENDENT').replace('linear_syzygy_coefficient_polynomials','self_dual_pairing_entry_polynomials').replace('all_fifteen_original_QQ_V_XYT_polynomial_sums_zero','all_self_duality_polynomial_equations_zero').replace('Q0*V0,...,Q0*V11,Q1*V0,...,Q14*V11','H00,H01,...,H0_14,H10,...,H14_14').replace('Universal syzygies only; self-dual cubic pairing and full source rank upper not yet proved','Universal self-dual pairings only; generic cubic algebra closure and full source rank upper remain open').replace('POLYNOMIAL_LINEAR_SYZYGY','POLYNOMIAL_SELF_DUAL_PAIRING').replace('NO_COMPLETE_POLYNOMIAL_SYZYGY_BASIS_THROUGH_DEGREE_FOUR_NOT_NONEXISTENCE','NO_COMPLETE_PAIRING_BASIS_THROUGH_DEGREE_TWO_NOT_NONEXISTENCE')
# Add a positive invertibility witness, separate from generic independence.
a="report={'status':"
pos=tail.index(a)
tail=tail[:pos]+'''Hmat=[]
 for solution in solutions:
  pols=[fmpq_mpoly(s,pc) for s in solution];vals=[]
  for p in pols:vals.append(sum(qmod(co)*point[0]**ex[0]*point[1]**ex[1]*point[2]**ex[2] for ex,co in p.to_dict().items())%prime)
  Hmat.append(nmod_mat([vals[15*i:15*i+15] for i in range(15)],prime))
 candidates=list(itertools.product([-1,0,1],repeat=3));best=None
 for weights in candidates:
  if not any(weights):continue
  H=nmod_mat(15,15,prime)
  for a,B in zip(weights,Hmat):H=H+a*B
  determinant=int(H.det())
  if determinant:
   score=sum(len(fmpq_mpoly(s,pc).to_dict()) for w,solution in zip(weights,solutions) if w for s in solution)
   if best is None or score<best[0]:best=(score,list(weights),determinant)
 assert best is not None
 '''+tail[pos:]
tail=tail.replace("'degree_bound':degree,","'degree_bound':degree,'generic_pairing_dimension_upper_positive_minor':point_upper,'invertible_pairing_combination':{'weights':best[1],'prime':prime,'parameter_point':point,'determinant':best[2]},'source_syzygy_literal_sha256':hashlib.sha256(Path('work/4743_universal_quadric_linear_syzygies.json').read_bytes()).hexdigest(),")
head='''from pathlib import Path
import sys,json,itertools,time,hashlib,runpy
from flint import fmpq,fmpq_mat,fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
st=time.monotonic();reduce_constraints=runpy.run_path('work/4743_exact_binomial_constraint_reduction.py')['reduce_constraints'];rec=json.load(open('work/4743_universal_quadric_linear_syzygies.json'));assert rec['status']=='PASS_FIFTEEN_UNIVERSAL_QQ_XYT_POLYNOMIAL_LINEAR_SYZYGIES_GENERICALLY_INDEPENDENT';pc=fmpq_mpoly_ctx.get(('x','y','t'));polys=[[fmpq_mpoly(s,pc) for s in row] for row in rec['linear_syzygy_coefficient_polynomials']];Sco=[[[polys[l][12*a+k] for l in range(15)] for a in range(15)] for k in range(12)];Sd=[[[p.to_dict() for p in row] for row in mat] for mat in Sco];prime=1000000007;history=[]
def qmod(c):return int(c.numerator)*pow(int(c.denominator),-1,prime)%prime
point=[2,3,7];J=[[[sum(qmod(co)*point[0]**ex[0]*point[1]**ex[1]*point[2]**ex[2] for ex,co in p.to_dict().items())%prime for p in row] for row in mat] for mat in Sco];point_rows=[]
for k in range(12):
 for i in range(15):
  for l in range(i,15):
   row=[0]*225
   for a in range(15):row[15*i+a]=(row[15*i+a]+J[k][a][l])%prime;row[15*l+a]=(row[15*l+a]+J[k][a][i])%prime
   point_rows.append(row)
P=nmod_mat(point_rows,prime);R,rk=P.rref();assert int(rk)==222;pivpoint=[next(j for j in range(225) if R[i,j]) for i in range(222)];PP=nmod_mat([[P[i,j] for i in range(1440)] for j in pivpoint],prime);RR,rk=PP.rref();rp=[next(j for j in range(1440) if RR[i,j]) for i in range(222)];detpoint=int(nmod_mat([[P[i,j] for j in pivpoint] for i in rp],prime).det());assert detpoint;point_upper={'prime':prime,'parameter_point':point,'rows':rp,'columns':pivpoint,'determinant':detpoint,'rank_lower':222,'generic_kernel_dimension_at_most':3}
for degree in range(3):
 pm=[tuple(w.count(j) for j in range(3)) for d in range(degree+1) for w in itertools.combinations_with_replacement(range(3),d)];width=len(pm);unknown=225*width;rowmap={}
 for k in range(12):
  for i in range(15):
   for l in range(i,15):
    for a in range(15):
     for base,d in [(15*i+a,Sd[k][a][l]),(15*l+a,Sd[k][a][i])]:
      if not d:continue
      for mi,mon in enumerate(pm):
       col=base*width+mi
       for ex,c in d.items():
        key=(k,i,l)+tuple(int(ex[j])+mon[j] for j in range(3));row=rowmap.setdefault(key,{});row[col]=row.get(col,fmpq(0))+c
'''
Path('work/4744_universal_self_dual_pairings.py').write_text(head+tail)
