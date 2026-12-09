from pathlib import Path
import sys,itertools,json,time,hashlib
from flint import fmpq,fmpq_mat,fmpq_poly,nmod_mat
st=time.monotonic();p=Path('work/4737_generic_source_block_rank_profile.py');src=p.read_text().split('for degree in [3,4]:')[0];ns={'__name__':'QQ_syzygy_algebra','__file__':str(p.resolve())};exec(compile(src,str(p),'exec'),ns);prime=ns['prime'];point=[2,3,7];mons=[tuple(w.count(j) for j in range(12)) for w in itertools.combinations_with_replacement(range(12),3)]
def qmod(c):return int(c.numerator)*pow(int(c.denominator),-1,prime)%prime
def evalQQ(poly):
 d={}
 for ex,c in poly.to_dict().items():
  a=c
  for k in range(3):a*=point[k]**int(ex[12+k])
  d[ex[:12]]=d.get(ex[:12],fmpq(0))+a
 return {e:c for e,c in d.items() if c}
q=list(map(evalQQ,ns['Q']));rows=[]
for pol in q:
 for k in range(12):
  d={}
  for ex,c in pol.items():ee=list(ex);ee[k]+=1;d[tuple(ee)]=c
  rows.append(d)
M=fmpq_mat([[r.get(ex,0) for r in rows] for ex in mons]);reports=[]
def exact_kernel(A,dimension,label):
 n,m=A.nrows(),A.ncols();GF=nmod_mat([[qmod(A[i,j]) for j in range(m)] for i in range(n)],prime);R,rank=GF.rref();rank=int(rank);assert m-rank==dimension;piv=[next(j for j in range(m) if R[i,j]) for i in range(rank)];free=[j for j in range(m) if j not in set(piv)];sub=nmod_mat([[GF[i,j] for i in range(n)] for j in piv],prime);RR,rk=sub.rref();selected=[next(j for j in range(n) if RR[i,j]) for i in range(int(rk))];assert int(rk)==rank;det=int(nmod_mat([[GF[i,j] for j in piv] for i in selected],prime).det());assert det;B=fmpq_mat([[A[i,j] for j in piv] for i in selected]);C=fmpq_mat([[-A[i,j] for j in free] for i in selected]);print('QQ_EXACT_KERNEL_SQUARE_READY',label,rank,dimension,time.monotonic()-st,flush=True);X=B.solve(C,algorithm='dixon');assert B*X==C;K=fmpq_mat(m,dimension)
 for k,j in enumerate(free):K[j,k]=1
 for i,j in enumerate(piv):
  for k in range(dimension):K[j,k]=X[i,k]
 assert A*K==fmpq_mat(n,dimension);record={'label':label,'rows':n,'columns':m,'rank':rank,'kernel_dimension':dimension,'positive_minor_prime':prime,'positive_minor_rows':selected,'positive_minor_columns':piv,'positive_minor_determinant_modp':det,'all_original_QQ_rows_zero':True,'free_kernel_rows_identity':free,'kernel_columns':[[str(K[i,j]) for i in range(m)] for j in range(dimension)]};reports.append(record);print('PASS_EXACT_QQ_ALLROW_KERNEL',label,rank,dimension,time.monotonic()-st,flush=True);return K
K=exact_kernel(M,15,'Q15_linear_syzygies');J=[fmpq_mat([[K[12*r+k,c] for c in range(15)] for r in range(15)]) for k in range(12)];equations=[]
for k in range(12):
 for i in range(15):
  for l in range(i,15):
   row=[fmpq(0)]*225
   for a in range(15):row[15*i+a]+=J[k][a,l];row[15*l+a]+=J[k][a,i]
   equations.append(row)
A=fmpq_mat(equations);L=exact_kernel(A,3,'self_dual_pairings');pairings=[fmpq_mat([[L[15*i+j,k] for j in range(15)] for i in range(15)]) for k in range(3)];H=pairings[0]+pairings[1]+pairings[2];assert H.det();Z=fmpq_mat(15,15)
for B in pairings:
 for C in J:E=B*C;assert E+E.transpose()==Z
T=[H.inv()*B for B in pairings];I=fmpq_mat(15,15)
for j in range(15):I[j,j]=1
assert T[0]+T[1]+T[2]==I;poly=fmpq_poly([0,1]);cp_records=[]
for j,U in enumerate(T):
 cp=U.charpoly();content,factors=cp.factor();small=fmpq_poly([1]);product=fmpq_poly([content])
 for f,e in factors:assert e==5;small*=f/f.leading_coefficient();product*=f**e
 assert product==cp and small.degree()==3 and small.gcd(small.derivative()).degree()==0;value=Z
 for c in reversed(small.coeffs()):value=value*U+c*I
 assert value==Z;cp_records.append({'basis_index':j,'characteristic_polynomial':list(map(str,cp.coeffs())),'separable_cubic_minimal_polynomial':list(map(str,small.coeffs())),'all_factors_exponent_five':True});print('PASS_QQ_PAIRING_CUBIC_ACTION',j,list(map(str,small.coeffs())),time.monotonic()-st,flush=True)
flat=fmpq_mat([[U[i,j] for U in T] for i in range(15) for j in range(15)]);GF=nmod_mat([[qmod(flat[i,j]) for i in range(225)] for j in range(3)],prime);E,rk=GF.rref();assert rk==3;chosen=[next(j for j in range(225) if E[i,j]) for i in range(3)];B=fmpq_mat([[flat[i,j] for j in range(3)] for i in chosen]);products=[]
for i,j in itertools.product(range(3),repeat=2):
 U=T[i]*T[j];assert U==T[j]*T[i];target=fmpq_mat([[U[a,b]] for a in range(15) for b in range(15)]);rhs=fmpq_mat([[target[k,0]] for k in chosen]);x=B.solve(rhs);assert flat*x==target;products.append({'left':i,'right':j,'coefficients':list(map(str,x.entries()))})
report={'status':'PASS_CLOSED_POINT_QQ_FIFTEEN_QUADRIC_LINEAR_SYZYGIES_AND_THREE_DIMENSIONAL_ETALE_PAIRING_ALGEBRA','scope':'Exact closed parameter point (x,y,t)=(2,3,7) ONLY; no universal structure or generic rank upper asserted','point':point,'kernel_witnesses':reports,'invertible_pairing_sum_determinant':str(H.det()),'all12_coefficient_matrices_simultaneously_skew_for_all3_pairings':True,'pairing_algebra_cubic_actions':cp_records,'pairing_algebra_commutative_multiplication':products,'family_cubic_cover':ns['ns']['model']['cubic_cover'] if 'ns' in ns else 'see pinned family input','source_input_sha256':{p:hashlib.sha256(Path(p).read_bytes()).hexdigest() for p in ['research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json','research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json']},'seconds':time.monotonic()-st};Path('work/4740_exact_QQ_syzygy_pairing_algebra.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
