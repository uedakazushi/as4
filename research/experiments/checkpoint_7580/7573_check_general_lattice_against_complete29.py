from pathlib import Path
from fractions import Fraction
from flint import fmpq_mat,fmpq,fmpz_mpoly
import json,time
start=time.monotonic();h=Path('work/7306_actual_two_source_polynomial_completion_independent.py').read_text();exec(h[:h.index("prefix='work/7302")]);D=json.load(open('work/7572_old_complete29_general_lattice_control.json'));C=json.load(open('work/7553_complete_old_virtual260_degree4_space_certificate.json'));assert C['characteristic_zero_QQ_dimension']==29;words=D['word_rows'];mono=[tuple(x)for x in D['monomials']];wi={w:i for i,w in enumerate(words)};mi={m:i for i,m in enumerate(mono)};nv=len(words)*len(mono);free=D['free_coordinate_rows'];basis=[]
for file in C['basis_covector_files']:
 for key,col in sorted(decode(file).items()):
  v=[Fraction(0)]*nv
  for w,(q,e,F)in col.items():
   assert all(x>=0 for x in e)
   for f,n in zip(sf,e):F*=f**n
   for m,n in F.to_dict().items():v[wi[w]*len(mono)+mi[tuple(map(int,m))]]=q*int(n)
  basis.append(v)
new=[]
for c in D['candidates']:
 v=[Fraction(0)]*nv
 for a in c['weights']:
  F=fmpz_mpoly(a['N'],ctx);q=Fraction(a['q']);assert not any(a['powers'])
  for m,n in F.to_dict().items():v[wi[a['word']]*len(mono)+mi[tuple(map(int,m))]]=q*int(n)
 new.append(v)
def mat(rows):return fmpq_mat([[fmpq(q.numerator,q.denominator)for q in row]for row in rows])
G=mat(basis);V=mat(new);F=mat([[v[i]for i in free]for v in basis]);W=mat([[v[i]for i in free]for v in new]);U=W*F.inv();assert U*G==V;assert U.rank()==len(new)==29;report=dict(status='PASS_GENERAL_DIMENSION_RATIONAL_LATTICE_ALL29_NEW_VECTORS_EXACTLY_SPAN_THE_ALREADY_COMPLETE_GLOBAL_QQ_SPACE',recovered_vectors=29,all_3900_scalar_coefficients_per_vector_verified=True,exact_constant_QQ_change_of_basis_rank=29,input_lattice_report='work/7572_old_complete29_general_lattice_control.json',reference_complete_certificate='work/7553_complete_old_virtual260_degree4_space_certificate.json',seconds=time.monotonic()-start,scope='Regression of generic lattice driver against an independently globally verified complete29dimensional space. It does not validate any new degree6candidate.');Path('work/7573_general_lattice_complete29_regression.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
