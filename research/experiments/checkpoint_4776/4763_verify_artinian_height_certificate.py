from pathlib import Path
import json,time,itertools,hashlib
from flint import nmod_mpoly_ctx,nmod_mpoly
st=time.monotonic();rec=json.load(open('work/4760_artinian_reduction_input.json'));p=rec['prime'];ctx=nmod_mpoly_ctx.get(tuple('z'+str(i) for i in range(9)),p,ordering='degrevlex');zero=ctx.constant(0);Q=[nmod_mpoly(s,ctx) for s in rec['quotient_quadric_polynomials']];gstrings=[s.strip() for s in Path('work/4764_artinian_full_basis.txt').read_text().split(',')];lstrings=[s.strip() for s in Path('work/4764_artinian_full_membership.txt').read_text().splitlines()];assert len(gstrings)==100 and len(lstrings)==1500;G=[nmod_mpoly(s,ctx) for s in gstrings];L=[nmod_mpoly(s,ctx) for s in lstrings];assert len(Q)==15
formats=[]
for fmt in ['row_major','column_major']:
 def at(i,j):return L[100*i+j] if fmt=='row_major' else L[15*j+i]
 if all(sum((Q[i]*at(i,j) for i in range(15)),zero)==G[j] for j in range(100)):formats.append(fmt)
assert len(formats)==1;fmt=formats[0]
def at(i,j):return L[100*i+j] if fmt=='row_major' else L[15*j+i]
leading=[]
for j,g in enumerate(G):
 ex=g.monoms()[0];degree=sum(ex);assert degree>=2 and degree<=7 and all(sum(e)==degree for e in g.monoms());leading.append(ex)
 for i in range(15):assert all(sum(e)==degree-2 for e in at(i,j).monoms())
assert sum((Q[i]*(at(i,0)+(1 if i==0 else 0)) for i in range(15)),zero)!=G[0]
hilbert=[]
for degree in range(8):
 standard=[]
 for w in itertools.combinations_with_replacement(range(9),degree):
  ex=tuple(w.count(i) for i in range(9))
  if not any(all(e[i]>=a[i] for i in range(9)) for a in leading for e in [ex]):standard.append(ex)
 hilbert.append(len(standard))
assert hilbert==[1,9,30,45,30,9,1,0];assert sum(hilbert)==125
report={'status':'PASS_EXACT_GF_ARTINIAN_Q15_REDUCTION_DEGREE7_FULL_SPAN_POSITIVE_CHAR0_GENERIC_DIMENSION_UPPER','prime':p,'point':rec['point'],'v0_v1_v2_images_on_z0_to_z8':rec['v0_v1_v2_images_on_z0_to_z8'],'original_reduced_quadrics':rec['quotient_quadric_polynomials'],'ideal_member_polynomials':gstrings,'membership_matrix_coefficients':lstrings,'membership_matrix_format':fmt,'all100_exact_GF_Q_times_membership_equals_member':True,'all_membership_coefficients_homogeneous':True,'all6435_degree7_monomials_divisible_by_some_member_leading_monomial':True,'initial_standard_monomial_counts_degrees0_to7':hilbert,'corrupted_membership_negative_control_rejected':True,'char0_proof':'The GF degree7 Macaulay map on the nine-variable quotient is surjective: every degree7 leading monomial is reducible by an exact homogeneous ideal member. This is full rank, hence some maximal minor is nonzero modp. The same maximal minor before specialization is nonzero over QQ(x,y,t). Therefore generic quotient by the three fixed integer linear forms is Artinian, and original Q15 quotient has dimension<=3. No GF-zero identity is inferred to hold over QQ.','limitations':'Dimension upper only until combined with three Pfaffian block lower bound; standard-monomial counts are an upper bound without a full Buchberger check.','seconds':time.monotonic()-st};Path('work/4763_artinian_height_certificate.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],fmt,hilbert,flush=True)
