from pathlib import Path
from fractions import Fraction
from flint import fmpz_mpoly_ctx,fmpz_mpoly,nmod_mat,fmpq_mat,fmpq
import json,time
start=time.monotonic();ctx=fmpz_mpoly_ctx.get(('k','tau'),ordering='lex');D=json.load(open('work/7606_four_prime_degree6_QQ_candidates.json'));M=json.load(open('work/7554_exact_lazy230_domain_block_manifest.json'));words=M['expression']['retained_word_rows'];r3=302055424;order=[r3]+[w for w in words if w!=r3];K,T=5,7;P=1000000007;H=[]
for c in D['candidates']:
 v={w['word']:Fraction(w['q'])*int(fmpz_mpoly(w['N'],ctx)(K,T))for w in c['weights']};H.append([v.get(w,Fraction(0))for w in order])
def qm(q):assert q.denominator%P;return q.numerator%P*pow(q.denominator,-1,P)%P
A=nmod_mat([[qm(x)for x in row]for row in H],P);R,rank=A.rref();assert rank==22;pivots=[next(j for j in range(len(order))if R[i,j])for i in range(rank)];drop=[order[j]for j in pivots];assert r3 in drop
B=fmpq_mat([[fmpq(H[i][j].numerator,H[i][j].denominator)for j in pivots]for i in range(rank)]);det=B.det();assert det and qm(Fraction(str(det)))==nmod_mat([[qm(H[i][j])for j in pivots]for i in range(rank)],P).det()
for j in range(rank):B[rank-1,j]=B[0,j]
assert not B.det()
report=dict(status='CONDITIONAL_ORIGINAL230_NONZERO22_MINOR_INCLUDING_THIRD_PIVOT_SMALL_COEFFICIENT_RESTRICTION',adopted=False,parent_exact_lazy_manifest='work/7554_exact_lazy230_domain_block_manifest.json',current_verified_primary='work/7601_exact_lazy229_third_source_projection_manifest.json',point=[K,T],relations=22,drop_word_rows=drop,retained_word_rows=[w for w in words if w not in drop],exact_QQ_determinant=str(det),duplicate_row_singular_control=True,unknown_determinant_not_inverted=True,proposed_rows=208,reason='Third source Gaussian projection makes the actual target gzip grow from111868737 bytes to about736MiB. After global22 identities pass, directly restricting parent230 gives208 rows with unchanged two-block coefficients and the same R-membership witnesses. It avoids materializing the much larger third-projection coefficients. The validated229 remains an alternative equivalent presentation.',seconds=time.monotonic()-start,scope='Nonzero coefficient-domain minor only. Full actual22 source+target global verification is still required before adoption. No source/target membership or classification claim.');Path('work/7611_conditional_small_coefficient208_minor.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],len(drop),report['seconds'],flush=True)
