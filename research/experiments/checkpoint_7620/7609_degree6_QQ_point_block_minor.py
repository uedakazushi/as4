from pathlib import Path
from fractions import Fraction
from flint import fmpz_mpoly_ctx,fmpz_mpoly,nmod_mat,fmpq_mat,fmpq
import json,time,hashlib
start=time.monotonic();ctx=fmpz_mpoly_ctx.get(('k','tau'),ordering='lex');D=json.load(open('work/7606_four_prime_degree6_QQ_candidates.json'));parent=json.load(open('work/7554_exact_lazy230_domain_block_manifest.json'));words=parent['expression']['retained_word_rows'];r3=302055424;assert len(D['candidates'])==22;P=1000000007;reports=[]
for K,T in [(5,7),(7,11),(11,19)]:
 H=[]
 for c in D['candidates']:
  V={w['word']:Fraction(w['q'])*int(fmpz_mpoly(w['N'],ctx)(K,T))for w in c['weights']};H.append([V.get(w,Fraction(0))for w in words])
 def qm(q):assert q.denominator%P;return q.numerator%P*pow(q.denominator,-1,P)%P
 A=nmod_mat([[qm(q)for q in row]for row in H],P);R,rank=A.rref();record=dict(kappa=K,tau=T,modular_row_rank=rank);reports.append(record)
 if rank!=22:continue
 pivots=[next(j for j in range(len(words))if R[i,j])for i in range(rank)];minor=fmpq_mat([[fmpq(H[i][j].numerator,H[i][j].denominator)for j in pivots]for i in range(rank)]);det=minor.det();assert det and qm(Fraction(str(det)))==nmod_mat([[qm(H[i][j])for j in pivots]for i in range(rank)],P).det();bad=fmpq_mat(minor)
 for j in range(rank):bad[rank-1,j]=bad[0,j]
 assert not bad.det();drop=[words[j]for j in pivots];record.update(exact_QQ_determinant=str(det),drop_word_rows=drop,duplicate_relation_row_control_determinant_zero=True)
 # Also record a229-column minor if available. Its use needs the B3 source-membership transport.
 rows229=[j for j,w in enumerate(words)if w!=r3];A229=nmod_mat([[qm(row[j])for j in rows229]for row in H],P);R229,rank229=A229.rref();record['rank_after_restricting_third_source_pivot']=rank229
 if rank229==22:
  p229=[rows229[next(j for j in range(len(rows229))if R229[i,j])]for i in range(rank229)];record['conditional_229_drop_rows']=[words[j]for j in p229];record['conditional_229_QQ_minor_determinant']=str(fmpq_mat([[fmpq(H[i][j].numerator,H[i][j].denominator)for j in p229]for i in range(rank229)]).det())
 break
result=dict(status='CONDITIONAL_DEGREE6_CANDIDATE_QQ_POINT_NONZERO22_BLOCK_MINOR_GLOBAL_IDENTITIES_PENDING',adopted=False,relations=22,parent_exact_lazy230_manifest='work/7554_exact_lazy230_domain_block_manifest.json',current_verified_primary='work/7601_exact_lazy229_third_source_projection_manifest.json',points=reports,candidate_file_sha256=hashlib.file_digest(open('work/7606_four_prime_degree6_QQ_candidates.json','rb'),'sha256').hexdigest(),seconds=time.monotonic()-start,scope='Exact nonzero polynomial minor certificate for candidate covectors only. No row deletion before all actual global identities pass. Domain-block restriction needs no inverse of the determinant. The optional229minor also requires the B3 source-membership covector transport.');Path('work/7609_degree6_conditional_QQ_point_block_minor.json').write_text(json.dumps(result,indent=2)+'\n');print(result['status'],reports[0]['modular_row_rank'],result['seconds'],flush=True)
