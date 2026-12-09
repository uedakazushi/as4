from pathlib import Path
from fractions import Fraction
from flint import fmpq_mat,fmpq,nmod_mat,fmpz_mpoly
import json,time,gzip,hashlib
start=time.monotonic();h=Path('work/7306_actual_two_source_polynomial_completion_independent.py').read_text();exec(h[:h.index("prefix='work/7302")]);exec(h[h.index('def zz('):h.index('words=set(cp)')]);C=json.load(open('work/7549_twenty_three_quartic_lifted_anchor_certificate.json'));assert C['actual_source_anchor_ZZ']==460 and C['actual_source_coefficient_plusone_rejections']==23;file=C['lifted_covector_file'];assert hashlib.file_digest(gzip.open(file,'rb'),'sha256').hexdigest()==C['native_lift_report']['lifted_covector_raw_sha256'];V=decode(file);B2=decode('work/7487_exact_second_virtual_source.bin.gz')[4000000000];old=json.load(open('work/7526_independent_unit_row_relations.json'));parent=json.load(open('work/7492_exact_lazy259_block_projection_manifest.json'));words=json.load(open('work/7505_exact_lazy259_fifteen_point_rowspace_binding.json'))['word_rows'];oldDrops=old['drops'];pivots=set(parent['projection']['delete_rows']);rows=[]
for r in old['relations']:rows.append({t['word']:(Fraction(t['coefficient']['q']),t['coefficient']['powers'],pol(t['coefficient']['N']))for t in r['terms']})
pairings=0
for j,col in sorted(V.items()):
 terms=[]
 for w,(q,e,N)in col.items():
  if w in B2:cq,ce,CN=B2[w];terms.append((q*cq,[a+b for a,b in zip(e,ce)],N*CN))
 assert not zz(terms);pairings+=1;rows.append({w:v for w,v in col.items()if w not in pivots})
assert len(rows)==29 and pairings==23;K,T,P=5,7,1000000007;sv=[int(F(K,T))for F in sf];assert all(f%P for f in sv)
def evaluate(a):
 if a is None:return Fraction(0)
 q,e,N=a;v=q*int(N(K,T))
 for f,n in zip(sv,e):v*=Fraction(f)**n
 return v
def mod(q):q=Fraction(q);assert q.denominator%P;return q.numerator%P*pow(q.denominator,-1,P)%P
Q=[[evaluate(row.get(w))for w in words]for row in rows];F=[[mod(q)for q in row]for row in Q];index={w:i for i,w in enumerate(words)}
for i,w in enumerate(oldDrops):assert all(Q[j][index[w]]==int(i==j)for j in range(6))
ret=[w for w in words if w not in set(oldDrops)];res=[]
for row in F[6:]:res.append([(row[index[w]]-sum(row[index[d]]*F[i][index[w]]for i,d in enumerate(oldDrops)))%P for w in ret])
A=nmod_mat(res,P);R,rank=A.rref();newDropCols=[next(j for j in range(len(ret))if R[i,j])for i in range(rank)];TR,trank=A.transpose().rref();assert trank==rank;newRowIds=[next(j for j in range(23)if TR[i,j])for i in range(rank)];selectedRows=list(range(6))+[6+j for j in newRowIds];delete=oldDrops+[ret[j]for j in newDropCols];assert len(delete)==len(selectedRows)==6+rank and len(set(delete))==len(delete);D=nmod_mat([[F[i][index[w]]for w in delete]for i in selectedRows],P);det=int(D.det());assert det
DQ=fmpq_mat([[fmpq(Q[i][index[w]].numerator,Q[i][index[w]].denominator)for w in delete]for i in selectedRows]);detQ=Fraction(str(DQ.det()));assert detQ and mod(detQ)==det;bad=fmpq_mat(DQ)
for j in range(bad.ncols()):bad[0,j]=bad[1,j]
assert not bad.det();remaining=[w for w in words if w not in set(delete)];assert len(remaining)==259-len(delete)
report=dict(status='CONDITIONAL_NONZERO_COEFFICIENT_DOMAIN_BLOCK_MINOR_ROW_RESTRICTION_NEW_GLOBAL_IDENTITIES_PENDING',adopted=False,parent_exact_lazy_manifest='work/7492_exact_lazy259_block_projection_manifest.json',current_verified_primary='work/7530_exact_lazy253_unit_row_restriction_manifest.json',all_original_source_keys_retained=True,sources_stored=634,selected_relation_rows=selectedRows,old_verified_drop_rows=oldDrops,additional_drop_rows=delete[6:],all_delete_rows=delete,retained_word_rows=remaining,additional_row_count=rank,candidate_ambient_rows=len(remaining),minor_size=len(delete),exact_QQ_point=[K,T],prime=P,finite_minor_determinant=det,independent_exact_QQ_point_minor_determinant=str(detQ),all_actual_coefficient_point_denominators_and_known_SF_admissible=True,duplicate_row_singular_minor_negative_control=True,all23_independent_B2_pairing_ZZ=pairings,required_new_full_global_relation_report='work/7550_twenty_three_quartic_all_actual_physical261_relations_report.json',required_successful_global_integer_identities=14651,required_actual_target_plusone_negatives=69,minor_determinant_claim='NONZERO_IN_R_ONLY_NOT_DECLARED_A_UNIT_NOT_INVERTED',coefficient_domain='QQ[k,tau,S15^-1], an integral domain independent of any domain assumption on the classified algebra',proof='Let H annihilate every source and target, and let its selected deleted-column square block D have nonzero determinant in the coefficient domain. If TminusSum(fC) vanishes on retained rows, it is supported on deleted rows and DtimesResidual=0. The adjugate identity det(D)timesResidual=0 and coefficient-domain injectivity imply Residual=0. Thus R-membership is equivalent with identical witness coefficients, without adjoining det(D)^-1. Nonzero exactQQpoint determinant proves nonzeroR determinant; it does not prove a unit. Full global identities must pass before adoption.',closed_fiber_scope='No converse nonmembership transfer at closed fibers where det(D)=0. Positive same-witness R-identities still specialize to all allowed closed points.',seconds=time.monotonic()-start);Path('work/7551_conditional_block_minor_row_restriction.json').write_text(json.dumps(report,indent=2)+'\n');print('CONDITIONAL_BLOCK_MINOR_ADDITIONAL_ROWS',rank,'candidate_rows',len(remaining),'QQdet_digits',len(str(detQ)),'seconds',report['seconds'],flush=True)
