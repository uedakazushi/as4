from pathlib import Path
from fractions import Fraction
from flint import fmpz_mpoly_ctx,fmpz_mpoly,nmod_mat,fmpq_mat,fmpq
import json,time
start=time.monotonic();ctx=fmpz_mpoly_ctx.get(('k','tau'),ordering='lex');A=json.load(open('work/7638_fixed_kappa5_degree2_QQ_candidates.json'));B=json.load(open('work/7641_fixed_kappa5_degree3_small_probe_candidates.json'));words=A['word_rows'];assert A['specialization_kappa']==B['specialization_kappa']==5 and words==B['word_rows']and len(A['candidates'])==22 and len(B['candidates'])==88;P=1000000007;lead_rows=[];selected=[]

def leading(c,d):
 cells={a['word']:a for a in c['weights']};out=[]
 for w in words:
  if w not in cells:out.append(Fraction(0));continue
  a=cells[w];assert not any(a['powers']);F=fmpz_mpoly(a['N'],ctx);assert all(int(i)==0 for i,j in F.to_dict())and F.total_degree()<=d;out.append(Fraction(a['q'])*int(F.to_dict().get((0,d),0)))
 return out

def qm(q):assert q.denominator%P;return q.numerator%P*pow(q.denominator,-1,P)%P
for j,c in enumerate(A['candidates']):lead_rows.append(leading(c,2));selected.append(dict(source='degree2',source_index=j,degree=2,candidate=c))
assert nmod_mat([[qm(v)for v in row]for row in lead_rows],P).rank()==22;rank=22;new=[]
for j,c in enumerate(B['candidates']):
 row=leading(c,3);nr=nmod_mat([[qm(v)for v in r]for r in lead_rows+[row]],P).rank()
 if nr>rank:lead_rows.append(row);rank=nr;new.append(dict(source='degree3',source_index=j,degree=3,candidate=c));selected.append(new[-1])
 if rank==66:break
assert rank==66 and len(new)==44;R,r=nmod_mat([[qm(v)for v in row]for row in lead_rows],P).rref();pivots=[next(j for j in range(len(words))if R[i,j])for i in range(66)];M=fmpq_mat([[fmpq(lead_rows[i][j].numerator,lead_rows[i][j].denominator)for j in pivots]for i in range(66)]);det=M.det();assert det
result=dict(status='FIXED_KAPPA5_CANDIDATE_ROW_REDUCED66_WITH_NONZERO_QQ_LEADING_MINOR_GLOBAL_CHECKS_PENDING',specialization_kappa=5,word_rows=words,relations=66,degree2_relations=22,new_degree3_relations=44,QQ_leading66_minor_determinant=str(det),leading_minor_word_columns=[words[j]for j in pivots],all66_candidates=selected,new44_degree3_candidates=new,scope='Exact QQ leading coefficient independence only; every candidate still needs full actual fixed-kappa source+target verification. Does not assert all-kappa identities, polynomial module generation or classification.',seconds=time.monotonic()-start);Path('work/7644_fixed_kappa5_row_reduced66_candidates.json').write_text(json.dumps(result,indent=2)+'\n');newfile=dict(status='FIXED_KAPPA5_NEW44_DEGREE3_CANDIDATES_PENDING_FULL_FIXED_CHECKS',specialization_kappa=5,degree=3,word_rows=words,candidates=[c['candidate']for c in new],parent_selection='work/7644_fixed_kappa5_row_reduced66_candidates.json');Path('work/7644_fixed_kappa5_new44_degree3_candidates.json').write_text(json.dumps(newfile,indent=2)+'\n');print(result['status'],len(new),result['seconds'],flush=True)
