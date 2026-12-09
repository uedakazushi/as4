from pathlib import Path
prefix=Path('work/3450_formI_x1_t0_candidate_probe.py').read_text().split('prime=32003')[0];exec(compile(prefix,'fresh_first_form_kernel','exec'))
import gzip,math
from flint import fmpq,fmpq_mat,ctx as flint_context
flint_context.threads=4;st=time.monotonic();lit=json.loads(Path('work/3454_formI_quadrics_QQ_proposals.json').read_text());assert not lit['missing_reconstructions'];ctx=nn['context'];g=ctx.gens();allpf=[p for ix,p in nn['sources']];D=math.lcm(*(int(c.denominator)for p in allpf for c in p.to_dict().values()));integerpf=[p*D for p in allpf];records=[];witness=[]
from flint import fmpq_mpoly
for block in lit['blocks']:
 parity=block['parity'];selected=[block['source_keys'][j]for j in block['pivot_source_indices']];mons=list(map(tuple,block['component_monomials']));where={m:i for i,m in enumerate(mons)};rank=len(selected);assert rank==len(mons);target=[P*fmpq_mpoly(p.replace('**','^'),ctx)for p in block['quadrics']];A=fmpq_mat(rank,rank);B=fmpq_mat(rank,len(target))
 for j,k in enumerate(selected):
  for m,c in (allpf[k//12]*g[k%12]).to_dict().items():
   if m in where:A[where[m],j]=c
 for j,p in enumerate(target):
  for m,c in p.to_dict().items():
   if m in where:B[where[m],j]=c
 print('EXACT_DIXON_START',parity,rank,len(target),time.monotonic()-st,flush=True);X=A.solve(B,algorithm='dixon');print('EXACT_DIXON_DONE',parity,time.monotonic()-st,flush=True);weights=[]
 for j,p in enumerate(target):
  cc=[(k,X[i,j])for i,k in enumerate(selected)if X[i,j]];LCD=math.lcm(*(int(c.denominator)for k,c in cc));answer=ctx.constant(0)
  for k,c in cc:answer+=integerpf[k//12]*g[k%12]*int(c*LCD)
  assert answer==p*D*LCD,('FULL_QQ_SOURCE_PRODUCT_NONZERO',parity,j);weights.append({str(k):str(c)for k,c in cc})
  if j%5==0:print('PASS_FULL_ORIGINAL_QQ_QUADRIC',parity,j+1,len(cc),time.monotonic()-st,flush=True)
 witness.append({'parity':parity,'quadrics':block['quadrics'],'weights':weights});records.append({'parity':parity,'source_basis_rank':rank,'exact_original_identities':len(target),'all_full_QQ_products_zero':True});out={'status':'PARTIAL_EXACT_QQ_IDENTITIES'if len(records)<2 else'PASS_ALL66_ORIGINAL_FORMI_X1_QUADRATIC_QQ_IDENTITIES','projection':'b²+c²+a²','records':records,'blocks':witness,'seconds':time.monotonic()-st};Path('work/3455_formI_x1_exact_quadric_witnesses.json.gz').write_bytes(gzip.compress(json.dumps(out).encode()))
print('PASS_ALL66_ORIGINAL_FORMI_X1_QUADRATIC_QQ_IDENTITIES',time.monotonic()-st,flush=True)
