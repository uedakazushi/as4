from pathlib import Path
from fractions import Fraction
from math import gcd,isqrt,lcm
from flint import nmod_mat
import json,time,gc,hashlib
h=Path('work/7306_actual_two_source_polynomial_completion_independent.py').read_text();exec(h[:h.index("prefix='work/7302")]);start=time.monotonic();framepath='work/7330_actual_eight_full_source_frame.bin.gz';frame=decode(framepath);finite=json.load(open('work/7310_current_candidate_finite_matrix.json'));drops={73729,4114,536936449};words=[w for w in finite['word_rows']if w not in drops];assert len(words)==277;P=1000000007;bound=isqrt(P//2);sourcekeys=sorted(frame);results=[]
def reconstruct(a):
 if not a:return Fraction(0)
 r0,r1=P,a;t0,t1=0,1
 while abs(r1)>bound:q=r0//r1;r0,r1=r1,r0-q*r1;t0,t1=t1,t0-q*t1
 if not t1 or abs(t1)>bound or gcd(r1,t1)!=1:return None
 c=Fraction(r1,t1);return c if(c.numerator-a*c.denominator)%P==0 else None
def qmod(q):
 assert q.denominator%P,'inadmissible scalar denominator';return q.numerator%P*pow(q.denominator,-1,P)%P
for strategy in ['unscaled_rows','inverse_first_anchor_known_unit_part']:
 print('BEGIN_GLOBAL_CONSTANT_COVECTOR_STRATEGY',strategy,flush=True);weights={};uncovered=[]
 for w in words:
  a=next((frame[key][w]for key in sourcekeys if w in frame[key]),None)
  if a is None:uncovered.append(w)
  weights[w]=(Fraction(1),[0]*15)if strategy=='unscaled_rows'or a is None else(1/a[0],[-e for e in a[1]])
 blocks=[];nrows=0
 for key in sourcekeys:
  entries=[]
  for i,w in enumerate(words):
   if w not in frame[key]:continue
   q,e,N=frame[key][w];u,ue=weights[w];entries.append((i,q*u,[x+y for x,y in zip(e,ue)],N))
  minimum=[min(e[j]for i,q,e,N in entries)for j in range(15)];polys={};monos=set()
  for i,q,e,N in entries:
   f=N
   for F,a,m in zip(sf,e,minimum):f*=F**(a-m)
   polys[i]=(q,f);monos.update(f.to_dict())
  order=sorted(monos);blocks.append((key,polys,{ex:nrows+j for j,ex in enumerate(order)}));nrows+=len(order);print('ANCHOR_POLYNOMIAL_BLOCK',key,'monomials',len(order),'constraints_so_far',nrows,flush=True)
 A=nmod_mat(nrows,len(words),P)
 for key,polys,index in blocks:
  for i,(q,f)in polys.items():
   qm=qmod(q)
   for ex,c in f.to_dict().items():A[index[ex],i]=int(c%P)*qm%P
 N,dim=A.nullspace();print('GLOBAL_CONSTANT_MODULAR_NULLITY',strategy,dim,'rows',nrows,'variables',len(words),flush=True);accepted=[];failed_reconstruction=0;failed_exact=0
 for jj in range(dim):
  co=[reconstruct(int(N[i,jj]))for i in range(len(words))]
  if any(x is None for x in co):failed_reconstruction+=1;continue
  good=True
  for key,polys,index in blocks:
   nonzero=[(co[i]*q,f)for i,(q,f)in polys.items()if co[i]]
   if not nonzero:continue
   den=lcm(*(q.denominator for q,f in nonzero));total=ctx.constant(0)
   for q,f in nonzero:total+=f*(den//q.denominator*q.numerator)
   if total:good=False;break
  if not good:failed_exact+=1;continue
  support=[i for i,c in enumerate(co)if c];records=[]
  for i in support:
   q,e=weights[words[i]];records.append(dict(word=words[i],QQ_constant=str(co[i]),coefficient_q=str(co[i]*q),coefficient_known_factor_powers=e,coefficient_unknown_numerator='1',coefficient_is_known_R15_unit=True))
  accepted.append(dict(modular_kernel_column=jj,support=len(support),weights=records,all8source_anchor_integer_polynomial_identities_verified=True,all_actual_augmented_columns_still_pending=True));print('EXACT_GLOBAL_SOURCE_ANCHOR_COVECTOR',strategy,'index',jj,'support',len(support),flush=True)
 result=dict(strategy=strategy,variables=len(words),source_anchors=sourcekeys,polynomial_coefficient_constraints=nrows,prime=P,modular_rank=len(words)-dim,modular_nullity=dim,all_scalar_denominators_admissible_at_prime=True,uncovered_rows=uncovered,known_unit_row_weights={str(w):dict(q=str(weights[w][0]),powers=weights[w][1])for w in words},accepted=accepted,failed_rational_reconstructions=failed_reconstruction,failed_exact_anchor_identities=failed_exact,accepted_QQ_constant_vectors_independent_by_modular_reduction=True,scope='Full logical277row source-anchor ansatz. Modular nullity is only an upper bound for characteristic-zero anchor constant relations when denominators are admissible. Accepted relations still need every actual source AND target checked before projection. No generic rank equality, membership, or classification claim.');results.append(result)
 Path('work/7334_global_constant_covector_anchor_search.json').write_text(json.dumps(dict(status='SOURCE_ANCHOR_GLOBAL_CONSTANT_COVECTOR_SEARCH_ONLY_FULL_AUGMENTED_CHECK_PENDING',frame=framepath,frame_sha256=hashlib.file_digest(open(framepath,'rb'),'sha256').hexdigest(),logically_projected_rows=sorted(drops),input_full_parent_RAW_CRC_binding='work/7330_actual_eight_full_source_frame.json',results=results,seconds=time.monotonic()-start),indent=2)+'\n');del A,N,blocks;gc.collect()
print('DONE_GLOBAL_CONSTANT_COVECTORS',[(r['strategy'],r['modular_nullity'],len(r['accepted']))for r in results],time.monotonic()-start,flush=True)
