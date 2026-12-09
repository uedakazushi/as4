from pathlib import Path
from fractions import Fraction
from math import lcm
import json,sys,time,hashlib
h=Path('work/7306_actual_two_source_polynomial_completion_independent.py').read_text();exec(h[:h.index("prefix='work/7302")]);exec(h[h.index('def zz('):h.index('words=set(cp)')]);start=time.monotonic();source=sys.argv[1];outprefix=sys.argv[2];D=json.load(open(source));words=sorted(map(int,D['known_unit_row_weights']));monos=[tuple(x)for x in D['monomials']];nm=len(monos);frames={};paths=['work/7330_actual_eight_full_source_frame.bin.gz','work/7336_actual_two_counterexample_full_source_frame.bin.gz','work/7339_actual_counterexample1267_full_source_frame.bin.gz']
for p in paths:frames.update(decode(p))
def known_unit_polynomial(N):
 if not N:return False
 p=N
 for f in sf:
  while p:
   q,r=divmod(p,f)
   if r:break
   p=q
 return len(p.to_dict())==1 and(0,0)in p.to_dict()
accepted=[];failed=[]
for r in D['reconstructed']:
 co=list(map(Fraction,r['QQ_coefficients']));assert len(co)==len(words)*nm;weights={}
 for i,w in enumerate(words):
  c=co[i*nm:(i+1)*nm];den=lcm(*(x.denominator for x in c));N=ctx.from_dict({m:int(q*den)for m,q in zip(monos,c)if q});g=D['known_unit_row_weights'][str(w)]
  if N:weights[w]=(Fraction(g['q'])/den,list(map(int,g['powers'])),N)
 good=True;negative=False;checked=0
 for key,col in sorted(frames.items()):
  terms=[]
  for w,(q,e,N)in weights.items():
   if w in col:
    cq,ce,CN=col[w];terms.append((q*cq,[a+b for a,b in zip(e,ce)],N*CN))
  if not terms:checked+=1;continue
  residual=zz(terms)
  if residual:
   ex,c=next(iter(residual.to_dict().items()));failed.append(dict(kernel_column=r['kernel_column'],first_failed_source_anchor=key,nonzero_integer_residual_coefficient=dict(exponent=list(map(int,ex)),coefficient=str(c))));good=False;break
  checked+=1
  if not negative:
   bad=list(terms);w=next(w for w in weights if w in col);q,e,N=weights[w];cq,ce,CN=col[w];bq,be,bN=bad[0];assert bq==q*cq;bad[0]=(bq,be,bN+CN);assert zz(bad);negative=True
 if not good:continue
 assert checked==len(frames)and negative;records=[dict(word=w,coefficient_q=str(q),coefficient_known_factor_powers=e,coefficient_unknown_numerator=str(N),coefficient_known_unit=known_unit_polynomial(N))for w,(q,e,N)in weights.items()];units=[x for x in records if x['coefficient_known_unit']];drop=(units[0]if units else records[0])['word'];accepted.append(dict(kernel_column=r['kernel_column'],support=len(records),drop=drop,drop_known_unit=bool(units),weights=records,all_actual_source_anchor_ZZ_identities=checked,real_anchor_coefficient_plus_one_rejected=True,all_full_actual_augmented_columns_still_pending=True));print('PASS_CRT_EXACT_SOURCE_ANCHORS',r['kernel_column'],'support',len(records),'unitdrop',bool(units),flush=True)
lines=[str(len(accepted))]
for r in accepted:
 lines.append(f'{r["support"]} {r["drop"]}')
 for x in r['weights']:lines.append(str(x['word'])+' '+x['coefficient_q']+' '+x['coefficient_unknown_numerator'].replace(' ','').replace('**','^')+' '+' '.join(map(str,x['coefficient_known_factor_powers'])))
Path(outprefix+'_literal_relations.txt').write_text('\n'.join(lines)+'\n');report=dict(status='CRT_QQ_COVECTORS_INDEPENDENT_TWO_VARIABLE_ALL_SOURCE_ANCHOR_ZZ_AND_COEFFICIENT_PLUS_ONE_CHECKED_FULL_AUGMENTED_PENDING',input_CRT=source,input_hash=hashlib.file_digest(open(source,'rb'),'sha256').hexdigest(),source_frame_hashes={p:hashlib.file_digest(open(p,'rb'),'sha256').hexdigest()for p in paths},accepted=accepted,failed=failed,seconds=time.monotonic()-start,scope='Source-anchor identities only. Every actual source and target still must be checked; no row projection or classification claim.');Path(outprefix+'.json').write_text(json.dumps(report,indent=2)+'\n');print('DONE_EXACT_CRT_ANCHORS',len(accepted),'accepted',len(failed),'failed',report['seconds'],flush=True)
