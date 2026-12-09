from pathlib import Path
from fractions import Fraction
from math import lcm
from flint import fmpz_mpoly_ctx
import json,gzip,struct,hashlib,sympy as S,time
start=time.monotonic();ctx=fmpz_mpoly_ctx.get(('k','tau'),ordering='lex');k,t=S.symbols('k tau');pol=lambda text:ctx.from_dict({e:int(c)for e,c in S.Poly(S.sympify(text,locals={'k':k,'tau':t}),k,t,domain='ZZ').terms()});sf=[pol(x)for x in json.load(open('work/7172_fifteen_known_AS_unit_inventory.json'))['unit_factors']]
def decode(path):
 with gzip.open(path,'rb')as f:b=f.read()
 pos=0
 def read(n):
  nonlocal pos
  a=b[pos:pos+n];pos+=n;assert len(a)==n;return a
 def u32():return struct.unpack('<I',read(4))[0]
 def text():return read(u32()).decode()
 assert u32()==0x41533456 and u32()==15;ns=u32();nt=u32();out={}
 for _ in range(ns+nt):
  key=u32();count=u32();col={}
  for _ in range(count):
   word=struct.unpack('<Q',read(8))[0];q=Fraction(text());e=struct.unpack('<15q',read(120));terms={}
   for _ in range(u32()):
    ex=u32();terms[(ex&255,ex>>8)]=int(text())
   assert word not in col;col[word]=(q,e,ctx.from_dict(terms))
  assert key not in out;out[key]=col
 assert pos==len(b);return out
prefix='work/7302_actual_polynomial_division_batch';old425='work/7305_actual_original_source425.bin.gz';old1633=prefix+'_op_0_original_destination.bin.gz';cpfile=prefix+'_op_0_pivot.bin.gz';old=decode(old425)|decode(old1633);cp=decode(cpfile)[1633];w=json.load(open(prefix+'_auto_unitizer_0_row_witness.json'))['witness'];weights={x['source_key']:(Fraction(x['q']),x['powers'],pol(x['unknown_numerator']))for x in w['weights']};assert set(weights)==set(old)=={425,1633}
def zz(terms):
 terms=[(q,e,N)for q,e,N in terms if q and N];minimum=[min(e[i]for q,e,N in terms)for i in range(15)];K=lcm(*(q.denominator for q,e,N in terms));total=ctx.constant(0)
 for q,e,N in terms:
  p=N*(K//q.denominator*q.numerator)
  for F,a,m in zip(sf,e,minimum):p*=F**(a-m)
  total+=p
 return total
words=set(cp)|set().union(*(set(c)for c in old.values()));negative=False
for word in sorted(words):
 terms=[]
 for key,(q,e,N)in weights.items():
  if word in old[key]:
   cq,ce,CN=old[key][word];terms.append((q*cq,[a+b for a,b in zip(e,ce)],N*CN))
 if word in cp:
  q,e,N=cp[word];terms.append((-q,e,N))
 assert not zz(terms),word
 if word!=w['word_row']and word in cp and not negative:
  q,e,N=cp[word];bad=list(terms);bad[-1]=(-q,e,N+1);assert zz(bad);negative=True;negative_word=word
assert negative and len(words)==275
parent=json.load(open('work/7281_full_actual_sampled_batch_inverse_binding.json'));h=lambda p:hashlib.file_digest(open(p,'rb'),'sha256').hexdigest();assert h(parent['child'])==parent['child_compressed_sha256']
paths=[old425,old1633,cpfile,prefix+'_auto_unitizer_0_weights.txt',prefix+'_auto_unitizer_0_row_witness.json'];r=dict(status='PASS_ACTUAL_NONUNIT_POLYNOMIAL_TWO_SOURCE_COMPLETION_ALL275_ROWS_INDEPENDENT_TWO_VARIABLE_INTEGER_POLYNOMIAL_IDENTITIES_AND_ACTUAL_NONPIVOT_PLUS_ONE_REJECTION',parent_full_compressed_sha256=parent['child_compressed_sha256'],parent_full_compressed_sha256_freshly_checked=True,extracted_source_parent_prefix_CRC_not_checked=True,extracted_gzip_and_both_native_snapshot_full_CRC_checked=True,source_keys=[425,1633],replacement_destination=1633,actual_all_word_row_identities_checked=len(words),negative_actual_nonpivot_word=negative_word,weight425_is_nonunit_polynomial=True,weight1633_is_known_unit=True,artifact_hashes={p:h(p)for p in paths},seconds=time.monotonic()-start,scope='Independent two-variable polynomial reconstruction of actual full source completion only. Native Gaussian/full parent inverse separate. No fullclassification claim.');Path('work/7306_actual_two_source_polynomial_completion_independent.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'],r['seconds'])
