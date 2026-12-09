from pathlib import Path
import pickle,gzip,json,time
from flint import fmpq_mpoly_ctx
pc=fmpq_mpoly_ctx.get(('xi','eta'),ordering='lex');start=time.monotonic();records=[]
def content(packed):
 den,dim,width,exponents,nums=packed;assert width==1 and dim==14;groups={}
 for i,c in enumerate(nums):
  m=exponents[i*dim:(i+1)*dim];groups.setdefault(m[:12],{})[tuple(m[12:])]=c
 common=None
 for dd in sorted(groups.values(),key=len):
  p=pc.from_dict(dd);mon=p.term_content().monoms()[0];p=p//pc.from_dict({mon:1});p=p/p.leading_coefficient();common=p if common is None else common.gcd(p)
  if common.total_degree()==0:break
 return common/common.leading_coefficient()
with gzip.open('work/2985_iterated_cubic.binary.gz','rb')as stream:
 h=pickle.load(stream)
 for i in range(h['new_cubic_count']+2*h['zero_basis_count']):pickle.load(stream)
 for i in range(len(h['pending_sources'])):
  meta=pickle.load(stream);packed,x,e=pickle.load(stream);full=pickle.load(stream);c=content(packed);co,fs=c.factor();result={'source':meta['source'],'last':meta['last'],'content':str(c),'factors':[[str(p),int(n)]for p,n in fs],'row_terms':len(packed[-1])};records.append(result);print(result,time.monotonic()-start,flush=True)
 footer=pickle.load(stream);assert footer['roundtrips_exact']
Path('work/2991_pending_parameter_contents.json').write_text(json.dumps({'status':'EXACT_QQ_PARAMETER_CONTENTS_OF_PENDING_ROWS','records':records,'seconds':time.monotonic()-start},indent=2)+'\n')
