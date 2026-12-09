from pathlib import Path
import json,gzip,pickle,math,time
start=time.monotonic();stats=[]
with gzip.open('work/3146_small601_functional_closure.binary.gz','rb')as st:
 h=pickle.load(st);nb=h['new_rows'];n=h['parent_metadata']['parent_metadata']['source_count'];nt=h['parent_metadata']['parent_metadata']['target_count']
 for i in range(nb+n+nt):
  rec,x,e,loc=pickle.load(st);den,dim,width,ex,nums=rec
  if not nums:continue
  gg=abs(nums[0])
  for a in nums[1:]:
   gg=math.gcd(gg,a)
   if gg==1:break
  raw=max(abs(a).bit_length()for a in nums);primitive=max(abs(a//gg).bit_length()for a in nums);stats.append({'row':i,'kind':'new_basis'if i<nb else'source'if i<nb+n else'target','terms':len(nums),'denominator_bits':int(den).bit_length(),'numerator_content_bits':int(gg).bit_length(),'raw_max_numerator_bits':raw,'primitive_max_numerator_bits':primitive})
 assert pickle.load(st)['complete']
Path('work/3148_numeric_content_diagnostic.json').write_text(json.dumps({'status':'EXACT_INTEGER_CONTENT_CACHE_DIAGNOSTIC','stats':stats,'seconds':time.monotonic()-start},indent=2)+'\n');print('CONTENT_DIAGNOSTIC',len(stats),'maxcontent',max(q['numerator_content_bits']for q in stats),'maxraw',max(q['raw_max_numerator_bits']for q in stats),'maxprimitive',max(q['primitive_max_numerator_bits']for q in stats),'seconds',time.monotonic()-start,flush=True)
