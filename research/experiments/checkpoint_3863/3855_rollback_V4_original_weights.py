from pathlib import Path
import json,struct,time,gzip
from flint import fmpq,fmpq_poly
st=time.monotonic();reports=[json.loads(Path('work/3852_axis_V4_QQ_relation_'+str(j)+'.json').read_text())for j in range(3)];weights=[]
for j,rep in enumerate(reports):
 assert rep['status']=='PASS';w={}
 for term in rep['identities'][0]:
  key,e=rep['source_specs'][term['source']];mon=fmpq_poly([0]*e+[fmpq(term['coefficient'])]);w[key]=w.get(key,fmpq_poly([]))+mon
 w[5940+j]=-fmpq_poly([0]*rep['target_multiplier_x_power']+[1]);weights.append(w)
raw=memoryview(Path('work/3842_axis_V4_QQ_prefix.json.history').read_bytes());pos=0

def get(fmt):
 global pos
 v=struct.unpack_from(fmt,raw,pos);pos+=struct.calcsize(fmt);return v
def string():
 global pos
 n,=get('<I');v=raw[pos:pos+n].tobytes().decode();pos+=n;return v
def poly():
 n,=get('<I');d={}
 for _ in range(n):e,=get('<I');d[e]=fmpq(string())
 return fmpq_poly([d.get(e,0)for e in range(max(d,default=-1)+1)])
magic,n=get('<II');assert magic==0x41533448 and n==493;history=[]
for _ in range(n):
 key,=get('<I');co=fmpq(string());count,=get('<I');others=[]
 for _ in range(count):j,=get('<I');others.append((j,poly()))
 history.append((key,co,others))
assert pos==len(raw);del raw
for step,(key,co,others)in enumerate(reversed(history)):
 for w in weights:
  assert not w.get(key);value=fmpq_poly([])
  for j,factor in others:
   if w.get(j):value+=w[j]*factor
  if value:w[key]=-value/co
 if step%100==0:print('ROLLED_BACK_EXACT_QQ_UNIT_STEPS',step,'seconds',time.monotonic()-st,flush=True)
report={'status':'EXTRACTED_EXACT_QQ_ORIGINAL_WEIGHTS_AWAIT_DIRECT_IDENTITY_CHECK','target_x_powers':[rep['target_multiplier_x_power']for rep in reports],'identities':[],'seconds':time.monotonic()-st}
for i,w in enumerate(weights):
 assert w[5940+i]==-fmpq_poly([0]*reports[i]['target_multiplier_x_power']+[1]);assert all(not w.get(5940+j)for j in range(3)if j!=i)
 terms=[{'source_key':key,'coefficients':[str(c)for c in pol.coeffs()]}for key,pol in sorted(w.items())if key<5940 and pol];rec={'target_index':i,'source_weights':terms,'max_x_degree':max(len(t['coefficients'])-1 for t in terms),'source_count':len(terms)};report['identities'].append(rec);print('ORIGINAL_AXIS_WEIGHT_COUNT',i,rec['source_count'],'degree',rec['max_x_degree'],flush=True)
raw=json.dumps(report,indent=2).encode();Path('work/3855_axis_V4_original_weights.json.gz').write_bytes(gzip.compress(raw,mtime=0));print('ORIGINAL_WEIGHTS_EXPORTED_GZIP',len(raw),len(gzip.compress(raw,mtime=0)),time.monotonic()-st,flush=True)
