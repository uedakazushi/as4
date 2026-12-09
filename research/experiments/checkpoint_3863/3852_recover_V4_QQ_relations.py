from pathlib import Path
import struct,time,json,sys,sympy as S
from sympy.polys.rings import ring
sys.path.insert(0,'code')
from exact_polynomial_span import certify_polynomial_span
st=time.monotonic();row_index=int(sys.argv[1])if len(sys.argv)>1 else 0;prof=json.loads(Path('work/3825_axis_selected_profile.json').read_text());can=json.loads(Path('work/3851_axis_V4_canonical_target_relations.json').read_text());gf=can['rows'][row_index];ns=can['target_start'];keys=prof['source_keys'];needed={keys[int(j)]for j in gf if int(j)<ns};targetkey=5940+row_index;needed.add(targetkey)
raw=memoryview(Path('work/3842_axis_V4_QQ_prefix.json.state').read_bytes());pos=0

def get(fmt):
 global pos
 v=struct.unpack_from(fmt,raw,pos);pos+=struct.calcsize(fmt);return v
magic,nsource,nt=get('<III');assert magic==0x41533453 and nt==3;R,*vars=ring(tuple('v'+str(j)for j in range(12))+('x',),S.QQ);X=vars[-1];polys={};rowcache={}
for _ in range(nsource+nt):
 key,count=get('<II');want=key in needed;terms={}
 for _ in range(count):
  row,n=get('<QI')
  if want:base=rowcache.setdefault(row,tuple((row>>(4*j))&15 for j in range(12)))
  for _ in range(n):
   e,k=get('<II')
   if want:
    co=raw[pos:pos+k].tobytes().decode();parts=co.split('/');a=int(parts[0]);b=int(parts[1])if len(parts)==2 else 1;terms[base+(e,)]=S.QQ(a,b)
   pos+=k
 if want:polys[key]=R.from_dict(terms)
assert pos==len(raw)and len(polys)==len(needed);del raw
source_specs=[];sources=[]
for j,coeffs in gf.items():
 j=int(j)
 if j>=ns:continue
 for e,c in enumerate(coeffs):
  if c:source_specs.append([keys[j],e]);sources.append(polys[keys[j]]*X**e)
target=polys[targetkey]*X**can['target_powers_x'][row_index];print('QQ_PARAMETRIC_SUPPORT_READY',row_index,len(sources),'source_terms',sum(len(q)for q in sources),'target_terms',len(target),'seconds',time.monotonic()-st,flush=True)
report=certify_polynomial_span(sources,[target],max_primes=24,prefer_sparse=True);report.update(scope='EXACTQQ[x]residualpolynomialspanAFTER493QQunitpivots;notASexhaustionbyitself',target_index=row_index,target_multiplier_x_power=can['target_powers_x'][row_index],source_specs=source_specs,unit_prefix_steps=493,seconds=time.monotonic()-st);Path('work/3852_axis_V4_QQ_relation_'+str(row_index)+'.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS_AXIS_PARAMETRIC_QQ_RESIDUAL_RELATION',row_index,report['seconds'],flush=True)
