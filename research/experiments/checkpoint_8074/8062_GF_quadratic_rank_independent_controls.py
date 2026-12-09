from pathlib import Path
import json,struct,hashlib,subprocess,sympy as S
exec(Path('work/8059_independent_quadratic_point_and_Hensel_lifts.py').read_text().split("k,t=S.symbols")[0])
k,t=S.symbols('k tau');columns={10:{16:k,256:1},20:{16:1,256:k},30:{16:k+3,256:1+3*k},6000:{16:10*k+t,256:10+k*t},6001:{4096:1},6002:{16:10*k+t,256:10+k*t,4096:1}}
def txt(q):
 b=str(q).encode();return struct.pack('<I',len(b))+b
def encode(items):
 raw=struct.pack('<IIII',0x4153344B,0,3,3)
 for key,col in items:
  raw+=struct.pack('<II',key,len(col))
  for word,F in sorted(col.items()):
   terms=S.Poly(F,k,t,domain='ZZ').terms();raw+=struct.pack('<QI',word,len(terms))
   for(i,j),n in terms:raw+=struct.pack('<I',i|(j<<8))+txt(n)
 return raw
raw=encode(columns.items());base='/tmp/as4-research/8062_GF_quadratic_control';inp=base+'.bin';Path(inp).write_bytes(raw);sha=hashlib.sha256(raw).hexdigest()
q=subprocess.run(['work/8062_native',inp,base+'.json',sha],capture_output=True,text=True);assert q.returncode==0,(q.stdout,q.stderr);R=json.load(open(base+'.json'))
def rank(keys):
 basis={}
 for key in keys:
  v=[]
  for word in [16,256,4096]:
   value=(0,0)
   for(i,j),n in S.Poly(columns[key].get(word,0),k,t).terms():
    a=(1,0)
    for _ in range(i):a=mul(a,(0,1),p)
    for _ in range(j):a=mul(a,(43,0),p)
    value=add(value,(int(n)*a[0]%p,int(n)*a[1]%p),p)
   v.append(value)
  for i,a in enumerate(v):
   if a==(0,0):continue
   if i not in basis:basis[i]=[mul(inv(a),b,p)for b in v];break
   v=[add(b,neg(mul(a,c,p),p),p)for b,c in zip(v,basis[i])]
 return len(basis)
expected=[rank([10,20,30,j])for j in [6000,6001,6002]]
assert R['source_rank']==rank([10,20,30])==2 and R['individual_augmented_ranks']==expected==[2,3,3]and R['all_targets_augmented_rank']==3 and R['selected_square_rank']==2 and R['selected_square_determinant']!=[0,0]
negative=[]
q=subprocess.run(['work/8062_native',inp,base+'_wrongsha.json','0'*64],capture_output=True,text=True);assert q.returncode!=0;negative.append('whole_input_SHA_required')
bad=list(columns.items());bad[3],bad[4]=bad[4],bad[3];b=encode(bad);path=base+'_roles.bin';Path(path).write_bytes(b)
q=subprocess.run(['work/8062_native',path,base+'_roles.json',hashlib.sha256(b).hexdigest()],capture_output=True,text=True);assert q.returncode!=0 and 'target role order'in q.stderr;negative.append('target_role_swap_fresh_input_SHA')
Path('work/8062_GF_quadratic_rank_independent_certificate.json').write_text(json.dumps(dict(status='PASS_GF1009_SQUARED_ORIGINAL_INTEGER_RANK_SELECTOR_INDEPENDENT_PLAIN_INTEGER_PAIR_ELIMINATION',source_rank=2,individual_augmented_ranks=expected,all_targets_augmented_rank=3,selected_square_rank_and_determinant_checked=True,negative_controls=negative,char0_rank_upper_bound_or_membership_claim=False),indent=2)+'\n');print('GF_QUADRATIC_RANK_INDEPENDENT_CONTROLS_PASS',expected)
