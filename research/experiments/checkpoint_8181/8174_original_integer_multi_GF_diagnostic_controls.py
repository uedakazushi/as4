from pathlib import Path
import sympy as S,struct,hashlib,json,subprocess
k,t=S.symbols('k tau');base='work/8174_multi_GF';points=[(101,7,11),(103,11,13)]
def text(value):
 b=str(value).encode();return struct.pack('<I',len(b))+b
def encode(C,duplicate_word=False):
 raw=struct.pack('<IIII',0x4153344B,0,2,3)
 for key,col in C.items():
  col={w:S.expand(f)for w,f in col.items()if f!=0};raw+=struct.pack('<II',key,len(col))
  for w,f in col.items():
   terms=S.Poly(f,k,t,domain='ZZ').terms();raw+=struct.pack('<QI',16 if duplicate_word else w,len(terms))
   for(a,b),n in terms:raw+=struct.pack('<I',a|(b<<8))+text(n)
 return raw
def save(path,raw):Path(path).write_bytes(raw);return hashlib.sha256(raw).hexdigest()
def rank(rows,p):
 A=[list(v)for v in rows];r=0
 for j in range(len(A[0])):
  z=next((i for i in range(r,len(A))if A[i][j]%p),None)
  if z is None:continue
  A[r],A[z]=A[z],A[r];a=pow(A[r][j]%p,-1,p);A[r]=[v*a%p for v in A[r]]
  for i in range(len(A)):
   if i!=r:
    a=A[i][j]%p;A[i]=[(x-a*y)%p for x,y in zip(A[i],A[r])]
  r+=1
  if r==len(A):break
 return r
def run(parent,spec,prefix,ih,sh,ok=True):
 p=subprocess.run(['work/8170_native',parent,spec,prefix,ih,sh],capture_output=True,text=True,timeout=60);assert(p.returncode==0)==ok,(p.stdout,p.stderr);return p
literal='2\n'+''.join(f'{p} {a} {b}\n'for p,a,b in points);spec=base+'_points.txt';sh=save(spec,literal.encode());cases=[]
for label,C in [('full_source_rank',{10:{16:k+7,64:S.Integer(1)},20:{16:t+7,64:S.Integer(2)}}),('proper_image',{10:{16:k+7,64:k+7},20:{16:t+7,64:t+7}})]:
 if label=='full_source_rank':
  for key,a,b in [(6000,3,-2),(6001,1,1),(6002,k+t,0)]:C[key]={w:S.expand(a*C[10][w]+b*C[20][w])for w in [16,64]}
 else:C.update({6000:{16:k+t+14,64:k+t+14},6001:{64:S.Integer(1)},6002:{16:2*k+14,64:2*k+14}})
 parent=base+'_'+label+'.bin';ih=save(parent,encode(C));prefix=base+'_'+label;run(parent,spec,prefix,ih,sh);report=json.load(open(prefix+'.json'))
 for native,(p,a,b)in zip(report['points'],points):
  vectors=[[int(S.expand(C[key].get(w,0)).subs({k:a,t:b}))%p for w in [16,64]]for key in C];rows=lambda indices:[[vectors[j][i]for j in indices]for i in range(2)]
  sr=rank(rows([0,1]),p);aug=[rank(rows([0,1,j]),p)for j in [2,3,4]];joint=rank(rows(range(5)),p)
  assert(native['source_rank'],native['individual_augmented_ranks'],native['joint_augmented_rank'])==(sr,aug,joint)
 cases.append(dict(case=label,points=len(points),independent_plain_integer_row_Gaussian_ranks_match=True))
 run(parent,spec,prefix+'_bad_input_SHA','0'*64,sh,False)
 bad=base+'_'+label+'_duplicate_word.bin';bh=save(bad,encode(C,True));run(bad,spec,prefix+'_duplicate_word',bh,sh,False)
for label,badliteral in [('known_unit_zero','1\n101 1 11\n'),('composite','1\n121 7 11\n'),('duplicate','2\n101 7 11\n101 7 11\n')]:
 badspec=base+'_'+label+'.txt';h=save(badspec,badliteral.encode());run(parent,badspec,base+'_'+label,ih,h,False)
Path('work/8174_multi_GF_diagnostic_certificate.json').write_text(json.dumps(dict(status='PASS_ORIGINAL_INTEGER_MULTI_GF_DIAGNOSTIC_ALL_RANKS_INDEPENDENT_ROW_GAUSSIAN_AND_NEGATIVE_CONTROLS',cases=cases,negative_controls=['whole_input_SHA','fresh_SHA_duplicate_words','S21_unit_zero','composite_modulus','duplicate_points'],char0_rank_or_membership_not_claimed=True),indent=2)+'\n');print('MULTI_GF_ORIGINAL_CONTROLS_PASS')
