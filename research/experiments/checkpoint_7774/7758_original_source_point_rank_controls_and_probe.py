from pathlib import Path
import json,hashlib,subprocess,struct,sympy as S
exe='work/7757_original_AS4K_point_rank_diagnostics';k,t=S.symbols('k tau');P=1000000007;D=t*(t-4);keys=[1,2,3,8000,8001,8002];cols=[{16:7*D,256:7*(k-5)*D},{16:3*t*D,256:3*(t-1)*D},{16:2*(k-5)*D,256:2*t*(t-1)*D},{16:k-4},{256:t-1},{256:t-1}];raw=bytearray(struct.pack('<IIII',0x4153344B,0,3,3))
for key,col in zip(keys,cols):
 raw+=struct.pack('<II',key,len(col))
 for word,F in col.items():
  terms=S.Poly(F,k,t,domain='ZZ').terms();raw+=struct.pack('<QI',word,len(terms))
  for(a,b),n in terms:
   text=str(n).encode();raw+=struct.pack('<II',a|(b<<8),len(text))+text
parent=Path('/tmp/as4-research/7758_point_rank_control_AS4K.bin');parent.write_bytes(raw);words=Path('work/7758_point_rank_control_words.txt');words.write_text('2\n16\n256\n');sha=hashlib.sha256(raw).hexdigest();prefix='work/7758_point_rank_control';points=[('5','7'),('-2','7'),('-1/2','11'),('-2','4')];args=[exe,str(parent),str(words),prefix,sha,str(P)]+[v for p in points for v in p];subprocess.run(args,check=True);report=json.load(open(prefix+'.json'))
def rank(A):
 if not any(any(row)for row in A):return 0
 if any((A[0][i]*A[1][j]-A[0][j]*A[1][i])%P for i in range(len(A[0]))for j in range(i)):return 2
 return 1
checks=0
for pt,R in zip(points,report['points']):
 K,T=map(S.Rational,pt)
 def mod(v):
  q=S.Rational(v);return(int(q.p)*pow(int(q.q),-1,P))%P
 A=[[mod(S.sympify(col.get(word,0)).subs({k:K,t:T}))for col in cols]for word in[16,256]]
 assert R['source_rank']==rank([row[:3]for row in A]);assert R['all_targets_augmented_rank']==rank(A);assert R['individual_augmented_ranks']==[rank([row[:3]+[row[3+j]]for row in A])for j in range(3)];checks+=5
negative=[]
for label,change in [('wrong_RAW_hash',{4:'0'*64}),('composite_modulus',{5:'1000000008'})]:
 a=args.copy()
 for j,v in change.items():a[j]=v
 q=subprocess.run(a,capture_output=True,text=True);assert q.returncode;negative.append(label)
Path('work/7758_point_rank_independent_control_certificate.json').write_text(json.dumps({'status':'PASS_SIGNED_AND_RATIONAL_KAPPA_POINT_RANK_SYMPY_CONTROLS','rank_checks':checks,'negative_controls':negative,'includes_tau4_actual_rank_loss':True},indent=2)+'\n')
rootsha='c9c9873e392edc0e4b7f754383d4db4bf966fa13582ad702514aefb2e660db53';args=[exe,'work/6319_three_L_residual_source.bin','work/7722_original_PL_516_words.txt','work/7758_actual_original_PL_exceptional_points',rootsha,str(P),'-2','7','-2','11','-1/2','7','-1/2','11','5','7'];subprocess.run(args,check=True);print('ACTUAL_POINT_DIAGNOSTICS_COMPLETE')
