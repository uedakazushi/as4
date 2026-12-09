import runpy,itertools,time,json
from pathlib import Path
ns=runpy.run_path('work/2304_balanced_nondeg_tone_candidate.py');globals().update(ns)
L=s.QQ.algebraic_field(s.I,s.sqrt(6),s.sqrt(3));RL=R.convert_to(L);zeta=(-1+s.I*s.sqrt(3))/2;B0=DM.from_Matrix(s.Matrix.hstack(s.eye(4)[:,0],s.eye(4)[:,3],s.Matrix([0,1,zeta,0]),s.Matrix([0,1,s.conjugate(zeta),0]))).convert_to(L);found=[];admissible=0
for orientation,B in [('direct',B0),('dual',B0.inv().transpose())]:
 BI=B.inv();rows=[];bil=BI.to_list()
 for i,j in itertools.product(range(4),repeat=2):rows.append([bil[i][a]*bil[j][b]for a,b in itertools.product(range(4),repeat=2)])
 RR=DM(rows,(16,16),L)*RL
 for perm in itertools.permutations(range(4)):
  mons=sorted(itertools.product(range(4),repeat=2),reverse=True);raw=RR.extract([4*perm[i]+perm[j]for i,j in mons],range(6)).transpose();E,piv=raw.rref();lead=[mons[j]for j in piv]
  if set(lead)!={(i,j)for i in range(4)for j in range(i)}:continue
  admissible+=1;rules={mons[col]:{mons[j]:-co for j,co in enumerate(row)if j!=col and co}for col,row in zip(piv,E.to_list())};cache={}
  def nf(word):
   if word in cache:return cache[word]
   at=next((i for i in range(len(word)-1)if word[i:i+2]in rules),None)
   if at is None:return{word:L.one}
   result={}
   for pair,co in rules[word[at:at+2]].items():
    for w,q in nf(word[:at]+pair+word[at+2:]).items():result[w]=result.get(w,L.zero)+co*q
   cache[word]={w:q for w,q in result.items()if q};return cache[word]
  good=True
  for a,b,c in itertools.combinations(range(4),3):
   word=(c,b,a);out={}
   for at,sign in [(0,1),(1,-1)]:
    for pair,co in rules[word[at:at+2]].items():
     for w,q in nf(word[:at]+pair+word[at+2:]).items():out[w]=out.get(w,L.zero)+sign*co*q
   if any(out.values()):good=False;break
  print('PBW_ADMISSIBLE',orientation,perm,'OVERLAPS',good,flush=True)
  if good:found.append({'orientation':orientation,'permutation':perm,'rules':{str(k):{str(w):str(L.to_sympy(co))for w,co in rr.items()}for k,rr in rules.items()}})
print('TONE_PBW_SCREEN',admissible,len(found),flush=True);Path('work/2308_balanced_nondeg_tone_pbw.json').write_text(json.dumps({'scope':'Onlyspecifiedtwoadaptedbases/24orders;notarbitraryPBWexclusion','admissible':admissible,'found':found},indent=2)+'\n')
