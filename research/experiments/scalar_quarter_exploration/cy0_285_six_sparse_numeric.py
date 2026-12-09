import json,random,time,sympy as s
from pathlib import Path
from sympy.polys.matrices import DomainMatrix
src=json.load(open('work/284_six_additional_samples.json'))[0];assert(src['x'],src['y'])==(2,7);t=s.symbols('t:7');pp=list(map(s.sympify,src['pf8']));h=s.sympify(src['six_cubics'][0]);units=[s.I if any(s.im(c)!=0 for c in s.Poly(q,*t).coeffs())else s.S.One for q in pp];pol=[s.Poly(s.expand(q/u),*t,domain=s.QQ)for q,u in zip(pp,units)];mons=sorted(set(m for q in pol for m in q.monoms()),reverse=True);mi={m:i for i,m in enumerate(mons)};data={}
for k,q in enumerate(pol):
 for m,c in q.terms():
  if c:data.setdefault(mi[m],{})[k]=s.QQ.from_sympy(c)
M=DomainMatrix(data,(len(mons),165),s.QQ);rng=random.Random(285);result=[]
for target_index in[1,2,3,4,6]:
 target=s.Poly(s.expand(t[target_index]*h/s.I),*t,domain=s.QQ);support=set(target.monoms());V=DomainMatrix({mi[m]:{0:s.QQ.from_sympy(c)}for m,c in target.terms()if c},(len(mons),1),s.QQ);scores=[(len(set(q.monoms())-support),len(q.monoms()))for q in pol];best=None;start=time.monotonic()
 for trial in range(45):
  if trial==0:order=sorted(range(165),key=lambda k:scores[k])
  else:
   jitter=[rng.random()for _ in range(165)];weight=10**rng.uniform(-1,1);order=sorted(range(165),key=lambda k:scores[k][0]*weight+jitter[k]*20)
  L=M.extract(range(len(mons)),order).hstack(V);R,piv=L.rref();assert all(k<165 for k in piv);R=R.to_Matrix();co={order[k]:R[row,165]for row,k in enumerate(piv)if R[row,165]!=0}
  if best is None or len(co)<len(best):
   best=co;print('target',target_index,'trial',trial,'support',len(best),'seconds',time.monotonic()-start,flush=True)
  if len(best)<=8:break
 assert s.expand(sum((c*pol[k].as_expr()for k,c in best.items()),s.S.Zero)-target.as_expr())==0
 result.append({'target_index':target_index,'pf_indices':sorted(best),'numeric_combination':{str(k):str(c)for k,c in best.items()}});Path('work/285_six_sparse_numeric.json').write_text(json.dumps(result,indent=2)+'\n')
