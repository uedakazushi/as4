import runpy
from pathlib import Path
# Reuse the interpolation routine, retaining its explicit discovery-only scope.
ns=runpy.run_path('work/2339_binary_coordinate_interpolation.py');globals().update(ns)
newfits={};newproposal={};labels2=['Z3scaled','v3Z','v5Z','v6Z','v10Z']
for prime in primes:
 records=json.load(open('work/2336_binary_parameter_odd_gauge_'+str(prime)+'.json'))['records'];values={name:[[]for j in range(4)]for name in labels2}
 for record in records:
  tt=record['t'];TT=tt*tt;AA=TT*TT-25*TT+36;BB=TT*TT-23*TT+40;raw=extract(record)
  def md(q):return int(s.numer(q))*pow(int(s.denom(q))%prime,-1,prime)%prime
  field={name:[md(q)*(tt**power)%prime for q,power in zip(coeff,[1,0,1,0]if labels[name][3]else[0,1,0,1])]for name,coeff in raw.items()}
  u0=-(TT-1)*(TT*TT-20*TT+28)*pow(16*AA%prime,-1,prime)%prime;u1=-tt*BB*pow(2*AA%prime,-1,prime)%prime;s0=(TT-4)*(TT*TT-8*TT+10)*pow(2*AA%prime,-1,prime)%prime;s1=2*tt*(TT-4)*(TT-8)*pow(AA%prime,-1,prime)%prime
  def mul(a,b):
   out=[0]*4
   for i,c in enumerate(a):
    for j,d in enumerate(b):
     mu=(i%2)+(j%2);rr=(i//2)+(j//2);terms={(mu,rr):c*d%prime}
     if rr==2:terms={(mu,0):c*d*s0%prime,(mu+1,0):c*d*s1%prime}
     while any(m>=2 for m,r in terms):
      nxt={}
      for(m,r),q in terms.items():
       if m<2:nxt[m,r]=(nxt.get((m,r),0)+q)%prime
       else:
        nxt[m-2,r]=(nxt.get((m-2,r),0)+q*u0)%prime;nxt[m-1,r]=(nxt.get((m-1,r),0)+q*u1)%prime
      terms=nxt
     for(m,r),q in terms.items():out[m+2*r]=(out[m+2*r]+q)%prime
   return out
  f=field['Z3']
  for j,q in enumerate(raw['Z3']):values['Z3scaled'][j].append((TT%prime,md(q)*pow(AA,2,prime)%prime))
  for name in ['v3','v5','v6','v10']:
   w=mul(f,field[name]);parity=[1,0,1,0]if labels[name][3]else[0,1,0,1]
   for j,(q,power)in enumerate(zip(w,parity)):values[name+'Z'][j].append((TT%prime,q*pow(tt**power,-1,prime)%prime))
 newfits[prime]={name:[rational_fit(samples,prime)for samples in rows]for name,rows in values.items()}
for name in labels2:
 coeff=[]
 for j in range(4):
  f1,f2=[newfits[p][name][j]for p in primes]
  if f1 is None or f2 is None or f1['degrees']!=f2['degrees']:coeff.append(None);continue
  exprs=[]
  for part in ['numerator','denominator']:
   arr=[]
   for a,b in zip(f1[part],f2[part]):
    q=a+primes[0]*((b-a)*pow(primes[0],-1,primes[1])%primes[1]);c=_integer_rational_reconstruction(q,primes[0]*primes[1],s.ZZ);arr.append(c)
   exprs.append(None if any(c is None for c in arr)else sum(s.Rational(c)*T**k for k,c in enumerate(arr)))
  if any(e is None for e in exprs):coeff.append(None);continue
  expr=s.factor(exprs[0]/exprs[1]);
  if name=='Z3scaled':expr=s.factor(expr/(T*T-25*T+36)**2)
  coeff.append(str(expr))
 newproposal[name]=coeff;print('NATURAL_COORDINATE',name,coeff,flush=True)
Path('work/2340_binary_natural_coordinates.json').write_text(json.dumps({'scope':'DISCOVERY_ONLY;allcoefficientfunctionsrequireoriginalQQ(t)Pfaffiancheck;mu/rrelationsusedasconjectures','proposal':newproposal,'fits':newfits},indent=2)+'\n')
