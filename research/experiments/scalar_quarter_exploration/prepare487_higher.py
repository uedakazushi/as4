import json,re
from fractions import Fraction
from pathlib import Path
from itertools import permutations
D=json.loads(Path('work/415_c0_four_points_real.json').read_text());charts=json.loads(Path('work/459_higher_orbits.json').read_text());weights=D['weights'];edges={(w.index(2),w.index(0)):j for j,w in enumerate(weights)if tuple(w)!=(1,1,1,1)};pure=[4,5,8,10,11,14]
def parse(expr):
 out={}
 for term in re.findall(r'[+-]?[^+-]+',expr.replace(' ','').replace('**','^')):
  co=Fraction(1);p=[0]*18
  if term.startswith('-'):co=-co;term=term[1:]
  elif term.startswith('+'):term=term[1:]
  for f in term.split('*'):
   if '/'in f:
    f,den=f.split('/');co/=Fraction(den)
   if f.startswith('z'):
    a,b=f.split('^')if'^'in f else(f,'1');p[int(a[1:])]+=int(b)
   else:co*=Fraction(f)
  k=tuple(p);out[k]=out.get(k,Fraction(0))+co
 return{k:v for k,v in out.items()if v}
Es=[parse(e)for e in D['E'].values()];pf=parse(D['pf'])
def norm(P,rep,basis):
 out={}
 for k,v in P.items():
  if any(k[j]and j not in rep+pure for j in range(18)):continue
  n=tuple(0 if j in basis else k[j]for j in range(18));out[n]=out.get(n,Fraction(0))+v
 return{k:v for k,v in out.items()if v}
def fmt(P):
 if not P:return'0'
 terms=[]
 for k,v in sorted(P.items()):
  coeff=str(v);m='*'.join('z'+str(j)+('^'+str(k[j])if k[j]>1 else'')for j in range(18)if k[j]);terms.append(coeff+('*'+m if m else''))
 return'+'.join(terms).replace('+-','-')
allmeta=[]
for rec in charts:
 if rec['support_size']<7:continue
 rep=rec['representative'];basis=None
 for pp in permutations(range(4)):
  candidate=[edges[(pp[j],pp[(j+1)%4])]for j in range(4)]
  if all(j in rep for j in candidate):basis=candidate;break
 if basis is None:
  for pp in permutations(range(4),3):
   tri=[edges[(pp[j],pp[(j+1)%3])]for j in range(3)]
   if not all(j in rep for j in tri):continue
   extra=next((j for j in rep if any(weights[j][v]!=1 for v in set(range(4))-set(pp))),None)
   if extra is not None:basis=tri+[extra];break
 if basis is None:basis=rec['basis']
 assert len(basis)==4
 pars=[j for j in rep if j not in basis];P=norm(pf,rep,basis);unit=pars+[j for j in pure if P and min(k[j]for k in P)>0];qs=[]
 for EE in Es:
  E=norm(EE,rep,basis)
  if not E:continue
  div={j:min(k[j]for k in E)for j in unit};E={tuple(k[j]-div.get(j,0)for j in range(18)):v for k,v in E.items()};qs.append(fmt(E))
 qs+=['h*('+fmt(P)+')-1','g*'+'*'.join('z'+str(j)for j in pars)+'-1'];meta=rec|{'basis':basis,'generators':qs};name='487_'+str(rec['support_size'])+'_'+str(rec['case']);Path('work/'+name+'_generators.json').write_text(json.dumps(meta,indent=2)+'\n');vars=['z'+str(j)for j in pure+pars]+['h','g'];script='ring r=0,('+','.join(vars)+'),dp;\nideal J='+','.join(qs)+';\nprint("START '+name+'");\nideal G=slimgb(J);\nprint("SIZE");size(G);print("DIM");dim(G);\nwrite("work/'+name+'_basis.txt",string(G));\nquit;\n';Path('work/'+name+'.sing').write_text(script);allmeta.append(meta)
Path('work/487_higher_charts.json').write_text(json.dumps(allmeta,indent=2)+'\n');print('Prepared',len(allmeta))
