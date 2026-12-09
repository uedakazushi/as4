import json,sympy as s
from pathlib import Path
for prefix,size in[('459',5),('463',6)]:
 for f in Path('work').glob(f'{prefix}_{size}_*_generators.json'):
  d=json.loads(f.read_text());names=['z'+str(j)for j in[4,5,8,10,11,14]];pars=['z'+str(j)for j in d['representative']if j not in d['basis']];vs=s.symbols(' '.join(names+pars+['h','g']));ns={str(v):v for v in vs};es=[s.sympify(e,locals=ns)for e in d['generators']];h=ns['h'];p=s.cancel((es[-2]+1)/h);PP=s.Poly(p,*vs[:-2]);units=[ns[n]for n in pars]+[ns[n]for n in names if min(ex[list(vs[:-2]).index(ns[n])]for ex,co in PP.terms())>0];qs=[]
  for e in es[:-2]:
   poly=s.Poly(e,*vs[:-2]);mon=s.prod(v**min(ex[list(vs[:-2]).index(v)]for ex,co in poly.terms())for v in units);qs.append(s.cancel(e/mon))
  qs+=es[-2:];d['generators']=list(map(str,qs));name='466_'+str(size)+'_'+str(d['case']);Path('work/'+name+'_generators.json').write_text(json.dumps(d,indent=2)+'\n');fmt=lambda e:str(e).replace('**','^');out='ring r=0,('+','.join(map(str,vs))+'),dp;\nideal J='+','.join(map(fmt,qs))+';\nideal G=std(J);\nprint("BASIS");print(G);\nmatrix LL=lift(J,ideal(1));\nfor(int aa=1;aa<=nrows(LL);aa++){print("COEFF "+string(aa));print(string(LL[aa,1]));}\nquit;\n';Path('work/'+name+'.sing').write_text(out)
