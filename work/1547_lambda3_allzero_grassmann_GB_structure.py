from pathlib import Path
import re,json,itertools,sympy as s
path=Path('work/1542_lambda3_allzero_grassmann_factored_global.out');names=['ww','zz','b0','b1','y0','y1','y3','b2'];supports=[];sparse=[];subset={'b0','b1','b2','y1'};elim=[]
with path.open()as f:
 for line in f:
  if line.startswith('#')or not line.strip()or line.strip()in(']',']:'):continue
  expr=line.strip().lstrip('[').rstrip(', ]:');first=re.split('[+-]',expr.lstrip('- '),maxsplit=1)[0];ss=set(re.findall(r'\b(ww|zz|b\d+|y\d+)\b',first));assert ss;supports.append(ss);allvars=set(re.findall(r'\b(ww|zz|b\d+|y\d+)\b',expr))
  if len(allvars)<=3:sparse.append({'variables':sorted(allvars),'poly':expr})
  if allvars<=subset:elim.append(expr)
free=[]
for bits in itertools.product((0,1),repeat=len(names)):
 ss={q for q,b in zip(names,bits)if b}
 if not any(vv<=ss for vv in supports):free.append(ss)
dim=max(map(len,free));maximal=[sorted(ss)for ss in free if len(ss)==dim];print('GRASS_QQ_GB_DIM',dim,'FREE_BASES',maximal,'SPARSE_POLYS',len(sparse),'ELIM_BASE',len(elim),flush=True)
for rec in sparse:print('SPARSE',rec['variables'],rec['poly'][:2500],flush=True)
for expr in elim:print('BASE_REL',s.factor(s.sympify(expr.replace('^','**'))),flush=True)
Path('work/1547_lambda3_allzero_grassmann_GB_structure_report.json').write_text(json.dumps({'scope':'QQmsolveGBinspection;necessity/leadingbasisvaliditymustbereplayed','dimension':dim,'free_bases':maximal,'sparse_polynomials':sparse,'base_elimination':elim},indent=2)+'\n')
