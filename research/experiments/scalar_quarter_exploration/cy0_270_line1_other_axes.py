import sys,json,itertools
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import tensor_quad
out=[]
for rec in json.load(open('work/270_line1_charts.json')):
 if rec['case']!='product_other':continue
 qs0=list(map(s.sympify,rec['quadrics']));es=sorted(set().union(*[q.free_symbols for q in qs0])-{s.Symbol(v)for v in ['a','b','c','d']},key=str)
 for p in itertools.product([0,1],repeat=len(es)):
  qs=[q.subs(dict(zip(es,p)))for q in qs0];ZZ=list(map(tensor_quad,qs))+K;pairs=list(itertools.combinations(range(10),2));basis=s.Matrix.hstack(*[s.kronecker_product(ZZ[i],ZZ[j])-s.kronecker_product(ZZ[j],ZZ[i])for i,j in pairs]);M=s.Matrix.hstack(*[cyclic(basis[:,j],s.I)for j in range(45)]);ns=M.nullspace();dim=len(ns);tt=s.symbols('t:'+str(dim));BB=s.zeros(10)
  if ns:
   N=s.Matrix.hstack(*ns);co=N*s.Matrix(tt)
   for v,(i,j)in zip(co,pairs):BB[i,j]=v;BB[j,i]=-v
  sample=BB.subs(dict(zip(tt,range(1,dim+1))));print(rec['case'],p,'kernel',dim,'sample ranks',sample.rank(),sample[:4,:].rank(),flush=True)
  out.append({'case':rec['case'],'support':p,'quadrics':list(map(str,qs)),'kernel_dimension':dim,'kernel':[list(map(str,n))for n in ns],'B':[[str(v)for v in row]for row in BB.tolist()]});Path('work/270_line1_other_axes.json').write_text(json.dumps(out,indent=2)+'\n')
