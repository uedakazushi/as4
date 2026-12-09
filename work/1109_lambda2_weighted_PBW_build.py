from pathlib import Path
p=Path('work/1106_lambda2_maincurve_pbw.py').read_text();p=p.replace('import sympy as s','import sympy as s\nfrom sympy.solvers.simplex import lpmin,InfeasibleLPError')
p=p.replace(' if not all(key(word)<key(lm)for lm,rr in rules.items()for word in rr):continue',''' weights=s.symbols('wt:4');ineq=[]
 for lm,rr in rules.items():
  for word in rr:
   expr=sum(weights[j]for j in lm)-sum(weights[j]for j in word);bound=0 if key(word)<key(lm)else 1;ineq.append(s.Ge(expr,bound))
 try:_,solution=lpmin(0,ineq+[s.Ge(q,0)for q in weights])
 except InfeasibleLPError:continue
 ww=[solution.get(q,0)for q in weights];print('WEIGHTED_ORDER',order,'WEIGHTS',ww,'DET',det,flush=True)
 oldkey=key;key=lambda word:(len(word),sum(ww[j]for j in word),oldkey(word))
 assert all(key(word)<key(lm)for lm,rr in rules.items()for word in rr)''')
Path('work/1109_lambda2_weighted_PBW.py').write_text(p)
