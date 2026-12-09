import sympy as s,json,time,resource
from pathlib import Path
from itertools import combinations
from functools import lru_cache
from sympy.polys.rings import ring
resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));start=time.monotonic()
D=json.loads(Path('certificates/scalar_quarter_zero_commutator_multilinear_certificate.json').read_text());N=s.Matrix([[s.Rational(v)for v in row]for row in D['kernel']]);indices=[4,5,8,10,11,14,0,1,2,9,12,13,15,16];symbols=s.symbols(' '.join('z'+str(j)for j in indices));RR,*gens=ring(list(symbols),s.QQ);z=[s.Integer(0)]*18
for j,v in zip(indices,symbols):z[j]=v
for j in[3,6,7,17]:z[j]=s.Integer(1)
C=[[RR.zero for j in range(12)]for i in range(12)]
for(a,b),v in zip(combinations(range(12),2),N.T*s.Matrix(z)):C[a][b]=RR.from_expr(v);C[b][a]=-C[a][b]
@lru_cache(None)
def pf(ix):
 if not ix:return RR.one
 return sum(((-1)**(k+1)*C[ix[0]][ix[k]]*pf(ix[1:k]+ix[k+1:])for k in range(1,len(ix))),RR.zero)
def fmt(poly):
 parts=[]
 for mon,co in poly.terms():
  term=str(co);term+=''.join('*'+str(v)+('^'+str(n)if n>1 else'')for v,n in zip(symbols,mon)if n);parts.append(term)
 return'+'.join(parts).replace('+-','-')or'0'
polys=[];seen=set()
for ix in combinations(range(12),8):
 pp=pf(ix)
 if pp:
  pp=pp.monic();key=tuple(pp.terms())
  if key not in seen:polys.append(pp);seen.add(key)
p=pf(tuple(range(6)));equations=list(map(fmt,polys))+['h*('+fmt(p)+')-1','g*z0*z1*z2*z9*z12*z13*z15*z16-1'];body='ring r=1009,('+','.join(map(str,symbols))+',h,g),dp;\nideal J='+','.join(equations)+';\nideal G=slimgb(J);\nprint("SIZE");size(G);print("DIM");dim(G);\nwrite("work/596_full_pfaffians_basis.txt",string(G));\nprint("COMPLETED");quit;\n';Path('work/596_full_pfaffians.sing').write_text(body);report={'pfaffians':495,'distinct_nonzero_generators':len(polys),'seconds':round(time.monotonic()-start,3),'generator_terms':sum(len(pp)for pp in polys),'ring':'QQ chart, script reduction mod1009','scope':'Full rank<=6 skew-Pfaffian ideal, not just the15 Schur generators; same Pfaffian-open/all-repeat-nonzero locus.'};Path('work/596_generation_report.json').write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True)
