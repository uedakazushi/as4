import sys,json,sympy as s
from pathlib import Path
from itertools import combinations
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
from verify_scalar_quarter_three_commutators_complete import pf
a,b,c,d=Y
source=json.loads(Path('certificates/scalar_quarter_line_transverse_projections_certificate.json').read_text())['all_six_projection_kernels'];records=[]
for rec in source:
 if not rec['case'].startswith('cubic'):continue
 B=s.Matrix([[s.sympify(v) for v in row] for row in rec['coefficient_matrix']]);n=rec['cyclic_kernel_dimension'];tt=s.symbols('t:'+str(n));pp=[s.factor(pf(B.extract(I,I))) for I in combinations(range(10),8)];G=s.groebner([p for p in pp if p],*tt,extension=s.I);ss=s.factor(pf(B[:4,:4]));print(rec['case'],'SSpf',ss,'G',G,flush=True);records.append({'case':rec['case'],'SSpf':str(ss),'pf8_groebner':list(map(str,G)),'pf8':list(map(str,pp))})
qs=[a*a,a*b,b*b,a*c+b*d];ZZ=list(map(tensor_quad,qs))+K;pairs=list(combinations(range(4),2))+[(j,4+k) for j in range(4) for k in range(6)]+[(4+i,4+j) for i,j in combinations(range(6),2)];basis=s.Matrix.hstack(*[s.kronecker_product(ZZ[i],ZZ[j])-s.kronecker_product(ZZ[j],ZZ[i]) for i,j in pairs]);M=s.Matrix.hstack(*[cyclic(basis[:,j],s.I) for j in range(45)]);ns=M.nullspace();N=s.Matrix.hstack(*ns);print('k3 kernel',len(ns),'SSdim',N[:6,:].rank(),flush=True)
tt=s.symbols('t:'+str(len(ns)));co=(N*s.Matrix(tt)).applyfunc(s.expand);B=s.zeros(10)
for t,(i,j) in zip(co,pairs):B[i,j]=t;B[j,i]=-t
pp=[s.factor(pf(B.extract(I,I))) for I in combinations(range(10),8)];G=s.groebner([p for p in pp if p],*tt,extension=s.I);ss=s.factor(pf(B[:4,:4]));print('k3 SSpf',ss,'G',G,flush=True)
records.append({'case':'line_k3','quadrics':list(map(str,qs)),'kernel':[list(map(str,n)) for n in ns],'matrix':[[str(v) for v in row] for row in B.tolist()],'SSpf':str(ss),'pf8_groebner':list(map(str,G)),'pf8':list(map(str,pp))})
Path('work/265_line_rank.json').write_text(json.dumps(records,indent=2)+'\n')
