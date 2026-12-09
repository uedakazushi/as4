import sys,json,time,sympy as s
from pathlib import Path
from itertools import combinations
sys.path.insert(0,'code')
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,NativeQuadraticFunctionField,NativeQuadraticFraction
start=time.monotonic();q,t=s.symbols('q s');loc={'q':q,'s':t};K=GaussianMultivariateFunctionField(q,t);rec=json.loads(Path('work/1605_lambda3_normalized_exact_points_report.json').read_text());L=K.from_sympy(s.sympify(rec['square'],locals=loc));F=NativeQuadraticFunctionField(K,L);byname={row['name']:[NativeQuadraticFraction(F,K.from_sympy(s.sympify(co['a'],locals=loc)),K.from_sympy(s.sympify(co['b'],locals=loc)))for co in row['point']]for row in rec['points']};p,qp,r,sp=[byname[n]for n in('p','q','r','s')];source=json.loads(Path('work/1323_lambda3_rational_parameter_family_report.json').read_text());R=[[F(K.from_sympy(s.sympify(text,locals=loc)))for text in row]for row in source['R']]
J=q*t+q-t+1;H=q*q*t+q*q-2*q*t-2*q+t-1;Dnorm=q*q*(t+1)**2+(t-1)**2;Bexpr=q*t*(t-1)*(t+1)*(q-1)*J*H*(q*t+q+t-1)*(q*q*t+q*q+t-1)*(q*q*t+q*q-t+1)*Dnorm;B=K.from_sympy(Bexpr).real
for co in[Rval.a for row in R for Rval in row]+[part for row in(p,qp,r,sp)for value in row for part in(value.a,value.b)]+[L]:
 pp=co.den
 while pp.total_degree()>0:
  g=pp.gcd(B);assert g.total_degree()>0,('Unexpectedinputdenominator',str(pp));pp=pp//g

def mult_rows(point):return [[sum((point[k]*R[4*i+k][j]for k in range(4)),F.zero)for j in range(6)]for i in range(4)]
def wedge(rows):
 out={():F.one}
 for row in rows:
  nxt={}
  for columns,co in out.items():
   for j,value in enumerate(row):
    if j in columns or not value:continue
    new=tuple(sorted(columns+(j,)));term=co*value
    if sum(k>j for k in columns)%2:term=-term
    nxt[new]=nxt.get(new,F.zero)+term
  out={cols:co for cols,co in nxt.items()if co}
 return out

def extend(vol,row):
 return sum(((-1 if (5-j)%2 else 1)*co*row[j]for cols,co in vol.items()for j in range(6)if j not in cols),F.zero)

pR=mult_rows(p);qR=mult_rows(qp);rR=mult_rows(r);sR=mult_rows(sp);aR=[R[4*j]for j in range(4)];bR=[R[4*j+1]for j in range(4)]
planes={'M1':pR[:3]+[bR[0],bR[2]],'M2':[aR[1],aR[2],aR[3],qR[0],qR[2]],'M3':rR[:3]+[bR[0],bR[2]]}
volumes={name:wedge(rows)for name,rows in planes.items()};pools={name:list(vol.values())for name,vol in volumes.items()}
pools.update(N1=[extend(volumes['M1'],row)for row in(aR[1],aR[2],aR[3])],N2=[extend(volumes['M2'],row)for row in rR],N3=[extend(volumes['M2'],row)for row in sR],N4=[extend(volumes['M3'],row)for row in sR])
records=[]
for name,values in pools.items():
 polynomials=[];common=None
 for value in values:
  if not value:continue
  norm=value.norm();assert norm;poly=norm.real*norm.real+norm.imag*norm.imag
  while poly.total_degree()>0:
   g=poly.gcd(B)
   if g.total_degree()==0:break
   poly=poly//g
  assert poly;poly=poly/poly.leading_coefficient();polynomials.append(str(poly));common=poly if common is None else common.gcd(poly)
 assert common is not None
 record={'space':name,'minor_pool_size':len(polynomials),'common_codimension_one_factor':str(common),'polynomials':polynomials};records.append(record);print('REGULAR_RANK_MINOR_POOL',name,'SIZE',len(polynomials),'GCD',str(common),'SECONDS',time.monotonic()-start,flush=True)
Path('work/1615_lambda3_regular_rank_minor_pools_report.json').write_text(json.dumps({'scope':'Necessaryregularpresentationrankminorpool;gcd1isNOTunitidealorallfiberrankproof.','temporary_open':str(Bexpr),'pools':records,'elapsed_seconds':time.monotonic()-start},indent=2)+'\n')
