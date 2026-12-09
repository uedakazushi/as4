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

records=[]
def unit_minor(value):
 if not value:return False
 nn=value.norm()
 if not nn:return False
 poly=nn.real*nn.real+nn.imag*nn.imag
 for pp in [poly,nn.den]:
  while pp.total_degree()>0:
   common=pp.gcd(B)
   if common.total_degree()==0:return False
   pp=pp//common
 return True

def choose_wedge(name,rows,rank):
 values=wedge(rows);assert len(rows)==rank
 for cols,value in values.items():
  if unit_minor(value):
   records.append({'case':name,'rank':rank,'rows':list(range(rank)),'columns':cols,'norm_unit_verified':True});print('UNIFORM_RANK_UNIT_MINOR_PASS',name,cols,time.monotonic()-start,flush=True);return
 raise AssertionError(('Noglobalunitminor',name))
for name,point in [('p',p),('q',qp),('r',r),('s',sp)]:
 left=mult_rows(point)[:3];right=[[sum((point[k]*R[4*k+i][j]for k in range(4)),F.zero)for j in range(6)]for i in range(3)]
 choose_wedge(name+'_left',left,3);choose_wedge(name+'_right',right,3)
aa=[F.one,F.zero,F.zero,F.zero];bb=[F.zero,F.one,F.zero,F.zero]
for name,point,indices in [('a',aa,[1,2,3]),('b',bb,[0,2,3])]:
 left=mult_rows(point);right=[[sum((point[k]*R[4*k+i][j]for k in range(4)),F.zero)for j in range(6)]for i in range(4)]
 choose_wedge(name+'_left',[left[j]for j in indices],3);choose_wedge(name+'_right',[right[j]for j in indices],3)
spaces={'M1':[p,bb],'M2':[aa,qp],'M3':[r,bb],'N1':[p,bb,aa],'N2':[aa,qp,r],'N3':[aa,qp,sp],'N4':[bb,r,sp]}
for name,rows in spaces.items():choose_wedge(name+'_degree1',rows,len(rows))
planes={'M1':pR[:3]+[bR[0],bR[2]],'M2':[aR[1],aR[2],aR[3],qR[0],qR[2]],'M3':rR[:3]+[bR[0],bR[2]]};volumes={name:wedge(rows)for name,rows in planes.items()}
for name,rows in planes.items():choose_wedge(name+'_degree2',rows,5)
for name,vol,extra in [('N1',volumes['M1'],aR),('N2',volumes['M2'],rR),('N3',volumes['M2'],sR),('N4',volumes['M3'],sR)]:
 found=False
 for idx,row in enumerate(extra):
  value=extend(vol,row)
  if unit_minor(value):records.append({'case':name+'_degree2','rank':6,'extra_row':idx,'norm_unit_verified':True});print('UNIFORM_RANK_UNIT_MINOR_PASS',name,idx,flush=True);found=True;break
 assert found,name
Path('work/1617_lambda3_uniform_regular_presentation_ranks_report.json').write_text(json.dumps({'status':'PASS','scope':'Allselectedleft/rightprincipalrank3,space1ranks,andplane/hyperplaneE2ranklowerboundsuniformontheexplicittemporaryopen;genericupperbounds/Frobeniusyieldallidealranks.','temporary_open':str(Bexpr),'all_input_denominators_checked_units':True,'rank_witnesses':records,'elapsed_seconds':time.monotonic()-start},indent=2)+'\n');print('UNIFORM_REGULAR_PRESENTATION_RANKS_PASS',time.monotonic()-start,flush=True)
