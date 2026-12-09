from pathlib import Path
import sys,json,itertools
sys.path.insert(0,'code')
src=Path('work/2246_balanced_nondeg_qzero_typed_cycle.py').read_text();ns={};exec(src[:src.index('def idealspace')],ns);globals().update(ns)
from exact_gaussian_multivariate_function import NativeQuadraticFunctionField
fiber=json.load(open('work/2272_balanced_nondeg_point_quadratic_data.json'))['fibers'][0];theta,p2=s.symbols('theta p2');tk=K.from_sympy(K.ext.as_expr())
def toK(expr):
 return sum((K.convert(co)*tk**int(mon[0])for mon,co in s.Poly(s.expand(expr),theta,domain=s.QQ).terms()),K.zero)
exprs=[s.sympify(co.replace('^','**'),locals={'theta':theta,'p2':p2})for co in fiber];pp=s.Poly(exprs[2],p2);A,B,C=[toK(pp.nth(j))for j in [2,1,0]];D=B*B-4*A*C;assert A and D;rho=toK(exprs[0]);LL=s.Poly(exprs[1],p2);ell0,ell1=toK(LL.nth(0)),toK(LL.nth(1))
class BaseAdapter:
 zero=K.zero;one=K.one
 def __call__(self,value):
  if isinstance(value,type(K.one)):return value
  try:return K.convert(value)
  except Exception:return K.from_sympy(s.sympify(value))
base=BaseAdapter();F=NativeQuadraticFunctionField(base,D);q=(-F(B)+F.generator)/(F(2)*F(A));psi=[F.one,F(ell0)+F(ell1)*q,q,F(rho)];assert F(A)*q*q+F(B)*q+F(C)==F.zero
CCoord={n:[[F(co)for co in row]for row in coDM.to_list()]for n,coDM in coord.items()}
def rr(rows,ncols):
 data=[row[:]for row in rows];piv=[];rank=0
 for col in range(ncols):
  chosen=next((j for j in range(rank,len(data))if data[j][col]),None)
  if chosen is None:continue
  data[rank],data[chosen]=data[chosen],data[rank];iv=F.one/data[rank][col];data[rank]=[co*iv for co in data[rank]]
  for j in range(len(data)):
   if j==rank:continue
   co=data[j][col]
   if co:data[j]=[a-co*b for a,b in zip(data[j],data[rank])]
  piv.append(col);rank+=1
  if rank==len(data):break
 assert all(not co for row in data[rank:]for co in row)
 return data[:rank],piv
def rbF(rows,ncols):return rr(rows,ncols)[0]
def transpose(rows,ncols):return [[row[j]for row in rows]for j in range(ncols)]
def null(rows,ncols):
 data,piv=rr(rows,ncols);free=[j for j in range(ncols)if j not in piv];out=[]
 for j in free:
  row=[F.zero]*ncols;row[j]=F.one
  for k,p in enumerate(piv):row[p]=-data[k][j]
  out.append(row)
 return out
def mulM(A,B,ncols):return [[sum((a*b for a,b in zip(row,col)),F.zero)for col in transpose(B,ncols)]for row in A]
def multiply(n,p):return [[sum((p[j]*CCoord[n+1][4*word+j][k]for j in range(4)),F.zero)for k in range(dims[n+1])]for word in words[n]]
def ideal(S):
 return{0:[],**{n:rbF([row for p in S for row in multiply(n-1,p)],dims[n])for n in range(1,5)}}
def colonF(S,p):
 JJ=ideal(S);eqs=[];colons=[]
 for n in range(4):
  ann=null(JJ[n+1],dims[n+1]);eq=mulM(multiply(n,p),transpose(ann,dims[n+1]),len(ann));eqs.append(eq);colons.append(rbF(null(transpose(eq,len(ann)),dims[n]),dims[n]))
 CI=ideal(colons[1]);valid=all(len(CI[n])==len(colons[n])and all(not co for row in mulM(CI[n],eqs[n],len(eqs[n][0])if eqs[n]else 0)for co in row)for n in range(4))and len(CI[4])==1
 return colons[1],valid,{'ann_dims':[len(a)for a in colons]+[1],'generated_dims':[len(CI[n])for n in range(5)]}
def fkey(row):return tuple((co.a,co.b)for co in rbF([row],4)[0])
def encode(co):return{'a':[str(c)for c in co.a.to_list()],'b':[str(c)for c in co.b.to_list()]}
allpoints=[];keys={};current=psi;records=[]
for n in range(20):
 kk=fkey(current)
 if kk in keys:print('ANN_POINT_CYCLE_CLOSED',keys[kk],n,flush=True);break
 keys[kk]=len(allpoints);current=rbF([current],4)[0];allpoints.append(current);target,valid,info=colonF([],current);print('QUADRATIC_POINT_LEFT_ANN',n,'LINEAR_DIM',len(target),'GENERATED',valid,info,flush=True);records.append({'point':n,'target_linear_dimension':len(target),'linearly_generated':valid,'info':info})
 if not valid or len(target)!=1:break
 current=target[0]
Path('work/2275_quadratic_point_annihilators.json').write_text(json.dumps({'base_minpoly':str(K.mod),'D':[str(c)for c in D.to_list()],'A':[str(c)for c in A.to_list()],'B':[str(c)for c in B.to_list()],'C':[str(c)for c in C.to_list()],'points':[[encode(co)for co in row]for row in allpoints],'records':records},indent=2)+'\n')
