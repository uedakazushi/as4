import sys,pickle,sympy as s,itertools
sys.path.insert(0,'code');from exact_multivariate_hilbert import FractionField,quotient
from verify_cy_zero_commutators_four_simple_two_rank_one_blocks_excluded import core
D,z,quad,es,mon,mat=pickle.load(open('work/cy0_248_alpha_open_matrix_normalized.pkl','rb'));lam,x,g,U,Km,A,B,C,J,DF,R,p,q,h,z1,z2,alpha,d,M,k,H,X,N,L,v,eq,MM=D;K=FractionField([lam,p,q]);data={j:{i:K.from_sympy(mat[i,j]) for i in range(mat.rows) if mat[i,j]!=0} for j in range(mat.cols)};coord,free,pivots=quotient(data,mat.rows,K);assert len(free)==2;print('KERNEL_FREE',free,flush=True)
# Each Plucker numerator vanishes at rank<10 away from the pivot denominator.
# To obtain globally valid minors, compute the complementary 10x10 determinant.
up=[K.from_sympy(e).n for e in [lam,lam+1,p-1,q-1,p*q-1]]
def stripunits(value):
 if not value:return value
 n,d=value.n,value.d
 for u in up:
  while not (common:=n.gcd(u)).is_constant():n=n//common
  while not (common:=d.gcd(u)).is_constant():d=d//common
 from exact_multivariate_hilbert import Fraction
 return Fraction(K,n,d)
selected=[i for i in range(mat.rows) if i not in free];rows=[[data[j].get(i,K.zero) for j in range(mat.cols)] for i in selected];det=K.one
for col in range(10):
 ii=min((i for i in range(col,10) if rows[i][col]),key=lambda i:len(str(rows[i][col].n))+len(str(rows[i][col].d)));rows[ii],rows[col]=rows[col],rows[ii]
 if ii!=col:det=-det
 val=rows[col][col];det=stripunits(det*val);print('PIVOT_DET',col,flush=True);rows[col]=[v/val for v in rows[col]]
 for i in range(col+1,10):
  val=rows[i][col]
  if val:rows[i]=[a-val*b for a,b in zip(rows[i],rows[col])]
ld={str(v):v for v in [lam,p,q]};polys=[];minors={};units=[lam,lam+1,p-1,q-1,p*q-1]
for i,j in itertools.combinations(range(12),2):
 val=det*(coord[i].get(0,K.zero)*coord[j].get(1,K.zero)-coord[i].get(1,K.zero)*coord[j].get(0,K.zero));val=stripunits(val);assert val.d.is_constant();num=s.sympify(str(val.n),locals=ld);f=core(num,units)
 if f!=0 and f not in polys:polys.append(f)
 minors[(i,j)]=num;print('MINOR',i,j,'coreops',s.count_ops(f),flush=True)
sat=s.symbols('sat');print('GB_START',len(polys),flush=True);GB=s.groebner(polys+[sat*lam*(lam+1)*(p-1)*(q-1)*(p*q-1)-1],sat,p,q,lam,order='grevlex');print('GB',list(GB),flush=True);pickle.dump((minors,polys,list(GB)),open('work/cy0_248_alpha_open_all_minors_normalized.pkl','wb'))
