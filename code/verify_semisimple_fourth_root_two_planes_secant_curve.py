"""Uniform algebraic-cover Koszul filtration on the primitive-fourth-root secant family."""
from random import Random
from itertools import combinations,product
from sympy import I,Matrix,Symbol,expand,factor,cancel
from flint import nmod_mat
from semisimple_fourth_root_two_planes import PURE,MIXED,X
from semisimple_fourth_root_two_planes_mixed_rank import mixed
from verify_semisimple_fourth_root_two_planes_opposite_flag import sing
from scalar_quarter_nonuniform_square_flag import singular_reduction
s,z=Symbol('s'),Symbol('z')
D=-s*s+2*s+1
EQ={
 'aa':(0,2*z),'cd':((0,I*(s+1)),(3,s-1)),'dc':((0,s+1),(3,I*(s-1))),
 'ab':(1,-(s*s-1)*z),'cc':((1,-I*s*(s-1)),(2,-s*(s-1))),'dd':((1,s+1),(2,I*(s+1))),
 'ba':(2,-(s*s-1)*z),'bb':(3,2*s*z),'ac':(4,D*z),'ca':((4,2*I*s),(5,-(s-1)**2)),
 'db':((4,(s+1)**2),(5,2*I*s)),'bd':(5,D*z)}
R=[Matrix.zeros(4) for _ in range(6)]
for w,rows in EQ.items():
 if isinstance(rows[0],int):rows=(rows,)
 for i,v in rows:R[i]['abcd'.index(w[0]),'abcd'.index(w[1])]=v
P=Matrix([1,1,1,1]);Q=Matrix([s+1,-I*(s-1),I*z*(s+1),z*(s-1)])
def diag(v):a,b,c,d=v;return Matrix([a,-b,I*c,-I*d])
def flip(v):a,b,c,d=v;return Matrix([s*(s+1)*b,-(s-1)*a,(s+1)*d,s*(s-1)*c])
labels={16:(0,0,0),19:(0,0,1),15:(0,1,0),13:(0,1,1),17:(0,2,0),18:(0,2,1),14:(0,3,0),12:(0,3,1),
        10:(1,0,0),8:(1,0,1),4:(1,1,0),6:(1,1,1),11:(1,2,0),9:(1,2,1),5:(1,3,0),7:(1,3,1)}
V={j:Matrix.eye(4)[:,j]for j in range(4)}
for n,(j,k,l) in labels.items():
 v=(P,Q)[j]
 for _ in range(k):v=diag(v)
 if l:v=flip(v)
 V[n]=v.applyfunc(expand)
SP=[(),(4,),(12,),(4,10),(4,8),(12,16),(12,17),(12,18),(0,4,8),(2,12,16),(0,1,2,3)]
SLOTS=(
 ((4,),(),4,(16,)),((12,),(),12,(7,)),((4,10),(10,),4,(13,16)),
 ((4,10),(4,),10,(14,18)),((4,8),(4,),8,(12,19)),
 ((12,16),(12,),16,(5,10)),((12,17),(12,),17,(5,11)),((12,18),(18,),12,(7,10)),
 ((0,4,8),(4,8),0,(3,14,18)),((2,12,16),(12,16),2,(1,4,8)),
 ((0,4,8,3),(0,4,8),3,(0,1,2,3)))
def degree2(vs,trans=False):
 return Matrix(4*len(vs),6,lambda j,k:((R[k].T if trans else R[k])*V[vs[j//4]])[j%4]).applyfunc(expand)
def prod(i,j):return [expand((V[i].T*m*V[j])[0])for m in R]
def sam(mat):
 def mod(v):return int(v.subs({s:1037,z:2,I:341}))%1097
 return [[mod(v)for v in row]for row in mat.tolist()]
def pivs(rows):
 if not rows:return []
 e,n=nmod_mat(rows,1097).rref();return [next(j for j in range(e.ncols())if e[r,j])for r in range(n)]
def check():
 lines=['proc pick(matrix M,intvec rr,intvec cc){matrix B[size(rr)][size(cc)];int a,b;for(a=1;a<=size(rr);a++){for(b=1;b<=size(cc);b++){B[a,b]=M[rr[a],cc[b]];}}return(B);}',
        'ring T=(0,i),(z,s),dp;minpoly=i^2+1;','poly H=z^2*(-s^2+2*s+1)-i*(s^2+2*s-1);ideal G=std(H);',
        'poly U=s*(s^2-1)*(s^2+1)*(s^2+2*s-1)*(s^2-2*s-1);','int ok=1;int k;']
 rng=Random(27)
 def rank(label,M,n,low=True):
  if not n:
   assert M==Matrix.zeros(M.rows,M.cols) or M.rows==0
   return
  a=sam(M);cs=pivs(a);rs=pivs(list(zip(*a)));assert len(cs)==len(rs)==n,(label,n,rs,cs)
  lines.append(f'matrix {label}[{M.rows}][{M.cols}]='+','.join(sing(v) for v in M)+';')
  def det(rows,cols):
   return f"det(pick({label},intvec("+','.join(str(i+1)for i in rows)+"),intvec("+','.join(str(i+1)for i in cols)+")))"
  if n<min(M.shape):
   ee=[det(rs+[r],cs+[c])for r in range(M.rows)if r not in rs for c in range(M.cols) if c not in cs]
   lines.extend([f'ideal A{label}='+','.join(ee)+';',f'if(size(reduce(A{label},G))!=0){{ok=0;print("UP{label}");}}'])
  if low:
   wit={tuple(sorted(rs))+(-1,)+tuple(sorted(cs))}
   for _ in range(24):
    rr=list(range(M.rows));cc=list(range(M.cols));rng.shuffle(rr);rng.shuffle(cc)
    pp=[[a[r][c]for c in cc]for r in rr]
    C=[cc[i]for i in pivs(pp)];R0=[rr[i]for i in pivs(list(zip(*pp)))];wit.add(tuple(sorted(R0))+(-1,)+tuple(sorted(C)))
   xx=[det(w[:n],w[n+1:])for w in sorted(wit)]
   lines.extend([f'ideal L{label}=H,'+','.join(xx)+';',f'ideal B{label}=std(L{label});if(reduce(U^96,B{label})!=0){{ok=0;print("LO{label}");short=0;print(B{label});}}'])
 for i,vs in enumerate(SP[1:]):
  d=len(vs);rank('V'+str(i),Matrix.hstack(*(V[j]for j in vs)),d)
  rank('M'+str(i),degree2(vs),(0,3,5,6,6)[d])
 rank('TOP',Matrix.hstack(*(V[j]for j in SLOTS[-1][0])),4)
 for i,pts in enumerate(point_pairs()):
  rank('P'+str(i),Matrix.hstack(*(V[j]for j in pts)),2)
 for j in (4,12):rank('K'+str(j),degree2((j,),True),3)
 for i,(m,p,j,c)in enumerate(SLOTS):
  a=degree2(p);vv=a.col_join(Matrix([prod(k,j) for k in c]))
  if not p:
   lines.append(f'ideal E{i}='+','.join(sing(x)for x in vv)+';')
   lines.append(f'if(size(reduce(E{i},G))!=0){{ok=0;print("IN{i}");}}')
  else:rank('A'+str(i),vv,(0,3,5,6,6)[len(p)],False)
 lines.append('if(ok){print("CERTIFIED");}')
 singular_reduction(lines,"CERTIFIED")

def permutations():
 a=[0,1,2,3,11,10,9,8,6,7,4,5,19,18,16,17,15,14,12,13]
 b=[1,0,3,2,6,7,5,4,11,10,8,9,15,14,12,13,19,18,16,17]
 out=[]
 for k,l in product(range(4),range(2)):
  g=list(range(20))
  for _ in range(k):g=[a[j]for j in g]
  if l:g=[b[j]for j in g]
  out.append(g)
 return out


def point_pairs():
 group=permutations()
 canon=lambda vv:min(tuple(sorted(g[j] for j in vv)) for g in group)
 # Orbit closure of the ideals and coverage of every subspace in the filtration.
 allowed={canon(v) for v in SP if len(v)<4}
 used={canon(row[0]) for row in SLOTS if len(row[0])<4}
 assert used|{()}==allowed
 for m,p,j,c in SLOTS:
  assert set(p)|{j}==set(m) and len(m)==len(p)+1
  assert canon(p) in allowed and (len(c)==4 or canon(c) in allowed)
 # On each nonaxis orbit the two displayed zero products prescribe an equivariant bijection.
 incoming={g[4]:g[16] for g in group}|{g[12]:g[7] for g in group}
 assert sorted(incoming)==sorted(incoming.values())==list(range(4,20))
 return sorted({canon(pair) for pair in combinations(range(4,20),2)})


def authentic():
 f,m,_=mixed(0,0)
 alpha=(z**2-I)/(2*z);beta=(z**2+I)/(2*z)
 sub=dict(zip([X[j]for j in (0,1,6,29,30,31)],(1,0,1,-(z*z+z**-2)*I/2,0,-(z*z+z**-2)*I/2)))
 f=f.subs(sub)
 ev=(f[:4,:4].inv()*f[:4,4:]).applyfunc(factor)
 expected=Matrix([[0,-alpha,I*alpha,0],[-I*beta,0,0,-I*beta],[-beta,0,0,beta],[0,-alpha,-I*alpha,0]])
 assert (ev-expected).applyfunc(cancel)==Matrix.zeros(4)
 assert (m[[0,3],4:]-Matrix([[2*beta,0,0,-2*alpha],[2*alpha,0,0,-2*beta]])).applyfunc(cancel)==Matrix.zeros(2,4)
 # In the normalized four directions, check both projective group generators on every point.
 aa,bb=permutations()[2],permutations()[1]
 for tr,perm in ((diag,aa),(flip,bb)):
  for j in range(20):
   u,v=tr(V[j]),V[perm[j]]
   assert all(expand(u[h]*v[k]-u[k]*v[h])==0 for h,k in combinations(range(4),2))


if __name__=="__main__":
 authentic()
 check()
 print("PASS: the full nonresonant fourth-root secant family is regular, including every z with z^8 != 1")
