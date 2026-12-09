"""Exact localized linear filtrations on t^2=L(n),certified by field norms.

All row reconstructions and colons are identities in Q(i)(n)[t]/(t^2-L).
Every pivot norm and every coefficient denominator must be a unit after
inverting the explicit base polynomial. This certifies every fiber of the
finite cover,not only its generic point. The caller proves cyclic Frobenius
structure and transfers the resulting Koszul filtration to AS regularity.
"""
from functools import lru_cache
from itertools import combinations
import sympy as s
from sympy.polys.agca.extensions import MonogenicFiniteExtension
from sympy.polys.matrices import DomainMatrix as DM
from verify_clifford_ore_repeated import modular_pivots
class QuadraticFunctionField(MonogenicFiniteExtension):
 # The inherited exquo divides in the polynomial ring rather than its quotient.
 # Matrix field division must use the extension element's exact inverse.
 def exquo(self,a,b):return a/b
 def quo(self,a,b):return a/b

def certify_quadratic_cover_filtration(w,n,t,L,subspaces,points,filtration,full,localization,sample_n=0,sample_t=(1+s.I)/2,sample_prime=17,sample_i=4):
 assert pow(sample_i,2,sample_prime)==sample_prime-1
 def pivots(M):return modular_pivots(M,prime=sample_prime)
 K=s.QQ_I.frac_field(n);F=QuadraticFunctionField(s.Poly(t*t-L,t,domain=K));LL=K.from_sympy(L);g=K.field.ring.from_expr(localization);norms=[]
 @lru_cache(maxsize=30000)
 def unit_poly(p):
  if not p:return False
  while p.degree()>0:
   a=p.gcd(g)
   if a.degree()==0:return False
   p=p.exquo(a)
  return True
 @lru_cache(maxsize=30000)
 def regular(co):return all(unit_poly(c.denom)for c in co.rep.to_list())
 @lru_cache(maxsize=30000)
 def norm(co):
  pp=co.rep.to_list();a=pp[-1]if pp else K.zero;b=pp[-2]if len(pp)>1 else K.zero;return a*a-LL*b*b
 def check_unit(co):
  nn=norm(co);assert nn and unit_poly(nn.numer)and unit_poly(nn.denom),('Nonunit pivot norm',str(s.factor(K.to_sympy(nn))));norms.append(nn)
 def matrix(rows,ncols=None):
  cols=ncols if ncols is not None else len(rows[0]);return DM([[F.from_sympy(s.cancel(c))for c in row]for row in rows],(len(rows),cols),F)
 def checkmat(M):assert all(regular(co)for row in M.to_list()for co in row),'Nonregular matrix coefficient';return M
 @lru_cache(maxsize=30000)
 def sample_co(co):
  q=s.cancel(F.to_sympy(co).subs({n:sample_n,t:sample_t}));a,b=q.as_numer_denom();return int(a.xreplace({s.I:sample_i}))*pow(int(b.xreplace({s.I:sample_i}))%sample_prime,-1,sample_prime)%sample_prime
 def sample(M):return s.Matrix([[sample_co(co)for co in row]for row in M.to_list()])
 def extract(M,rows,cols):return M.extract(list(rows),list(cols))
 def inv(M):return checkmat(M.inv())
 def basis(M,allow_rows=True):
  checkmat(M)
  if M.shape[0]==0:return M,[]
  sampled=sample(M);rows=pivots(sampled.transpose());rank=len(rows)
  if not rows:assert M.is_zero_matrix;return extract(M,[],range(M.shape[1])),[]
  rowsets=[tuple(rows)]
  if allow_rows:
   orders=[list(reversed(range(M.shape[0])))]+[list(range(k,M.shape[0]))+list(range(k))for k in range(1,min(M.shape[0],16))]
   for order in orders:
    chosen=pivots(sampled[order,:].transpose());rowsets.append(tuple(order[j]for j in chosen))
  failures=[]
  for rr in dict.fromkeys(rowsets):
   if len(rr)!=rank:continue
   B=extract(M,rr,range(M.shape[1]));cols=pivots(sample(B));assert rank==len(cols)
   reverse=list(reversed(range(M.shape[1])));revcols=[reverse[j]for j in pivots(sample(extract(B,range(B.shape[0]),reverse)))];candidates=[tuple(cols),tuple(revcols)]
   if M.shape[1]<=8:candidates+=list(combinations(range(M.shape[1]),rank))
   for cc in dict.fromkeys(candidates):
    pivot=extract(B,range(rank),cc);value=pivot.det();nn=norm(value)
    if not nn:continue
    if not(unit_poly(nn.numer)and unit_poly(nn.denom)):failures.append(nn);continue
    check_unit(value);assert(M-extract(M,range(M.shape[0]),cc)*inv(pivot)*B).is_zero_matrix
    return B,list(cc)
  raise AssertionError(('No global unit pivot in selected row/column candidates',[str(s.factor(K.to_sympy(nn)))for nn in failures[:6]]))
 def ann(M):
  B,cols=basis(M);free=[j for j in range(M.shape[1])if j not in cols];normalized=checkmat(inv(extract(B,range(B.shape[0]),cols))*B)if cols else B;out=[[F.zero for _ in free]for _ in range(M.shape[1])];raw=normalized.to_list()
  for j,c in enumerate(free):
   out[c][j]=F.one
   for k,p in enumerate(cols):out[p][j]=-raw[k][c]
  return DM(out,(M.shape[1],len(free)),F)
 ww=[F.from_sympy(s.cancel(c))for c in w];assert len(ww)==256 and all(regular(co)for co in ww);coord={0:DM.eye(1,F)};words={0:[0]};dims=[1]
 for degree in range(1,5):
  cols=4**(4-degree);M=DM([ww[j*cols:(j+1)*cols]for j in range(4**degree)],(4**degree,cols),F);B,piv=basis(M,allow_rows=False);rows=pivots(sample(M.transpose()));coord[degree]=checkmat(extract(M,range(M.shape[0]),piv)*inv(extract(B,range(B.shape[0]),piv)));words[degree]=rows;dims.append(len(rows));print('COVER_FLAT',degree,len(rows),flush=True)
 assert dims==[1,4,6,4,1]
 SS={j:matrix(S.tolist(),4)for j,S in subspaces.items()};PP=[tuple(F.from_sympy(s.cancel(co))for co in p)for p in points];ideals={0:{degree:DM.zeros((0,dims[degree]),F)for degree in range(5)}}
 @lru_cache(maxsize=2000)
 def multiplication(degree,p):
  raw=coord[degree+1].to_list();out=[]
  for word in words[degree]:out.append([sum((p[k]*raw[4*word+k][j]for k in range(4)),F.zero)for j in range(dims[degree+1])])
  return checkmat(DM(out,(len(out),dims[degree+1]),F))
 for j in filtration:
  S=SS[j];assert basis(S)[0].shape[0]==S.shape[0];ideal={0:DM.zeros((0,1),F)}
  for degree in range(1,5):
   rr=[]
   for row in S.to_list():rr.extend(multiplication(degree-1,tuple(row)).to_list())
   ideal[degree]=basis(DM(rr,(len(rr),dims[degree]),F))[0]
  ideals[j]=ideal;print('COVER_IDEAL',j,flush=True)
 for j,(smaller,letter,target)in filtration.items():
  S,T,p=SS[j],SS[smaller],PP[letter];combined=T.vstack(DM([list(p)],(1,4),F));rank=basis(combined)[0].shape[0];assert rank==T.shape[0]+1==S.shape[0]and(S*ann(combined)).is_zero_matrix
  for degree in range(4):
   eq=checkmat(multiplication(degree,p)*ann(ideals[smaller][degree+1]));rank=basis(eq)[0].shape[0]if eq.shape[1]else 0;assert ideals[target][degree].shape[0]==dims[degree]-rank,(j,degree,'dimension');assert(ideals[target][degree]*eq).is_zero_matrix
  assert ideals[target][4].shape[0]==1;print('COVER_COLON',j,flush=True)
 assert ideals[full][1].shape[0]==4
 return {'dimensions':dims,'norm_units':sorted(set(str(s.factor(K.to_sympy(co)))for co in norms)),'localization':str(localization),'quadratic_cover':str(t*t-L),'colon_table':filtration,'ideal_dimensions':{j:[I[degree].shape[0]for degree in range(5)]for j,I in ideals.items()},'uniformity':'All pivot norms and all coefficient denominators are units in Q(i)[n,1/G];all row and colon identities hold exactly on the full quadratic cover.'}
