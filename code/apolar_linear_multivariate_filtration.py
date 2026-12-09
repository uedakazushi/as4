"""Exact uniform apolar-filtration certificates on an explicit principal open.

All polynomial gcds and matrix identities are exact over Q(i). Sample values
only propose pivot sets. Every pivot minor and every reconstructed denominator
must be a unit after inverting the supplied polynomial. A generic-only rank
cannot pass these checks.
"""
import sympy as s
from functools import lru_cache
from sympy.polys.matrices import DomainMatrix
from verify_clifford_ore_repeated import modular_pivots

def certify_apolar_linear_multivariate_filtration(w,parameters,subspaces,points,filtration,full,localization,sample_values):
 parameters=tuple(parameters);assert len(parameters)==len(sample_values);sample_subs=dict(zip(parameters,sample_values))
 K=s.QQ_I.frac_field(*parameters);minors=[]
 @lru_cache(maxsize=20000)
 def polynomial_unit(poly):
  p=s.Poly(poly,*parameters,domain=s.QQ_I)
  if p.is_zero:return False
  if localization is None:return p.total_degree()==0
  g=s.Poly(localization,*parameters,domain=s.QQ_I);assert not g.is_zero
  while p.total_degree()>0:
   common=p.gcd(g)
   if common.total_degree()==0:return False
   p=p.exquo(common)
  return True
 @lru_cache(maxsize=20000)
 def regular(co):
  return polynomial_unit(s.cancel(co).as_numer_denom()[1])
 w=list(w);assert len(w)==256 and all(regular(co)for co in w)
 @lru_cache(maxsize=20000)
 def canonical(co):return s.cancel(co)
 def reduced(M):
  N=M.applyfunc(canonical);assert all(regular(co)for co in N);return N
 def inv(M):return DomainMatrix.from_Matrix(M).convert_to(K).inv().to_Matrix()
 def sample(M):
  def mod(v):
   n,d=s.cancel(v.subs(sample_subs)).as_numer_denom();return int(n.xreplace({s.I:4}))*pow(int(d.xreplace({s.I:4}))%17,-1,17)%17
  return M.applyfunc(mod)
 def basis(M):
  if M.rows==0:return M,[]
  rows=modular_pivots(sample(M.T));B=M[rows,:];cols=modular_pivots(sample(B));assert len(rows)==len(cols)
  if not rows:assert reduced(M)==s.zeros(*M.shape);return B,cols
  det=s.factor(B[:,cols].det());minors.append(det);num,den=s.cancel(det).as_numer_denom();assert polynomial_unit(num)and polynomial_unit(den),('Nonunit rank minor',det)
  assert reduced(M-M[:,cols]*inv(B[:,cols])*B)==s.zeros(*M.shape)
  return B,cols
 def ann(M):
  B,cols=basis(M);free=[j for j in range(M.cols)if j not in cols];N=s.zeros(M.cols,len(free));Bn=reduced(inv(B[:,cols])*B)if cols else B
  for j,c in enumerate(free):
   N[c,j]=1
   for k,p in enumerate(cols):N[p,j]=-Bn[k,c]
  return N
 coords={0:s.ones(1,1)};words={0:[0]};dims=[1]
 for n in range(1,5):
  M=s.Matrix(4**n,4**(4-n),w);B,cols=basis(M);rows=modular_pivots(sample(M.T));coords[n]=reduced(M[:,cols]*inv(B[:,cols]));words[n]=rows;dims.append(len(rows))
 assert dims==[1,4,6,4,1]
 subspaces={j:reduced(S)for j,S in subspaces.items()};points=[reduced(p)for p in points]
 ideals={0:{n:s.zeros(0,dims[n])for n in range(5)}}
 def multiplication(n,point):
  return reduced(s.Matrix(len(words[n]),dims[n+1],lambda row,col:sum(point[k]*coords[n+1][4*words[n][row]+k,col]for k in range(4))))
 for identifier in filtration:
  S=subspaces[identifier];ideal={0:s.zeros(0,1)};assert basis(S)[0].rows==S.rows
  for n in range(1,5):
   products=s.Matrix.vstack(*[multiplication(n-1,S[row,:])for row in range(S.rows)]);ideal[n]=basis(products)[0]
  ideals[identifier]=ideal
 for identifier,(smaller,letter,target)in filtration.items():
  S=subspaces[identifier];T=subspaces[smaller];p=points[letter];combined=s.Matrix.vstack(T,p.T);rank=basis(combined)[0].rows;assert rank==T.rows+1==S.rows
  assert reduced(S*ann(combined))==s.zeros(S.rows,combined.cols-rank)
  for n in range(4):
   eq=reduced(multiplication(n,p)*ann(ideals[smaller][n+1]));rank=basis(eq)[0].rows if eq.cols else 0
   assert ideals[target][n].rows==dims[n]-rank,(identifier,n,'dimension')
   assert reduced(ideals[target][n]*eq)==s.zeros(ideals[target][n].rows,eq.cols),(identifier,n,'containment')
  assert ideals[target][4].rows==1
 assert full in ideals and ideals[full][1].rows==4
 return {"dimensions":dims,"unit_minors":sorted(set(map(str,minors))),"basis_words":words,"colon_table":filtration,"ideal_dimensions":{mask:[I[n].rows for n in range(5)]for mask,I in ideals.items()},"uniformity":("All chosen minors are nonzero constants in Q(i);all entries and identities polynomial;every parameter value."if localization is None else"Every numerator/denominator of rank minors is a unit in Q(i)[parameters,1/("+str(localization)+")];all entries regular and all colon identities exact throughout this open set.")}
