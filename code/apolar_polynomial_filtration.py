"""Uniform finite apolar Koszul-filtration checks over Q(i)[u].

The sample only chooses pivots. By default every used minor is a nonzero constant,
all reconstructed identities must hold as polynomials, and all full colon
spaces are checked. With an explicit localization polynomial, denominators
and rank minors are required to be units on that open set instead.
A function-field-only rank cannot pass. The caller must
prove the supplied cyclic apolar quotient is a two-sided Frobenius algebra.
"""
import sympy as s
from sympy.polys.matrices import DomainMatrix
from verify_clifford_ore_repeated import modular_pivots

def certify_apolar_polynomial_filtration(w,u,filtration,localization=None,sample_value=1):
 K=s.QQ_I.frac_field(u);minors=[]
 def polynomial_unit(poly):
  p=s.Poly(poly,u,domain=s.QQ_I)
  if p.is_zero:return False
  if localization is None:return p.degree()==0
  g=s.Poly(localization,u,domain=s.QQ_I);assert not g.is_zero
  while p.degree()>0:
   common=p.gcd(g)
   if common.degree()==0:return False
   p=p.exquo(common)
  return True
 def regular(co):
  return polynomial_unit(s.cancel(co).as_numer_denom()[1])
 w=list(w);assert len(w)==256 and all(regular(co)for co in w)
 def reduced(M):
  N=M.applyfunc(s.cancel);assert all(regular(co)for co in N);return N
 def inv(M):return DomainMatrix.from_Matrix(M).convert_to(K).inv().to_Matrix()
 def sample(M):
  def mod(v):
   n,d=s.cancel(v.subs(u,sample_value)).as_numer_denom();return int(n.xreplace({s.I:4}))*pow(int(d.xreplace({s.I:4}))%17,-1,17)%17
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
 ideals={0:{n:s.zeros(0,dims[n])for n in range(5)}}
 for mask in filtration:
  ideal={0:s.zeros(0,1)}
  for n in range(1,5):
   prod=[4*word+k for word in words[n-1]for k in range(4)if mask>>k&1];ideal[n]=basis(coords[n][prod,:])[0]
  ideals[mask]=ideal
 for mask,(smaller,x,target)in filtration.items():
  assert mask==smaller|(1<<x)and not smaller>>x&1
  for n in range(4):
   mul=coords[n+1][[4*word+x for word in words[n]],:];eq=reduced(mul*ann(ideals[smaller][n+1]));rank=basis(eq)[0].rows if eq.cols else 0
   assert ideals[target][n].rows==dims[n]-rank,(mask,n,'dimension',ideals[target][n].rows,dims[n]-rank)
   assert reduced(ideals[target][n]*eq)==s.zeros(ideals[target][n].rows,eq.cols),(mask,n,'containment')
  assert ideals[target][4].rows==1


 assert 15 in ideals and ideals[15][1].rows==4
 return {"dimensions":dims,"unit_minors":sorted(set(map(str,minors))),"basis_words":words,"colon_table":filtration,"ideal_dimensions":{mask:[I[n].rows for n in range(5)]for mask,I in ideals.items()},"uniformity":("All chosen minors are nonzero constants in Q(i);all entries and identities polynomial;every parameter value."if localization is None else"Every numerator/denominator of rank minors is a unit in Q(i)[u,1/("+str(localization)+")];all entries regular and all colon identities exact throughout this open set.")}
