"""Exploratory higher jets with r=-1 and guessed y=(x²-1)/4; full Pf check validates any truncation."""
from pathlib import Path
ns={};exec(Path('work/2712_second_order_obstruction_at_extra_AS.py').read_text().rsplit('records=[]',1)[0],ns);globals().update(ns)
Ncurve=N.subs(y,(x*x-1)/4);degree=max(s.Poly(c,x).degree()for c in Ncurve if c);Ns=[Ncurve.applyfunc(lambda c:s.Poly(c,x).nth(j))for j in range(degree+1)];us=[uu];Cs=[Ns[0]*uu];limit=20
for n in range(1,limit+1):
 known=sum((Ns[j]*us[n-j]for j in range(1,min(n,degree)+1)),s.zeros(66,1));coeffs=Cs+[known];Cp=[[fmpq_poly([])for j in range(12)]for i in range(12)]
 for row,(a,b)in enumerate(PAIRS):Cp[a][b]=fmpq_poly([fmpq(str(c[row]))for c in coeffs]);Cp[b][a]=-Cp[a][b]
 @lru_cache(None)
 def pf(ix):
  if not ix:return fmpq_poly([1])
  return sum(((-1 if j%2==0 else 1)*(Cp[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])).truncate(n+1)for j in range(1,len(ix))),fmpq_poly([])).truncate(n+1)
 rhs=(-s.Matrix([s.Rational(str(pf(ix)[n]))for ix in indices])).col_join(s.zeros(1,1));un=inverse*rhs[rows,:];res=JM*un-rhs
 if res!=s.zeros(16,1):print('HIGHER_ORIGINAL_OBSTRUCTION',n,[(i,str(c))for i,c in enumerate(res)if c],flush=True);break
 us.append(un);Cs.append(known+Ns[0]*un);print('FIXED_R_EXACT_JET',n,'u10',un[10],'nonzero',sum(bool(c)for c in un),flush=True)
# Rational reconstruction is only a proposal; original full Pfaffians decide validity.
from sympy.series.approximants import approximants
values=[]
for k in range(12):
 candidates=list(approximants([u[k]for u in us],X=x));values.append(s.cancel(candidates[-1]))
common=s.lcm([s.denom(value)for value in values]);nums=[s.cancel(common*value)for value in values];assert all(s.denom(value)==1 for value in nums)
Cc=Ncurve*s.Matrix(nums);Cp=[[fmpq_poly([])for j in range(12)]for i in range(12)]
for value,(a,b)in zip(Cc,PAIRS):
 p=s.Poly(s.expand(value),x);Cp[a][b]=fmpq_poly([fmpq(str(p.nth(j)))for j in range(max(0,p.degree())+1)]);Cp[b][a]=-Cp[a][b]
@lru_cache(None)
def fullpf(ix):
 if not ix:return fmpq_poly([1])
 return sum(((-1 if j%2==0 else 1)*Cp[ix[0]][ix[j]]*fullpf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),fmpq_poly([]))
zero=all(not fullpf(ix)for ix in indices);print('FULL_ORIGINAL_RATIONAL_FAMILY_CHECK',zero,'common_denominator',s.factor(common),flush=True)
Path('work/2716_fixed_r_polynomial_lift.json').write_text(json.dumps({'status':'ACTUAL_ALL_X_ORIGINAL_PF_RATIONAL_FAMILY'if zero else'FORMAL_JETS_ONLY_NOT_ACTUAL_FAMILY','y':'(x²-1)/4','u':list(map(str,values)),'common_denominator':str(common),'jet_order':len(us)-1,'all15_original_Pf_identically_zero':zero,'scaled_P':str(fullpf(tuple(range(6)))),'seconds':time.monotonic()-start},indent=2)+'\n')
