from pathlib import Path
import sys,time,json
sys.path.insert(0,'code')
from first_I_triple_cubic_finite_open_exclusion import build_triple_tau_original_model
from flint import fmpq
m=build_triple_tau_original_model('.');Q=m['normalized_Q'];P=m['normalized_P'];tau_desc=lambda q:q
from first_I_resonant_fzero_uniform_Koszul import echelon
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction
from flint import fmpq_poly,nmod_mat
import sympy as S
st2=time.monotonic();tauvar=S.Symbol('tau');F=GaussianMultivariateFunctionField(tauvar);fc=F.context;fz,fo=F.zero,F.one
lit=json.load(open('work/5620_triple_tau_rational_reconstruction.json'));assert lit['all_linear_forms_held_out_pass']
def pol(cs):return fc.from_dict({(j,):fmpq(c)for j,c in enumerate(cs)if fmpq(c)})
def func(c):return GaussianMultivariateFraction(F,pol(c['n']),fc.constant(0),pol(c['d']),True)
L=[[func(c)for c in row]for row in lit['linear_forms']];zero=(0,)*6;Z=[{tuple(int(i==j)for i in range(6)):fo}for j in range(6)];linear=[{tuple(int(k==j)for k in range(6)):-L[i][j+6]for j in range(6)if L[i][j+6]}for i in range(6)]+Z
cache={}
def add(out,term):
 for ex,c in term.items():
  v=out.get(ex,fz)+c
  if v:out[ex]=v
  elif ex in out:del out[ex]
 return out
def mul(a,b):
 out={}
 for x,c in a.items():
  for y,d in b.items():
   e=tuple(xx+yy for xx,yy in zip(x,y));out[e]=out.get(e,fz)+c*d
 return {ex:c for ex,c in out.items()if c}
def mono(indices):
 if indices not in cache:
  out={zero:fo}
  for i in indices:out=mul(out,linear[i])
  cache[indices]=out
 return cache[indices]
def restricted(q):
 groups={}
 for ex,c in q.to_dict().items():
  inds=tuple(i for i in range(12)for _ in range(int(ex[i])));groups.setdefault(inds,{})[(int(ex[12]),)]=c
 out={}
 for inds,co in groups.items():
  cc=GaussianMultivariateFraction(F,fc.from_dict(co),fc.constant(0),fc.constant(1),False);add(out,{ex:cc*v for ex,v in mono(inds).items()})
 return out
qs=[restricted(tau_desc(q))for q in Q];pp=restricted(tau_desc(P));print('CONDITIONAL_RESTRICTED_POLYS_READY',time.monotonic()-st2,flush=True)
columns=[mul(q,Z[j])for q in qs for j in range(6)];mons=sorted({ex for q in columns+[pp]for ex in q});assert len(mons)==56
A=[[q.get(ex,fz)for q in columns]for ex in mons];B=[pp.get(ex,fz)for ex in mons];prime=1009;fac=json.load(open('work/5644_triple_curve_exception_factors.json'));q7=next(d for d in fac['factors']if d['degree']==7);qc=[fmpq(c)for c in q7['coefficients']];qmod=[int(c.numerator)%prime*pow(int(c.denominator)%prime,-1,prime)%prime for c in qc];roots=[a for a in range(1,prime)if sum(c*pow(a,j,prime)for j,c in enumerate(qmod))%prime==0];assert roots;at=roots[0];print('CUBIC_Q7_ROOT',prime,at,flush=True)
def rat(c):return int(c.numerator)*pow(int(c.denominator),-1,prime)%prime
def sample(v):
 assert not v.imag
 def ev(p):return sum(rat(c)*pow(at,int(ex[0]),prime)for ex,c in p.to_dict().items())%prime
 return ev(v.real)*pow(ev(v.den),-1,prime)%prime
Am=nmod_mat([[sample(v)for v in row]for row in A],prime);RR,r=Am.rref();cols=[next(j for j in range(90)if RR[i,j])for i in range(r)];TT,rt=Am.transpose().rref();rows=[next(j for j in range(56)if TT[i,j])for i in range(rt)];assert r==rt==40
print('CONDITIONAL_CUBIC_FIELD_SOLVE_START',time.monotonic()-st2,flush=True);red,pivs=echelon([[A[i][j]for j in cols]+[B[i]]for i in rows],41,F);assert pivs==list(range(40));co=[fz]*90
for i,j in enumerate(cols):co[j]=red[i][40]
assert all(sum((row[j]*co[j]for j in range(90)),fz)==B[i]for i,row in enumerate(A))
enc=lambda v:{'n':str(v.real),'d':str(v.den)}
report={'status':'PASS_EXACT_SECOND_CUBIC_IDENTITY_Q7_CHART_COVER','linear_forms_proposal':lit['linear_forms'],'coefficient_functions':[enc(v)for v in co],'all56_original_coefficient_rows_checked':True,'scope':'Second restricted cubic identity, known verified760 generic L; full56 QQ(tau) row identity.', 'prime':prime,'q7_root':at,'selected_columns':cols,'selected_rows':rows,'seconds':time.monotonic()-st2};Path('work/5650_triple_tau_second_cubic.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
