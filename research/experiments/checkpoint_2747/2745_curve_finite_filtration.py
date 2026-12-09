import sys,json,time,itertools
from pathlib import Path
import sympy as s
from flint import nmod_mat
sys.path.insert(0,'code')
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,NativeQuadraticFunctionField
from apolar_native_quadratic_filtration import certify
from exact_multivariate_hilbert import quotient,hilbert
start=time.monotonic();x=s.Symbol('x',real=True);B=GaussianMultivariateFunctionField(x);Q=s.QQ_I.frac_field(x);d=json.loads(Path('work/2744_curve_exact_cycle.json').read_text());literal=json.loads(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_II_simultaneous_half_AS4.json').read_text());raw=json.loads(Path('work/2740_curve_R_W.json').read_text());D=s.sympify(d['D'],locals={'x':x});F=NativeQuadraticFunctionField(B,B.from_sympy(D));prime,im,em,at=d['embedding']
def rat(q):q=s.Rational(q);return int(q.p)*pow(int(q.q),-1,prime)%prime
def evpoly(poly):return sum(rat(s.Rational(str(co)))*pow(at,mon[0],prime)for mon,co in poly.to_dict().items())%prime
def evB(c):return(evpoly(c.real)+im*evpoly(c.imag))*pow(evpoly(c.den),-1,prime)%prime
def sample(c):return(evB(c.a)+em*evB(c.b))%prime
def c(expr):return F(B.from_sympy(s.sympify(expr,locals={'x':x,'I':s.I})))
cycle=[[c(a)+c(b)*F.generator for a,b in point]for point in d['points']];cycle=cycle[2:]+cycle[:2];points=[[F.zero,F.zero,F.one,F.zero],[F.zero,F.one,-F.one,F.zero]]+cycle
print('POINTS_ALIGNED',[[sample(co)for co in p]for p in cycle],flush=True)
RR=[[c(co)for co in row]for row in raw['R']];wd=[c(co)for co in raw['W']];norms=[]
def unit(nn):assert nn;norms.append(nn)
def rowbasis(rows):
 rows=[list(row)for row in rows];pivot=0
 for j in range(4):
  choice=next((i for i in range(pivot,len(rows))if sample(rows[i][j])),None)
  if choice is None:continue
  rows[pivot],rows[choice]=rows[choice],rows[pivot];v=rows[pivot][j];unit(v.norm());rows[pivot]=[co/v for co in rows[pivot]]
  for i in range(len(rows)):
   if i!=pivot:
    co=rows[i][j]
    if co:rows[i]=[a-co*b for a,b in zip(rows[i],rows[pivot])]
  pivot+=1
 assert all(not co for row in rows[pivot:]for co in row);return rows[:pivot]
oldtable={int(i):edge for i,edge in literal['table'].items()};spaces={0:[]};quotient_points=[];table={}
for idx in oldtable:spaces[idx]=rowbasis([points[j]for j in literal['spans'][str(idx)]])
for idx,(smaller,row,target)in oldtable.items():quotient_points.append(spaces[idx][row]);table[idx]=(smaller,len(quotient_points)-1,target)
print('SPACES_READY',time.monotonic()-start,flush=True)
fil=certify(wd,F,sample,prime,spaces,quotient_points,table,int(literal['full']),unit_callback=unit);pivots=fil.pop('pivot_norms');print('CURVE_FULL_FINITE_FILTRATION_PASS',len(pivots),len(norms),time.monotonic()-start,flush=True)
# This unnormalized open is explicit: invert numerators and denominators of every norm and all input coefficients.
serB=lambda co:str(B.to_sympy(co))
Path('work/2745_curve_finite_filtration.json').write_text(json.dumps({'status':'EXACT_CURVE_GENERIC_FULL_FILTRATION_PASS','filtration':fil,'norms':[serB(co)for co in norms],'points':[[[serB(co.a),serB(co.b)]for co in p]for p in points],'seconds':time.monotonic()-start},separators=(',',':'))+'\n')
