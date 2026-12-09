"""Exact closed Koszul certificate over QQ(i,sqrt165), from ORIGINAL matrices."""
import sys,json,time,itertools
from pathlib import Path
import sympy as s
from flint import nmod_mat
sys.path.insert(0,'code')
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,NativeQuadraticFunctionField
from apolar_native_quadratic_filtration import certify
from exact_multivariate_hilbert import quotient,hilbert
start=time.monotonic();closed=json.loads(Path('work/2730_half_original_data.json').read_text());old=json.loads(Path('work/2733_half_exact_point_cycle.json').read_text());gf=json.loads(Path('work/2734_half_GF_filtration_search.json').read_text());unused=s.Symbol('unused',real=True);B=GaussianMultivariateFunctionField(unused);F=NativeQuadraticFunctionField(B,B.from_sympy(165));gaussian=s.Rational(7,24)+s.Rational(56,27)*s.I;assert s.cancel(165*gaussian*gaussian-s.sympify(old['square'],locals={'I':s.I}),extension=s.I)==0
prime,im,oldem=old['embedding']
def rational_mod(q):q=s.Rational(q);return int(q.p)*pow(int(q.q),-1,prime)%prime
def smod(expr):a,b=s.expand(expr).as_real_imag();return(rational_mod(a)+im*rational_mod(b))%prime
em=oldem*pow(smod(gaussian),-1,prime)%prime;assert(em*em-165)%prime==0
Q=s.QQ_I.frac_field(unused)
def fb(expr):return F(B.from_sympy(s.sympify(expr,locals={'I':s.I})))
def evB(c):
 p=B.to_fraction_field(Q,c);assert all(not any(m)for poly in [p.numer,p.denom]for m,co in poly.terms());return smod(Q.to_sympy(p))
def sample(c):return(evB(c.a)+em*evB(c.b))%prime
cycle=[[fb(a)+fb(s.sympify(b,locals={'I':s.I})*gaussian)*F.generator for a,b in point]for point in old['points']];assert[[sample(c)for c in p]for p in cycle]==old['modular_points'];RR=[[fb(c)for c in row]for row in closed['R']];wd=[fb(c)for c in closed['W']];points=[[F.zero,F.zero,F.one,F.zero],[F.zero,F.one,-F.one,F.zero]]+cycle
unit_norms=[]
def serB(c):return str(s.expand(Q.to_sympy(B.to_fraction_field(Q,c))))
def unit(norm):
 p=B.to_fraction_field(Q,norm);assert p and all(not any(mon)for poly in [p.numer,p.denom]for mon,co in poly.terms());unit_norms.append(serB(norm))
def det(M):
 n=len(M);ans=F.zero
 for perm in itertools.permutations(range(n)):
  co=F((-1)**sum(perm[i]>perm[j]for i in range(n)for j in range(i+1,n)))
  for i,j in enumerate(perm):co*=M[i][j]
  ans+=co
 return ans
for k,p in enumerate(cycle):
 nextp=cycle[(k+1)%len(cycle)];M=[[sum((p[j]*RR[4*i+j][ell]for j in range(4)),F.zero)for ell in range(6)]for i in range(4)];assert all(not sum((nextp[i]*M[i][ell]for i in range(4)),F.zero)for ell in range(6));E,rank=nmod_mat([[sample(co)for co in row]for row in M],prime).rref();assert rank==3;cols=[next(j for j in range(6)if E[i,j])for i in range(3)];T,rank2=nmod_mat([[sample(M[i][j])for i in range(4)]for j in cols],prime).rref();assert rank2==3;rows=[next(j for j in range(4)if T[i,j])for i in range(3)];unit(det([[M[i][j]for j in cols]for i in rows]).norm())
print('EXACT_CLOSED_HALF_ALL_FOUR_EDGES_PASS',flush=True)
# Actual quadratic dual from the orthogonal complement of the original six relations.
data={k:{j:RR[j][k]for j in range(16)if RR[j][k]}for k in range(6)};co,free,piv=quotient(data,16,F);assert len(free)==10;dual=[[(i,j,co[4*i+j][k])for i,j in itertools.product(range(4),repeat=2)if co[4*i+j].get(k)]for k in range(10)];HD,steps=hilbert(dual,F,5);assert HD==[1,4,6,4,1,0]
def rowbasis(rows):
 rows=[list(row)for row in rows];pivot=0
 for j in range(4):
  choice=next((i for i in range(pivot,len(rows))if sample(rows[i][j])),None)
  if choice is None:continue
  rows[pivot],rows[choice]=rows[choice],rows[pivot];v=rows[pivot][j];unit(v.norm());rows[pivot]=[c/v for c in rows[pivot]]
  for i in range(len(rows)):
   if i!=pivot:
    c=rows[i][j]
    if c:rows[i]=[a-c*b for a,b in zip(rows[i],rows[pivot])]
  pivot+=1
 assert all(not c for row in rows[pivot:]for c in row);return rows[:pivot]
oldtable={int(i):edge for i,edge in gf['filtration']['table'].items()};spaces={0:[]};quotient_points=[];table={}
for idx in oldtable:
 origin=gf['nodes'][idx]['origin'];assert 'span_points'in origin;spaces[idx]=rowbasis([points[j]for j in origin['span_points']]);assert[[sample(c)for c in row]for row in spaces[idx]]==[[int(c)%prime for c in row]for row in gf['nodes'][idx]['space']]
for idx,(smaller,row,target)in oldtable.items():quotient_points.append(spaces[idx][row]);table[idx]=(smaller,len(quotient_points)-1,target)
fil=certify(wd,F,sample,prime,spaces,quotient_points,table,int(gf['filtration']['full']),unit_callback=unit);norms=fil.pop('pivot_norms');print('EXACT_CLOSED_HALF_KOSZUL_AS4_FINITE_CERTIFICATE_PASS',len(norms),len(unit_norms),time.monotonic()-start,flush=True)
def serF(c):return[serB(c.a),serB(c.b)]
Path('work/2735_half_exact_filtration.json').write_text(json.dumps({'status':'EXACT_CLOSED_HALF_ACTUAL_DUAL_AND_FINITE_KOSZUL_CERTIFICATE_PASS','field':'QQ(i)[h]/(h²-165)','embedding':[int(prime),im,int(em)],'points':[[serF(c)for c in point]for point in points],'filtration':fil,'spans':{str(i):gf['nodes'][i]['origin']['span_points']for i in oldtable},'old_table':oldtable,'norms':unit_norms,'actual_dual_H':HD,'dual_steps':steps,'seconds':time.monotonic()-start},separators=(',',':'))+'\n')
