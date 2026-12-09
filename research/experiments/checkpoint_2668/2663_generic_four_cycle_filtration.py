"""Exact native quadratic-field lift of the discovered eleven-ideal filtration."""
import sys,json,itertools,time
from pathlib import Path
sys.path.insert(0,'code')
ns={};exec(Path('work/2626_y_line_actual_extra_family.py').read_text().split('mode=sys.argv')[0],ns);globals().update(ns)
from flint import nmod_mat
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,NativeQuadraticFunctionField,NativeQuadraticFraction
from apolar_native_quadratic_filtration import certify
start0=time.monotonic();B=GaussianMultivariateFunctionField(r);F=NativeQuadraticFunctionField(B,B.from_sympy(2*(r**3+8)*(3*r**3+8)))
def fb(expr):return F(B.from_sympy(expr))
t=fb(((-1+s.I)*r**3-8*(1+s.I))/(4*r*r))
bq=fb(-(1+s.I)*(r**3+4+4*s.I)/(2*r))
ell=-bq/2+fb((r**3+8*s.I)/(8*r**4))*F.generator
q1=fb((s.I-1)*(r**6-64)/(8*r*(r**3+8*s.I)))+fb(-(1+s.I)*r**3/(r**3+8*s.I))*ell
P0=[F.one,q1,ell,t]
prime=1009;at=-1;im=469
def evB(co):
 def ev(p):return sum(int(c.numerator)*pow(int(c.denominator),-1,prime)*pow(at,int(mon[0]),prime)for mon,c in p.to_dict().items())%prime
 d=ev(co.den);assert d;return(ev(co.real)+im*ev(co.imag))*pow(d,-1,prime)%prime
em_candidates=s.sqrt_mod(evB(F.square),prime,all_roots=True);em=next(int(e)for e in em_candidates if(evB(ell.a)+int(e)*evB(ell.b))%prime==834)
def sample(co):return(evB(co.a)+em*evB(co.b))%prime
assert [sample(c)for c in P0]==[1,327,834,961]
RR=[[F(B.from_fraction_field(K,co))for co in row]for row in relations.to_list()]
edge_norms=[]
def det(M):
 n=len(M);ans=F.zero
 for p in itertools.permutations(range(n)):
  term=F((-1)**sum(p[i]>p[j]for i in range(n)for j in range(i+1,n)))
  for i,j in enumerate(p):term*=M[i][j]
  ans+=term
 return ans
def successor(point):
 M=[[sum((point[j]*RR[4*i+j][k]for j in range(4)),F.zero)for k in range(6)]for i in range(4)]
 E,rank=nmod_mat([[sample(c)for c in row]for row in M[1:]],prime).rref();assert rank==3
 cols=[next(j for j in range(6)if E[i,j])for i in range(3)]
 A=[[M[i][j]for j in cols]for i in range(1,4)];D=det(A);assert D.norm();edge_norms.append(D.norm())
 inverse=[[(-1)**(i+j)*det([[A[a][b]for b in range(3)if b!=i]for a in range(3)if a!=j])/D for j in range(3)]for i in range(3)]
 answer=[F.one]+[-sum((M[0][cols[a]]*inverse[a][i]for a in range(3)),F.zero)for i in range(3)]
 assert all(not sum((answer[i]*M[i][k]for i in range(4)),F.zero)for k in range(6))
 return answer
cycle=[P0]
for i in range(3):
 cycle.append(successor(cycle[-1]));print('EXACT_QUADRATIC_FOUR_CYCLE_EDGE',i,[sample(c)for c in cycle[-1]],time.monotonic()-start0,flush=True)
assert successor(cycle[-1])==P0
assert len({tuple(map(sample,p))for p in cycle})==4
points=[[F.zero,F.zero,F.one,F.zero],[F.zero,F.one,-F.one,F.zero],cycle[3],cycle[0],cycle[1],cycle[2]]
gf=json.loads(Path('work/2657_rminusone_GF_cycle_filtration_0.json').read_text());assert [[sample(c)for c in p]for p in points]==[[int(c)%prime for c in row]for row in gf['symbolic_initial_points']]
space_norms=[]
def rowbasis(rows):
 rows=[list(row)for row in rows];pivot=0
 for j in range(4):
  choice=next((i for i in range(pivot,len(rows))if sample(rows[i][j])),None)
  if choice is None:continue
  rows[pivot],rows[choice]=rows[choice],rows[pivot];v=rows[pivot][j];assert v.norm();space_norms.append(v.norm());rows[pivot]=[c/v for c in rows[pivot]]
  for i in range(len(rows)):
   if i==pivot:continue
   c=rows[i][j]
   if c:rows[i]=[a-c*b for a,b in zip(rows[i],rows[pivot])]
  pivot+=1
 assert all(not c for row in rows[pivot:]for c in row)
 return rows[:pivot]
oldtable={int(i):edge for i,edge in gf['filtration']['table'].items()};spaces={0:[]};quotient_points=[];table={}
for idx in oldtable:
 node=gf['nodes'][idx];assert 'span_points'in node['origin'];spaces[idx]=rowbasis([points[j]for j in node['origin']['span_points']])
for idx,(smaller,row,target)in oldtable.items():quotient_points.append(spaces[idx][row]);table[idx]=(smaller,len(quotient_points)-1,target)
print('EXACT_QUADRATIC_POINTS_AND_SPACES_PASS',len(spaces),time.monotonic()-start0,flush=True)
wd=[F(B.from_fraction_field(K,c))for c in W]
def generic_unit(norm):assert norm
fil=certify(wd,F,sample,prime,spaces,quotient_points,table,int(gf['filtration']['full']),unit_callback=generic_unit)
norms=fil.pop('pivot_norms');print('EXACT_GENERIC_FOUR_CYCLE_ELEVEN_IDEALS_PASS',len(norms),time.monotonic()-start0,flush=True)
def serializeB(c):return {'real':[[list(map(int,m)),str(a)]for m,a in c.real.to_dict().items()],'imag':[[list(map(int,m)),str(a)]for m,a in c.imag.to_dict().items()],'den':[[list(map(int,m)),str(a)]for m,a in c.den.to_dict().items()]}
def serializeF(c):return [serializeB(c.a),serializeB(c.b)]
report={'status':'EXACT_GENERIC_FOUR_CYCLE_FILTRATION_PASS_NOT_ALL_CLOSED','field':'QQ(i)(r)[h]/(h²-2(r³+8)(3r³+8))','embedding':[prime,at,im,em],'points':[[serializeF(c)for c in p]for p in points],'quotient_points':[[serializeF(c)for c in p]for p in quotient_points],'spaces':{j:[[serializeF(c)for c in row]for row in rows]for j,rows in spaces.items()},'filtration':fil,'edge_norms':list(map(serializeB,edge_norms)),'space_norms':list(map(serializeB,space_norms)),'pivot_norms':list(map(serializeB,norms)),'seconds':time.monotonic()-start0}
Path('work/2663_generic_four_cycle_filtration.json').write_text(json.dumps(report,separators=(',',':'))+'\n')
