from pathlib import Path
exec(Path('work/5534_K_deformation_homogeneous_point_normalization.py').read_text())
from apolar_finite_filtration_basis_trace import certify
from exact_iterated_quadratic_algebra import full_norm
from flint import fmpq_mpoly
F0=GaussianMultivariateFunctionField(us);U0=F0(us);ki=F0(-1+S.I);i0=F0(S.I);linear=kk+1-ii;quad=F.context.gens()[1]**2+2*F.context.gens()[1]+2
def eval_poly(real,imag):
 def pol(q):return sum((F0(S.Rational(str(co)))*U0**int(ex[0])*ki**int(ex[1])for ex,co in q.to_dict().items()),F0.zero)
 return pol(real)+i0*pol(imag)
def eval_base(v):
 assert val(v,linear)>=0
 d=v.den;power=0
 while not divmod(d,quad)[1]:d=divmod(d,quad)[0];power+=1
 onep=F.context.constant(1);n=GaussianMultivariateFraction(F,v.real,v.imag,onep);d=GaussianMultivariateFraction(F,v.den,F.context.constant(0),onep)
 if power:n=n/linear**power;d=d/linear**power
 assert n.den.degrees()==d.den.degrees()==(0,0)
 return eval_poly(n.real,n.imag)/eval_poly(d.real,d.imag)
Q0=IteratedQuadraticAlgebra(F0,eval_base(Q.square));eta0=Q0.generator
def spec(v):return Q0(eval_base(v.a))+eta0*Q0(eval_base(v.b))
ref=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_zero_filtration.json'));oldtable={int(j):tuple(v)for j,v in ref['filtration'].items()};spaces={0:[]};charts={}
for sj,ids in ref['ideal_point_subsets'].items():
 sj=int(sj)
 if sj==0:continue
 rows=[points[k]for k in ids];dim=len(rows)
 for cols in itertools.combinations(range(4),dim):
  aug=[[row[c]for c in cols]+[Q(int(i==j))for j in range(dim)]for i,row in enumerate(rows)]
  ee,ps=echelon(aug,2*dim,Q)
  if ps!=list(range(dim)):continue
  inv=[r[dim:]for r in ee];rr=[[sum((inv[i][j]*rows[j][c]for j in range(dim)),Q.zero)for c in range(4)]for i in range(dim)]
  if not all(val(v.a,linear)>=0 and val(v.b,linear)>=0 for row in rr for v in row):continue
  spaces[sj]=[[spec(v)for v in row]for row in rr];charts[sj]=list(cols);break
 else:raise AssertionError(('NO_REGULAR_GRASSMANNIAN_CHART',sj))
print('ALL11_FLAT_LIMIT_SPACES_Zm2_READY',charts,time.monotonic()-st,flush=True)
newpoints=[];table={}
for sj,(smaller,letter,target)in oldtable.items():
 before=len(spaces[smaller]);chosen=None
 for row in spaces[sj]:
  ee,ps=echelon(spaces[smaller]+[row],4,Q0)
  if len(ps)==before+1:chosen=row;break
 assert chosen is not None;table[sj]=(smaller,len(newpoints),target);newpoints.append(chosen)
print('ALL11_EDGE_GENERATORS_Zm2_READY',time.monotonic()-st,flush=True)
ww=[Q0(eval_base(v))for v in W]
data={'representatives':{deg:[{word:Q0(eval_base(co))for word,co in row.items()}for row in rows]for deg,rows in coordinate_data['representatives'].items()},'coordinates':{deg:[[Q0(eval_base(co))for co in row]for row in rows]for deg,rows in coordinate_data['coordinates'].items()}}
p=1009;im=469
def rat(c):return int(c.numerator)*pow(int(c.denominator),-1,p)%p
def leaf(v,at):
 def pol(q):return sum(rat(c)*pow(at,int(ex[0]),p)for ex,c in q.to_dict().items())%p
 return(pol(v.real)+im*pol(v.imag))*pow(pol(v.den),-1,p)%p
for at in range(2,30):
 if at==4 or(4*at-1)%p==0:continue
 try:
  roots=S.sqrt_mod(leaf(Q0.square,at),p,all_roots=True)
  if not roots:continue
  eta=int(roots[0]);sample=lambda v:(leaf(v.a,at)+eta*leaf(v.b,at))%p
  assert all(any(sample(c)for c in pt)for pt in newpoints);break
 except(ZeroDivisionError,ValueError):continue
else:raise AssertionError('NO_SAMPLE')
print('Zm2_CHOSEN_SAMPLE',at,eta,time.monotonic()-st,flush=True)
result=certify(ww,Q0,sample,p,spaces,newpoints,table,int(ref['full']),coordinate_data=data);norms=result.pop('pivot_norms');assert all(full_norm(v)for v in norms)
print('PASS_Zm2_GENERIC_AS_BY_FLAT_LIMIT_FILTRATION',len(norms),len(result['basis_trace']),time.monotonic()-st,flush=True)
Path('work/5551_K_deformation_Zm2_flat_filtration.json').write_text(json.dumps({'status':'PASS_Zm2_GENERIC_AS_BY_EXACT_FLAT_LIMIT_KOSZUL_FILTRATION','flat_space_charts':charts,'finite_filtration':result,'sample':[p,im,at,eta],'norm_count':len(norms),'seconds':time.monotonic()-st},indent=2)+'\n')
