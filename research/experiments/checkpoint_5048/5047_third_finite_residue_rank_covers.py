from pathlib import Path
import sys,json,gzip,time,functools,random
sys.path.insert(0,str(Path('code').resolve()))
from flint import nmod_poly,fmpq_mpoly,fmpq_mpoly_ctx,fmpq_poly
from exact_iterated_quadratic_algebra import IteratedQuadraticAlgebra
from exact_gaussian_multivariate_function import NativeQuadraticFraction
st=time.monotonic();ctx=fmpq_mpoly_ctx.get(('u',));prime=65537
lit=json.load(gzip.open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_resonant_third_uniform_Koszul_literals.json.gz','rt'));src=json.load(open('work/5041_fresh_third_source.json'));ref=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_zero_filtration.json'));inv=json.load(open('work/5045_third_exception_support_inventory.json'));norms=json.load(open('work/5043_third_exact_selected_minor_norms.json'))['witnesses']
def qqpoly(s):
 d=fmpq_mpoly(s.replace('x','u'),ctx).to_dict();return fmpq_poly([d.get((i,),0)for i in range(max((m[0]for m in d),default=0)+1)])
def modular(p):return nmod_poly([int(c.numerator)*pow(int(c.denominator),-1,prime)%prime for c in p],prime)
class Ring:
 def __init__(self,mod):self.mod=mod;self.zero=Elt(self,nmod_poly([],prime));self.one=Elt(self,nmod_poly([1],prime))
 def __call__(self,v):
  if isinstance(v,Elt):assert v.F is self;return v
  return Elt(self,nmod_poly([int(v)%prime],prime))
class Elt:
 def __init__(self,F,v):self.F=F;self.v=v%F.mod
 def __bool__(self):return bool(self.v)
 def __eq__(self,w):return self.v==self.F(w).v
 def __neg__(self):return Elt(self.F,-self.v)
 def __add__(self,w):return Elt(self.F,self.v+self.F(w).v)
 __radd__=__add__
 def __sub__(self,w):return self+-self.F(w)
 def __rsub__(self,w):return self.F(w)+-self
 def __mul__(self,w):return Elt(self.F,self.v*self.F(w).v)
 __rmul__=__mul__
 def __truediv__(self,w):
  w=self.F(w);g,s,t=w.v.xgcd(self.F.mod);assert g.degree()==0 and g[0];return Elt(self.F,self.v*s/int(g[0]))
 def __rtruediv__(self,w):return self.F(w)/self
 def __pow__(self,n):
  if n<0:return(self.F.one/self)**(-n)
  a=self.F.one;b=self
  while n:
   if n&1:a*=b
   b*=b;n//=2
  return a
outpath=Path('work/5047_third_finite_residue_rank_covers.json');out=json.loads(outpath.read_text())if outpath.exists()else{'status':'WIP_MODULAR_POSITIVE_UNIT_COVERS','factors':{}}
for factor in inv['extra_rank_factors']:
 f=qqpoly(factor);key=str(f.degree())+'_'+str(inv['extra_rank_factors'].index(factor));saved=out['factors'].setdefault(key,{'factor':factor,'degree':f.degree(),'covers':{}});bad=[(k,v)for k,v in norms.items()if not k.startswith(('pair_','fixed_left_kernel'))and qqpoly(v['num']).gcd(f).degree()>0];mod=modular(f);assert mod.degree()==f.degree();mod=mod/mod.leading_coefficient();A=Ring(mod);Ai=IteratedQuadraticAlgebra(A,-1);K=IteratedQuadraticAlgebra(Ai,2)
 @functools.cache
 def leafpoly(s):return Elt(A,modular(qqpoly(s)))
 def dec(v,F):
  if isinstance(v,dict):assert F is Ai;return(Ai(leafpoly(v['real']))+Ai.generator*Ai(leafpoly(v['imag'])))/Ai(leafpoly(v['den']))
  return NativeQuadraticFraction(F,dec(v[0],F.base),dec(v[1],F.base))
 E=IteratedQuadraticAlgebra(K,dec(lit['s_square'],K));F=IteratedQuadraticAlgebra(E,dec(lit['f_square'],E));Q=IteratedQuadraticAlgebra(F,dec(lit['aux_square'],F));Z=Q.zero
 def norm(v):
  while isinstance(v,NativeQuadraticFraction):v=v.norm()
  return v.v
 for name,v in [('Y',Q(E.square)),('eta',Q(F.square)),('aux',Q(Q.square))]:assert norm(v).gcd(mod).degree()==0,('RADICAND_NOT_UNIT',key,name)
 R=[[Q(dec(v,F))for v in row]for row in src['R']];W=[Q(dec(v,F))for v in src['W']];ii=Q(Ai.generator);points=[[Z,Q.one,ii,Z],[Z,Q.one,-ii,Z]]+[[dec(v,Q)for v in row]for row in lit['four_cycle_points']];eye=[[Q(int(i==j))for j in range(4)]for i in range(4)]
 def mul(a,b):return[sum((R[4*i+j][k]*a[i]*b[j]for i in range(4)for j in range(4)),Z)for k in range(6)]
 mp=None;rp=None
 def matrix(label):
  global mp,rp
  if label.startswith(('point_','ideal_'))and mp is None:mp=[[mul(w,p)for w in eye]for p in points]
  if label.startswith('point_left_'):return mp[int(label.split('_')[-1])]
  if label.startswith('point_right_'):return[mul(points[int(label.split('_')[-1])],w)for w in eye]
  if label.startswith('distinct_points_'):
   a,b=map(int,label.split('_')[-2:]);return[points[a],points[b]]
  if label.startswith('ideal_'):
   ids=ref['ideal_point_subsets'][label.split('_')[1]];return[points[j]for j in ids]if label.endswith('degree1')else[v for j in ids for v in mp[j]]
  if label=='source_relation_columns':return R
  if label=='outer_first_flattening':return[[W[64*i+j]for j in range(64)]for i in range(4)]
  if label=='outer_second_flattening':return[[W[16*i+j]for j in range(16)]for i in range(16)]
  if label=='outer_top':return[W]
  raise ValueError(label)
 def det(rows):
  n=len(rows)
  @functools.cache
  def sub(rr,cc):
   if len(rr)==1:return rows[rr[0]][cc[0]]
   if len(rr)==2:
    i,j=rr;a,b=cc;return rows[i][a]*rows[j][b]-rows[i][b]*rows[j][a]
   return sum(((-1)**k*rows[rr[0]][j]*sub(rr[1:],cc[:k]+cc[k+1:])for k,j in enumerate(cc)if rows[rr[0]][j]),Z)
  return sub(tuple(range(n)),tuple(range(n)))
 for label,w in bad:
  if label in saved['covers']:continue
  rows=matrix(label);rank=len(w['minor']['rows'])if 'rows'in w['minor']else 1;nr,nc=len(rows),len(rows[0]);rng=random.Random(723000+inv['extra_rank_factors'].index(factor)*1000+list(norms).index(label));print('BEGIN_COVER',key,label,nr,nc,rank,time.monotonic()-st,flush=True)
  for attempt in range(12):
   left=[[rng.randrange(-2,3)for _ in range(nr)]for _ in range(rank)];right=[[rng.randrange(-2,3)for _ in range(rank)]for _ in range(nc)];temp=[[sum((c*rows[a][j]for a,c in enumerate(row)if c),Z)for j in range(nc)]for row in left];compressed=[[sum((temp[i][j]*right[j][k]for j in range(nc)if right[j][k]),Z)for k in range(rank)]for i in range(rank)];n=norm(det(compressed));g,s,t=n.xgcd(mod)
   if g.degree()!=0:print('NONUNIT_COMPRESSION',key,label,attempt,g.degree(),flush=True);continue
   assert g[0];s=s/int(g[0]);t=t/int(g[0]);assert s*n+t*mod==nmod_poly([1],prime);saved['covers'][label]={'rank':rank,'left_integer_compression':left,'right_integer_compression':right,'norm_remainder_mod_p':list(map(int,n)),'bezout_norm':list(map(int,s)),'bezout_modulus':list(map(int,t)),'attempt':attempt};print('PASS_POSITIVE_UNIT_COVER',key,label,attempt,time.monotonic()-st,flush=True);outpath.write_text(json.dumps(out,indent=2)+'\n');break
  else:raise AssertionError(('NO_UNIT_COVER',key,label))
 saved['all_initial_bad_ranks_covered']=len(saved['covers'])==len(bad);outpath.write_text(json.dumps(out,indent=2)+'\n')
out['status']='PASS_ALL_EIGHT_EXTRA_FACTORS_FULL32_POSITIVE_UNIT_RANK_COVERS';out['prime']=prime;out['seconds']=time.monotonic()-st;outpath.write_text(json.dumps(out,indent=2)+'\n');print(out['status'],out['seconds'],flush=True)
