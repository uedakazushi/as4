from pathlib import Path
import sys,json,gzip,time,functools,random
sys.path.insert(0,str(Path('code').resolve()))
from flint import nmod_poly,fmpq_poly
from exact_iterated_quadratic_algebra import IteratedQuadraticAlgebra
from exact_gaussian_multivariate_function import NativeQuadraticFraction
from first_I_resonant_third_degree40_open import Ring,Elt,PRIME,modular,qqpoly,matrix_factory,determinant,selected_matrix
st=time.monotonic();new=json.load(open('work/5075_third_B14_regular_model.json'));src=new;lit={'s_square':new['s_square'],'f_square':new['eta_square']};new=dict(new,new_auxiliary_square=new['aux_square']);ref=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_zero_filtration.json'));old=json.load(gzip.open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_resonant_third_degree40_open_literals.json.gz','rt'))['selected_norms'];g=qqpoly('2048*u^14-5760*u^13+988497*u^12-34686040*u^11+271466442*u^10-278853880*u^9-986217617*u^8-4932520240*u^7+58247436*u^6-58704560*u^5+10695135*u^4-425080*u^3+2186*u^2+40*u+1');mod=modular(g);A=Ring(mod);Ai=IteratedQuadraticAlgebra(A,-1);K=IteratedQuadraticAlgebra(Ai,2)
@functools.cache
def lp(s):return Elt(A,modular(qqpoly(s)))
def dec(v,F):
 if isinstance(v,dict):assert F is Ai;return(Ai(lp(v['real']))+Ai.generator*Ai(lp(v['imag'])))/Ai(lp(v['den']))
 return NativeQuadraticFraction(F,dec(v[0],F.base),dec(v[1],F.base))
E=IteratedQuadraticAlgebra(K,dec(lit['s_square'],K));F=IteratedQuadraticAlgebra(E,dec(lit['f_square'],E));Q=IteratedQuadraticAlgebra(F,dec(new['new_auxiliary_square'],F));R=[[Q(dec(v,F))for v in row]for row in src['R']];W=[Q(dec(v,F))for v in src['W']];ii=Q(Ai.generator);points=[[Q.zero,Q.one,ii,Q.zero],[Q.zero,Q.one,-ii,Q.zero]]+[[dec(v,Q)for v in row]for row in new['four_cycle_points']];mf=matrix_factory(R,W,points,Q,ref)
def norm(v):
 while isinstance(v,NativeQuadraticFraction):v=v.norm()
 return v.v
units={}
for name,v in [('Y',Q(E.square)),('eta',Q(F.square)),('aux',Q(Q.square))]:
 n=norm(v);gg,s,t=n.xgcd(mod);assert gg.degree()==0;units[name]={'norm':list(map(int,n)),'bezout_norm':list(map(int,s)),'bezout_modulus':list(map(int,t))}
out={'status':'WIP_RESOLVED_POINT_POLE_FULL32_UNIT_COVERS','prime':PRIME,'radicand_units':units,'ranks':{}};outpath=Path('work/5076_third_B14_regular_model_full_rank_covers.json')
for label,row in old.items():
 rows=mf(label);w=row['minor'];rank=len(w['rows'])if 'rows' in w else 1;selected=selected_matrix(rows,w);n=norm(determinant(selected,Q.zero));gg,s,t=n.xgcd(mod);rec={'rank':rank,'original_selected_minor':w}
 if gg.degree()>0:
  rng=random.Random(726000+list(old).index(label));nr,nc=len(rows),len(rows[0])
  for attempt in range(12):
   left=[[rng.randrange(-2,3)for _ in range(nr)]for _ in range(rank)];right=[[rng.randrange(-2,3)for _ in range(rank)]for _ in range(nc)];temp=[[sum((c*rows[a][j]for a,c in enumerate(row)if c),Q.zero)for j in range(nc)]for row in left];matrix=[[sum((temp[i][j]*right[j][k]for j in range(nc)if right[j][k]),Q.zero)for k in range(rank)]for i in range(rank)];n=norm(determinant(matrix,Q.zero));gg,s,t=n.xgcd(mod)
   if gg.degree()==0:rec['left_integer_compression']=left;rec['right_integer_compression']=right;rec['attempt']=attempt;break
  else:raise AssertionError(('NO_RANK_COVER',label))
 assert gg[0]==1 and s*n+t*mod==nmod_poly([1],PRIME);rec.update(norm=list(map(int,n)),bezout_norm=list(map(int,s)),bezout_modulus=list(map(int,t)));out['ranks'][label]=rec;outpath.write_text(json.dumps(out,indent=2)+'\n');print('PASS_B14_ALL32_RANK_UNIT',label,'compressed',bool(rec.get('left_integer_compression')),time.monotonic()-st,flush=True)
assert len(out['ranks'])==53;out['status']='PASS_B14_RESOLVED_POINT_POLE_ALL53_FULL32_RANK_UNITS';out['seconds']=time.monotonic()-st;outpath.write_text(json.dumps(out,indent=2)+'\n');print(out['status'],out['seconds'],flush=True)
