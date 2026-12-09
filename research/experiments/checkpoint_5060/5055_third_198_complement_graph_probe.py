from pathlib import Path
import sys,json,gzip,time,functools
sys.path.insert(0,str(Path('code').resolve()))
from flint import nmod_poly,fmpq_poly
from exact_iterated_quadratic_algebra import IteratedQuadraticAlgebra
from exact_gaussian_multivariate_function import NativeQuadraticFraction
from first_I_resonant_third_degree40_open import Ring,Elt,PRIME,modular,qqpoly,matrix_factory,determinant,selected_matrix
st=time.monotonic();lit=json.load(gzip.open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_resonant_third_uniform_Koszul_literals.json.gz','rt'));src=json.load(open('work/5041_fresh_third_source.json'));ref=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_zero_filtration.json'));norms=json.load(open('work/5043_third_exact_selected_minor_norms.json'))['witnesses'];f=fmpq_poly([1,-198,1]);mod=modular(f);A=Ring(mod);Ai=IteratedQuadraticAlgebra(A,-1);u=Elt(A,nmod_poly([0,1],PRIME));r=Ai((u-99)/70);assert r*r==Ai(2)
@functools.cache
def lp(s):return Elt(A,modular(qqpoly(s)))
def dl(v):return (Ai(lp(v['real']))+Ai.generator*Ai(lp(v['imag'])))/Ai(lp(v['den']))
def dk(v):return dl(v[0])+r*dl(v[1])
E=IteratedQuadraticAlgebra(Ai,dk(lit['s_square']))
def de(v):return NativeQuadraticFraction(E,dk(v[0]),dk(v[1]))
F=IteratedQuadraticAlgebra(E,de(lit['f_square']))
def df(v):return NativeQuadraticFraction(F,de(v[0]),de(v[1]))
Q=IteratedQuadraticAlgebra(F,df(lit['aux_square']))
def dq(v):return NativeQuadraticFraction(Q,df(v[0]),df(v[1]))
def norm(v):
 while isinstance(v,NativeQuadraticFraction):v=v.norm()
 return v.v
units={}
for name,v in [('Y',Q(E.square)),('eta',Q(F.square)),('aux',Q(Q.square))]:
 n=norm(v);g,s,t=n.xgcd(mod);print('RADICAND',name,'gcddegree',g.degree(),time.monotonic()-st,flush=True);assert g.degree()==0;units[name]={'norm':list(map(int,n)),'bezout_norm':list(map(int,s)),'bezout_modulus':list(map(int,t))}
R=[[Q(df(v))for v in row]for row in src['R']];W=[Q(df(v))for v in src['W']];ii=Q(Ai.generator);points=[[Q.zero,Q.one,ii,Q.zero],[Q.zero,Q.one,-ii,Q.zero]]+[[dq(v)for v in row]for row in lit['four_cycle_points']];mf=matrix_factory(R,W,points,Q,ref);ranks={}
for label in ['distinct_points_2_4','distinct_points_3_5']:
 w=norms[label]['minor'];n=norm(determinant(selected_matrix(mf(label),w),Q.zero));g,s,t=n.xgcd(mod);print('RANK',label,g.degree(),time.monotonic()-st,flush=True);assert g.degree()==0;ranks[label]={'selected_minor':w,'norm':list(map(int,n)),'bezout_norm':list(map(int,s)),'bezout_modulus':list(map(int,t))}
out={'status':'PASS_COMPLEMENT_198_R_GRAPH_FULL16_UNIT_COVER','prime':PRIME,'graph':'r=(u-99)/70, u²-198u+1=0; complementary to u=delta³','radicand_units':units,'rank_units':ranks,'seconds':time.monotonic()-st};Path('work/5055_third_198_complement_graph_probe.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],out['seconds'],flush=True)
