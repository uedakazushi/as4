from pathlib import Path
import sys,time,json
sys.path.insert(0,'code')
from exact_gaussian_number_field import Field,Wrapped,tt,ii
from exact_iterated_quadratic_algebra import IteratedQuadraticAlgebra,full_norm
from first_I_resonant_third_rational_model import construct_third_model
from first_I_resonant_third_degree27_open import compact_recovery
from first_I_resonant_third_degree40_open import qqpoly,leafpoly
from first_I_resonant_third_all_finite_Punit_AS import separate_graphs
st=time.monotonic();src=construct_third_model('.');C,P=compact_recovery(src);E,F=src['E'],src['F'];_,graphs=separate_graphs(P,E.square)
pol=qqpoly('u^4-120*u^3+270*u^2-120*u+1');rg=qqpoly(graphs[str(pol)]['critical_r_graph'])
base=Wrapped(Field([(str(co),'0')for co in pol.coeffs()]));u=base(tt);im=base(ii)
def vp(p):
 out=base.zero
 for co in reversed(p.coeffs()):out=out*u+base(co)
 return out
r=vp(rg);assert r*r==base(2);d=3-2*r;alpha=3+2*r;L=1+alpha;b=d**3;c=25-35*r/2
assert u*u-(12*c/5)*u+b==base.zero
Y=68*d*d/(1-b/u**2);cache={}
def leaf(v):
 key=(str(v.real),str(v.imag),str(v.den))
 if key not in cache:
  den=vp(leafpoly(v.den));assert full_norm(den);cache[key]=(vp(leafpoly(v.real))+im*vp(leafpoly(v.imag)))/den
 return cache[key]
def kv(v):return leaf(v.a)+r*leaf(v.b)
def ev(v):return kv(v.a)+Y*kv(v.b)
assert Y*Y==kv(E.square);sq=ev(F.square);assert sq==d/(16*(L*u+2*d)**2);assert full_norm(sq)
J=IteratedQuadraticAlgebra(base,sq);eta=J.generator
def fv(v):return J(ev(v.a))+eta*J(ev(v.b))
cc=[[fv(v)for v in row]for row in C];assert full_norm(fv(P));assert cc[1][4]*J(u)==J.one
assert cc[0][5]==J.zero
assert cc[0][2]==J(1/(u*(L*u+2*d)))
assert cc[0][4]==J(-1/(d*(L*u+2*d)))
assert cc[0][7]==J(-1/(2*d*(L*u+2*d)))
assert cc[0][10]==J(1/(2*u*(L*u+2*d)))
assert cc[0][6]==eta/J(u)
assert cc[0][11]==eta/J(d*d)
assert cc[0][1]+2*cc[0][8]==2*eta/J(d)
print('PASS_FRESH_THIRD_ALL_FREE_COORDINATES_EQUAL_XY33_MODEL',time.monotonic()-st,flush=True)
xy=9+alpha*L*(u+b/u);assert xy==base(33)
H3=b/u**2;assert H3*H3-70*H3+1==base.zero
x3=(alpha*u+1+d)**3/u;assert x3*x3-382*x3+35937==base.zero
assert full_norm(u*(u-b)*(u-1)*(L*u+2*d)*(68*b))
print('PASS_SIX_DISTINCT_PROJECTION_COVER_AND_P_UNIT_TWO_ETA_POINTS',time.monotonic()-st,flush=True)
Path('work/5187_xy33_third_fresh_coverage.json').write_text(json.dumps({'status':'PASS_FRESH_THIRD_XY33_ALL_MODEL_FREE_COORDINATES_AND_SIX_PROJECTION_COVER','B4':str(pol),'r_graph':str(rg),'source_P_unit':True,'eta_square_unit':True,'all_model_coordinates_match':True,'Gamma_xy33_six_point_cover_uses_written_normalization_injectivity':True,'all_AS_via_parent727':True,'one_class_per_Nakayama_Eprime_X17_Zplus34r':True,'seconds':time.monotonic()-st},indent=2)+'\n')
