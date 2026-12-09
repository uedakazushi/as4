"""Load the proved hi finite family into a fresh original coefficient algebra."""
import sympy as sp
from first_I_reflected_regular_points import archive
from first_I_hi_quartic_actual_tensor import construct
from exact_gaussian_multivariate_function import NativeQuadraticFunctionField,NativeQuadraticFraction
from first_I_hi_quartic_coefficient_algebra import decode_field,Element


def load():
    B,F,T,ii,W,R=construct();Q=NativeQuadraticFunctionField(F,T*(T-4));source=archive('certificates/first_I_hi_uniform_Koszul_open.json.gz')['all_original_cycles_norms_and_poles']['exact_original_E2_cycles'];dec=lambda c:NativeQuadraticFraction(Q,Element(F,[decode_field(B,x)for x in c[0]]),Element(F,[decode_field(B,x)for x in c[1]]));vec=lambda v:[dec(c)for c in v];R=[[Q(c)for c in row]for row in R];zero,one=Q.zero,Q.one;up=[zero,one,(-Q(T)+Q.generator)/2,zero];um=[zero,one,(-Q(T)-Q.generator)/2,zero];p=source['plane_cycle']['records'];eu,au=vec(p[0]['canonical_plane_generator']),vec(p[0]['second_plane_generator']);em,am=vec(p[1]['canonical_plane_generator']),vec(p[1]['second_plane_generator']);planes={'P+':[up,eu],'Q+':[up,au],'P-':[um,em],'Q-':[um,am]};qs={'P+':vec(source['plus_plane_E2_annihilator']),'P-':vec(source['minus_plane_E2_annihilator'])};return B,F,Q,R,W,planes,qs,source
