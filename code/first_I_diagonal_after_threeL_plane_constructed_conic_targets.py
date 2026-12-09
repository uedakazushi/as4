"""Exact two pole-free constructedconic targets on the adapted rank3 plane.

Definitions only: necessity from originalQ/Pf is a separate obligation.
Both QQ(r,s)[y] coefficients,only structural denominator clearing.
Native100/40000bit/100kterms/1mproducts,120s/600s/2GiB.
"""
import itertools,json,resource,signal,time
import sympy as sp
from flint import fmpq
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_diagonal_bounded_gaussian import Field
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT,archive

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));gold=archive('certificates/first_I_diagonal_after_threeL_constant_determinant48_constructed_recognition_coordinates.json.gz');prior=archive('certificates/first_I_diagonal_generic_original_exhaustion.json.gz');old=gold['fresh_allclosed_five_source_and_split_constructed_plane']['fresh_original_allclosed_five_source_and_split_constructed_plane'];new=gold['fresh_actual_constant_determinant48_adapted_coordinates'];K=Field(*sp.symbols('r s'));r,s=map(K,K.parameters);z,o=K.zero,K.one;P0=(z,z);t=2*(1+s)/(1-s);h=((1+r*r*s)/(1-r*r*s),2*r/(1-r*r*s))
 def dec(c):
  pp=lambda row:K.context.from_dict({tuple(m):fmpq(v)for m,v in row});return K(GaussianMultivariateFraction(K.native,pp(c['real']),pp(c['imag']),pp(c['den'])))
 def add(a,b):return(a[0]+b[0],a[1]+b[1])
 def scale(a,c):return(a[0]*c,a[1]*c)
 def mul(A,B):a,b=A;c,d=B;return(a*c+s*b*d,a*d+b*c)
 top=[[tuple(map(dec,pair))for pair in row]for row in old['actual_original_top_five_source']];change=[[dec(c)for c in row]for row in new['actual_final_column_change_from_original_five']];forms=[]
 for index in[4,5,6]:
  vals=[]
  for j in range(3):
   v=P0
   for k in range(5):
    if change[k][j]and any(top[index][k]):v=add(v,scale(top[index][k],change[k][j]))
   vals.append(v)
  forms.append(vals)
 forms[2]=[add(scale(a,t),scale(b,-o))for a,b in zip(forms[1],forms[2])];mons=list(itertools.combinations_with_replacement(range(3),2));midx={m:i for i,m in enumerate(mons)};products={}
 for i,j in itertools.combinations_with_replacement(range(3),2):
  row=[P0]*6
  for a,b in itertools.product(range(3),repeat=2):at=midx[tuple(sorted((a,b)))];row[at]=add(row[at],mul(forms[i][a],forms[j][b]))
  products[i,j]=row
 maxh=max(a for row in prior['source_conics_after_exact_content_divisions']for m,co in row for(a,b),c in co);maxt=max(b for row in prior['source_conics_after_exact_content_divisions']for m,co in row for(a,b),c in co);hp=[(o,z)];tp=[o]
 for _ in range(maxh):hp.append(mul(hp[-1],h))
 for _ in range(maxt):tp.append(tp[-1]*t)
 targets=[];clearings=[];profiles=[]
 for original in prior['source_conics_after_exact_content_divisions']:
  row=[P0]*6
  for mon,co in original:
   ids=[i for i,power in enumerate(mon)for _ in range(power)];assert len(ids)==2;coefficient=P0
   for(a,b),c in co:coefficient=add(coefficient,scale(hp[a],K(c)*tp[b]))
   for j,v in enumerate(products[tuple(ids)]):row[j]=add(row[j],mul(coefficient,v))
  D=K.context.constant(1)
  for pair in row:
   for c in pair:assert not c.imag;D*=c.den//D.gcd(c.den)
  factor=[(str(f/f.leading_coefficient()),int(e))for f,e in D.factor()[1]];assert{f for f,e in factor}<= {'r','s','s - 1','s + 1','r^2*s - 1','r^2*s + 3'};DD=K(GaussianMultivariateFraction(K.native,D,K.native.polynomial_zero,K.native.polynomial_one));row=[scale(pair,DD)for pair in row];assert all(c.den==K.native.polynomial_one and not c.imag for pair in row for c in pair);targets.append([[encode(c)for c in pair]for pair in row]);clearings.append({'actual_scalar_unit':encode(DD),'actual_unit_factors':factor});profiles.append([max(int(c.real.degrees()[i])for pair in row for c in pair)for i in range(2)])
 out={'status':'EXACT_TWO_POLEFREE_CONSTRUCTED_CONIC_TARGETS_ON_ADAPTED_PLANE_DEFINED','actual_three_phase_quadratic_monomial_pairs':list(map(list,mons)),'actual_conic_targets_both_y_components':targets,'actual_target_scalar_unit_clearings':clearings,'actual_original_identity_S_F_U_forms':[[[encode(c)for c in pair]for pair in row]for row in forms],'actual_target_parameter_degree_profiles':profiles,'logical_equivalence':'Onceell=m0(topintheconstructedplane),thesetwotargetszerowithonlydisplayedunitclearingsareexactlythepolefreeconstructedtwo-conicK4membershipconditionsfrom135. No necessityfromQ/Pfassertedyet.','native_products':K.multiplications,'native_max_degree':K.max_degrees,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<600;(ROOT/'work/after_threeL_plane_constructed_conic_targets.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS_DEFINED_EXACT_PLANE_CONIC_TARGETS','profiles',profiles,'clearings',[x['actual_unit_factors']for x in clearings],'products',K.multiplications,'maxdegree',K.max_degrees,'seconds',time.monotonic()-st,flush=True);return out
if __name__=='__main__':run()
