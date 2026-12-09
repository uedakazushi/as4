"""Finite comparison of actual parent source with pole-free constructed plane."""
import argparse,json
from flint import fmpq,nmod_mpoly_ctx,nmod_mpoly,nmod_mat
from first_I_reflected_regular_points import ROOT,archive

def run(rv=2,sv=4,yv=2):
 p=1009;assert yv*yv%p==sv%p;d=json.load(open(ROOT/f'work/plus_i_after_threeL_recognition_r{rv}_s{sv}.json'));s=archive('certificates/first_I_diagonal_general_quadratic_parent_J_quotient_global_polynomial_seven_and_full495_source.json.gz');orig=s['fresh_actual_J_quotient_original_source'];l=s['fresh_original_threeL_even_odd_reduction_to_two_targets'];B=l['actual_scaled_basis_B'];T=orig['actual_global_phase_T_even_y_odd'];C=nmod_mpoly_ctx.get(names=('x0','x1','x2','x3'),modulus=p);z=[nmod_mpoly(a,C)for a in d['actual_phase_affine_map']]
 def rational(v):v=fmpq(v);return int(v.numerator)%p*pow(int(v.denominator)%p,-1,p)%p
 def ev(co):
  assert not co['imag']
  pp=lambda row:sum(rational(c)*pow(rv,m[0],p)*pow(sv,m[1],p)for m,c in row)%p
  return pp(co['real'])*pow(pp(co['den']),-1,p)%p
 top=[]
 for row in T:
  co=[sum((ev(pair[0])+yv*ev(pair[1]))*ev(B[j][k])for j,pair in enumerate(row))%p for k in range(7)];top.append(sum((c*v for c,v in zip(co,z)),C.constant(0)))
 frame=archive('certificates/first_I_diagonal_generic_original_exhaustion.json.gz')['pole_free_original_marker_plane'];hv=(1+rv*yv)*pow((1-rv*yv)%p,-1,p)%p;tv=2*(1+sv)*pow((1-sv)%p,-1,p)%p;answers=[]
 for hh in[hv,pow(hv,-1,p),1]:
  dd=sum(rational(c)*pow(hh,m[0],p)*pow(tv,m[1],p)for m,c in frame['common_denominator'])%p;coeff=[]
  for row in frame['top_coordinate_numerators']:
   vals=[0,0,0]
   for m,c in row:
    assert sum(m[2:])==1;j=next(j for j in range(3)if m[2+j]);vals[j]=(vals[j]+rational(c)*pow(hh,m[0],p)*pow(tv,m[1],p))%p
   coeff.append(vals)
  remainder=[dd*top[j]-a*top[4]-b*top[5]-c*(tv*top[5]-top[6])for j,(a,b,c)in enumerate(coeff)];mon=[(0,0,0,0)]+[tuple(int(i==j)for i in range(4))for j in range(4)];rows=[[int(f.to_dict().get(m,0))for m in mon]for f in remainder];R,rank=nmod_mat(rows,p).rref();rows=[list(map(int,[R[i,j]for j in range(5)]))for i in range(rank)];ann=json.load(open(ROOT/f'work/plus_i_after_threeL_P_linear_span_P2_w3_r{rv}_s{sv}.json'))['relations'];linear=[a['linear_coefficients_constant_x0_x1_x2_x3']for a in ann];aug=nmod_mat(rows+linear,p).rank();answer={'h':hh,'constructed_plane_residual_rank':rank,'with_actual_P2_linear_annihilator_rank':aug,'actual_residual_rref':rows};answers.append(answer)
 print('FINITE_CONSTRUCTED_PLANE_COMPARISON',answers,flush=True);(ROOT/f'work/plus_i_after_threeL_constructed_plane_r{rv}_s{sv}.json').write_text(json.dumps({'status':'FINITE_ONLY_PLANE_COMPARISON','p':p,'r':rv,'s':sv,'y':yv,'cases':answers},indent=2)+'\n')
if __name__=='__main__':run()
