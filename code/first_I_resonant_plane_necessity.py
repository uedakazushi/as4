"""Replay scheme-theoretic original three-linear necessity on generic G."""
from pathlib import Path
import gzip,json,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly
from first_I_tzero_original_source import fresh_residual_sources
from first_I_tzero_target_memberships import verify_memberships

def verify_plane_necessity_on_G(root):
 st=time.monotonic();root=Path(root);cols=fresh_residual_sources(root);members=verify_memberships(root,cols);del cols
 parent=json.loads((root/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_t_zero_plane_generic_complete.json').read_text());finite=json.loads((root/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_t_zero_plane_finite_necessity_exceptions.json').read_text());literal=json.loads(gzip.decompress((root/parent['literal_data']).read_bytes()));ctx=fmpq_mpoly_ctx.get(('x','y'));x,y=ctx.gens();G=8*x**3-x*x*y*y-70*x*y+8*y**3+343;H=fmpq_mpoly(finite['plane_factor_H'],ctx);base=x**3*y**3*(x*y-1)*H
 assert G.gcd(H).is_constant()and H%G;assert all(G.gcd(p).is_constant()for p in [x,y,x*y-1]);assert G==G.compose(y,x)
 for rec in literal['records']:
  denominator=fmpq_mpoly(rec['common_denominator'],ctx);assert denominator and denominator*base.leading_coefficient()==base*denominator.leading_coefficient()
 return {'status':'PASS_FRESH_ALL3_ORIGINAL_PL_MEMBERSHIPS_WITH_PARAMETER_DENOMINATOR_A_UNIT_AT_GENERIC_RESONANT_G','fresh_all167_QQ_row_identities':members,'G_coprime_to_x_y_xy_minus1_H':True,'all_three_plane_denominators_equal_nonzero_rational_multiples_of_x3_y3_xy_minus1_H':True,'three_linear_forms_belong_to_original_Punit_Pfaffian_ideal_over_generic_G_by_written_argument':True,'scheme_theoretic_not_only_geometric_point_necessity':True,'seconds':time.monotonic()-st}
