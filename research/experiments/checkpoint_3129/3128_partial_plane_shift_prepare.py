from pathlib import Path
p=Path('work/3125_model_shifted_generic_candidate.py').read_text();a="for j in range(12):sub[j]=modelpoly(8*eta*E[j])+(8*g[-1]*g[j]if j not in [9,11]else ctx.constant(0))";b="""sub[11]=ctx.constant(1);sub[3]=g[3]+g[5];sub[1]=g[1]+g[10]-(3-g[-2])*g[9]-2*(g[-1]+g[-2]);sub[4]=g[4]+g[10]-2*g[9]-(g[-2]+g[-1]);sub[7]=g[7]+g[10]+2*g[9]+3*g[-2];sub[8]=g[8]+(g[-2]-3)*g[9]+2*g[-1]-3*g[-2]
Phi=[g[3]-g[5],g[1]-g[10]+(3-g[-2])*g[9]+2*(g[-1]+g[-2])*g[11],g[4]-g[10]+2*g[9]+(g[-2]+g[-1])*g[11],g[7]-g[10]-2*g[9]-3*g[-2]*g[11],g[8]-(g[-2]-3)*g[9]-(2*g[-1]-3*g[-2])*g[11]]
assert [f.compose(*sub)for f in Phi]==[g[j]for j in [3,1,4,7,8]]""";assert p.count(a)==1;p=p.replace(a,b)
p=p.replace("_,rr=divmod(pp.compose(*submodel),Q);assert not rr;translated.append(pp)","translated.append(pp)")
p=p.replace("(hh,v0,v1,v2,v3,v4,v5,v6,v7,v8,v10,v9),dp","(hh,v1,v3,v4,v7,v8,v0,v2,v5,v6,v10,v9),wp(1,8,8,8,8,8,1,1,1,1,1,1)")
p=p.replace("'model_retention_mod_t_quadratic':True,'coordinate_shift_invertible_over_eta_unit':True","'partial_shift_maps_five_general_Phi_to_coordinates':True,'coordinate_shift_polynomial_invertible_determinant1':True")
p=p.replace('3125','3128').replace('SHIFTED_GENERIC','PARTIAL_PLANE_SHIFTED_GENERIC').replace('SHIFTED_NECESSARY','PARTIAL_PLANE_SHIFTED_NECESSARY').replace('model_shifted_generic_candidate','partial_plane_shifted_generic_candidate');Path('work/3128_partial_plane_shifted_generic_candidate.py').write_text(p)
