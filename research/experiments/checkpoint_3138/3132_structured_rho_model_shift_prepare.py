from pathlib import Path
p=Path('work/3125_model_shifted_generic_candidate.py').read_text();p=p.replace('.subs(rho,xi+2*t)','.subs(rho,t)').replace('assert E[9]==t and E[11]==1','assert E[9]==(t-xi)/2 and E[11]==1')
a="for j in range(12):sub[j]=modelpoly(8*eta*E[j])+(8*g[-1]*g[j]if j not in [9,11]else ctx.constant(0))";b="""for j in range(12):
 if j==0:sub[j]=g[j]+modelpoly(eta*E[j])
 elif j in [9,11]:sub[j]=modelpoly(E[j])
 else:sub[j]=g[j]+modelpoly(E[j])
def eta_v0_rescaling(p):
 dd=p.to_dict();power=max(0,max(int(m[0]-m[-1])for m in dd));return ctx.from_dict({m[:-1]+(int(m[-1]+power-m[0]),):c for m,c in dd.items()})
""";assert p.count(a)==1;p=p.replace(a,b).replace('Q=g[9]**2+g[-2]*g[9]+g[-1]','Q=g[9]**2-g[-2]**2+4*g[-1]').replace('pp=p.compose(*sub)','pp=eta_v0_rescaling(p).compose(*sub)').replace("P=nn['SS'].compose(*sub)","P=eta_v0_rescaling(nn['SS']).compose(*sub)").replace("'coordinate_shift_invertible_over_eta_unit':True","'coordinate_shift_invertible_over_eta_unit':True,'structured_only_eta_v0_rescaled':True,'rho_quadratic_is_even':True")
p=p.replace('3125','3132').replace('model_shifted_generic_candidate','structured_rho_model_shifted_candidate').replace('SHIFTED_GENERIC','STRUCTURED_RHO_GENERIC').replace('SHIFTED_NECESSARY','STRUCTURED_RHO_NECESSARY');Path('work/3132_structured_rho_model_shifted_candidate.py').write_text(p)
