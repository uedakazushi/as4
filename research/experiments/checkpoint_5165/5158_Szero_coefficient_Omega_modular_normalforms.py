exec(open('work/5146_Szero_modular_quotient_xy_audit.py').read().split('for e in range(1,5):')[0])
rows=[]
for e in range(1,5):
 r=nf(((x*y-17)*(x*y-33))**e);print('OMEGA_NORMALFORM',e,r.as_expr(),time.monotonic()-st,flush=True);rows.append({'power':e,'remainder':str(r.as_expr()),'zero':r.is_zero})
 if r.is_zero:break
Path('work/5158_Szero_coefficient_Omega_modular_normalforms.json').write_text(json.dumps({'status':'MODULAR_DISCOVERY_ONLY','normalforms':rows},indent=2)+'\n')
