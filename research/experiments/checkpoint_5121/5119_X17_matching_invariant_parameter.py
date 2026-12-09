exec(open('work/5116_X17_fourpoint_support_recognition.py').read())
m=[hh[0]*hh[5],hh[1]*hh[4],hh[2]*hh[3]];fac=[m[0]-m[1]-m[2],m[1]-m[0]-m[2],m[2]-m[0]-m[1]];omega=fac[0]*fac[1]*fac[2];print('OMEGA_IDENTICALLY_ZERO',not omega,'FACTOR_NORMS',[str(full_norm(q))for q in fac],flush=True)
assert not omega
vv=(sum(m,H.zero)**3)/(8*m[0]*m[1]*m[2])-2
print('SYMMETRIC_CLASS_v',en(vv),flush=True)
for q in range(-100,101):
 if vv==H(q):print('RATIONAL_CLASS_PARAMETER',q,flush=True)
Path('work/5119_X17_matching_invariant_parameter.json').write_text(json.dumps({'status':'PASS_X17_ADDITIVE_MATCHING_PRODUCT_AND_SYMMETRIC_CLASS_PARAMETER','matching_additive_product_zero':not omega,'A_v_invariant':en(vv),'seconds':time.monotonic()-st},indent=2)+'\n')
