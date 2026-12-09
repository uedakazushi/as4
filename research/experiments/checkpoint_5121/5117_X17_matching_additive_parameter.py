exec(open('work/5116_X17_fourpoint_support_recognition.py').read())
m=[hh[0]*hh[5],hh[1]*hh[4],hh[2]*hh[3]];relations=[not(m[0]-m[1]-m[2]),not(m[1]-m[0]-m[2]),not(m[2]-m[0]-m[1])];print('MATCHING_ADDITIVE_RELATIONS',relations,flush=True)
assert sum(relations)==1;idx=relations.index(True);a,b=[m[j]for j in range(3)if j!=idx];x=a/b;vv=x+1/x;assert full_norm(x*(x-1)*(x+1));vencoded=en(vv);print('CLASS_PARAMETER_v_X17',vencoded,flush=True)
for q in range(-100,101):
 if vv==H(q):print('CLASS_PARAMETER_RATIONAL',q,flush=True)
Path('work/5117_X17_matching_additive_parameter.json').write_text(json.dumps({'additive_matching_index':idx,'A_x_parameter':en(x),'A_v_class_parameter':vencoded,'x_nonzero_and_not_plusminus1':True,'seconds':time.monotonic()-st},indent=2)+'\n')
