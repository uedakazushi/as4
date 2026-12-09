exec(open('work/5258_formIII_generic_necessary_plane_span.py').read().split('parameter=s.Rational')[0])
par=json.load(open('work/5271_formIII_parity_frames.json'));NN=s.Matrix([[s.sympify(q,locals={'ell':ell})for q in row]for row in par['new_kernel']]);U=s.Matrix([[s.sympify(q,locals={'ell':ell})for q in row]for row in par['compact_basis']]);B=s.eye(12)
B[1,4]=-ell;B[2,4]=-(3*ell**2-2*ell+1)/ell**2;B[3,4]=(ell**2-ell+s.Rational(1,2))/ell
B[11,10]=-ell/2;B[8,10]=ell+s.Rational(1,2);B[5,10]=-(ell+1)**2/(4*ell);B[6,10]=-ell/2;B[9,10]=ell/2+s.Rational(1,4)
assert B.det()==1
W=s.zeros(8,12);indices=[1,2,3,4,5,7,8,9]
for z,i in enumerate(indices):W[z,i]=1;W[z,10]=-vp[0][i];W[z,11]=-slopes[i]
WW=(W*U*B).applyfunc(s.cancel);errors=[1,2,3,5,6,8,9,11];assert all(WW[:,j]==s.zeros(8,1)for j in [0,4,7,10]);det=s.factor(WW[:,errors].det());print('ORIGINAL_EIGHT_PLANE_CHANGE_DET',det,'seconds',time.monotonic()-st,flush=True)
NNN=(NN*B).applyfunc(s.cancel);assert all(par['compact_signs'][i]==par['compact_signs'][j]or not B[i,j]for i in range(12)for j in range(12))
Path('work/5281_formIII_deviation_coordinates.json').write_text(json.dumps({'kernel':[[str(v)for v in row]for row in NNN.tolist()],'B':[[str(v)for v in row]for row in B.tolist()],'original_V_map':[[str(v)for v in row]for row in (U*B).applyfunc(s.cancel).tolist()],'error_coordinates':errors,'original_eight_plane_error_matrix':[[str(v)for v in row]for row in WW[:,errors].tolist()],'original_eight_plane_error_det':str(det),'compact_signs':par['compact_signs'],'frame_signs':par['frame_signs'],'seconds':time.monotonic()-st},indent=2)+'\n');print('PASS_EXACT_ALL_ELL_UNIT_EIGHT_PLANES_ARE_EIGHT_ERROR_COORDINATES',time.monotonic()-st,flush=True)
