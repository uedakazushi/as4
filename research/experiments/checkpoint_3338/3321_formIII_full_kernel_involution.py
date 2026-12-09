from pathlib import Path
prefix=Path('work/3299_formIII_involution_candidates.py').read_text().split('normals=[]')[0]
exec(compile(prefix,'original_formIII_full_involution_action','exec'))
cols=[];full=[]
for k in range(12):
 ck=s.zeros(12)
 for co,(i,j)in zip(N[:,k],PAIRS):ck[i,j]=co;ck[j,i]=-co
 cp=(M*ck*M.T).applyfunc(s.cancel);co=[cp[i,j]for i,j in PAIRS];full.append(co);cols.append(s.Matrix([co[j]for j in d['compact_free_rows']]))
TR=s.Matrix.hstack(*cols);assert(s.Matrix.hstack(*[s.Matrix(c)for c in full])-N*TR).applyfunc(s.cancel)==s.zeros(66,12);T=(TR/ell**2).applyfunc(s.cancel);assert(T*T-s.eye(12)).applyfunc(s.cancel)==s.zeros(12);H=s.eye(12)
for i in range(10):H[i,10]=-v0[i];H[i,11]=-s.cancel((v1[i]-v0[i])/(-ell))
D=(H*T*H.inv()).applyfunc(s.cancel);assert D[:10,10:]==s.zeros(10,2);results=[]
for i in range(10):
 nonzero=[{'coordinate':j,'coefficient':str(s.factor(D[i,j]))}for j in range(12)if D[i,j]!=0];sign=1 if len(nonzero)==1 and nonzero[0]['coordinate']==i and s.cancel(D[i,i]-1)==0 else -1 if len(nonzero)==1 and nonzero[0]['coordinate']==i and s.cancel(D[i,i]+1)==0 else None;results.append({'Psi_index':i,'eigen_sign':sign,'action_in_delta_s_t':nonzero})
plus=(s.eye(12)+T)/2;minus=(s.eye(12)-T)/2;pr=list(plus.subs(ell,2).T.rref()[1]);mr=list(minus.subs(ell,2).T.rref()[1]);E=plus.extract(pr,range(12)).col_join(minus.extract(mr,range(12)));det=s.factor(E.det());assert det!=0;assert(E*T-s.diag(*([1]*len(pr)+[-1]*len(mr)))*E).applyfunc(s.cancel)==s.zeros(12)
report={'status':'EXACT_QQ_FULL_FORMIII_KERNEL_INVOLUTION_PARITY_DISCOVERY','kernel_action_full792_verified':True,'T_raw':[[str(s.factor(c))for c in row]for row in TR.tolist()],'T_normalized':[[str(s.factor(c))for c in row]for row in T.tolist()],'delta_coordinate_action':[[str(s.factor(c))for c in row]for row in D.tolist()],'Psi_actions':results,'eigen_dimensions':{'plus':len(pr),'minus':len(mr)},'eigen_coordinate_rows_plus':pr,'eigen_coordinate_rows_minus':mr,'eigen_coordinate_matrix':[[str(s.factor(c))for c in row]for row in E.tolist()],'eigen_coordinate_determinant':str(det),'all_candidates_eigen_or_fixed_assumed':False,'seconds':time.monotonic()-start};Path('work/3321_formIII_full_kernel_involution.json').write_text(json.dumps(report,indent=2)+'\n');print('FULL_KERNEL_INVOLUTION_PARITY','dims',len(pr),len(mr),'det',det,'Psi_actions',results,time.monotonic()-start,flush=True)
