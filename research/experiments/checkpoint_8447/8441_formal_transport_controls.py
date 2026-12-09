from pathlib import Path
exec(Path('work/7876_unit_row_projection_independent_controls.py').read_text().split('alpha=')[0])
C={10:{0:k+7},20:{0:t+9},30:{},6000:{0:k*t+13}};mu={20:{0:k+t},30:{0:k*k+1},6000:{0:t-2}};inp='work/8441_control_input.bin.gz';ih=save(inp,matrix(C,3));mp='work/8441_control_mu.bin.gz';mh=save(mp,matrix(mu,2));r=subprocess.run(['work/8441_native',inp,mp,'work/8441_control',ih,mh,'10','f'*64],capture_output=True,text=True);assert r.returncode==0,(r.stdout,r.stderr);out,_,_=decode('work/8441_control_covector.bin.gz')
for key,col in mu.items():assert S.cancel(out[key].get(0,0)-C[key].get(0,0)+col[0]*(k+7))==0
for label,index,value in [('input',4,'0'*64),('mu',5,'0'*64),('target_role',6,'6000')]:
 args=['work/8441_native',inp,mp,'work/8441_bad_'+label,ih,mh,'10','f'*64];args[index]=value;r=subprocess.run(args,capture_output=True,text=True);assert r.returncode!=0
Path('work/8441_formal_transport_independent_certificate.json').write_text(json.dumps(dict(status='PASS_FORMAL_COEFFICIENT_R_LINEAR_TRANSPORT_INDEPENDENT_SYMPY_NONUNIT_PIVOT_AND_HASH_ROLE_REJECTIONS',no_unit_assumption_on_formal_pivot=True,actual_matrix_operation_applied=False),indent=2)+'\n');print('FORMAL_TRANSPORT_INDEPENDENT_CONTROLS_PASS')
