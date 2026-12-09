from pathlib import Path
import json
slug='scalar_quarter_one_point_mixed_axis_net_nonvanishing_square_flags_excluded';names=['B0','B1','B010','B011','B000','B001','E','E0','E001','E000','E_z0','E0_z0'];fams=[]
for name in names:
 r=json.load(open('work/361_D1_sq_'+name+'_full.json'));r['name']='D1_sq_'+name;fams.append(r)
Path('research_inputs/'+slug+'_witness.json').write_text(json.dumps(dict(families=fams),indent=2)+'\n')
src=Path('code/verify_scalar_quarter_one_point_double_axis_net_transverse_bd_excluded.py').read_text();head=src[:src.index('modeldata=[]')].replace('scalar_quarter_one_point_double_axis_net_transverse_bd_excluded',slug)
modelsrc='''def B(ell,v,w,z):return[a*a,a*ell,c*c+v*a*d,d*d+w*a*c,b*(c+d)+z*a*d]
modeldata=[]
for e in range(2):
 for tag,v,w in [('',1,t),('01',0,1),('00',0,0)]:modeldata.append(('D1_sq_B'+tag+str(e),B(b,v,w,e)))
z=s.Symbol('z');modeldata += [('D1_sq_E',B(b+c+d,1,t,z)),('D1_sq_E0',B(b+c+d,0,1,z)),('D1_sq_E001',B(b+c+d,0,0,1)),('D1_sq_E000',B(b+c+d,0,0,0)),('D1_sq_E_z0',B(b+c+d,1,t,0)),('D1_sq_E0_z0',B(b+c+d,0,1,0))]
'''
metas={r['name']:(len(r['N']),r['kernel_determinant'],r['constraint_determinant'])for r in fams};modelsrc+='metadata='+repr(metas)+'''\nmodels={name:(U,metadata[name][0],s.sympify(metadata[name][1]),s.sympify(metadata[name][2]))for name,U in modeldata}
assert len(proof['families'])==12
hzero=[];checked=[]
'''
body=src[src.index("for rec in proof['families']:"):src.index('assert len(hzero)==26')].replace('pars=[t,x];checked','pars=[t,z];checked');body+="assert len(hzero)==12 and set(checked)==set(models)\n"
trans=Path('work/cy0_361_transform.py').read_text();# all generic graph normalizations are harmless and give stronger coverage checks.
trans=trans[trans.index('a,b,c,d=Y;'):trans.index("print('D1_SQUARE_GRAPH")]
body=body.replace("z=s.symbols('z:'+str(n))","zz=s.symbols('z:'+str(n))").replace('N.T*s.Matrix(z)','N.T*s.Matrix(zz)')
body+=trans+'''
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i,c1,D1 plane net,square-containing flag whose other factor ell is nonzero at the plane support point.','normal_model_count':10,'full_kernel_count':12,'all_H_zero_count':12,'conclusion':'Both flag orbits ell=b,b+c+d,all graph coefficients and every boundary,are excluded.','limitations':['The square flags ell=c+kd and all square-free flags remain.','Independent audit,novelty and global classification remain incomplete.']}
(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\\n');print('PASS: both support-nonvanishing square flags of the mixed-axis net are excluded')
'''
Path('code/verify_'+slug+'.py').write_text(head+modelsrc+body)
