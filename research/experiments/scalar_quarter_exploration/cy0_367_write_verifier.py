from pathlib import Path
import json
slug='scalar_quarter_one_point_mixed_axis_net_sum_square_flag_excluded';names=['Kuz','Kwy','Kwz','Kw','Kyz','Ky','K0'];fams=[]
for name in names:
 r=json.load(open('work/361_D1_sq_'+name+'_full.json'));r['name']='D1_sq_'+name;fams.append(r)
Path('research_inputs/'+slug+'_witness.json').write_text(json.dumps({'families':fams},indent=2)+'\n')
src=Path('code/verify_scalar_quarter_one_point_double_axis_net_transverse_bd_excluded.py').read_text();head=src[:src.index('modeldata=[]')].replace('scalar_quarter_one_point_double_axis_net_transverse_bd_excluded',slug)
modelsrc='''plane_z=s.Symbol('z')
def KK(u,w,y,z):return[a*a,a*(c+d),c*c+u*a*b,d*d+w*a*b,b*(c+d)+y*a*b+z*a*d]
modeldata=[('D1_sq_Kuz',KK(1,t,0,1)),('D1_sq_Kwy',KK(0,1,1,plane_z)),('D1_sq_Kwz',KK(0,1,0,1)),('D1_sq_Kw',KK(0,1,0,0)),('D1_sq_Kyz',KK(0,0,1,1)),('D1_sq_Ky',KK(0,0,1,0)),('D1_sq_K0',KK(0,0,0,0))]
'''
meta={r['name']:(len(r['N']),r['kernel_determinant'],r['constraint_determinant'])for r in fams};modelsrc+='metadata='+repr(meta)+'''\nmodels={name:(U,metadata[name][0],s.sympify(metadata[name][1]),s.sympify(metadata[name][2]))for name,U in modeldata}
assert len(proof['families'])==7
hzero=[];checked=[]
'''
body=src[src.index("for rec in proof['families']:"):src.index('assert len(hzero)==26')].replace('pars=[t,x];checked','pars=[t,plane_z];checked');body+="assert len(hzero)==7 and set(checked)==set(models)\n"
geom=Path('work/cy0_367_K_geometry.py').read_text();geom=geom[geom.index('a,b,c,d=Y;'):].replace('def K(', 'def graph(').replace(' K(', ' graph(').replace(',K(', ',graph(').replace('space(K(', 'space(graph(').replace('for f in K(', 'for f in graph(')
body+=geom+'''
previous=json.loads((ROOT/'certificates/scalar_quarter_real_cyclic_constraints_certificate.json').read_text());assert previous['status']=='PASS'
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i,c1,D1 plane net,square flag U cap aV=<a²,a(c+d)>.','normal_model_count':10,'new_full_kernel_charts':7,'all_H_zero_count':7,'conclusion':'Every graph coefficient and every parameter boundary of the sum-direction square flag are excluded.','geometric_reductions':['Ku:t!=1 toD0,t=1 toplane pencil','Kuz:t=1 toC','Kz toF'],'dependencies':['scalar_quarter_real_cyclic_constraints','scalar_quarter_one_point_double_axis_net_complete','scalar_quarter_one_point_plane_pencil_excluded','scalar_quarter_one_point_curvilinear_net_complete','scalar_quarter_one_point_fat_net_complete'],'limitations':['Square-free D1 flags remain.','Independent audit,novelty and global classification remain incomplete.']}
(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\\n');print('PASS: the sum-direction square flag of the mixed-axis net is excluded')
'''
Path('code/verify_'+slug+'.py').write_text(head+modelsrc+body)
