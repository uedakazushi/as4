from pathlib import Path
import json
slug='scalar_quarter_one_point_mixed_axis_net_transverse_cd_excluded';names=['A_global','B','B0','Bm1'];fams=[]
for name in names:
 r=json.load(open('work/369_D1_cd_'+name+'_full.json'));r['name']='D1_cd_'+name;fams.append(r)
Path('research_inputs/'+slug+'_witness.json').write_text(json.dumps({'families':fams},indent=2)+'\n')
src=Path('code/verify_scalar_quarter_one_point_double_axis_net_transverse_bd_excluded.py').read_text();head=src[:src.index('modeldata=[]')].replace('scalar_quarter_one_point_double_axis_net_transverse_bd_excluded',slug)
extra=Path('code/verify_scalar_quarter_one_point_mixed_axis_net_generic_square_flags_excluded.py').read_text();extra=extra[extra.index('from verify_scalar_large_commutators import INDEX,WORDS'):extra.index('def L(')];head+=extra
modelsrc='''p0,q0=s.symbols('p0 q0')
def V(t,u,v,w,x,y):return[a*c,a*d,c*c+t*a*a+u*a*b,d*d+v*a*a+w*a*b,b*(c+d)+x*a*a+y*a*b]
modeldata=[('D1_cd_A_global',V(1,p0,1,p0+1,q0,0)),('D1_cd_B',V(0,p0,0,p0+1,1,0)),('D1_cd_B0',V(0,0,0,1,1,0)),('D1_cd_Bm1',V(0,-1,0,0,1,0))]
'''
meta={r['name']:(len(r['N']),r['kernel_determinant'],r['real_constraint_determinant'])for r in fams};modelsrc+='metadata='+repr(meta)+'''\nmodels={name:(U,metadata[name][0],s.sympify(metadata[name][1]),s.sympify(metadata[name][2]))for name,U in modeldata}
assert len(proof['families'])==4
hzero=[];checked=[]
'''
body=src[src.index("for rec in proof['families']:"):src.index('assert len(hzero)==26')].replace('pars=[t,x];checked','pars=[p0,q0];checked').replace('minor(M,rec,pars,mdet,n)','constraint_minor(M,rec,pars,mdet,n)');body+="assert len(hzero)==4 and set(checked)==set(models)\n"
trans=Path('work/cy0_369_transform.py').read_text();trans=trans[trans.index('a,b,c,d=Y;'):];geom=Path('work/cy0_369_cd_geometry.py').read_text();geom=geom[geom.index('a,b,c,d=Y;'):];body+=trans+geom+'''
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i,c1,finite one-point support,D1 plane net,U cap aV=<ac,ad>.','normal_model_count':9,'new_full_kernel_charts':4,'all_H_zero_count':4,'conclusion':'All graph coefficients and every boundary of the square-free cd flag are excluded.','geometric_reductions':['C,E tocurvilinear C net','D,F(nonzero),G1,H tofat F net','F(0)=G0 toplane pencil'],'limitations':['The other square-free D1 flags remain.','Independent audit,novelty and global classification remain incomplete.']}
(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\\n');print('PASS: the square-free transverse cd flag of the mixed-axis net is excluded')
'''
Path('code/verify_'+slug+'.py').write_text(head+modelsrc+body)
