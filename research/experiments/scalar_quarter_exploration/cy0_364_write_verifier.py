from pathlib import Path
import json
slug='scalar_quarter_one_point_mixed_axis_net_axis_square_flags_excluded';names=['C0','C1','C010','C011','C000','C001','C0t0','C0t1','C1t0','C1t1'];fams=[]
for name in names:
 r=json.load(open('work/361_D1_sq_'+name+'_full.json'));r['name']='D1_sq_'+name;f=Path('work/361_D1_sq_'+name+'_pf.json')
 if f.exists():r['pf']=json.loads(f.read_text())
 fams.append(r)
ident=json.load(open('work/364_identities.json'))+json.load(open('work/364_boundary_identities.json'));Path('research_inputs/'+slug+'_witness.json').write_text(json.dumps(dict(families=fams,identities=ident),indent=2)+'\n')
src=Path('code/verify_scalar_quarter_one_point_double_axis_net_transverse_bd_excluded.py').read_text();head=src[:src.index('modeldata=[]')].replace('scalar_quarter_one_point_double_axis_net_transverse_bd_excluded',slug)
modelsrc='''def C(u,v,w):return[a*a,a*c,c*c+u*a*b+v*a*d,d*d+w*a*b,b*(c+d)]
modeldata=[('D1_sq_C0',C(1,0,t)),('D1_sq_C1',C(1,1,t)),('D1_sq_C010',C(0,0,1)),('D1_sq_C011',C(0,1,1)),('D1_sq_C000',C(0,0,0)),('D1_sq_C001',C(0,1,0))]
for e in range(2):
 for w in range(2):modeldata.append(('D1_sq_C'+str(e)+'t'+str(w),C(1,e,w)))
'''
metas={r['name']:(len(r['N']),r['kernel_determinant'],r['constraint_determinant'])for r in fams};modelsrc+='metadata='+repr(metas)+'''\nmodels={name:(U,metadata[name][0],s.sympify(metadata[name][1]),s.sympify(metadata[name][2]))for name,U in modeldata}
assert len(proof['families'])==10
identity_count=0;pf_counts={};hzero=[];checked=[]
'''
basesrc=Path('code/verify_scalar_quarter_one_point_curvilinear_net_transverse_bc_excluded.py').read_text();body=basesrc[basesrc.index("for rec in proof['families']:"):basesrc.index('t,u,v,w,x,y,X,Z,A,C,D=s.symbols',basesrc.index("for rec in proof['families']:"))];a=body.index('assert identity_count==29');body=body[:a]+"assert identity_count==12 and len(hzero)==6 and set(checked)==set(models)\n"
trans=Path('work/cy0_361_transform.py').read_text();trans=trans[trans.index('a,b,c,d=Y;'):trans.index("print('D1_SQUARE_GRAPH")];body+=trans+'''
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i,c1,D1 plane net,square flag ell=c or ell=d.','normal_model_count':6,'full_kernel_count':10,'all_H_zero_count':6,'membership_identity_count':12,'conclusion':'Both square-axis flags,all graph coefficients and every boundary,are excluded.','limitations':['Other ell=c+kd square flags and square-free flags remain.','Independent audit,novelty and global classification remain incomplete.']}
(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\\n');print('PASS: both square-axis flags of the mixed-axis net are excluded')
'''
Path('code/verify_'+slug+'.py').write_text(head+modelsrc+body)
