from pathlib import Path
import json
slug='scalar_quarter_one_point_mixed_axis_net_balanced_squarefree_flag_excluded';names=['A','AZ','AF','B','B0','C','D'];fams=[]
for name in names:
 r=json.load(open('work/370_D1_mix_'+name+'_full.json'));r['name']='D1_mix_'+name;fams.append(r)
Path('research_inputs/'+slug+'_witness.json').write_text(json.dumps({'families':fams},indent=2)+'\n')
src=Path('code/verify_scalar_quarter_one_point_double_axis_net_transverse_bd_excluded.py').read_text();head=src[:src.index('modeldata=[]')].replace('scalar_quarter_one_point_double_axis_net_transverse_bd_excluded',slug);ex=Path('code/verify_scalar_quarter_one_point_mixed_axis_net_generic_square_flags_excluded.py').read_text();head+=ex[ex.index('from verify_scalar_large_commutators import INDEX,WORDS'):ex.index('def L(')]
modelsrc='''p0,q0,r0=s.symbols('p0 q0 r0')
def V(t,v,w,x,y):return[a*(c-d),a*(b+c+d),c*c+t*a*a,d*d+v*a*a+w*a*c,b*(c+d)+x*a*a+y*a*c]
modeldata=[('D1_mix_A',V(p0,q0,1,r0,0)),('D1_mix_AZ',V(p0,q0,1,-4*p0,0)),('D1_mix_AF',V(p0,q0,1,4*(p0-q0)**2,0)),('D1_mix_B',V(p0,p0+1,0,-4*p0,q0)),('D1_mix_B0',V(p0,p0+1,0,-4*p0,0)),('D1_mix_C',V(p0,p0,0,q0,1)),('D1_mix_D',V(p0,p0,0,1-4*p0,0))]
'''
meta={r['name']:(len(r['N']),r['kernel_determinant'],r['real_constraint_determinant'])for r in fams};modelsrc+='metadata='+repr(meta)+'''\nmodels={name:(U,metadata[name][0],s.sympify(metadata[name][1]),s.sympify(metadata[name][2]))for name,U in modeldata}
assert len(proof['families'])==7
hzero=[];checked=[]
'''
body=src[src.index("for rec in proof['families']:"):src.index('assert len(hzero)==26')].replace('pars=[t,x];checked','pars=[p0,q0,r0];checked').replace('minor(M,rec,pars,mdet,n)','constraint_minor(M,rec,pars,mdet,n)');body+="assert len(hzero)==7 and set(checked)==set(models)\n"
trans=Path('work/cy0_370_transform.py').read_text();trans=trans[trans.index('a,b,c,d=Y;'):];ref=Path('work/cy0_370_AF_cover.py').read_text();ref=ref[ref.index('p0,q0,r0='):];body+=trans+ref+'''
J=(p0-q0)**2+p0;Z0=4*p0+r0;F0=4*(p0-q0)**2-r0;assert s.expand(Z0+F0-4*J)==0
assert s.expand((4*(p0-q0)-1)+(4*(-(p0-q0)-s.Rational(1,2))-1))==-4
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i,c1,finite one-point support,D1 plane net,U cap aV=<a(c-d),a(b+c+d)>.','normal_model_count':4,'new_full_kernel_charts':7,'all_H_zero_count':7,'conclusion':'Every graph coefficient and every admissible boundary of this mixed square-free flag are excluded.','boundary_cover':'A zero factors sum to4J;the AZ/AF intersection is geometrically inadmissible;AF reflected minors have coprime linear factors.','limitations':['The remaining direction family W=<b,c+kd> is unresolved.','Independent audit,novelty and global classification remain incomplete.']}
(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\\n');print('PASS: the balanced square-free flag of the mixed-axis net is excluded')
'''
Path('code/verify_'+slug+'.py').write_text(head+modelsrc+body)
