from pathlib import Path
import json
slug='scalar_quarter_one_point_double_axis_net_transverse_bd_excluded';fams=[]
for f in sorted(Path('work').glob('357v2_*_full.json')):
 r=json.loads(f.read_text());r['name']=f.name[len('357v2_'):-10];fams.append(r)
assert len(fams)==26
Path('research_inputs/'+slug+'_witness.json').write_text(json.dumps(dict(families=fams),indent=2)+'\n')
src=Path('code/verify_scalar_quarter_one_point_curvilinear_net_transverse_bc_excluded.py').read_text();head=src[:src.index('def BC(')].replace('scalar_quarter_one_point_curvilinear_net_transverse_bc_excluded',slug)
# Determinants follow the saved polynomial-unit elimination order; no coefficient is inverted.
ordered=Path('work/rect_minor.py').read_text();ordered=ordered[ordered.index('def ordered_det('):ordered.index(" print('ORDERED_REMAINDER'")]+''' if n<=4:
  from itertools import permutations
  val=dom.zero
  for perm in permutations(range(n)):
   term=dom.one
   for i,j in enumerate(perm):term*=mat[i][j]
   val+=(-1)**sum(perm[i]>perm[j]for i in range(n)for j in range(i+1,n))*term
 else:val=DomainMatrix(mat,(n,n),dom).det()
 return dom.to_sympy(fac*val)
'''
head=head.replace('value=detpoly(M[rows,cols],pars)','value=ordered_det(M[rows,cols],pars)')+ordered
ss=Path('work/cy0_357v2_bd_models.py').read_text();defs=ss[ss.index('models=[]'):ss.index('for name,U,pars,sample in models:')];ss=Path('work/cy0_357v2_boundary.py').read_text();defs+=ss[ss.index("add('",ss.index('def add')):ss.index('for name,U,pars,sample in models:')];defs=defs.replace('models=[]','modeldata=[]').replace('models.append','modeldata.append')
metas={r['name']:(len(r['N']),r['kernel_determinant'],r['constraint_determinant'])for r in fams}
modelsrc=defs+'\nmetadata='+repr(metas)+'''\nmodels={name:(U,metadata[name][0],s.sympify(metadata[name][1]),s.sympify(metadata[name][2]))for name,U,pars,sample in modeldata}
assert len(proof['families'])==26
hzero=[];checked=[]
'''
body=src[src.index("for rec in proof['families']:"):src.index(" pfrec=rec['pf'];",src.index("for rec in proof['families']:"))].replace('pars=[t];checked','pars=[t,x];checked');body=body.replace(" if 'pf'not in rec:assert HH==[0]*6;hzero.append(name);print('ALL_H_ZERO_PASS',name,flush=True);continue"," assert HH==[0]*6;hzero.append(name);print('ALL_H_ZERO_PASS',name,flush=True)");body+="assert len(hzero)==26 and set(checked)==set(models)\n"
tail=Path('work/cy0_357v2_transform.py').read_text();tail=tail[tail.index('a,b,c,d=Y;'):];tail+='''
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i,c1,finite one-point support,D0=<c²,d²,bc>,U cap aV=<ab,ad>.','normal_model_count':19,'full_kernel_count':26,'all_H_zero_count':26,'conclusion':'Every graph coefficient and every admissible boundary is excluded.','normalization_caution':'The rejected b->b+Xc does not preserve this flag and is not used.','limitations':['Independent audit,novelty and global classification remain incomplete.']}
(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\\n');print('PASS: the transverse bd flag of the one-point double-axis net is excluded')
'''
Path('code/verify_'+slug+'.py').write_text(head+modelsrc+body+tail)
