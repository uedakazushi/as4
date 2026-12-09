import json,gzip
from pathlib import Path
slug='scalar_quarter_one_point_curvilinear5_embedding_excluded'
r=json.loads(Path('work/343_one_AG_curv5_full.json').read_text());r['name']='one_AG_curv5';r['pf']=json.loads(Path('work/343_one_AG_curv5_pf.json').read_text());r['exponents']=[int(x)for x in Path('work/345_AG_curv5_nil_exponents.txt').read_text().split()];r['witness']=[]
for line in Path('work/345_AG_curv5_nil_witness.txt').read_text().splitlines():
 j,k,p=line.split('|',2);r['witness'].append([int(j)-1,int(k)-1,p])
Path('research_inputs/'+slug+'_witness.json.gz').write_bytes(gzip.compress(json.dumps({'families':[r]},separators=(',',':')).encode(),mtime=0))
src=Path('code/verify_scalar_quarter_two_point_third_net_mixed_bcd_flag_excluded.py').read_text();head=src[:src.index('AA=t-v+x;KK=')].replace('scalar_quarter_two_point_third_net_mixed_bcd_flag_excluded',slug)
head=head.replace('"""Exclude the N3 finite two-point square-free flag <ab,a(c-d)> with every graph coefficient and boundary."""','"""Exclude the one-point length-five embedding (a,b,c,d)=(t²,1,t,t³)."""')
body=src[src.index('for rec,(tail,U,pars,n,kdet,mdet)in zip'):src.index('assert identity_count==60')]
body=body.replace("name='N3_sf_bcd_'+tail;", "name=tail;").replace('targets=[h*h for h in H]', "assert rec['exponents']==[2,2,4,2,2,3];targets=[h**e for h,e in zip(H,rec['exponents'])]")
models="models=[('one_AG_curv5',[c*c-a*b,a*c-b*d,a*a-c*d,a*d,d*d],[t],10,90000,75*(1+s.I)/64)];assert len(proof['families'])==1;identity_count=0;pf_counts={};hzero=[]\n"
tail='''assert identity_count==6 and not hzero
# Finite projective support b; the b=1 chart is the curvilinear length-five algebra.
U=models[0][1];gb=s.groebner([q.subs(b,1)for q in U],a,d,c);assert [p.as_expr()for p in gb.polys]==[a-c*c,-c**3+d,c**5]
inf=s.groebner([q.subs(b,0)for q in U],a,c,d);assert all(inf.reduce(x**4)[1]==0 for x in [a,c,d])
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i,c1,and symmetric projection U=<c²-ab,ac-bd,a²-cd,ad,d²>.','conclusion':'No AS regular algebra has this symmetric projection.','full_kernel_count':1,'kernel_dimension':10,'nonzero_pfaffian_count':pf_counts,'polynomial_identity_count':6,'nilpotence_exponents':[2,2,4,2,2,3],'limitations':['Only this specified projective embedding of the length-five curvilinear scheme is excluded.','Other one-support embeddings and lifts are not classified here.','Independent audit,novelty search and global classification remain incomplete.']}
(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\\n');print('PASS: curvilinear length-five embedding excluded')
'''
Path('code/verify_'+slug+'.py').write_text(head+models+body+tail)
