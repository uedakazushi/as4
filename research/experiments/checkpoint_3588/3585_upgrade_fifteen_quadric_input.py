from pathlib import Path
import json
old='scalar_quarter_two_point_balanced_nondeg_form_I_fourteen_necessary_quadrics';new='scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics';R=json.load(open('work/3583_reflected_fourteen_pool.json'));D=json.load(open('research_inputs/'+old+'.json'));D['scope']=D['scope'].replace('Fourteen','Fifteen');D['independent_count']=15;D['reflected_source_index']=6;D['reflected_quadric']=R['selected_quadrics'][-1];Path('research_inputs/'+new+'.json').write_text(json.dumps(D,indent=2)+'\n')
s=Path('code/verify_'+old+'.py').read_text().replace(old,new).replace('and rank14','and rank15').replace("assert fmpq_mat(rows).rank()==14","assert fmpq_mat(rows).rank()==15")
a=s.index('qmons=list(')
s=s[:a]+'''# One further globally necessary quadric is the reflection of node6.
Tv=[sum((fmpq_mpoly(c,ctx)*v[k]for k,c in enumerate(row)if c!='0'),zero)for row in J['reflection_T']]
ref=allq[inp['reflected_source_index']].compose(*Tv,y,x,t);assert str(ref)==inp['reflected_quadric'];assert ref.compose(*Tv,y,x,t)==allq[inp['reflected_source_index']];allq.append(ref);assert len(allq)==15
'''+s[a:]
s=s.replace("PASS_FOURTEEN_ORIGINAL_FIRST_FORM_NECESSARY_QUADRICS_ALL_QQ","PASS_FIFTEEN_ORIGINAL_FIRST_FORM_NECESSARY_QUADRICS_ALL_QQ_AND_REFLECTION").replace("'exact_QQ_independence_rank':14","'exact_QQ_independence_rank':15,'additional_global_reflection_quadric_terms':len(ref),'reflection_involution':True")
Path('code/verify_'+new+'.py').write_text(s)
for folder,suffix in [('code/verify_','.py'),('research_inputs/','.json'),('certificates/','_certificate.json')]:
 p=Path(folder+old+suffix)
 if p.exists():p.rename(Path('work')/('3585_preliminary_'+p.name))
