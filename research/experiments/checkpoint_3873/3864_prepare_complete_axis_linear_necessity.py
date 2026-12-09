from pathlib import Path
import json,hashlib
slug='scalar_quarter_two_point_balanced_nondeg_form_I_x_axis_all_closed_three_linear_necessities';parent='scalar_quarter_two_point_balanced_nondeg_form_I_x_axis_three_linear_necessities';fam='scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family';D=json.loads(Path('research_inputs/'+fam+'.json').read_text());inp={'scope':'OriginalfirstIaxisallnonzero x/Punit/rank6 implies3L withoutchartorASassumptions. Criticalq=-27/4doubleboundaryexcludedbyQQunitidealafterexactVi=x^alphaUi descent. TogetherknownoriginASclassification, allclosedaxisAScandidatessatisfy3L. GeometricgenericaxisoriginalPunitcandidatev11nonzero. No count/exhaustion.','family_input':'research_inputs/'+fam+'.json','parent_linear_proof':'research/proofs/'+parent.upper()+'.tex','parent_linear_certificate':'certificates/'+parent+'_certificate.json','necessary_quadrics_input':'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json','necessary_quadrics_proof':'research/proofs/SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_FORM_I_FIFTEEN_NECESSARY_QUADRICS.tex','origin_AS_proof':D['binary_AS_proof'],'constructed_axis_proof':'research/proofs/SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_FORM_I_COMPLETE_CLOSED_AXIS_AS_SUBSET.tex','normalizer_proof':'research/proofs/SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_Q_ATLAS.tex','coordinate_weights_alpha':[0,1,1,2,0,2,2,0,1,1,2,0]}
for key in list(inp):
 if key not in['scope','coordinate_weights_alpha']:inp[key+'_sha256']=hashlib.sha256(Path(inp[key]).read_bytes()).hexdigest()
Path('research_inputs/'+slug+'.json').write_text(json.dumps(inp,indent=2)+'\n')
code='''from pathlib import Path
import json,hashlib,sys,time,itertools,functools,subprocess,os
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly
ROOT=Path(__file__).resolve().parents[1];SLUG=SLUG_PLACEHOLDER
ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
for key in ['family_input','parent_linear_proof','parent_linear_certificate','necessary_quadrics_input','necessary_quadrics_proof','origin_AS_proof','constructed_axis_proof','normalizer_proof']:assert hashlib.sha256((ROOT/inp[key]).read_bytes()).hexdigest()==inp[key+'_sha256']
st=time.monotonic();D=json.loads((ROOT/inp['family_input']).read_text());Qd=json.loads((ROOT/inp['necessary_quadrics_input']).read_text());ctx=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x',));g=ctx.gens();v=g[:12];x=g[-1];Z=ctx.constant(0);O=ctx.constant(1);pc=fmpq_mpoly_ctx.get(('x','y','t'));C=[[Z]*12 for _ in range(12)]
for row,(i,j)in zip(D['global_kernel_numerator'],itertools.combinations(range(12),2)):
 q=sum((fmpq_mpoly(co,pc).compose(x,Z,Z)*v[k]for k,co in enumerate(row)if co!='0'),Z);C[i][j]=q;C[j][i]=-q
@functools.lru_cache(None)
def pf(ix):
 if not ix:return O
 return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),Z)
sc=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'));quad=[fmpq_mpoly(q,sc).compose(*v,x,Z,Z)for q in Qd['known_six_quadrics']+[r['quadric']for r in Qd['records']]+[Qd['reflected_quadric']]];border=[pf(tuple(range(6))+(j,k))for j,k in itertools.combinations(range(6,12),2)];P=pf(tuple(range(6)));raw=quad+border
nc=fmpq_mpoly_ctx.get(tuple('u'+str(j)for j in range(12))+('q',));ug=nc.gens();u=ug[:12];q=ug[-1];zero=nc.constant(0);one=nc.constant(1);alpha=inp['coordinate_weights_alpha'];checkctx=fmpq_mpoly_ctx.get(tuple('u'+str(j)for j in range(12))+('xx',));cg=checkctx.gens();cu=cg[:12];cx=cg[-1];records=[]
def descend(poly):
 groups={}
 for m,c in poly.to_dict().items():
  e=int(m[12])+sum(alpha[j]*int(m[j])for j in range(12));res=e%3;key=tuple(int(m[j])for j in range(12))+(e//3,);groups.setdefault(res,{})[key]=c
 assert len(groups)<=1
 res=next(iter(groups),0);out=nc.from_dict(next(iter(groups.values()),{}));left=poly.compose(*[cx**a*cu[j]for j,a in enumerate(alpha)],cx);right=cx**res*out.compose(*cu,cx**3);assert left==right
 return out,res
F=[]
for i,p in enumerate(raw):
 ff,res=descend(p);F.append(ff);records.append({'source_index':i,'x_character':res,'q_polynomial_sha256':hashlib.sha256(str(ff).encode()).hexdigest()})
PP,pr=descend(P);assert pr==0
L=[]
for row,res in zip(D['linear_rows'],[0,1,2]):
 rawL=sum((fmpq_mpoly(co,pc).compose(x,Z,Z)*v[k]for k,co in enumerate(row)),Z);ll,character=descend(rawL);assert character==res;L.append(ll)
assert L[0]==u[0]-4*q*u[5]+6*u[7];assert L[1]==u[0]+fmpq(2,3)*u[2]+fmpq(4,3)*q*u[5]+fmpq(2,3)*u[7]-4*u[9];assert L[2]==-u[0]+u[10]-3*u[5]-2*u[7]+2*u[9]
work=ROOT/'work';work.mkdir(exist_ok=True);env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD';cas=[]
for kind in['critical_double_boundary','generic_v11_boundary']:
 if kind=='critical_double_boundary':
  nv=[zero if j in[4,11]else u[j]for j in range(12)];param=nc.constant(fmpq(-27,4));coefficient='0';names=[str(u[j])for j in range(12)if j not in[4,11]]
 else:
  nv=[4*q*u[5]-6*u[7],u[1],-8*q*u[5]+8*u[7]+6*u[9],u[3],u[4],u[5],u[6],u[7],u[8],u[9],(4*q+3)*u[5]-4*u[7]-2*u[9],zero];param=q;coefficient='(0,q)';names=['u5','u7','u9','u1','u3','u4','u6','u8']
 eq=[f.compose(*nv,param)for f in F];sat=PP.compose(*nv,param);lines=['ring r='+coefficient+',('+','.join(names)+',zp),dp;','short=0;','option(redSB);','ideal I='+','.join(str(f)for f in eq if f)+',zp*('+str(sat)+')-1;','ideal G=std(I);','if(size(G)!=1||G[1]!=1){print("ERROR_NOT_UNIT");quit;}','print("PASS_EXACT_QQ_UNIT_'+kind+'");','quit;'];sp=work/(SLUG+'_'+kind+'.sing');sp.write_text('\\n'.join(lines)+'\\n');run=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(sp)],env=env,text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=45);out=run.stdout;assert run.returncode==0 and'?'not in out and'error'not in out.lower()and('PASS_EXACT_QQ_UNIT_'+kind)in out,out;cas.append({'kind':kind,'coefficient_field':'QQ'if kind=='critical_double_boundary'else'QQ(q)','source_sha256':hashlib.sha256(sp.read_bytes()).hexdigest(),'output':out,'threeL_assumed_only_after_proved_necessity':kind=='generic_v11_boundary'});print('PASS_AXIS_UNIT_SYSTEM',kind,time.monotonic()-st,flush=True)
parent=json.loads((ROOT/inp['parent_linear_certificate']).read_text());assert parent['status']=='PASS_ALL_CLOSED_AXIS_THREE_LINEAR_NECESSITIES_WITHOUT_CHART_ASSUMPTION'
report={'status':'PASS_ALL_NONZERO_AXIS_ORIGINAL_THREE_LINEAR_NECESSITIES_AND_GENERIC_NORMALIZATION','scope':inp['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'coordinate_weights_alpha':alpha,'exact_weight_descent_records':records,'exact_P_character':pr,'closed_critical_unit_and_generic_normalization':cas,'all_nonzero_x_original_candidate_threeL_necessary':True,'origin_AS_case_uses_existing_complete_classification':True,'all_closed_axis_AS_candidate_threeL_necessary':True,'geometric_generic_axis_original_Punit_candidates_v11_nonzero':True,'candidate_count_or_exhaustion_claim':False,'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['Allrank-sixcandidatesatx=0arenotnewlyclassifiedhere; existingASoriginclassificationisused.','No count or exhaustion of the generic or allclosedoriginalaxis candidates.','Offaxisnecessity, independentaudit,novelty andfullAS4classificationremainopen.'],'seconds':time.monotonic()-st}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\\n');print(report['status'],report['seconds'],flush=True)
'''
Path('code/verify_'+slug+'.py').write_text(code.replace('SLUG_PLACEHOLDER',repr(slug)))
print(slug)
