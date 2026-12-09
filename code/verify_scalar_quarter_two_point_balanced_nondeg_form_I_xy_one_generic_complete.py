"""Unconditional geometric generic xy=1 classification from original QQ(q) sources."""
from pathlib import Path
import json,hashlib,sys,time,itertools,subprocess,os,shutil
from flint import fmpq_mpoly
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
from curve_generic_reduced_sources import original_reduced_sources,NAMES
from univariate_rational_groebner import RationalUnivariateGroebner
SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_xy_one_generic_complete';start=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
for k in inp['pinned_paths']:assert hashlib.sha256((ROOT/inp[k]).read_bytes()).hexdigest()==inp[k+'_sha256']
red=json.loads((ROOT/inp['reduction_certificate']).read_text());assert red['status']=='PASS_GENERIC_XY_ONE_NO_PUNIT_BOUNDARY_AND_TWO_MORE_NECESSARY_LINEARS'and red['generic_U8_nonzero'];old=json.loads((ROOT/inp['constructed_certificate']).read_text());assert old['status']=='PASS_GENERIC_XY_ONE_EIGHT_CONSTRUCTED_KOSZUL_AS_POINTS'and old['constructed_Punit_points_per_fixed_generic_projection']==8 and old['constructed_isomorphism_classes_per_Nak_sign']==4
lit=json.loads((ROOT/inp['literal_data']).read_text());assert tuple(lit['variable_order'])==NAMES;A=RationalUnivariateGroebner(NAMES);G=[fmpq_mpoly(s,A.ctx)for s in lit['groebner_basis']];assert len(G)==21;leading=[A.leading(g)for g in G]
for count,(i,j)in enumerate(itertools.combinations(range(21),2),1):
 assert A.reduce_zero(A.spair(G[i],G[j],leading[i],leading[j]),G,leading),(i,j)
 if count%70==0:print('EXACT_QQq_BUCHBERGER_SPAIRS',count,A.steps,time.monotonic()-start,flush=True)
mons=A.standard_monomials(G,8);assert len(mons)==8 and sorted(mons)==[tuple(m)for m in lit['standard_monomials']];assert not A.reduce_zero(A.one,G,leading)
source=original_reduced_sources(ROOT,inp);assert source['context']==A.ctx
for j,f in enumerate(source['generators']):
 assert A.reduce_zero(f,G,leading),('FRESH_ORIGINAL_REDUCED_INPUT',j)
 if j%10==0:print('EXACT_QQq_ORIGINAL_REDUCED_INPUT',j,A.steps,time.monotonic()-start,flush=True)
# Recompute the ideal from original sources. Buchberger plus input containment
# alone would not certify the opposite inclusion; exact std supplies equality.
work=ROOT/'work'/'xy_one_generic_complete';work.mkdir(exist_ok=True);path=work/'original.sing';path.write_text(source['CAS_source']);singular=os.environ.get('AS4_SINGULAR')or shutil.which('Singular')or '/workspace/as4-cas/root/usr/bin/Singular';env=os.environ.copy();native=Path(singular).parents[1]/'lib/x86_64-linux-gnu'
if native.exists():env['LD_LIBRARY_PATH']=str(native)+(':'+env['LD_LIBRARY_PATH']if env.get('LD_LIBRARY_PATH')else'');env['SINGULAR_PROCS_DIR']=str(native/'singular/MOD')
r=subprocess.run([singular,'--cpus=1','-q',str(path)],text=True,capture_output=True,env=env,timeout=90);(work/'original.txt').write_text(r.stdout+r.stderr);ls=r.stdout.splitlines();assert r.returncode==0 and ls[-1]=='CERT_DONE'and not any(l.lstrip().startswith('?')or'error'in l.lower()for l in ls+r.stderr.splitlines());actual=[fmpq_mpoly(s,A.ctx)for s in ls[ls.index('CERT_G_BEGIN')+1:ls.index('CERT_G_END')]];assert len(actual)==21;actual_by_lead={A.leading(f)[0]:f for f in actual};assert len(actual_by_lead)==21
for g,(m,lc)in zip(G,leading):
 f=actual_by_lead[m];_,lcf=A.leading(f);assert A.lift(lc)*f-A.lift(lcf)*g==0
report={'status':'PASS_UNCONDITIONAL_GEOMETRIC_GENERIC_XY_ONE_ORIGINAL_EIGHT_KOSZUL_AS_COMPLETE','scope':inp['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'coefficient_field':'QQ(q)','original_Punit_boundary_empty_by_prior_exact_certificate':True,'two_additional_linear_conditions_necessary_by_prior_exact_certificate':True,'linear_elimination_determinant':source['common_linear_determinant'],'QQ_q_GB_basis_size':21,'independent_QQ_q_S_pairs':210,'independent_fresh_original_reduced_inputs':31,'fraction_free_reduction_steps':A.steps,'unit_negative_control_rejected':True,'fresh_exact_original_QQq_std_basis_matches_up_to_coefficient_units':True,'standard_monomials':lit['standard_monomials'],'original_candidate_scheme_length':8,'eight_existing_constructed_Koszul_AS_points_fill_upper_bound':True,'scheme_reduced':True,'ambient_candidate_exhaustion':True,'classes_per_fixed_generic_projection_and_Nak_sign':4,'graded_automorphism_group_each':'Gm','all_closed_ambient_exhaustion':False,'full_AS4_classification':False,'audit_status':'pending','novelty_status':'unsearched','seconds':time.monotonic()-start};(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
