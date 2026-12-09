from pathlib import Path
import gzip,json,hashlib
oldslug='scalar_quarter_two_point_balanced_nondeg_form_II_y_original_necessities';slug='scalar_quarter_two_point_balanced_nondeg_form_II_y_v11_nonzero_complete'
data=json.loads(gzip.decompress(Path('research_inputs/'+oldslug+'.json.gz').read_bytes()));full=json.loads(gzip.decompress(Path('work/2690_y_line_all_original_QQ_necessities.json.gz').read_bytes()));assert full['status']=='PASS_FORTY_SIX_ORIGINAL_ALL_PARAMETER_QQ_NECESSITY_IDENTITIES';assert len(full['witnesses'])==46
q=json.loads(gzip.decompress(Path('work/2618_y_line_global_quadrics_discovery.json.gz').read_bytes()))['records'][0]['proposals'];lift=json.loads(Path('work/2692_normalized_chart_target_lifts.json').read_text());assert lift['source_count']==64
family='research_inputs/scalar_quarter_two_point_balanced_nondeg_form_II_y_generic_extra_AS_family.json';data.update({'source_descriptors':full['source_descriptors'],'identities':full['witnesses'],'quadrics':[x['terms']for x in q],'normalized_chart_source_count':64,'normalized_chart_target_terms':lift['terms'],'normalized_chart_targets':['v2-1','v7+v9','2*v4-v8+2*z','v5-z*v9-3','z*v5+4*z*v6+v10','z*v10-z**2-v9','z*v3-v5-v6+1','v1-v10+5*z','v9**2+4*z','2*z**2*v8-z**3+2*z*v9+1','14*v8**2+18*v8*v10+5*v10**2+7*v0+34*v3-2*v9'],'family_input':family,'family_input_sha256':hashlib.sha256(Path(family).read_bytes()).hexdigest(),'scope':'Complete original P-unit rank6 candidate coverage for Q=b²+bc+z ac, z!=0, original compact u11!=0. Every candidate normalizes to the proved B_r with r²=-4z and r(r³-8)(3r³+8)!=0. The u11=0 chart and ambient/global classification are separate.'})
Path('research_inputs/'+slug+'.json.gz').write_bytes(gzip.compress(json.dumps(data,separators=(',',':')).encode(),9,mtime=0))
t=Path('code/verify_'+oldslug+'.py').read_text().replace(oldslug,slug)
t=t.replace('assert len(literal[\'identities\']) == 2',"assert len(literal['identities'])==46")
t=t.replace('targets=[g[11]*(g[2]-g[11]),g[-1]*g[11]*(g[7]+g[9])]',"targets=[ctx.from_dict({tuple(mon):fmpq(co)for mon,co in terms})for terms in literal['quadrics']];assert len(targets)==46")
a=t.index('report={')
new='''# Exact original-source lifts of all defining normal-form equations after u11=1.
from flint import fmpq_mpoly_ctx
extctx=fmpq_mpoly_ctx.get(tuple(map(str,variables))+('h',),ordering='lex');eh=extctx.gens()[-1]
def embed(p):return extctx.from_dict({tuple(mon)+(0,):co for mon,co in p.to_dict().items()})
chart_sources=[embed(q.subs({'v11':1}))for q in targets]+[embed(native['pfaffian'](tuple(range(6))+pair).subs({'v11':1}))for pair in itertools.combinations(range(6,12),2)]+[eh*embed(g[-1]*P.subs({'v11':1}))-1,extctx.constant(0),extctx.constant(0)]
assert len(chart_sources)==literal['normalized_chart_source_count']==64
h=s.Symbol('h');ev=variables+(h,);localext={str(x):x for x in ev}
def extpoly(expr):
 p=s.Poly(s.sympify(expr.replace('^','**'),locals=localext),*ev,domain=s.QQ)
 return extctx.from_dict({mon:fmpq(str(co))for mon,co in p.terms()})
normal=[s.sympify(co,locals=localvars)for co in literal['normalized_chart_targets']];assert len(normal)==11
answers=[extctx.constant(0)for unused in normal];seen=set()
for j,i,co in literal['normalized_chart_target_terms']:
 assert 0<=j<11 and 0<=i<64 and (j,i)not in seen;seen.add((j,i));answers[j]+=extpoly(co)*chart_sources[i]
assert all(answer==extpoly(str(target))for answer,target in zip(answers,normal))
print('PASS_ELEVEN_ORIGINAL_NORMAL_FORM_TARGET_LIFTS',len(seen),flush=True)

# Triangular recovery has only rational constants and powers of the declared unit z.
vsyms=variables[:12];parameter=s.Symbol('r',real=True);solved={vsyms[11]:s.Integer(1),vsyms[9]:parameter}
order=[(0,2,1),(1,7,1),(9,8,2*z*z),(2,4,2),(5,10,z),(7,1,1),(3,5,1),(4,6,4*z),(6,3,z),(10,0,7)]
for target_index,j,expected_pivot in order:
 expression=s.cancel(normal[target_index].subs(solved));pol=s.Poly(expression,vsyms[j]);assert pol.degree()==1 and s.cancel(pol.nth(1)-expected_pivot)==0
 value=s.cancel(-pol.nth(0)/pol.nth(1));assert value.free_symbols<={z,parameter};solved[vsyms[j]]=value
assert s.cancel(normal[8].subs(solved)-(parameter**2+4*z))==0
zz=-parameter**2/4;vf=s.Matrix([s.cancel(solved[v].subs(z,zz))for v in vsyms])
family_path=ROOT/literal['family_input'];assert hashlib.sha256(family_path.read_bytes()).hexdigest()==literal['family_input_sha256'];family=json.loads(family_path.read_text());uu=s.Matrix([s.sympify(co,locals={'r':parameter})for co in family['u']])
assert (T.subs(z,zz)*vf-uu).applyfunc(s.cancel)==s.zeros(12,1)
# Evaluate the original P, without replacing it by the conjectured formula.
rf=s.QQ.frac_field(parameter);values=[rf.from_sympy(co)for co in vf]+[rf.from_sympy(zz)];actual=rf.zero
for mon,co in P.to_dict().items():
 term=rf.from_sympy(s.Rational(str(co)))
 for value,power in zip(values,mon):term*=value**power
 actual+=term
assert actual==rf.from_sympy(-(parameter**3-8)**4*(3*parameter**3+8)/(32*parameter**9))
print('PASS_COMPLETE_V11_NONZERO_ORIGINAL_CANDIDATE_RECOVERY',flush=True)

report={
 'status':'PASS_COMPLETE_V11_NONZERO_ORIGINAL_CANDIDATE_CHART',
 'scope':literal['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),
 'uniform_full_constraint_rank':54,'uniform_kernel_dimension':12,'polynomial_change_determinant':'1',
 'original_compact_u11_equals_new_v11':True,'exact_original_P_times_quadrics':46,'nonzero_original_Pf_witness_terms':counts,
 'exact_normalized_chart_target_identities':11,'nonzero_chart_lift_terms':len(seen),
 'triangular_pivots':[str(item[2])for item in order],'parameter_relation':'r²+4z=0',
 'original_P_on_unique_recovered_normal_form':'-(r³-8)^4*(3r³+8)/(32r9)',
 'sufficiency':'Recovered normal form equals all twelve original compact coordinates of B_r; the independently proved all-closed AS4 theorem covers exactly its P-unit open.',
 'complete_AS_chart_isomorphisms':'rprime³=r³; Aut_gr=Gm, inherited from the all-closed B_r theorem.',
 'CAS_required_for_replay':False,'finite_field_required_for_replay':False,
 'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched',
 'limitations':['The original u11=0 chart, other corrections and global classification are not included.'],
 'elapsed_seconds':time.monotonic()-start,
}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\\n')
print('PASS_COMPLETE_V11_NONZERO_CHART',time.monotonic()-start,flush=True)
'''
t=t[:a]+new;t=t.replace('"""Original all-parameter y-line necessities and boundary; exact QQ replay only."""','"""Complete nonzero-u11 original candidate chart, by exact polynomial identities."""');Path('code/verify_'+slug+'.py').write_text(t)
