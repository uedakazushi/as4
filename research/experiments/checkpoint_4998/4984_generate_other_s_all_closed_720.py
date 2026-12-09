from pathlib import Path
import json
slug='scalar_quarter_two_point_balanced_nondeg_form_I_resonant_other_s_all_closed_AS_classification'
graph=json.load(open('work/4980_other_s_exception_graphs_verified.json'));covers=json.load(open('work/4982_other_s_exception_finite_covers_verified.json'));known=json.load(open('work/4983_other_s_remaining_known_graphs_verified.json'));assert covers['status']=='PASS_ALL_EIGHT_COVERS'
literals={'normalizing_linear_form':[1,2,3,5],'extra_graphs':graph['graphs'],'local_covers':covers['covers'],'known_graphs':known['known_factors']}
Path('research_inputs/'+slug+'_literals.json').write_text(json.dumps(literals,indent=2)+'\n')
# Port previously successful exploratory calculations into argument-only proof functions.
s1=Path('work/4981_other_s_exception_regular_coordinates.py').read_text();start=s1.index('model=construct_rational_model');end=s1.index("data={'status'")
s1=s1[start:end];s1=s1.replace('root,lits','root,uniform').replace("json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_resonant_other_s_projective_classification_literals.json'))",'projective').replace('weights=[1,2,3,5]','weights=literals[\'normalizing_linear_form\']').replace("graphs=json.load(open('work/4980_other_s_exception_graphs_verified.json'))['graphs'];", "graphs=literals['extra_graphs'];")
s1+='assert not fails\nreturn {\'fractions\':all_fracs,\'W\':wdata,\'points_flat_a_b\':pdata,\'failed_denominators\':fails}\n'
s2=Path('work/4982_other_s_exception_finite_covers.py').read_text();utility=s2[s2.index('def rat('):s2.index('def setup(')]
body=s2[s2.index('reports=[]'):s2.index(" Path('work/4982")];body=body.replace('for graph in graphs:',"for graph,expected in zip(graphs,literals['local_covers']):").replace('p,at,r,emb=setup(graph);',"p,at,r,emb=expected['prime'],expected['root'],expected['r_root'],expected['embeddings'];validate_embedding(graph,p,at,r,emb,typed);")
# Remove exploratory exception swallowing; all failed obligations must abort.
body=body.replace(' try:\n','').replace(" except Exception as exc:\n  traceback.print_exc();reports.append({'index':graph['index'],'status':'FAIL','exception':repr(exc)})\n",'')
lines=body.splitlines();body='\n'.join(line[1:]if line.startswith('  ')else line for line in lines)+'\n'
body=body.replace("reports.append({'index':graph['index']", "assert result['basis_trace']==generic['finite_filtration']['basis_trace']\n assert json.loads(json.dumps(result))==expected['filtration'] and norms==expected['full_unit_norm_values']\n assert cols==expected['degree3_columns'] and word==expected['top_word'] and pa.norm()==expected['outer_Pf_norm'] and det3.norm()==expected['outer_degree3_det_norm']\n reports.append({'index':graph['index']")
body+='return reports\n'
header='''"""Exact finite exception graphs, regular projective points and all-embedding unit covers."""
from pathlib import Path
import json,time,itertools,functools
import sympy as S
from flint import fmpq,fmpq_poly,nmod_poly,fmpq_mpoly
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction,NativeQuadraticFraction
from first_I_resonant_other_s_rational_model import construct_rational_model
from finite_split_fiber_product import Product
from exact_etale_matrix_inverse import division_free_inverse_rows
from apolar_finite_filtration_basis_trace import certify,NonUnitPivotError
'''
validate='''def validate_embedding(graph,p,at,r,emb,typed):
 assert S.isprime(p) and p%8==1
 g=fmpq_poly(list(map(fmpq,graph['factor'])))
 assert pol(graph['factor'],at,p)==0 and pol(list(map(str,g.derivative().coeffs())),at,p)!=0
 assert r==pol(graph['r_phi_coefficients'],at,p) and r*r%p==2
 c=(-192+256*r)*pow(23,-1,p)%p;b=(3819-2700*r)*pow(2116,-1,p)%p;aux=c*at*(at*at-b)%p;assert aux
 ys=list(map(int,S.sqrt_mod(aux,p,all_roots=True)));ims=list(map(int,S.sqrt_mod(-1,p,all_roots=True)))
 assert len(ys)==len(ims)==2 and emb==[[im,y]for im in ims for y in ys]
 assert all(typedpoly(rec['denom'],at,r,p)for rec in typed['fractions'])
'''
helper=header+utility+'\n'+validate+'\ndef regular_coordinates(root,uniform,projective,literals):\n st=time.monotonic()\n'+''.join(' '+line+'\n'for line in s1.splitlines())+'\ndef verify_local_covers(typed,literals,generic,reference):\n st=time.monotonic();graphs=literals[\'extra_graphs\']\n'+''.join(' '+line+'\n'for line in body.splitlines())
Path('code/first_I_resonant_other_s_all_closed.py').write_text(helper)
print('GENERATED',slug)
