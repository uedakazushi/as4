"""Finite geometry and all complete cyclic kernels for the31length-three projections."""
import json
from pathlib import Path
from itertools import product
import sympy as s
from scalar_quarter_finite_three_model import build_model
from verify_cy_three_commutators_reduction import Y
ROOT=Path(__file__).resolve().parents[1];a,b,c,d=Y
records=[]
for filename in('scalar_quarter_finite_three_complement_kernels.json','scalar_quarter_finite_three_containing_kernels.json'):records+=json.loads((ROOT/'research_inputs'/filename).read_text())
assert len(records)==31 and len({r['name']for r in records})==31

def affine(qs,index):
    variables=tuple(x for j,x in enumerate(Y)if j!=index);G=s.groebner([s.expand(q.subs(Y[index],1))for q in qs],*variables,order='lex',domain=s.QQ)
    if len(G.polys)==1 and G.polys[0].as_expr()==1:return 0,[],None,G,variables
    assert G.is_zero_dimensional
    leads=[tuple(p.LM(order=G.order).exponents)for p in G.polys];bounds=[]
    for j in range(3):
        pure=[mon[j]for mon in leads if mon[j]and all(mon[k]==0 for k in range(3)if k!=j)];assert pure;bounds.append(min(pure))
    standard=[mon for mon in product(*(range(bound)for bound in bounds))if not any(all(x>=y for x,y in zip(mon,lm))for lm in leads)];coord=[]
    for x in Y:
        normal=s.Poly(G.reduce(s.sympify(x.subs(Y[index],1)))[1],*variables,domain=s.QQ);coord.append([normal.coeff_monomial(mon)for mon in standard])
    return len(standard),standard,s.Matrix(coord).T,G,variables
def check_single_chart(quadrics, expected_length, planar):
    # Let h=a+b+c+d be the fourth coordinate. Cover all support by D(h).
    plane_at_infinity = [q.subs(d, -a-b-c) for q in quadrics]
    assert s.groebner(plane_at_infinity, a, b, c, domain=s.QQ).is_zero_dimensional
    transformed = [q.subs(d, d-a-b-c) for q in quadrics]
    length, _, coordinates, _, _ = affine(transformed, 3)
    assert length == expected_length
    assert coordinates.rank() == (3 if planar else 4)
    if planar:
        original_d = coordinates[:, 3] - sum(
            (coordinates[:, j] for j in range(3)), s.zeros(length, 1)
        )
        assert original_d == s.zeros(length, 1)


reports=[]
for rec in records:
    name=rec['name'];qs=[s.sympify(text,locals=dict(zip('abcd',Y)))for text in rec['quadrics']]
    check_single_chart(qs, 3, planar=True)
    expected={0:1,1:1,2:1}if name.startswith('simple3')else({0:2,2:1}if name.startswith('double3')else{0:3})
    evaluation=[];local=[]
    for index in range(4):
        length,standard,coord,G,variables=affine(qs,index);assert length==expected.get(index,0),(name,index,length)
        if length:
            assert G.reduce(d)[1]==0,(name,index,'Base not scheme-theoretically planar')
            evaluation+=coord[:,:3].tolist();local.append({'chart':str(Y[index]),'length':length,'standard_monomials':standard})
    assert s.Matrix(evaluation).det()!=0
    D=build_model(True,name);assert D['kernel'].shape==(66,15)and D['frame'].rank()==12 and D['pfaffian']!=0
    reports.append({'name':name,'local_charts':local,'length':3,'scheme_planar':True,'span_dimension_projective':2,'cyclic_constraint_rank':51,'full_kernel_dimension':15,'distinct_nonzero_pfaffians':len(D['generators'])})
    print('GEOMETRY_KERNEL_PASS',name,flush=True)
# All gradient gauges and flag directions used in the geometric proof.
nets={'simple':[a*b,a*c,b*c],'double':[b*b,b*c,a*c],'curvilinear':[a*c-b*b,b*c,c*c],'squarezero':[b*b,b*c,c*c]}
flags={'simple':[((1,0,0),2),((1,1,0),2),((1,1,1),3)],'double':[((0,1,0),2),((0,1,1),3),((1,0,0),1),((0,0,1),2),((1,0,1),2)],'curvilinear':[((0,0,1),3),((0,1,0),2),((1,0,0),1)],'squarezero':[((0,1,0),2),((1,0,0),0)]}
gradients=[]
for kind,net in nets.items():
    for ell,rank in flags[kind]:
        substitution=dict(zip(Y[:3],ell));matrix=s.Matrix([[s.diff(q,x).subs(substitution,simultaneous=True)for x in Y[:3]]for q in net]);assert matrix.rank()==rank;residual={('simple',(1,0,0)):(2,),('simple',(1,1,0)):(2,),('simple',(1,1,1)):(),('double',(0,1,0)):(2,),('double',(0,1,1)):(),('double',(1,0,0)):(0,1),('double',(0,0,1)):(0,),('double',(1,0,1)):(0,),('curvilinear',(0,0,1)):(),('curvilinear',(0,1,0)):(2,),('curvilinear',(1,0,0)):(1,2),('squarezero',(0,1,0)):(2,),('squarezero',(1,0,0)):(0,1,2)}[kind,ell]
        augmented=matrix.row_join(s.eye(3)[:,list(residual)])if residual else matrix;assert augmented.rank()==3 and len(residual)==3-rank
        gradients.append({'net':kind,'annihilator_point':ell,'gradient_rank':rank,'residual_coefficient_indices':residual,'matrix':matrix.tolist()})
# Nine excluded lift forms have lengthfour andspanP3,not lengththree.
excluded={'simple_axis_zero':[a*b,a*c,b*c,b*d,c*d,d*d], 'double_a_zero':[b*b,b*c,a*c,b*d,c*d,d*d], 'double_a_rank1':[b*b-a*d,b*c,a*c,b*d,c*d,d*d], 'double_c_zero':[b*b,b*c,a*c,a*d,b*d,d*d], 'curv_a_zero':[a*c-b*b,b*c,c*c,b*d,c*d,d*d], 'curv_a_next':[a*c-b*b,b*c-a*d,c*c,b*d,c*d,d*d], 'fat_a_zero':[b*b,b*c,c*c,b*d,c*d,d*d], 'fat_a_rank1':[b*b-a*d,b*c,c*c,b*d,c*d,d*d], 'fat_a_rank2':[b*b-a*d,b*c,c*c-a*d,b*d,c*d,d*d]};excluded_reports=[]
for name,qs in excluded.items():
    check_single_chart(qs, 4, planar=False)
    evaluation=[];lengths=[]
    for index in range(4):
        length,standard,coord,G,variables=affine(qs,index);lengths.append(length)
        if length:evaluation+=coord.tolist()
    assert sum(lengths)==4 and s.Matrix(evaluation).det()!=0
    excluded_reports.append({'name':name,'chart_lengths':lengths,'projective_span':3})
certificate={'status':'PASS','scope':'Thirty-one explicit finite-length-three projection normal forms:all local scheme lengths,schemeplanarity,span,andcomplete cyclic kernels;gradient gauges andnine lengthfour exclusions. Exhaustiveness is proved separately inTeX.','projection_models':reports,'gradient_flag_gauges':gradients,'excluded_length_four_lifts':excluded_reports,'limitations':['No full AS-regular classification ofthe31models claimed.','Independent geometric audit andglobal classification remain open.']}
(ROOT/'certificates/scalar_quarter_finite_three_projection_geometry_certificate.json').write_text(json.dumps(certificate,ensure_ascii=False,indent=2,default=str)+'\n');print('PASS:31finite-three projections,all cyclic kernels,gradient gauges,andnine excluded lengthfour lifts')
