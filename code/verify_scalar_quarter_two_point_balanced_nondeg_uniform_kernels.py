"""Global polynomial cyclic bases for both complete balanced-nondegenerate Q charts."""
import json
from pathlib import Path
import sympy as s
from sympy.polys.matrices import DomainMatrix
from scalar_quarter_fixed_projection_kernel import Y,PAIRS,RIGHT,REVLEFT,LEFT
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_large_commutators import K as WEDGES
from scalar_quarter_parametric_unit_kernel import reconstruct_unit_kernel as standard_kernel
ROOT=Path(__file__).resolve().parents[1]

def bezout_kernel(quadrics,parameters,inverted_parameters):
    parameters=tuple(parameters);inverted_parameters=tuple(inverted_parameters);u,w=parameters[2],parameters[3];bezout_steps=[]
    assert all(p.is_real for p in parameters),'Real formal symbols are used only to separate QQ and i*QQ coefficient identities.'
    allowed={parameters.index(p) for p in inverted_parameters}
    frame=s.Matrix.hstack(*[tensor_quad(q) for q in quadrics],*[s.I*q for q in WEDGES])
    tensors=s.Matrix.hstack(*[s.kronecker_product(frame[:,j],frame[:,k])-s.kronecker_product(frame[:,k],frame[:,j]) for j,k in PAIRS])
    constraints=tensors[RIGHT,:]+s.I*tensors;rational=constraints.applyfunc(s.re)
    assert (constraints-rational+s.I*rational[REVLEFT,:]).applyfunc(s.expand)==s.zeros(256,66)
    assert [REVLEFT[REVLEFT[j]] for j in range(256)]==list(range(256))
    field=s.QQ.frac_field(*parameters)
    original=DomainMatrix.from_Matrix(rational).convert_to(field)
    sparse=original.to_sdm();rows=[dict(sparse.get(j,{})) for j in range(256)]
    def allowed_monomial(pp):
        if len(pp)!=1:return False
        return all(not exponent or j in allowed for j,exponent in enumerate(next(iter(pp))))
    def unit(co):return allowed_monomial(co.numer) and allowed_monomial(co.denom)
    pivots=[]
    for rank in range(66):
        candidate=None
        for i in range(rank,256):
            for j,co in rows[i].items():
                if j not in pivots and unit(co):
                    score=len(rows[i])
                    if candidate is None or score<candidate[0]:candidate=(score,i,j,co)
        if candidate is None:
            # Two unimodular Bezout row steps: u*w-(u*w-1)=1.
            factor=field.from_sympy(u);fw=field.from_sympy(w);fuw=field.from_sympy(u*w-1)
            changed=False
            for col in [46,50]:
                ii=next((i for i in range(rank,256)if rows[i].get(col)==fw),None)
                jj=next((i for i in range(rank,256)if rows[i].get(col)==fuw),None)
                if ii is None or jj is None:continue
                old=rows[ii];other=rows[jj];combined={k:factor*old.get(k,field.zero)-other.get(k,field.zero)for k in set(old)|set(other)};combined={k:co for k,co in combined.items()if co};assert combined[col]==field.one
                rows[ii]=combined;rows[jj]=old;changed=True;bezout_steps.append({'rank':rank,'column':col,'rows':[ii,jj],'determinant':'1'});print('UNIMODULAR_BEZOUT_STEP',rank,col,flush=True)
            if changed:
                for i in range(rank,256):
                    for j,co in rows[i].items():
                        if j not in pivots and unit(co):
                            score=len(rows[i])
                            if candidate is None or score<candidate[0]:candidate=(score,i,j,co)
            if candidate is None:break
        _,i,j,co=candidate;assert unit(co)
        rows[rank],rows[i]=rows[i],rows[rank]
        pivotrow={k:v/co for k,v in rows[rank].items()};rows[rank]=pivotrow
        for other in range(rank+1,256):
            if j not in rows[other]:continue
            factor=rows[other][j]
            for k,v in pivotrow.items():
                value=rows[other].get(k,field.zero)-factor*v
                if value:rows[other][k]=value
                elif k in rows[other]:del rows[other][k]
        pivots.append(j)
    assert not any(rows[len(pivots):]),'Nonunit residual pivots require a separate parameter chart.'
    free=[j for j in range(66) if j not in pivots];n=len(free)
    basis=[[field.zero for k in range(n)] for j in range(66)]
    for k,j in enumerate(free):basis[j][k]=field.one
    for row,j in reversed(list(enumerate(pivots))):
        for k in range(n):basis[j][k]=-sum((co*basis[col][k] for col,co in rows[row].items() if col!=j),field.zero)
    matrix=DomainMatrix.from_list(basis,field).to_sparse()
    assert original.matmul(matrix).is_zero_matrix
    assert matrix.extract(free,range(n)).to_Matrix()==s.eye(n)
    assert all(allowed_monomial(co.denom) for row in basis for co in row)
    # Independent left-cycle check, over the typed Gaussian rational-function field.
    complex_field=s.QQ_I.frac_field(*parameters)
    left=DomainMatrix.from_Matrix(tensors+s.I*tensors[LEFT,:]).convert_to(complex_field)
    assert left.matmul(matrix.convert_to(complex_field)).is_zero_matrix
    return {'frame':frame,'tensor_columns':tensors,'kernel':matrix.to_Matrix(),
            'free_rows':free,'uniform_constraint_rank':len(pivots),'parameters':parameters,
            'inverted_parameters':inverted_parameters,'unit_pivot_columns':pivots,'bezout_steps':bezout_steps}


a,b,c,d=Y;x,y,u,w=s.symbols('x y u w',real=True);U0=[a*b,a*d,b*d-a*a,c*d,d*d-a*c];records=[]
for name,Q,params,free,expected_det in [('v_one',x*a*a+y*a*c+u*b*b+b*c+w*c*c,(x,y,u,w),[0,2,3,4,10,11,12,13,14,16,17,31],32768),('v_zero',x*a*a+y*a*c+b*b+c*c,(x,y),[0,1,2,3,4,5,6,7,9,10,12,13],-524288)]:
 data=bezout_kernel(U0+[Q],params,())if name=='v_one'else standard_kernel(U0+[Q],params,());assert data['kernel'].cols==12
 if name=='v_one':assert len(data['bezout_steps'])==2
 K=s.QQ.frac_field(*params);M=DomainMatrix.from_Matrix(data['kernel'][free,:]).convert_to(K);det=s.factor(M.det().as_expr());assert det==expected_det;N=(data['kernel']*M.inv().to_Matrix()).applyfunc(s.cancel);assert N[free,:]==s.eye(12)
 assert all(s.fraction(co)[1].is_number for co in N)
 records.append({'chart':name,'parameters':list(map(str,params)),'uniform_kernel_dimension':12,'polynomial_kernel':[[str(co)for co in row]for row in N.tolist()],'compact_free_rows':free,'constant_compact_minor':str(det),'max_parameter_degree':max(s.Poly(co,*params).total_degree()for co in N if co),'bezout_steps':data.get('bezout_steps',[])});print('FULL_BALANCED_NONDEG_POLYNOMIAL_KERNEL_PASS',name,flush=True)
report={'status':'PASS','scope':'BothENTIRE Qcharts v1fourparams andv0normalizedtwo params. Originalleft/rightcyclicmaps verified atALLparameters. NOparameter is inverted,not even thebinarydiscriminant. Rank6/ASareseparate.',
 'charts':records,'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['RemainingPfaffianconditions/ASclassificationnotproved.','Otherglobalstrataandauditsremainopen.']}
(ROOT/'certificates/scalar_quarter_two_point_balanced_nondeg_uniform_kernels_certificate.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS BOTH_GLOBAL_BALANCED_NONDEGENERATE_TWELVE_DIMENSIONAL_KERNELS',flush=True)
