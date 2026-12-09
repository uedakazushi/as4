#!/usr/bin/env python3
"""Uniform closed hi finite-filtration norm localization.

600s/2GiB whole;fieldcoordinates degree100/40000bits and one million
products unchanged.Scalar quartic norms retain the declared degree1600/
250000bit bounds;their Gaussian QQ norms have degree at most3200.
"""
import itertools,json,signal,time
import sympy as sp
from flint import fmpq,fmpq_poly,nmod_mat
from first_I_reflected_regular_points import ROOT,archive
from first_I_hi_hyperplane_colon_orbit import run as hyperplanes
from first_I_hi_nil_parent_primitive_basis import NonIntegralSample
from first_I_hi_native_quotient import encode_field,field_bounds
from exact_gaussian_multivariate_function import GaussianMultivariateFraction,NativeQuadraticFraction
from first_I_hi_quartic_coefficient_algebra import Element


def run():
    start=time.monotonic();cycles,data=hyperplanes();signal.alarm(max(1,int(600-(time.monotonic()-start))));B,F,Q,up,um,R,W,planes,qs,records,initial,units,pool,evalB,evalF,evalQ=data;one,zero=Q.one,Q.zero
    def total(values):return sum(values,zero)
    def det(M):
        out=zero;n=len(M)
        for p in itertools.permutations(range(n)):
            v=one
            for i,j in enumerate(p):v*=M[i][j]
            out+=(-1 if sum(p[i]>p[j]for i in range(n)for j in range(i+1,n))%2 else 1)*v
        return out
    def select_minor(M,rank,label):
        for point in pool:
            try:mod=[[evalQ(c,point)for c in row]for row in M]
            except NonIntegralSample:continue
            p=point['p'];A,r=nmod_mat(mod,p).rref()
            if r!=rank:continue
            cols=[next(j for j in range(A.ncols())if A[i,j])for i in range(r)];AA,rr=nmod_mat(list(map(list,zip(*mod))),p).rref();rows=[next(j for j in range(AA.ncols())if AA[i,j])for i in range(rr)];assert rr==rank
            value=det([[M[i][j]for j in cols]for i in rows]);assert value;units.append((label,value));return {'label':label,'rows':rows,'columns':cols,'proper_sample':point}
        raise AssertionError(('No integral declared rank sample',label))
    selections=[]
    for name,v in[('up',up),('um',um)]:
        right=[[total(R[k][4*a+b]*v[b]for b in range(4))for a in range(4)]for k in range(6)];left=[[total(R[k][4*b+a]*v[b]for b in range(4))for a in range(4)]for k in range(6)]
        assert all(not total(a*b for a,b in zip(row,v))for row in right+left)
        selections.append(select_minor(right,3,name+'_right_nil_rank3'));selections.append(select_minor(left,3,name+'_left_nil_rank3'))
    def colmatrix(ann,x):return[[total(z[k]*total(R[k][4*a+b]*x[b]for b in range(4))for k in range(6))for a in range(4)]for z in ann]
    for name,(parent,x,second,ann)in zip(['up','um'],planes):
        for tag,y in[('canonical',x),('second',second)]:selections.append(select_minor(colmatrix(ann,y),2,name+'_'+tag+'_colon_rank2'))
    assert len(units)==15
    D=fmpq_poly([1]);norms=[];pole_keys=set();pole_count=0
    def polynomial(poly):
        raw=poly.to_dict();return fmpq_poly([raw.get((j,),0)for j in range(max((int(m[0])for m in raw),default=-1)+1)])
    def add(poly):
        nonlocal D
        if not poly or poly.degree()<=0:return
        poly=poly/poly.leading_coefficient();poly=poly//poly.gcd(poly.derivative());D=(D*poly)//D.gcd(poly);D=D/D.leading_coefficient()
    def pole_poly(p):
        nonlocal pole_count
        key=tuple(map(str,p.coeffs()))
        if key in pole_keys:return
        pole_keys.add(key);pole_count+=1;add(p)
    def pole(poly):pole_poly(polynomial(poly))
    def walk(value):
        if isinstance(value,GaussianMultivariateFraction):field_bounds(value);pole(value.den)
        elif isinstance(value,Element):
            for c in value.values:walk(c)
        elif isinstance(value,NativeQuadraticFraction):walk(value.a);walk(value.b)
        elif isinstance(value,(list,tuple)):
            for c in value:walk(c)
        elif isinstance(value,dict):
            if all(k in value for k in['real','imag','den']):pole_poly(fmpq_poly([fmpq(c)for c in value['den']]))
            else:
                for c in value.values():walk(c)
    walk([R,W,planes,qs,records,initial,F.table]);parent=archive('certificates/first_I_hi_native_quartic_generic_AS.json.gz');walk(parent)
    t=fmpq_poly([0,1]);add(t*(t-2)*(t-4)*(t*t-10*t+32))
    closed=archive('certificates/first_I_hi_closed_degenerations_and_isomorphisms.json.gz')['fresh_original_projective_resultant_and_native_Macaulay_matrices']['closed_discovery'];rv=closed['chart_V_resultant']['native'];a,b,d=[fmpq_poly([fmpq(c)for c in rv[k]])for k in['real','imag','den']];add(a*a+b*b);add(d)
    enc=lambda c:[[encode_field(a)for a in v.values]for v in[c.a,c.b]]
    for label,value in units:
        nn=value.norm();norm=F.norm(nn);assert norm
        real,imag,den=[polynomial(p)for p in[norm.real,norm.imag,norm.den]];qqnum=real*real+imag*imag;assert qqnum.degree()<=3200 and den.degree()<=1600;add(qqnum);add(den)
        norms.append({'label':label,'actual_field_unit':enc(value),'quadratic_then_quartic_scalar_norm':encode_field(norm),'Gaussian_QQ_numerator_coefficients':list(map(str,qqnum.coeffs()))});print('HI_UNIFORM_KOSZUL_NORM',len(norms),label,'normdegree',qqnum.degree(),'currentDdegree',D.degree(),'seconds',time.monotonic()-start,flush=True)
    assert D.gcd(D.derivative()).degree()==0
    scalar,factors=D.factor();assert all(e==1 for f,e in factors)
    report={'status':'HI_EXPLICIT_ALL_CLOSED_NIL_PLANE_HYPERPLANE_KOSZUL_LOCALIZATION_DISCOVERY','exact_original_E2_cycles':cycles,'original_rank_minor_selections':selections,'all15_actual_unit_norms':norms,'distinct_regular_coordinate_denominators':pole_count,'all_regular_scalar_denominator_polynomials':[list(c)for c in sorted(pole_keys)],'squarefree_QQ_exclusion_polynomial':list(map(str,D.coeffs())),'exclusion_degree':D.degree(),'squarefree_exception_factors':[[str(c)for c in f.coeffs()]for f,e in factors],'degree_after_removing_0_2_4':D.degree()-sum(int(not D(x))for x in[0,2,4]),'limits':['The all-degree scalar-Frobenius colon lemma and independent fixed replay must be integrated before adoption.','Originalcandidateexhaustion andfullAS4remainOPEN.']}
    signal.alarm(0);print(report['status'],'Ddegree',D.degree(),'seconds',time.monotonic()-start,flush=True);return report


if __name__=='__main__':
    r=run();p=ROOT/'work/first_I_hi_uniform_Koszul_norms.json';assert not p.exists();p.write_text(json.dumps(r,indent=2)+'\n')
