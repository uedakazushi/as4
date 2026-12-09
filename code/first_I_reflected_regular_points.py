#!/usr/bin/env python3
"""Exact specialization-regularity gates for the existing reflected proofs.

Nonzero modular determinants prove only that specified characteristic-zero
denominators/minors do not vanish identically on a curve. All identities and
rank upper bounds used for transport remain explicit written dependencies.
This driver never infers an AS conclusion from finite-field rank alone.
"""
import argparse
import gzip
import hashlib
import itertools
import json
import math
from pathlib import Path
import time

from flint import fmpq_mpoly_ctx, fmpq_mpoly, nmod_mat, nmod_mpoly_ctx, nmod_poly
from diagnose_first_I_A0_root import ROOT, prepare
from first_I_double_cubic_generic_exclusion import Division
from first_I_unit_lift_probe import generate
from fixed_certificate_archive import read_archive


def archive(path):
    path=ROOT/path
    return read_archive(path)


class Point:
    def __init__(self,k,tau,prime=1009):
        self.k,self.tau,self.p=k,tau,prime
        self.pc=fmpq_mpoly_ctx.get(('k','tau'))
        self.scalar_cache={}
    def scalar(self,text):
        if text not in self.scalar_cache:
            q=fmpq_mpoly(text,self.pc)(self.k,self.tau)
            den=int(q.denominator)%self.p
            assert den,('bad rational constant denominator',text[:80])
            self.scalar_cache[text]=int(q.numerator)%self.p*pow(den,-1,self.p)%self.p
        return self.scalar_cache[text]
    def nonzero(self,text,label):
        r=self.scalar(text)
        assert r,('point on required pole',label,text[:100])
        return r
    def fraction(self,encoded,label):
        if isinstance(encoded,dict):a,b=encoded['n'],encoded['d']
        else:a,b=encoded
        return self.scalar(a)*pow(self.nonzero(b,label),-1,self.p)%self.p
    def poly(self,text,variables):
        ctx=fmpq_mpoly_ctx.get(tuple(variables)+('k','tau'))
        dest=nmod_mpoly_ctx.get(tuple(variables),self.p)
        dd={}
        for e,c in fmpq_mpoly(text,ctx).to_dict().items():
            den=int(c.denominator)%self.p;assert den
            a=int(c.numerator)%self.p*pow(den,-1,self.p)%self.p
            at=e[:-2]
            dd[at]=(dd.get(at,0)+a*pow(self.k,e[-2],self.p)*pow(self.tau,e[-1],self.p))%self.p
        return dest.from_dict(dd)
    def univariate(self,text):
        ctx=fmpq_mpoly_ctx.get(('k','tau','u'))
        dd=[0]*8
        for e,c in fmpq_mpoly(text,ctx).to_dict().items():
            den=int(c.denominator)%self.p;assert den
            dd[e[2]]=(dd[e[2]]+int(c.numerator)*pow(den,-1,self.p)*pow(self.k,e[0],self.p)*pow(self.tau,e[1],self.p))%self.p
        return nmod_poly(dd,self.p)


def a0_gates(point,model,candidate,literal,witness):
    e=Division(candidate)
    for i,poly in enumerate(candidate['generators']):
        pp={tuple(m):c for m,c in poly};lm=max(pp,key=e.key)
        point.nonzero(pp[lm],f'Gleading{i}')
    matrix=[];denominators=0
    for i,r in enumerate(literal['completed_relations']):
        matrix.append([point.fraction(c,f'quarticC{i}') for c in r['quartic_coefficients']])
        for j,shift,c in r['lower_generator_coefficients']:
            point.fraction(c,f'quartic_lower{i}_{j}');denominators+=1
    det=int(nmod_mat(matrix,point.p).det());assert det
    point.nonzero(witness['common_denominator'],'original_A0_witness_D')
    variables=tuple('w'+str(i) for i in range(9))
    qc=nmod_mpoly_ctx.get(variables,point.p);w=qc.gens()
    q=[point.poly(t,variables) for t in model['quadrics']]
    ranks=[]
    for degree,columns in [(2,q),(3,[f*v for f in q for v in w])]:
        mons=[tuple(ix.count(i) for i in range(9)) for ix in itertools.combinations_with_replacement(range(9),degree)]
        rank=nmod_mat([[int(f.to_dict().get(m,0)) for m in mons] for f in columns],point.p).rank()
        ranks.append(rank)
    assert ranks==[15,117],ranks
    return {'all41_leading_coefficients_nonzero':True,'quartic_lower_denominators':denominators,
            'quartic_C_determinant':det,'original_A0_D_nonzero':True,'Q2_Q3_ranks':ranks}


def pencil_gates(point,eight,geom,exceptions,projective=False,collision=None,marker_root=None,
                 excluded_root=None,kernel_overrides=None):
    assert marker_root is None or excluded_root is None
    certified_root=marker_root if marker_root is not None else excluded_root
    kernel_overrides=kernel_overrides or {}
    p=point.p;variables=('m0','m1')+tuple('s'+str(i) for i in range(6))
    adapted=[point.poly(t,variables) for t in geom['adapted_quadrics']]
    adapted_p=point.poly(geom['adapted_P'],variables)
    assert all(adapted) and adapted_p
    point.nonzero(geom['coordinate_D'],'adapted_coordinate_D')
    # Check the five recorded positive quadric relations have a nonzero
    # primitive-normalization scalar at this point.
    ratios=[]
    for i,r in enumerate(geom['five_vanishing_quadric_relations']):
        q=adapted[r['source_Q_index']]
        for index,c in zip(r['basis'],r['coefficients']):
            q-=point.fraction(c,f'five_relation{i}')*adapted[index]
        f=point.poly(geom['five_quadrics'][i],variables)
        assert f and q
        m=next(iter(f.to_dict()));scale=int(q.to_dict().get(m,0))*pow(int(f.to_dict()[m]),-1,p)%p
        assert scale and q==scale*f,('five relation proportionality',i)
        ratios.append(scale)
    E=[[point.univariate(t) for t in row] for row in geom['matrix_E6x8']]
    one=nmod_poly([1],p);zero=nmod_poly([],p);cache={}
    def determinant(rows,cols):
        key=tuple(rows),tuple(cols)
        if key in cache:return cache[key]
        if not rows:return one
        result=sum(((-1 if j%2 else 1)*E[rows[0]][c]*determinant(rows[1:],cols[:j]+cols[j+1:])
                    for j,c in enumerate(cols)),zero)
        cache[key]=result;return result
    factors=[point.univariate(t) for t in ['(k+1)*u-1',
        '(k^3-k^2*tau+3*k^2-k*tau-k-3)*u-k^2+3*k*tau+1',
        'k*((k+1)*tau-8*k-4)*u+8*k-2']]
    if projective:
        homogeneous_roots=[((-int(f[0]))%p,int(f[1])) for f in factors]
        assert all(s or t for s,t in homogeneous_roots)
        for i in range(3):
            for j in range(i):
                same=(homogeneous_roots[i][0]*homogeneous_roots[j][1]-homogeneous_roots[j][0]*homogeneous_roots[i][1])%p==0
                assert same==bool(collision and {i,j}==set(collision['root_indices'])),('exact collision pattern',i,j)
        roots=[None if not t else s*pow(t,-1,p)%p for s,t in homogeneous_roots]
    else:
        assert all(f.degree()==1 for f in factors)
        roots=[-int(f[0])*pow(int(f[1]),-1,p)%p for f in factors];assert len(set(roots))==3
    product=factors[0]*factors[1]*factors[2]**2
    quotients=[];minor_records=[]
    for cols in itertools.combinations(range(8),6):
        det=determinant(list(range(6)),list(cols))
        if 0 not in cols or 1 not in cols:assert not det,('unexpected generic marker row omission',cols)
        if det:
            q,r=divmod(det,product);assert not r
            assert q.degree()<=2
            quotients.append(q);minor_records.append(list(cols))
    assert quotients
    gcd=quotients[0]
    for q in quotients[1:]:gcd=gcd.gcd(q)
    marker_factor=None
    if certified_root is None:
        assert gcd.degree()==0
        pair_degree=2
    else:
        # The caller supplies a separately proved characteristic-zero
        # ratio-exclusion certificate for this root. This finite gate
        # checks exactly its common factor; it is not itself that proof.
        assert gcd.degree()==1 and int(gcd(certified_root))==0
        marker_factor=list(map(int,gcd.coeffs()));divided=[]
        for q in quotients:
            v,r=divmod(q,gcd);assert not r;divided.append(v)
        quotients=divided;pair_degree=1
    # Degree<=2 follows universally from six rows linear in u and the
    # known primitive degree4 divisor. Full degree2 at this point makes
    # the 4x4 Sylvester resultant a valid nonzero integer-polynomial witness.
    combinations=[]
    for i,q in enumerate(quotients):
        if q.degree()==pair_degree:combinations.append(([int(i==j) for j in range(len(quotients))],q))
    if not combinations:raise AssertionError('no full-degree quotient')
    a,qa=combinations[0];chosen=None
    for i,q in enumerate(quotients):
        for c in range(1,20):
            b=a[:];b[i]=(b[i]+c)%p;qb=qa+c*q
            if qb.degree()==pair_degree and qa.gcd(qb).degree()==0:
                chosen=(b,qb);break
        if chosen:break
    assert chosen
    b,qb=chosen
    if pair_degree==2:
        syl=[[int(qa[2]),int(qa[1]),int(qa[0]),0],[0,int(qa[2]),int(qa[1]),int(qa[0])],
             [int(qb[2]),int(qb[1]),int(qb[0]),0],[0,int(qb[2]),int(qb[1]),int(qb[0])]]
    else:syl=[[int(qa[1]),int(qa[0])],[int(qb[1]),int(qb[0])]]
    resultant=int(nmod_mat(syl,p).det());assert resultant
    infinity=nmod_mat([[int(f[1]) for f in row] for row in E],p)
    if not projective:assert infinity.rank()==6
    records=[]
    for fi,(root,r) in enumerate(zip(roots,exceptions['records'])):
        if fi in kernel_overrides:
            ov=kernel_overrides[fi];assert root==excluded_root and projective
            coefficients=ov['kernel_coefficients'];n=len(coefficients[0])
            assert len(coefficients)==8 and all(len(row)==n for row in coefficients)
            s,t=homogeneous_roots[fi]
            Er=nmod_mat([[(int(f[0])*t+int(f[1])*s)%p for f in row] for row in E],p)
            X=nmod_mat([[point.scalar(c) for c in row]for row in coefficients],p)
            assert X.rank()==n and Er.rank()==8-n
            assert not any(int(c)for row in(Er*X).tolist()for c in row)
            vv=tuple('v'+str(i)for i in range(n));vc=nmod_mpoly_ctx.get(vv,p);v=vc.gens()
            images=[sum((int(X[i,j])*v[j]for j in range(n)),vc.constant(0))for i in range(8)]
            assert adapted_p.compose(*images) and images[1]
            for c in ov['primitive_contents']:point.nonzero(c,'new_kernel_primitive_content')
            cert=ov['positive_membership_certificate'];assert (ROOT/cert).is_file()
            records.append({'root':root,'pencil_rank':8-n,'kernel_rank':n,
                            'new_positive_P_times_m1_certificate':cert,
                            'certificate_sha256':hashlib.sha256((ROOT/cert).read_bytes()).hexdigest(),
                            'all_used_normalization_contents_nonzero':True})
            if ov.get('exclusion_kind')=='two_step_quadric_marker':
                records[-1]['new_positive_quadric_marker_certificate']=records[-1].pop('new_positive_P_times_m1_certificate')
            continue
        if collision and fi==collision['root_indices'][0]:continue
        if collision and fi==collision['root_indices'][1]and not collision.get('skip_only',False):
            s,t=homogeneous_roots[fi]
            Er=nmod_mat([[(int(f[0])*t+int(f[1])*s)%p for f in row] for row in E],p)
            names=tuple('z'+str(i)for i in range(4));images=[point.poly(v,names)for v in collision['kernel_images']]
            xx=[[int(f.to_dict().get(tuple(int(j==h)for j in range(4)),0))for h in range(4)]for f in images]
            X=nmod_mat(xx,p);assert X.rank()==4 and Er.rank()==4
            assert not any(int(c)for row in (Er*X).tolist()for c in row)
            for q in collision['source_contents']:
                if q['kind']=='Q'and not any(j//10==q['index']for j in collision['selected_sources']if j<150):continue
                if q['kind']=='Pf'and 150+collision.get('Pf_indices',[0,1,5]).index(q['index'])not in collision['selected_sources']:continue
                point.nonzero(q['content'],'new_collision_source_content')
            d=nmod_poly(collision['denominator'],p);assert int(d(point.k))
            point.nonzero('k*(k+1)','collision_coordinate_denominator')
            records.append({'root':root,'pencil_rank':4,'kernel_rank':4,'new_char0_Pfaffian_identity':True,
                            'primitive_source_contents_are_units':True,'new_weight_denominator_nonzero':int(d(point.k))})
            continue
        n=r['kernel_dimension'];assert n==[3,3,4][fi]
        if projective:
            s,t=homogeneous_roots[fi]
            Er=nmod_mat([[(int(f[0])*t+int(f[1])*s)%p for f in row] for row in E],p)
        else:Er=nmod_mat([[int(f(root)) for f in row] for row in E],p)
        assert Er.rank()==8-n
        vv=tuple('v'+str(i) for i in range(n));vc=nmod_mpoly_ctx.get(vv,p)
        images=[point.poly(t,vv) for t in r['kernel_images']]
        xx=[]
        for f in images:
            xx.append([int(f.to_dict().get(tuple(int(j==h) for j in range(n)),0)) for h in range(n)])
        X=nmod_mat(xx,p);assert X.rank()==n and not any(int(c) for row in (Er*X).tolist() for c in row)
        source_qs=sorted({j//(n*(n+1)//2) for j in r['degree4_sources_selected']})
        assert all(adapted[j].compose(*images) for j in source_qs),('vanishing primitive source content',fi)
        if not projective:assert adapted_p.compose(*images) and images[1],('vanishing P or m1 primitive content',fi)
        for j,c in enumerate(r['degree4_coefficients']):point.fraction(c,f'exception{fi}_weight{j}')
        records.append({'root':root,'pencil_rank':8-n,'kernel_rank':n,'used_primitive_Q_indices':source_qs,
                        'all_used_normalization_contents_nonzero':True,'weight_denominators_nonzero':len(r['degree4_coefficients'])})
    result={'five_relation_scales':ratios,'nonzero_minor_columns':minor_records,
            'quotient_pair_integer_combinations':[a,b],'quotient_pair_coefficients_modp':[list(map(int,qa.coeffs())),list(map(int,qb.coeffs()))],
            'quotient_degree_universal_bound':2,'sylvester_determinant':resultant,
            'infinity_rank':int(infinity.rank()),'rational_exception_roots':roots,'exception_records':records}
    if projective:result['homogeneous_exception_roots']=[list(r) for r in homogeneous_roots]
    if marker_factor is not None:result['separately_certified_marker_factor']={'root':marker_root,'factor_modp':marker_factor,'quotient_degree_after_deflation':pair_degree}
    if excluded_root is not None:
        del result['separately_certified_marker_factor']
        result['separately_certified_ratio_factor']={'root':excluded_root,'factor_modp':marker_factor,'quotient_degree_after_deflation':pair_degree}
    return result


def coordinate_identities(model,rows,eight,geom,points):
    """Fresh char0 source pullbacks and fixed-G6 containment, not sampling."""
    variables=('m0','m1')+tuple('s'+str(i) for i in range(6))
    ad=fmpq_mpoly_ctx.get(variables+('k','tau'));k,tau=ad.gens()[-2:]
    pc=fmpq_mpoly_ctx.get(('k','tau'))
    old=fmpq_mpoly_ctx.get(tuple('u'+str(i) for i in range(8))+('k','tau'))
    source=fmpq_mpoly_ctx.get(tuple('w'+str(i) for i in range(9))+('k','tau'))
    adapted_images=[fmpq_mpoly(t,ad) for t in geom['original_eight_images']]
    images=[fmpq_mpoly(t,old).compose(*(adapted_images+[k,tau])) for t in eight['images']]
    def coefficients(f,n):
        groups={}
        for e,c in f.to_dict().items():groups.setdefault(e[:n],{})[e[n:]]=c
        return {m:pc.from_dict(d) for m,d in groups.items()}
    normalizers=[]
    for label,raw_text,normalized_text in [('Q'+str(i),a,b) for i,(a,b) in enumerate(zip(model['quadrics'],geom['adapted_quadrics']))]+[('P',model['P'],geom['adapted_P'])]:
        raw=fmpq_mpoly(raw_text,source).compose(*(images+[k,tau]));normalized=fmpq_mpoly(normalized_text,ad)
        assert raw and normalized
        a,b=coefficients(raw,8),coefficients(normalized,8);m=next(iter(b))
        q,r=divmod(a.get(m,pc.constant(0)),b[m]);assert not r and q,(label,'not a parameter-normalized source')
        embedded=ad.from_dict({(0,)*8+ex:c for ex,c in q.to_dict().items()})
        assert raw==embedded*normalized,('fresh raw source normalization mismatch',label)
        for point in points:point.nonzero(str(q),'fresh_source_content_'+label)
        normalizers.append({'source':label,'normalizer':str(q)})
    original_linears=[]
    for i,row in enumerate(rows):
        text='+'.join('('+c+')*w'+str(j) for j,c in enumerate(row['linear_coefficients']) if c!='0')
        value=fmpq_mpoly(text,source).compose(*(images+[k,tau]))
        if i==0:assert not value
        else:
            dd=coefficients(value,8);expected=tuple(int(j==i-1) for j in range(8))
            assert set(dd)=={expected}
            original_linears.append(str(dd[expected]))
    # Both linear coordinate changes have full rank at every witness point;
    # their determinants therefore are nonzero along the reflected curves.
    charts=[]
    for point in points:
        matrix=[]
        for text in geom['original_eight_images']:
            f=point.poly(text,variables).to_dict()
            matrix.append([int(f.get(tuple(int(j==h) for j in range(8)),0)) for h in range(8)])
        det=int(nmod_mat(matrix,point.p).det());assert det
        point.nonzero('12*k*(k-1)','A0_coordinate_pivot')
        charts.append(det)
    # Identify the entire three-row kernel with the fixed six-dimensional
    # image, uniformly over QQ(k,tau), rather than only on cyclotomic k.
    fixed=archive('research/experiments/checkpoint_5950/5906_conditional_six_free_model.json.gz')
    fc=fmpq_mpoly_ctx.get(tuple('v'+str(i) for i in range(6))+('k','tau'))
    frame=[]
    for text in fixed['images']:
        d=coefficients(fmpq_mpoly(text,fc),6)
        frame.append([d.get(tuple(int(j==h) for j in range(6)),pc.constant(0)) for h in range(6)])
    lk,lt=pc.gens()
    for h,index in enumerate(fixed['free_indices']):
        assert all(frame[index][j]==(lk if h==j else pc.constant(0)) for j in range(6))
    aa=[[fmpq_mpoly(c,pc) for c in row['linear_coefficients']] for row in rows]
    for row in aa:
        for h in range(6):assert not sum((c*frame[j][h] for j,c in enumerate(row)),pc.constant(0))
    assert all(not aa[i][j] for i in range(3) for j in range(3) if i!=j)
    assert aa[0][0]*aa[1][1]*aa[2][2]==lk**4*((lk+5)*lt-6*lk+6)**3
    for point in points:
        point.nonzero('(k+5)*tau-6*k+6','three_row_kernel_minor')
        point.nonzero('k*tau*(k^2-1)*(tau-4)','fixed_six_theorem_base')
    return {'fresh_raw_normalizers':normalizers,'A0_image_zero':True,
            'A1_A2_images_only_m0_m1_coefficients':original_linears,
            'adapted_coordinate_determinants_modp':charts,
            'fixed_G6_all18_annihilations_char0':True,'fixed_G6_free_rows_k_identity':True,
            'three_row_minor':'k^4*((k+5)*tau-6*k+6)^3'}


def run(scratch):
    start=time.monotonic();spec=prepare(scratch)
    model=json.loads((scratch/'work/5889_double_surface_conditional_model.json').read_text())
    candidate=archive(spec['archive_sources'][4]['archive'])
    literal=archive(spec['archive_sources'][7]['archive'])
    witness=archive(spec['archive_sources'][5]['archive'])
    eight=archive('research/experiments/checkpoint_5972/5954_one_flag_eight_Q_model.json.gz')
    geom=archive('research/experiments/checkpoint_5972/5966_eight_one_flag_pencil.json.gz')
    exceptions=archive('research/experiments/checkpoint_5972/5969_eight_exceptions_QQ.json.gz')
    records=[];points=[]
    units=generate(scratch/'S21_input')['S21_factors']
    for k,tau in [(27,981),(64,473)]:
        point=Point(pow(k,-1,1009),tau)
        for text in units:
            point.nonzero(text,'reflected_S21_unit')
            Point(k,tau).nonzero(text,'original_S21_unit')
        a=a0_gates(point,model,candidate,literal,witness)
        print('A0_REFLECTED_REGULAR_POINT',k,tau,a,flush=True)
        b=pencil_gates(point,eight,geom,exceptions)
        records.append({'original_point':[k,tau],'reflected_point':[point.k,tau],'A0_regularity':a,'single_flag_regularity':b})
        points.append(point)
        print('SINGLE_FLAG_REFLECTED_REGULAR_POINT',k,tau,'sylvester',b['sylvester_determinant'],flush=True)
    rows=json.loads((scratch/'work/5900_conditional_parameter_module.json').read_text())['targets']
    coordinates=coordinate_identities(model,rows,eight,geom,points)
    report={'status':'REFLECTED_CURVE_SPECIALIZATION_REGULARITY_GATES_ONLY','records':records,
            'coordinate_identities':coordinates,'all_original_and_reflected_S21_factors_nonzero':True,
            'seconds':time.monotonic()-start,
            'limits':['Uses previously proved polynomial identities; does not infer characteristic-zero rank upper bounds from finite-field ranks.',
                      'This module supplies regularity gates; the AS conclusion requires the separate transport theorem and its dependencies.']}
    (scratch/'regular_points.json').write_text(json.dumps(report,indent=2)+'\n')
    print('PASS_REFLECTED_REGULARITY_GATES',report['seconds'],flush=True)
    return report


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--scratch',type=Path,default=ROOT/'work/first_I_reflected_regular_points')
    args=ap.parse_args();run(args.scratch.resolve())
