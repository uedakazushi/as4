#!/usr/bin/env python3
"""Exact marker row-space certificates at both H6 pencil-gate fields."""
import argparse,hashlib,json,time
from flint import nmod_mat
from first_I_reflected_regular_points import ROOT,archive,Point
from first_I_pencil_boundary_field import Field,fresh_quotients,SOURCE
from first_I_cyclotomic_closed_point_lift import pivots
from fixed_certificate_archive import write_new_archive

CERT='certificates/first_I_H6_marker_rows_compact.json.gz'
EXPANDED='certificates/first_I_H6_marker_rows.json.gz'

def coefficient_fingerprint(values):
    h=hashlib.sha256()
    for c in values:h.update(str(c).encode());h.update(b'\n')
    return {'degree':len(values)-1,'canonical_coefficient_sha256':h.hexdigest()}

def compact_existing():
    r=archive(EXPANDED)
    for rec in r['records']:
        rec['five_minor']=coefficient_fingerprint(rec['five_minor']);rec['marker_row_weights']=[coefficient_fingerprint(v)for v in rec['marker_row_weights']]
    r['certificate_representation']='Positive Cramer determinant recipes from selected rows/columns,with canonical coefficient hashes. Expanded coefficients are reproducible,not duplicated.'
    write_new_archive(ROOT/CERT,r);print('NEW_COMPACT_CERTIFICATE_DERIVED_FROM_UNCHANGED_EXPANDED_CERTIFICATE')

def compute():
    start=time.monotonic();geom,tab,source_check=fresh_quotients();cases=[r for r in archive('research_inputs/first_I_pencil_gate_intersections.json')['records']if r['gate']=='H6'];assert sorted(r['field_degree']for r in cases)==[56,141];records=[]
    for rec in cases:
        assert time.monotonic()-start<600;f=Field(rec);p=Point(*rec['witness']['reflected_point'],rec['witness']['prime']);Qs=[f.homogeneous(r['primitive_quotient'],4)for r in tab['records']];assert all(len(q)==3 for q in Qs);a,b,c=Qs[0][2],Qs[0][1],Qs[0][0];assert f.at(a,p);chosen=None
        for j in range(1,15):
            D=f.mul(a,Qs[j][1])-f.mul(Qs[j][2],b);N=f.mul(Qs[j][2],c)-f.mul(a,Qs[j][0]);D%=f.G;N%=f.G
            if D and f.at(D,p):chosen=j,N,D;break
        assert chosen;j,N,D=chosen
        for q in Qs:assert not(f.mul(q[2],f.mul(N,N))+f.mul(q[1],f.mul(N,D))+f.mul(q[0],f.mul(D,D)))%f.G
        u=f.at(N,p)*pow(f.at(D,p),-1,p.p)%p.p;old=[p.univariate(s)for s in['(k+1)*u-1','(k^3-k^2*tau+3*k^2-k*tau-k-3)*u-k^2+3*k*tau+1','k*((k+1)*tau-8*k-4)*u+8*k-2']];assert all(q.degree()==1 and q(u)for q in old)
        E=[]
        for row in geom['matrix_E6x8']:
            rr=[]
            for text in row:
                q=f.homogeneous(text,5);assert len(q)<=2;q+= [f.zero]*(2-len(q));rr.append((f.mul(q[0],D)+f.mul(q[1],N))%f.G)
            E.append(rr)
        em=nmod_mat([[f.at(c,p)for c in row]for row in E],p.p);assert em.rank()==5;rows=pivots(em.transpose());selected=nmod_mat([[em[i,j]for j in range(8)]for i in rows],p.p);cols=pivots(selected);assert len(rows)==len(cols)==5 and 1 in cols;at=cols.index(1);T=[[E[i][j]for j in cols]for i in rows];Delta=f.determinant(T);assert Delta and f.at(Delta,p)
        weights=[]
        for i in range(5):weights.append(((-1)**(i+at))*f.determinant([[T[r][c]for c in range(5)if c!=at]for r in range(5)if r!=i]))
        for col in range(8):assert sum((f.mul(w,E[row][col])for w,row in zip(weights,rows)),f.zero)%f.G==(Delta if col==1 else f.zero)
        # The same row-combination check rejects a changed marker component.
        assert sum((f.mul(w,E[row][0])for w,row in zip(weights,rows)),f.zero)%f.G!=Delta
        records.append({'gate':'H6','curve':rec['curve'],'field_degree':rec['field_degree'],'witness':rec['witness'],'additional_ratio_root_mod_prime':u,'selected_quotient_index':j,'u_numerator':f.encode(N),'u_denominator':f.encode(D),'all15_quotients_vanish_exactly':True,'first_quadratic_leading_coefficient_unit':True,'u_elimination_linear_coefficient_unit':True,'u_distinct_from_all_three_old_roots':True,'cleared_E_rows_tau_B_power':5,'selected_rows':rows,'selected_columns':cols,'five_minor':coefficient_fingerprint(Delta.coeffs()),'marker_row_weights':[coefficient_fingerprint(w.coeffs())for w in weights],'all8_marker_row_components_exact':True,'actual_changed_marker_component_rejected':True})
        print('EXACT_H6_MARKER_ROW_FIELD',rec['field_degree'],'all8','seconds',time.monotonic()-start,flush=True)
    assert time.monotonic()-start<600
    return {'status':'BOTH_H6_ADDITIONAL_RATIO_KERNELS_HAVE_M0_M1_ZERO_EXACTLY','records':records,'fresh_polynomial_source_checks':source_check,'pinned_inputs':{q:hashlib.sha256((ROOT/q).read_bytes()).hexdigest()for q in[SOURCE,'research_inputs/first_I_pencil_gate_intersections.json','research_inputs/first_I_pencil_quotient_discovery.json.gz']},'proof_logic':['The exact all15 source quotient identities and6 identically zero missing-marker minors describe every maximal pencil minor.','A nonzero elimination linear coefficient and all15 cleared evaluations give exactly one additional common ratio root. Its leading quadratic coefficient is a unit,so no additional infinity root is missed.','The explicit row combination gives Delta*e_m1 in the E row space,with nonzero5minor Delta. Therefore every vector in the additional kernel has m1=0;the last pencil row also forces m0=0.'],'limits':['Original A0 necessity and the other three ratio-root exclusions must still be combined before AS exclusion.'],'certificate_representation':'Positive Cramer determinant recipes from selected rows/columns,with canonical coefficient hashes. Expanded coefficients are reproducible,not duplicated.'}

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');ap.add_argument('--freeze-compact-existing',action='store_true');a=ap.parse_args()
    if a.freeze_compact_existing:compact_existing();raise SystemExit(0)
    r=compute();scratch=ROOT/'work/first_I_H6_marker_rows';scratch.mkdir(parents=True,exist_ok=True);(scratch/'compact_report.json').write_text(json.dumps(r,indent=2)+'\n')
    if a.generate:assert not(ROOT/CERT).exists(),'do not replace fixed certificate';write_new_archive(ROOT/CERT,r)
    else:assert r==archive(CERT),'H6 exact marker-row replay mismatch'
