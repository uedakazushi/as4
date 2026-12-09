#!/usr/bin/env python3
"""Exact birational genus2 model of the original geometrically integral hi cover.

120s/2GiB,parameterdegree100/40000bit gates are retained.
No AS conclusion is inferred from the coefficient-curve geometry.
"""
import argparse,hashlib,json,resource,signal,time
import sympy as sp
from first_I_reflected_regular_points import ROOT,archive
from first_I_hi_node_projection import compute as node
from fixed_certificate_archive import write_new_archive

CERT='certificates/first_I_hi_genus2_coefficient_curve.json.gz'


def compute():
    start=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));r=node();signal.alarm(max(1,int(120-(time.monotonic()-start))));q=sp.Symbol('r');C,B,A=[sp.sympify(t,locals={'r':q})for t in r['quadratic_z_coefficients']]
    assert sp.expand(A-((-24-32*sp.I)*q**4+(176-168*sp.I)*q**3+(446+352*sp.I)*q**2+(-298+530*sp.I)*q-236-88*sp.I))==0
    assert sp.expand(B-((32+16*sp.I)*q**3+(-40+152*sp.I)*q**2+(-244-4*sp.I)*q-32-136*sp.I))==0
    assert sp.expand(C-(-8*q**2-(12+20*sp.I)*q+8-20*sp.I))==0
    Delta=sp.sympify(r['hyperelliptic_square_Delta'],locals={'r':q});assert sp.expand(B**2-4*A*C-Delta)==0
    assert sp.expand((B+1)**2-4*A*C-Delta)!=0
    D=sp.Poly(Delta,q,domain=sp.QQ_I);assert D.degree()==5 and D.gcd(D.diff()).degree()==0
    assert r['generic_field_degree_over_QQi_T']==4 and r['smooth_projective_normalization_genus']==2 and r['maximum_stored_native_parameterdegree']<=100
    assert r['r_infinity_unique_allowed_point']['T']=='6'
    T=sp.Symbol('T');assert sp.expand(sp.sympify(r['original_affine_Uzero_resultant'],locals={'T':T})+2*sp.I*T**4*(T**2-24*T+96))==0
    pins=['code/first_I_hi_node_projection.py','code/first_I_hi_projective_conics.py','certificates/first_I_hi_native_quartic_generic_AS.json.gz','certificates/first_I_hi_closed_degenerations_and_isomorphisms.json.gz']
    report={'status':'ORIGINAL_HI_COEFFICIENT_COVER_GEOMETRICALLY_INTEGRAL_AND_GENUS2_NATIVE_QUADRATIC_MODEL','fresh_original_node_projection_and_both_native_pullbacks':r,'full_polynomial_quadratic_discriminant_and_changed_coefficient_rejection':True,'geometric_irreducibility_proof':'Squarefree odd degree5 Delta stays nonsquare after every algebraically closed constant extension;the primitive node-projection quadratic is irreducible;the original generic cover is birational to it by exact T and inverse identities.','genus_proof':'The smooth projective double cover has the5 simple finite branch points and one at infinity,so its genus is2.','chart_limit':'The rational slope chart omits a unique allowed point atT6;Uzero affine charts lie only atT^2-24T+96=0;other projective charts are retained in the original finite-flat cover.','pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},'limits':['No closed Koszul/AS sufficiency follows from this reparametrization.','No original-candidate exhaustiveness or fullAS4 completeness.']}
    signal.alarm(0);report=json.loads(json.dumps(report));print(report['status'],'seconds',time.monotonic()-start,flush=True);return report


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--generate',action='store_true');args=parser.parse_args();r=compute()
    if args.generate:write_new_archive(ROOT/CERT,r)
    else:assert r==archive(CERT),'hi genus2 coefficient curve replay mismatch'
