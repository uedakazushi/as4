#!/usr/bin/env python3
"""Fresh six-cell replay and exact census for the full3x3 kernel-frame E grid."""
import argparse,hashlib,json,time
from flint import fmpz_poly
from first_I_reflected_regular_points import ROOT,archive
from verify_first_I_E_B1_self_exclusion import compute as self_compute
from verify_first_I_E_kernel_cell_exclusion import compute
from fixed_certificate_archive import write_new_archive

CERT='certificates/first_I_E_kernel_grid.json.gz'


def canonical(g):
    content,ff=g.factor();assert len(ff)==1 and ff[0][1]==1
    return ff[0][0]


def run():
    start=time.monotonic();records=[];polys=[]
    for pair in[(14,14),(14,18),(14,23),(18,18),(18,23),(23,23)]:
        i,j=pair
        if i==j==14:
            r=self_compute();name='certificates/first_I_E_B1_self_exclusion.json.gz'
        else:
            r=compute(i,j);name=f'certificates/first_I_E_kernel_cell_{i}_{j}_v2.json.gz'
        assert r==archive(name),('kernel-cell fixed replay mismatch',pair)
        g=fmpz_poly(r['field_polynomial']);assert canonical(g)==g
        polys.append((pair,g));records.append({'pair':list(pair),'degree':g.degree(),'certificate':name,'sha256':hashlib.sha256((ROOT/name).read_bytes()).hexdigest()})
        if i!=j:
            rho=canonical(fmpz_poly(list(reversed(g.coeffs()))));assert rho.degree()==g.degree()
            polys.append(((j,i),rho))
    assert len(polys)==9
    for at,(pair,g)in enumerate(polys):
        for other,h in polys[:at]:assert g.gcd(h).degree()==0,('grid census overlap needs separate tau check',pair,other)
    assert sum(g.degree()for pair,g in polys)==696
    support=archive('certificates/first_I_global_AS_coefficient_support.json.gz');fs=support['finite_residual_factored_polynomial']
    for root,i in enumerate([14,18,23]):
        rec=next(a for a in support['squarefree_AS_necessary_support']if a['polynomial']==fs[i])
        assert 'actual_old_kernel_minor_'+str(root)in rec['origins']
    pins=['certificates/first_I_global_AS_coefficient_support.json.gz','code/verify_first_I_E_B1_self_exclusion.py','code/verify_first_I_E_kernel_cell_exclusion.py','code/first_I_E_pair_intersection.py']
    report={'status':'ALL_NINE_KERNEL_FRAME_E_CELLS_ALL696_DISTINCT_COEFFICIENT_PAIRS_NON_AS',
      'six_freshly_replayed_certificates':records,'nine_ordered_cells':[{'pair':list(pair),'degree':g.degree(),'field_polynomial':list(map(int,g.coeffs()))}for pair,g in polys],
      'all_nine_field_polynomials_pairwise_coprime':True,'distinct_coefficient_pairs':696,
      'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},
      'proof_logic':['The three factors are bound to actual old kernel minors0/1/2 in the fixed global support. All six unordered cells have fresh complete resultant/cofactor/original-equation/A0/intrinsic-cubic/G6 replays.',
        'The actual generator reflection exchanges the ordered cells(i,j)and(j,i),preserving S21,selected chart and AS. The reflected irreducible k polynomial is its primitive reversed coefficient vector.',
        'All nine k polynomials are pairwise coprime. Each base cell has unique tau and its reflection does also. Hence the nine coefficient sets are disjoint and their degrees sum to696. This census concerns this grid only.'],
      'limits':['The other E cells and other charts remain open. No addition to older overlapping censuses is claimed.','AllAS4 remains open;the bivariate sharp Q4 upper bound is still unproved.']}
    folder=ROOT/'work/first_I_E_kernel_grid_verify';folder.mkdir(exist_ok=True);(folder/'report.json').write_text(json.dumps(report,indent=2)+'\n')
    print(report['status'],'seconds',time.monotonic()-start,flush=True);return report


if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');a=ap.parse_args();r=run()
    if a.generate:write_new_archive(ROOT/CERT,r)
    else:assert r==archive(CERT),'kernel-grid fixed replay mismatch'
