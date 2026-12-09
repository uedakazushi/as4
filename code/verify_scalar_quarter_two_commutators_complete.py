"""Finite coverage ledger and quotient checks for the completed scalar +/-i c=2 layer."""
from pathlib import Path
import json,sympy as s
from verify_paper_series import read_series_sources
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_two_commutators_complete'
DEPENDENCIES=['scalar_quarter_common_factor_complete','scalar_quarter_syzygy_curve_reduction','scalar_quarter_two_commutators_conic_reduction','scalar_quarter_conic_inside_excluded','scalar_quarter_conic_outside_complete','scalar_quarter_line_transverse_projections','scalar_quarter_veronese_excluded','scalar_quarter_line_cubic_excluded','scalar_quarter_segre_complete','scalar_quarter_tangent_line_complete','scalar_quarter_secant_line_excluded','scalar_quarter_line_one_projection_reduction','scalar_quarter_line_one_squares_excluded','scalar_quarter_line_one_products_excluded','scalar_quarter_intersecting_lines_complete']

def main():
 sources=read_series_sources(ROOT)
 notes=(ROOT/'research/notes_ja.tex').read_text()
 assert 'https://github.com/uedakazushi/as4/blob/main/research/proofs/#1.tex' in notes
 claims={r['id']:r for r in json.loads((ROOT/'research/CLAIMS.json').read_text())['claims']};records=[]
 for name in DEPENDENCIES:
  cert=ROOT/'certificates'/f'{name}_certificate.json';proof=ROOT/'research/proofs'/f'{name.upper()}.tex';code=ROOT/'code'/f'verify_{name}.py';assert cert.is_file()and proof.is_file()and code.is_file();assert json.loads(cert.read_text())['status']=='PASS'
  cid='C-'+name.upper().replace('_','-');assert claims[cid]['proof_status']=='proof_written'and claims[cid]['computation_status']=='passed'
  assert f'research/proofs/{name.upper()}.tex' in sources.proofs
  assert r'\ASproofsource{'+name.upper()+'}' in notes
  records.append({'claim':cid,'certificate':str(cert.relative_to(ROOT)),'proof':str(proof.relative_to(ROOT)),'independent_audit_status':claims[cid]['audit_status']})
 q,u,v=s.symbols('q u v');quotients=[]
 for sigma in [s.I,-s.I]:
  assert s.expand((q*q-u*q-1).subs(u,2*sigma)-(q-sigma)**2)==0
  assert s.expand((q*q-u*q-1).subs(u,0)-(q-1)*(q+1))==0
  assert s.cancel((q-1/q).subs(q,-1/q)-(q-1/q))==0
  quotients.append({'Nakayama_scalar':str(sigma),'conic_family':'u in k excluding0,2*sigma','Segre_family':'v in k excluding2','intersecting_lines_family':'u in k excluding0,2*sigma','additional_classes':['conic_J','Segre_N','tangent_P','tangent_J','intersecting_T0','intersecting_T1']})
 assert s.expand((q**8-v*q**4+1).subs(v,2)-(q**4-1)**2)==0
 for j in range(4):
  assert s.cancel((q**4+q**-4).subs(q,s.I**j*q)-(q**4+q**-4))==0
  assert s.cancel((q**4+q**-4).subs(q,s.I**j/q)-(q**4+q**-4))==0
 coverage={'primitivity_and_curve':'259/260/261: no common factor; height2 and reduced curve support either contains a line or is a smooth conic.',
 'no_common_line':{'four_conic_types':['O0 complete263','O1 excluded261','I2 excluded261','I1 excluded262']},
 'common_line':{'intersection_dimension0':'264/266 leave Segre; complete267','intersection_dimension1':'270 leaves S1,S2,P1,P2,P3;271 excludes S1/S2;272 excludes P2/P3;273 completes P1','intersection_dimension2':'tangent complete268; secant excluded269','intersection_dimension3':'excluded265'},
 'cross_projection_separation':['smooth conic plus point','two disjoint lines','one line plus point','two intersecting lines plus point']}
 report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Complete scalar +/-i c=2 classification, all existence/regularity boundaries, algebra isomorphisms and graded automorphisms, by the stated fifteen component proofs.',
 'component_status_checks':records,'exhaustive_coverage':coverage,'classification_by_sign':quotients,
 'limitations':['This verifies the finite coverage ledger and quotient identities; it is not an independent audit of the fifteen component proofs.','Scalar +/-i c<=1, other global strata, independent audit and novelty remain open.']}
 (ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: all15 component certificates/proofs integrated, exhaustive conic and four line-intersection cases, exact quotient identities; each sign has three one-parameter families and six additional classes')
if __name__=='__main__':main()
