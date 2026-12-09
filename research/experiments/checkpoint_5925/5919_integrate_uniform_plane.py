from pathlib import Path
import json,hashlib
slug='scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_simple_marked_plane_all_closed_exclusion';parent='scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_minusone_all_closed_AS_exclusion';sha=lambda p:hashlib.sha256(Path(p).read_bytes()).hexdigest();proof='research/proofs/SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_FORM_I_DOUBLE_CUBIC_SIMPLE_MARKED_PLANE_ALL_CLOSED_EXCLUSION.tex'
wrapper='''"""Source-bound all closed simple-marker projective-plane family exclusion."""
from pathlib import Path
import sys,json,gzip,hashlib,time
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
from first_I_double_cubic_simple_plane_all_closed import verify_uniform_simple_plane
SLUG='''+repr(slug)+'''
def main():
 st=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.load(open(ip))
 for p,h in inp['pinned_sha256'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==h,('PIN_MISMATCH',p)
 for p,status in inp['parents'].items():assert json.load(open(ROOT/p))['status']==status
 report=verify_uniform_simple_plane(ROOT,json.load(gzip.open(ROOT/inp['witness'],'rt')));report.update(scope=inp['scope'],input_sha256=hashlib.sha256(ip.read_bytes()).hexdigest(),pinned_files=len(inp['pinned_sha256']),limitations=inp['limitations'],seconds=time.monotonic()-st);(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\\n');print(report['status'],report['seconds'],flush=True)
if __name__=='__main__':main()
''';Path('code/verify_'+slug+'.py').write_text(wrapper);inp=json.load(open('research_inputs/'+parent+'.json'));inp.update(scope='ENTIRE simple-root marked PROJECTIVE PLANE FAMILY over double-root first-I coefficients x=r²+2/r,y=2r+r^-2,r unit,t²!=4, including its closure and ALL CLOSED coefficients, both Nakayama signs: every original Punit rank6 candidate in that family/closure is NON-AS. All plane candidates forced into parent764 imageclosure via fresh original unit ratios, BOTH Paux identities valid over full base, finiteflat length4 conic pencil; exceptional kappa±1/t0 covered by pinned whole-coefficient theorems. Does NOT exhaust all original candidates on the double coefficient surface.',witness='research_inputs/'+slug+'_witness.json.gz',limitations=['All original candidates in the specified simple-marker projective-plane family and its closure, not all candidates on the entire double-root coefficient surface.','The proof uses fresh original source unit comparisons; pending auxiliary pilot-linear membership computations are not assumptions or dependencies.','On k*tau*(k²-1)*(tau-4) unit, every candidate hasH4>=37 by parent764 closure. Remaining coefficient curves use pinned complete exclusion theorems.','Independent audit pending, novelty unsearched, proof-assistant verification and full AS4 classification remain open.']);paths=['code/first_I_double_cubic_simple_plane_all_closed.py','code/verify_'+slug+'.py',proof,inp['witness'],'research_inputs/'+parent+'.json','certificates/'+parent+'_certificate.json','research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_unconditional_generic_exhaustion_descent_literal.json.gz']
for s in[parent,'scalar_quarter_two_point_balanced_nondeg_form_I_tzero_all_closed_classification','scalar_quarter_two_point_balanced_nondeg_form_I_triple_cubic_all_closed_AS_exclusion']:
 p='certificates/'+s+'_certificate.json';inp['parents'][p]=json.load(open(p))['status'];paths.append(p)
for p in paths:inp['pinned_sha256'][p]=sha(p)
Path('research_inputs/'+slug+'.json').write_text(json.dumps(inp,ensure_ascii=False,indent=2)+'\n')
for fn in['as4_notes_ja_20261024_v1.tex','as4_paper_ja_20261024_v1.tex']:
 p=Path(fn);s=p.read_text();needle='\\input{research/proofs/SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_FORM_I_DOUBLE_CUBIC_GENERIC_THREE_LINEAR_NECESSITY}';assert needle in s;s=s.replace(needle,needle+'\n\\input{'+proof[:-4]+'}');p.write_text(s)
p=Path('as4_plan_ja_20261024_v1.tex');s=p.read_text();needle='二重根係数曲面全体の元候補網羅性と残る係数層を続けて調べる。';assert needle in s;s=s.replace(needle,'単純根標識の射影平面族については、全閉係数で元候補を排除した。元の二次式と三つの境界 Pfaffian を平面上で作り直し、簡約式との差が基底環の単元だけであることを確認した。主 Pfaffian と二補助二次式の積を十七源・全二十一行で厳密に表し、二次曲線 pencil の二根が常に分離することから有限平坦な長さ四の交差を得た。従って全閉候補が既知の排除族の閉包に入る。標識表示の極と三重根係数、交差係数が零の境界も既証の全候補定理で覆った。'+needle);p.write_text(s)
print('UNIFORM_PLANE_INPUT_PINS',len(inp['pinned_sha256']))
