from pathlib import Path
import json,copy
slug='scalar_quarter_two_point_balanced_nondeg_form_II_C_curve_complete';cert=json.loads((Path('certificates')/(slug+'_certificate.json')).read_text());assert cert['status']=='PASS_COMPLETE_ORIGINAL_FORM_II_C_CURVE_AS_AND_ISOMORPHISM_CLASSIFICATION'
proof='research/proofs/SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_FORM_II_C_CURVE_COMPLETE.tex';cp=Path('research/CLAIMS.json');claims=json.loads(cp.read_text());old=claims['claims'][-1];assert old['id'].endswith('-L-CURVE-COMPLETE')and len(claims['claims'])==620
new=copy.deepcopy(old);new.update(id=old['id'].replace('-L-CURVE-','-C-CURVE-'),title='元第三曲線9y³−2x²y²−xy+1=0の全AS分類・全同型条件',statement='元の第二形式固定射影Q=b²+bc+xa²+yac、第三曲線9y³−2x²y²−xy+1=0の全AS分類と曲線全体の全同型条件。xi=xy,eta=y³=(2xi−1)(xi+1)/9で固定射影AS同型類数はxi2で0、xi0で2、その他1。全ASはB(x=xi/y,r=(xi−2)/(3y))のxi非2全閉値とxi0の追加Ay_eta=-1/9。B同士iso iff xi一致、追加Ayは一類で全Bと非同型、全AutGm/固定スカラー符号。元核から964必要四次/617行を再生し、616行で整理した六P倍一次式について二被覆×六の全243係数恒等式と六単位Bezoutを確認。840制限必要式/66行/五追加P倍一次式から一射影点、全495Pf零/主Pf単位、元十二係数は主係数一の三次式剰余と分母終結式単位で既証Bへ全根・全閉値一致。Delta=256(xi−2)^3/9。xi0は既証Yline、xi2はD0、零chartは611で補い全被覆。D/L/C三境界の和集合上の全分類と族間同型も確定。一般非零chart/全体分類は未完了。',limitations=['The original three special curves are now classified, but generic original nonzero-chart candidate coverage remains open.','Independent audit, novelty research and global AS4 classification remain open.'])
new['dependencies']+=['C-SCALAR-QUARTER-TWO-POINT-BALANCED-NONDEG-FORM-II-STRICT-SECOND-SATURATION',old['id']]
new['evidence']=[{'path':proof,'locator':'QBGd169–181; all closed C-curve projections, full AS/isomorphism classification and complete D/L/C boundary corollary'},{'path':'code/verify_'+slug+'.py','locator':f"Fresh original964sources/617DAG/12full243-coefficientidentities/6unitBezout/840sources66rows/5Plinearcoords/495Pf/12familymatches+15resultantnorms PASS{cert['seconds']:.2f}s"},{'path':'code/exact_Ccurve_parameter_polynomial.py','locator':'Only xi,2xi-1,xi+1,xi-2 units; all3localization slots real, eta dummy rejected, no compact inversion'},{'path':'research_inputs/'+slug+'.json','locator':'Pinned original sources/helper/family/AS/iso/axis/D0/L dependencies and finite 3.68MB witness'},{'path':'certificates/'+slug+'_certificate.json','locator':'Complete per-projection counts0atxi2/2atxi0/1otherwise, fullcurve B xi-invariant, extraAy_-1/9 disjoint, allAutGm'}]
claims['claims'].append(new);claims['updated_date']='2026-10-31';claims['claims'][-2]['limitations'][0]='This claim classifies the second special curve; the third curve is treated in the subsequent C-curve theorem. Generic original nonzero-chart coverage remains open.';claims['claims'][-3]['limitations'][0]='This claim classifies the discriminant curve; the other two special curves are treated in the subsequent L/C-curve theorems. Generic original nonzero-chart coverage remains open.';cp.write_text(json.dumps(claims,ensure_ascii=False,indent=2)+'\n')
for n in ['as4_notes_ja_20261024_v1.tex','as4_paper_ja_20261024_v1.tex']:
 p=Path(n);txt=p.read_text();needle='\\input{research/proofs/SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_FORM_II_L_CURVE_COMPLETE}';assert txt.count(needle)==1;txt=txt.replace(needle,needle+'\n\\input{'+proof[:-4]+'}');p.write_text(txt)
p=Path('as4_plan_ja_20261024_v1.tex');txt=p.read_text();txt=txt.replace('元の十二係数が既証族へ一致することも確認した。残る第三特殊曲線と一般非零chartの被覆へ進む。','元の十二係数が既証族へ一致することも確認した。続く第三特殊曲線の分類と合わせ、一般非零chartの被覆へ進む。');paragraph=r'''
\paragraph{元の第三特殊曲線と三境界の完了。}
$9y^3-2x^2y^2-xy+1=0$ の全AS対象と全同型条件を確定した。
$\xi=xy$ に対する固定射影のAS同型類数は $\xi=2$ で零、$\xi=0$ で二、その他で一である。
全対象は $\mathcal B_{(\xi/y,(\xi-2)/(3y))}$ と、$\xi=0$ の追加 $A_y$ 一類に尽くされる。
族内同型は $\xi$ の一致、追加類は全 $\mathcal B$ と非同型で、全自己同型群はスカラーである。
元の六百十七必要行、十二の全係数恒等式、六つの単位Bezout被覆、制限後六十六行を永久再生した。
元の十二係数の一致は主係数一の三次式による剰余と分母終結式の単位性で全根・全閉値を確認した。
これで元の三特殊曲線の和集合上は全分類され、二つの $\mathcal B$ 曲線間の同型も排除できた。
三曲線の外側の一般非零chartと全AS4分類、独立監査、新規性の確認は残る。
''';txt=txt.replace('\\end{document}',paragraph+'\n\\end{document}');p.write_text(txt)
p=Path('README.md');txt=p.read_text();p.write_text(f"2026-10-31 JST: 元第三曲線9y³−2x²y²−xy+1=0の全AS分類と全同型条件を確定。xi=xyに対する固定射影AS同型類数は2で0、0で2、その他1。B族はxi一致で同型、追加Ay_-1/9は全Bと非同型、全AutGm。元617行/12全243係数恒等式/6単位被覆/66制限行/全12係数三次式剰余と分母ノルム単位を永久再生{cert['seconds']:.2f}秒。621主張。これで三特殊曲線の和集合を全分類。一般被覆・全体分類・独立監査は未完了。三PDFは再ビルド中。\n\n"+txt)
print('REGISTERED_CCURVE621',cert['seconds'])
