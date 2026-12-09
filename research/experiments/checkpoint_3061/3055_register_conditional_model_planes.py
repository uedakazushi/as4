from pathlib import Path
import json
slug='scalar_quarter_two_point_balanced_nondeg_form_II_discriminant_model_plane_obstruction';stem='SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_FORM_II_'
for n in ['notes','paper']:
 p=Path('as4_'+n+'_ja_20261024_v1.tex');s=p.read_text();old='\\input{research/proofs/'+stem+'ETA1_THREE_EXCEPTIONAL_FIBERS}';assert old in s;s=s.replace(old,old+'\n\\input{research/proofs/'+stem+'DISCRIMINANT_MODEL_PLANE_OBSTRUCTION}');p.write_text(s)
p=Path('as4_plan_ja_20261024_v1.tex');s=p.read_text();s=s.replace('\\end{document}',r'''\paragraph{判別式曲線の条件付き模型平面排除。}
$\eta=\xi^2/4$ の元の $P S\ne0$ 候補が六模型平面を同時に満たすことはない。
三つの元Pfaffian、第十七三次式、二つの全域四次必要式による
$(\xi-2)SP$ の六項恒等式を元核から再生し、残る $\xi=2$ は既証の特殊繊維排除で処理する。
六平面の必要性は仮定のままであり、判別式曲線全体の分類とは区別する。
次は残る一変数係数行列を小さく射影して必要平面の導出を調べる。

\end{document}''');p.write_text(s)
p=Path('research/CLAIMS.json');d=json.loads(p.read_text());targets={'certificates/scalar_quarter_two_point_balanced_nondeg_form_II_strict_second_saturation_certificate.json','certificates/scalar_quarter_two_point_balanced_nondeg_form_II_second_saturation_49_certificate.json','certificates/scalar_quarter_two_point_balanced_nondeg_form_II_eta1_three_exceptional_fibers_certificate.json'};deps=[q['id']for q in d['claims']if any(e['path']in targets for e in q['evidence'])];assert len(deps)==3
assert len(d['claims'])==617
d['claims'].append({'id':'C-SCALAR-QUARTER-TWO-POINT-BALANCED-NONDEG-FORM-II-DISCRIMINANT-MODEL-PLANE-OBSTRUCTION','title':'判別式曲線の六模型平面を仮定した元候補の条件付き排除','statement':'元のP,S非零/xi非零/eta=xi²/4において、明示六模型一次式Phi1,Phi3,Phi4,Phi7,Phi8,Phi9は同時に零でない。六平面の商で(xi-2)SPが三元Pfaffian/第十七三次式S倍/二全域四次必要式の六項パラメータ多項式線形結合に一致。候補ならxi2となるが既証617がその繊維を排除。六平面の必要性は主張せず、全D0曲線被覆ではない。元792核/全495Pf/第十七必要式/787四次DAG/二S*Q所属/斉次四次恒等式を永久検証66.72秒で再生。','proof_status':'proof_written','audit_status':'pending','computation_status':'passed','novelty_status':'unsearched','dependencies':deps,'issues':[],'evidence':[{'path':'research/proofs/'+stem+'DISCRIMINANT_MODEL_PLANE_OBSTRUCTION.tex','locator':'QBGd144–148; six explicitly assumed planes and homogeneous obstruction identity'},{'path':'code/verify_'+slug+'.py','locator':'Fresh original/global necessities plus six-term homogeneous identity PASS66.72s; noCAS or sampling'},{'path':'research_inputs/'+slug+'.json','locator':'Pinned strict17/quartic witness/exceptional-fiber theorem and six exact coefficients'},{'path':'certificates/'+slug+'_certificate.json','locator':'Explicit conditional scope; no necessity or fullD0 coverage claim'}],'limitations':['The six plane equations are hypotheses. Their necessity for arbitrary original candidates remains unproved.','No complete classification of the discriminant curve or generic nonzero chart is asserted.','Independent audit, novelty research and global AS4 classification remain open.']});p.write_text(json.dumps(d,ensure_ascii=False,indent=2)+'\n')
p=Path('README.md');p.write_text('2026-10-31 JST: 判別式曲線の六模型平面を仮定した元候補を排除。三元Pfaffian・第十七三次式・二全域四次必要式による(xi−2)SPの六項恒等式を元核から永久検証66.72秒で再生。六平面の必要性は未証明であり、曲線全体分類は未主張。618主張、三PDF再構築中。一般被覆・全体分類・独立監査は未完了。\n\n'+p.read_text())
