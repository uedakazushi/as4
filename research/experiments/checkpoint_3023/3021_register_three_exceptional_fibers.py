from pathlib import Path
import json
slug='scalar_quarter_two_point_balanced_nondeg_form_II_eta1_three_exceptional_fibers';stem='SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_FORM_II_'
for n in ['notes','paper']:
 p=Path('as4_'+n+'_ja_20261024_v1.tex');s=p.read_text();old='\\input{research/proofs/'+stem+'SECOND_SATURATION_49}';s=s.replace(old,old+'\n\\input{research/proofs/'+stem+'ETA1_THREE_EXCEPTIONAL_FIBERS}');p.write_text(s)
p=Path('as4_plan_ja_20261024_v1.tex');s=p.read_text();s=s.replace('\\end{document}',r'''\paragraph{元の三つの特殊射影繊維の完了。}
$y=1$ 上の $x=2,-2,-5/2$ を、元の全候補からAS分類した。
$P$ 倍の一次式を元Pfaffianと全域十七三次式の有理数線形結合として示し、線形制限を反復した。
最初の二点では非零chart自体が空であり、第三点では既構成の $\mathcal B_{(-5/2,-3/2)}$ だけが残る。
既証の零chart分類と併せ、全AS同型類数はそれぞれ零、零、一、第三点の自己同型群はスカラーである。
特殊曲線全体と一般非零chartの網羅性は引き続き解析する。

\end{document}''');p.write_text(s)
p=Path('research/CLAIMS.json');d=json.loads(p.read_text());targets={'certificates/scalar_quarter_two_point_balanced_nondeg_form_II_strict_second_saturation_certificate.json','certificates/scalar_quarter_two_point_balanced_nondeg_form_II_simultaneous_surface_uniform_AS_certificate.json','certificates/scalar_quarter_two_point_balanced_nondeg_form_II_canonical_moduli_certificate.json','certificates/scalar_quarter_two_point_balanced_nondeg_form_II_global_u11zero_complete_certificate.json'};deps=[q['id']for q in d['claims']if any(e['path']in targets for e in q['evidence'])];assert len(deps)==4
d['claims'].append({'id':'C-SCALAR-QUARTER-TWO-POINT-BALANCED-NONDEG-FORM-II-ETA1-THREE-EXCEPTIONAL-FIBERS','title':'元のy1射影の三特殊繊維x2/-2/-5/2の完全AS分類','statement':'第二形式の元のP非零固定射影Q=b²+bc+x a²+yac、y=1においてx=2,-2のu11非零候補は空、x=-5/2では射影候補が唯一で既証B(-5/2,-3/2)に一致する。元792核/全495Pf/全域17三次式から、P倍一次式の元QQ所属恒等式を全34本再生。x2は7+5平面でu11零矛盾、x-2は6+5平面でP恒等零、x-5/2は3+8平面で一射影直線となり全Pf零/P非零と元十二係数一致を確認。D/L/Cを反転せず、既証零chart全分類により三非零xのu11零ASはない。全AS同型類数0,0,1、唯一族の完全不変量alpha5/3,beta-27/8、AutGm。特殊曲線全体/eta1全直線/一般非零chart被覆は主張しない。','proof_status':'proof_written','audit_status':'pending','computation_status':'passed','novelty_status':'unsearched','dependencies':deps,'issues':[],'evidence':[{'path':'research/proofs/'+stem+'ETA1_THREE_EXCEPTIONAL_FIBERS.tex','locator':'QBGd139–143; exact P-linear restriction and all candidate charts'},{'path':'code/verify_'+slug+'.py','locator':'Fresh original17 replay/34QQidentities/full linear changes/modelmatching PASS54.42s; no sampling or externalCAS at replay'},{'path':'research_inputs/'+slug+'.json','locator':'Pinned strict17/AS/moduli/zero-chart dependencies and compressed QQ witnesses'},{'path':'certificates/'+slug+'_certificate.json','locator':'Complete original AS counts0,0,1; noDLC unit assumption'}],'limitations':['Exactly three projection fibers only, not the entire eta=1 line or complete boundary curves.','Original general nonzero-chart coverage, independent audit, novelty research and global AS4 classification remain open.']});p.write_text(json.dumps(d,ensure_ascii=False,indent=2)+'\n')
