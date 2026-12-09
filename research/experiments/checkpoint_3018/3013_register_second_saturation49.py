from pathlib import Path
import json
slug='scalar_quarter_two_point_balanced_nondeg_form_II_second_saturation_49';stem='SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_FORM_II_'
for n in ['notes','paper']:
 p=Path('as4_'+n+'_ja_20261024_v1.tex');s=p.read_text();old='\\input{research/proofs/'+stem+'STRICT_SECOND_SATURATION}';s=s.replace(old,old+'\n\\input{research/proofs/'+stem+'SECOND_SATURATION_49}');p.write_text(s)
p=Path('as4_plan_ja_20261024_v1.tex');s=p.read_text();s=s.replace('\\end{document}',r'''\paragraph{指定開集合上の四十九本の三次必要式。}
$D=\xi^2-4\eta$, $L=\eta-\xi+1$, $C=9\eta-2\xi^2-\xi+1$ と置く。
$\xi\eta DLC\ne0$ の全標数零閉値で、元イデアルの二回目の飽和に含まれる
四十九本の独立な三次必要式を構成した。既証の十六本を含むので、商の次元は三十三以上である。
元の核と全Pfaffianから、十三本の四次所属、全行操作、全割切れと単位係数ブロックを厳密に再生した。
二回目コロンの全階数や候補の網羅性は未証明であり、三つの特殊曲線上の扱いも別途必要である。

\end{document}''');p.write_text(s)
p=Path('research/CLAIMS.json');d=json.loads(p.read_text());d['claims'].append({'id':'C-SCALAR-QUARTER-TWO-POINT-BALANCED-NONDEG-FORM-II-SECOND-SATURATION-49','title':'指定DLC開集合上の二回飽和に含まれる四十九本の独立三次必要式','statement':'D=xi²-4eta,L=eta-xi+1,C=9eta-2xi²-xi+1とし、R*=QQ[xi^±1,eta^±1,D^-1,L^-1,C^-1]上で元495四次PfaffianイデアルIの(I:u11²)3に四十九本の明示独立三次式を構成する。最初の十六本は既証U=(I:u11)3の基底。元792核/全Pfから、787元QQ履歴と13本u11*QがI5に属する恒等式、全609四次行/96零制限行/33三次像/49圧縮と単位上三角係数ブロックを再生。全xi*eta*D*L*C非零の標数零閉値で二回目コロン次元49以上、一次コロンとの商33以上。Pを反転せず、元u11非零候補には全49式の消滅が必要。二回目コロンの全階数49・飽和完了・候補被覆は主張しない。','proof_status':'proof_written','audit_status':'pending','computation_status':'passed','novelty_status':'unsearched','dependencies':['C-SCALAR-QUARTER-TWO-POINT-BALANCED-NONDEG-FORM-II-GLOBAL-PFAFFIAN-MODULES'],'issues':[],'evidence':[{'path':'research/proofs/'+stem+'SECOND_SATURATION_49.tex','locator':'QBGd134–138; explicit base open, second-colon membership and uniform rank lower bounds'},{'path':'code/verify_'+slug+'.py','locator':'Fresh original kernel/787DAG/13I5 identities/609+96DAG/33cubicimages/49unitblock and canonical manifests PASS338.15s'},{'path':'code/exact_DLC_parameter_polynomial.py','locator':'Exact native fixed-factor localization; onlyxi eta D L C units'},{'path':'research_inputs/'+slug+'.json','locator':'Pinned dependency/helper and compressed finite witness'},{'path':'certificates/'+slug+'_certificate.json','locator':'49independent second-colon cubics onDLCunits, noP inversion'}],'limitations':['Forty-nine is a lower bound and independent submodule, not the full second-colon rank.','Three base curves DLC=0 and original candidate completeness remain open.','Global AS4 classification, independent audit and novelty research remain open.']});p.write_text(json.dumps(d,ensure_ascii=False,indent=2)+'\n')
