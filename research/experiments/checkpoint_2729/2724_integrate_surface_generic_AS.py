from pathlib import Path
import json,hashlib
slug='scalar_quarter_two_point_balanced_nondeg_form_II_simultaneous_surface_generic_AS';proof='SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_FORM_II_SIMULTANEOUS_SURFACE_GENERIC_AS';cid='C-SCALAR-QUARTER-TWO-POINT-BALANCED-NONDEG-FORM-II-SIMULTANEOUS-SURFACE-GENERIC-AS';report=json.loads(Path('certificates/'+slug+'_certificate.json').read_text());assert report['status']=='PASS_ORIGINAL_SIMULTANEOUS_SURFACE_GENERIC_AS_FINITE_PREMISES';assert report['input_sha256']==hashlib.sha256(Path('research_inputs/'+slug+'.json').read_bytes()).hexdigest()
for name in ['as4_notes_ja_20261024_v1.tex','as4_paper_ja_20261024_v1.tex']:
 p=Path(name);t=p.read_text();mark='\\input{research/proofs/SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_FORM_II_SIMULTANEOUS_CURVE_GENERIC_AS}';assert t.count(mark)==1;t=t.replace(mark,mark+'\n\\input{research/proofs/'+proof+'}');p.write_text(t)
p=Path('as4_plan_ja_20261024_v1.tex');t=p.read_text().replace('\n\\end{document}','''
\\paragraph{同時補正の二パラメータ族。}
五つの厳密な固定パラメータ曲線から二変数の係数を提案し、
元の二変数多項式環で十五Pfaffian・二百五十六巡回係数を完全検証した。
$y=(x^2-r^2)/4$ の明示二パラメータ族は $x=0$ の既証 $B_r$ 軸を丸ごと含み、
幾何学的一般点は有限平坦双対とbar複体比較によりKoszul AS正則である。
AS元の全同型条件は $(x',r')=(\\zeta^2x,\\zeta^2r)$、$\\zeta^3=1$ で、
同型不変量は $x/r,r^3$、全自己同型群はスカラーとなる。
全許容閉値正則性、一般同時補正の全候補被覆と全体分類・監査は引き続き調べる。

\\end{document}''');p.write_text(t)
p=Path('research/CLAIMS.json');d=json.loads(p.read_text());assert len(d['claims'])==599;ids={c['id']for c in d['claims']};deps=['C-SCALAR-QUARTER-TWO-POINT-BALANCED-NONDEG-FORM-II-Y-FOUR-CYCLE-UNIFORM-AS','C-SCALAR-QUARTER-TWO-POINT-BALANCED-NONDEG-FORM-II-SIMULTANEOUS-CURVE-GENERIC-AS','C-SCALAR-QUARTER-TWO-POINT-BALANCED-NONDEG-UNIFORM-KERNELS','C-SCALAR-QUARTER-TWO-POINT-BALANCED-NONDEG-Q-ATLAS'];assert all(c in ids for c in deps)
d['claims'].append({'id':cid,'title':'同時二補正の明示二パラメータ族・幾何学的一般AS4・AS元の全同型','statement':'Q=b²+bc+x a²+(x²-r²)ac/4の明示十二有理座標族B_(x,r)を構成。H1=(x+3r)(x²-r²)-8、H2=(x+r)(x-r)²-8、全r(x²-r²)H1H2非零で元rank6巡回候補、P=r²H1H2^4/[32(x+r)^5(x-r)^6]、正則六関係を持つ。二変数元15Pf/256巡回/余因子逆行列/軸x0=B_r全12座標/曲線r−1=599を厳密再生。既証(0,-1)から有限平坦双対/bar複体で幾何学的一般点Koszul AS4を証明。AS元同士iso iff (xprime,rprime)=(zeta²x,zeta²r),zeta³=1、同値にxprime/rprime=x/rとrprime³=r³。全AutGm。全閉値正則性や全候補被覆・既約成分性は未主張。','proof_status':'proof_written','audit_status':'pending','computation_status':'passed','novelty_status':'unsearched','dependencies':deps,'issues':[],'evidence':[{'path':'research/proofs/'+proof+'.tex','locator':'QBGd47–51; exact surface, regular rank6 graph, finite-flat generic AS argument, complete conditional AS-member isomorphisms'},{'path':'code/verify_'+slug+'.py','locator':'Fresh original two-variable15Pf/256cyclic, exact P, Pfaffian cofactor inverse, whole AS axis/599curve alignment, intrinsic r recovery and all weights; no interpolation in replay'},{'path':'research_inputs/'+slug+'.json','locator':'All12 exact numerator/denominator polynomials and pinned original/AS-axis/curve dependencies'},{'path':'certificates/'+slug+'_certificate.json','locator':'PASS exact finite premises with scope limitations; all-closed candidate regularity distinct from AS regularity'}],'limitations':['All-closed AS regularity off the already proved x0 axis is not established.','No complete simultaneous-parameter candidate coverage or irreducible-moduli-component claim.','Global AS4 classification, independent audit and novelty research remain open.']});p.write_text(json.dumps(d,ensure_ascii=False,indent=2)+'\n')
p=Path('README.md');p.write_text('''2026-10-31 JST: 同時二補正Q=b²+bc+x a²+(x²−r²)ac/4の明示二パラメータ族を構成。元の二変数多項式恒等式で15Pf/256巡回/P因数分解・正則余因子逆行列を検証し、既証AS軸から幾何学的一般点Koszul AS4を証明した。AS元の全同型は(xprime,rprime)=(zeta²x,zeta²r),zeta³=1、AutGm。600主張。全閉値AS・同時補正全候補被覆・既約成分性・全体分類・独立監査は未完了。

'''+p.read_text())
p=Path('research/TASKS.md');p.write_text(p.read_text()+'''\n2026-10-31: 同時補正の明示二パラメータ族B_(x,r)を元二変数多項式恒等式から構成。x0=B_r全軸、r−1=599曲線を確認し、一般点Koszul AS4とAS元の全iso有限mu3作用/AutGmを証明。600主張、全閉値正則性・全候補被覆・全体分類と監査を継続する。
''')
