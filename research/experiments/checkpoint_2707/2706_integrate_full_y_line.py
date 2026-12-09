from pathlib import Path
import json
slug='scalar_quarter_two_point_balanced_nondeg_form_II_y_line_complete';cid='C-SCALAR-QUARTER-TWO-POINT-BALANCED-NONDEG-FORM-II-Y-LINE-COMPLETE';r=json.loads(Path('certificates/'+slug+'_certificate.json').read_text());assert r['status']=='PASS_COMPLETE_AC_CORRECTION_LINE_ALL_CLOSED_AS4_CLASSIFICATION'
for name in ['as4_notes_ja_20261024_v1.tex','as4_paper_ja_20261024_v1.tex']:
 p=Path(name);t=p.read_text();mark='\\input{research/proofs/SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_FORM_II_Y_V11_NONZERO_COMPLETE}';assert t.count(mark)==1;t=t.replace(mark,mark+'\n\\input{research/proofs/SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_FORM_II_Y_V11_ZERO_CANDIDATES}\n\\input{research/proofs/SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_FORM_II_Y_LINE_COMPLETE}');p.write_text(t)
p=Path('as4_plan_ja_20261024_v1.tex');t=p.read_text().replace('\n\\end{document}','''
\\paragraph{単独ac補正直線の全分類。}
残る $u_{11}=0$ の全候補も、既知の $A_z$ と二次曲線上の $E_{r,h}$ に完全帰着した。
後者の全関係を可逆な生成元変換で有理パラメータへ降下し、
元の六関係の厳密な六次元を $88$ と計算した。
全係数が正則な自由テンソル上の関係行列へ戻すことで、全閉値で六次元が
$88$ 以上となり、所要値 $84$ を持たないことを証明した。
従ってこの補正直線のAS正則類は $A_z$ と許容な $B_r$ に尽くされ、
全特殊値、同型、自己同型群まで完了した。
固定非零射影で通常三類、$z^3=-1,-1/9$ で二類、基準射影で一類となる。
次は同時に複数の補正を持つ第二形式と、他配置・全体の網羅性・独立監査へ進む。

\\end{document}''');p.write_text(t)
p=Path('research/CLAIMS.json');d=json.loads(p.read_text());assert len(d['claims'])==597;ids={c['id']for c in d['claims']};deps=['C-SCALAR-QUARTER-TWO-POINT-BALANCED-NONDEG-FORM-II-Y-V11-NONZERO-COMPLETE','C-SCALAR-QUARTER-TWO-POINT-BALANCED-NONDEG-FORM-II-Y-FOUR-CYCLE-UNIFORM-AS','C-SCALAR-QUARTER-TWO-POINT-BALANCED-NONDEG-FORM-II-Y-AS-FAMILY','C-SCALAR-QUARTER-TWO-POINT-BALANCED-NONDEG-FORM-II-BASE-COMPLETE'];assert all(x in ids for x in deps)
d['claims'].append({'id':cid,'title':'第二形式の単独ac補正直線の全閉値AS4・全同型・全自己同型の完全分類','statement':'Q=b²+bc+z acの元P非零枠内の全AS4はA_z（全z）とB_r（z=-r²/4、r(r³−8)(3r³+8)非零）に尽くされる。u11零チャートの全候補をAとh²=r³(16−r³)上のEへ帰着し、Eは可逆生成元降下と有理化後に一般H0..6=[1,4,10,20,35,56,88]。元7680x4096六次関係行列の一般階数4008から全閉値dimA6>=88>84として全排除。固定zのAS類はz0で1、非零通常3、z³=-1,-1/9で2/中山符号。全iso A:zprime³=z³、B:rprime³=r³、族間非同型。Aut A0はGm×mu3、他はGm。','proof_status':'proof_written','audit_status':'pending','computation_status':'passed','novelty_status':'unsearched','dependencies':deps,'issues':[],'evidence':[{'path':'research/proofs/SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_FORM_II_Y_V11_ZERO_CANDIDATES.tex','locator':'QBGd35–38: all original zero-chart candidate fibers,297 polynomial lifts, actual P norm, generic finite Frobenius actual dual'},{'path':'research/proofs/SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_FORM_II_Y_LINE_COMPLETE.tex','locator':'QBGd39–42: invertible presentation rationalization, exact H6, uniform original-matrix rank upper bound and complete classification'},{'path':'code/verify_'+slug+'.py','locator':'Fresh original zero-chart replay, all96 transformed relation coefficients, all denominators, exact rational generic H6=88; no GF/CAS dependency'},{'path':'code/verify_scalar_quarter_two_point_balanced_nondeg_form_II_y_v11_zero_candidates.py','locator':'Fresh46 original necessary quadrics,297 zero-chart lifts, all15Pf/rank6/cyclic256/all closed relation regularity, actual dual146410'},{'path':'research_inputs/'+slug+'.json','locator':'Pinned full original zero-chart input and rationalized literal six-relation matrix'},{'path':'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_II_y_v11_zero_candidates.json.gz','locator':'Literal297 original source polynomial coefficients and pinned original46-identity input'},{'path':'certificates/'+slug+'_certificate.json','locator':'PASS complete all-closed ac-line54.84s including original zero-chart dependency replay'},{'path':'certificates/scalar_quarter_two_point_balanced_nondeg_form_II_y_v11_zero_candidates_certificate.json','locator':'PASS all closed original candidate atlas; generic actual finite Frobenius dual remains distinct from Koszulity'}],'limitations':['Only the single ac-correction line in the stated second-form P-unit framework; simultaneous/general corrections and global classification remain open.','Independent mathematical audit and novelty research remain pending.']})
for c in d['claims']:
 if c['id'].endswith('Y-V11-NONZERO-COMPLETE'):
  c['limitations']=[x.replace('The original u11=0 chart, other corrections/configurations and global classification remain open.','The original u11=0 chart is settled by the subsequent full ac-line theorem; simultaneous/general corrections and global classification remain open.')for x in c['limitations']]
 if c['id'].endswith('Y-FOUR-CYCLE-UNIFORM-AS'):
  c['limitations']=[x.replace('original u11=0 and the fixed/general y total coverage remain separate.','the subsequent full ac-line theorem also settles original u11=0; simultaneous/general corrections remain separate.')for x in c['limitations']]
p.write_text(json.dumps(d,ensure_ascii=False,indent=2)+'\n')
p=Path('README.md');p.write_text('''2026-10-31 JST: 第二形式Q=b²+bc+z acの単独ac補正直線を全閉値で完全分類。全AS4は既証A_zと許容B_rに尽くされ、全特殊値・全同型・全Autまで確定した。残余二次曲線候補は、元の関係の有理化後の厳密H6=88と全閉値dimA6>=88>84で排除。固定zで基準1類、非零通常3類、z³=-1,-1/9で2類/中山符号。598主張。一般同時補正・他配置・全体分類・独立監査は未完了。

'''+p.read_text())
p=Path('research/TASKS.md');p.write_text(p.read_text()+'''\n2026-10-31: 単独ac補正直線の全AS4分類を完了。零u11チャート全候補をAと二次曲線Eへ帰着し、Eは有理化した元六関係の厳密六次元88、全係数正則な元自由テンソル関係行列の一般階数4008により全閉値で所要84を排除。A/B全許容閉値・全同型・全Autと合わせ全zを被覆。次はx a²+z ac同時補正とその他一般補正、他配置・全体分類・独立監査へ進む。
''')
# The candidate-only verifier records its own limited scope; point readers to the proved dependent exclusion.
p=Path('code/verify_scalar_quarter_two_point_balanced_nondeg_form_II_y_v11_zero_candidates.py');t=p.read_text().replace("'Koszulity and all closed AS status of the quadratic-curve family remain unproved.'", "'This verifier proves candidates and a generic finite dual only; the dependent y_line_complete verifier and written rank-specialization proof exclude the curve from the target AS4 class.'");p.write_text(t)
p=Path('certificates/scalar_quarter_two_point_balanced_nondeg_form_II_y_v11_zero_candidates_certificate.json');d=json.loads(p.read_text());d['limitations']=[x.replace('Koszulity and all closed AS status of the quadratic-curve family remain unproved.','This verifier proves candidates and a generic finite dual only; the dependent y_line_complete verifier and written rank-specialization proof exclude the curve from the target AS4 class.')for x in d['limitations']];p.write_text(json.dumps(d,indent=2)+'\n')
