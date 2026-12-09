from pathlib import Path
import json
slug='scalar_quarter_two_point_balanced_nondeg_form_II_y_v11_nonzero_complete';proof='SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_FORM_II_Y_V11_NONZERO_COMPLETE';cid='C-SCALAR-QUARTER-TWO-POINT-BALANCED-NONDEG-FORM-II-Y-V11-NONZERO-COMPLETE'
r=json.loads(Path('certificates/'+slug+'_certificate.json').read_text());assert r['status']=='PASS_COMPLETE_V11_NONZERO_ORIGINAL_CANDIDATE_CHART'
p=Path('research/proofs/'+proof+'.tex');t=p.read_text().replace('ここでは最後に第十列へ第四列の $3/4$ 倍と第八列を加える操作も $T$ に含める。','列番号は零始まりとし、最後に列10へ列4の $3/4$ 倍と列8を加える操作も $T$ に含める。');t=t.replace(' v_3&=\\frac{v_5+v_6-1}{z},&&&\n v_0&=-\\frac{14v_8^2+18v_8v_{10}+5v_{10}^2+34v_3-2r}{7}.\n \\tag{QBGd34}\n\\end{align*}', ' v_3&=\\frac{v_5+v_6-1}{z}.\n\\end{align*}\n\\[\n v_0=-\\frac{14v_8^2+18v_8v_{10}+5v_{10}^2+34v_3-2r}{7}.\n \\tag{QBGd34}\n\\]');p.write_text(t)
for name in ['as4_notes_ja_20261024_v1.tex','as4_paper_ja_20261024_v1.tex']:
 p=Path(name);t=p.read_text();mark='\\input{research/proofs/SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_FORM_II_Y_FOUR_CYCLE_UNIFORM_AS}';assert t.count(mark)==1;t=t.replace(mark,mark+'\n\\input{research/proofs/'+proof+'}');p.write_text(t)
p=Path('as4_plan_ja_20261024_v1.tex');t=p.read_text().replace('\n\\end{document}','''
\\paragraph{追加compact座標非零チャートの全候補被覆。}
非零 $ac$ 補正で $u_{11}\\ne0$ の全 $P$ 非零巡回候補を、上の $B_r$ に完全帰着した。
元のPfaffianから四十六二次必要条件を有理係数恒等式として認証し、
十一個の正規形条件を百一個の係数多項式による所属恒等式で導いた。
全pivotの積 $112z^5$ により、非零補正の全特殊値を扱える。
固定射影で二候補、二つの例外軌道では一候補となり、すべてAS正則である。
残る $u_{11}=0$ チャートと一般補正、他配置・全体分類・独立監査を続ける。

\\end{document}''');p.write_text(t)
p=Path('research/CLAIMS.json');d=json.loads(p.read_text());assert len(d['claims'])==596;ids={c['id']for c in d['claims']};assert cid not in ids
d['claims'].append({'id':cid,'title':'非零ac補正のcompact u11非零チャートの全候補・全AS4分類','statement':'Q=b²+bc+z ac、z非零、元compact u11非零・P非零の全階数六巡回候補は、最高テンソルのスカラーを除きB_r、r²=-4z、r(r³−8)(3r³+8)非零に尽くされる。46個の元P*q=ΣQQ*Pf8*v_j*z^eと11個の正規形所属恒等式（101非零係数）、pivot積112z^5、元12座標回復から全特殊値を被覆。全候補はAS4、固定zで通常二類、z³=-1または-1/9で一類。このチャート内の個数でありu11零は未分類。全iso rprime³=r³、Aut Gm。','proof_status':'proof_written','audit_status':'pending','computation_status':'passed','novelty_status':'unsearched','dependencies':['C-SCALAR-QUARTER-TWO-POINT-BALANCED-NONDEG-UNIFORM-KERNELS','C-SCALAR-QUARTER-TWO-POINT-BALANCED-NONDEG-FORM-II-Y-FOUR-CYCLE-UNIFORM-AS'],'issues':[],'evidence':[{'path':'research/proofs/'+proof+'.tex','locator':'QBGd31–34; original Pfaffian necessities, normalized chart membership, triangular unit recovery, all special parameters'},{'path':'code/verify_'+slug+'.py','locator':'Fresh full cyclic kernel, 46 exact original QQ identities, 11 exact source lifts, all original compact coordinates and P; no external CAS/GF replay dependency'},{'path':'research_inputs/'+slug+'.json.gz','locator':'Literal all 82800 witness coefficients, unimodular basis, 101 normalized target lift terms'},{'path':'certificates/'+slug+'_certificate.json','locator':'PASS complete original u11-nonzero chart exact replay20.65s'},{'path':'code/verify_scalar_quarter_two_point_balanced_nondeg_form_II_y_original_necessities.py','locator':'Independent smaller two-identity and Pz-boundary polynomial replay3.70s'}],'limitations':['The original u11=0 chart, other corrections/configurations and global classification remain open.','Proof and exact computation are recorded; independent audit and novelty review remain pending.']})
for c in d['claims']:
 if c['id'].endswith('Y-FOUR-CYCLE-UNIFORM-AS'):
  c['limitations']=[x.replace('No claim that this family and the previous constructed family cover all candidates on the fixed/general y projection.','The subsequent u11-nonzero-chart theorem proves candidate completeness on that chart; original u11=0 and the fixed/general y total coverage remain separate.')for x in c['limitations']]
p.write_text(json.dumps(d,ensure_ascii=False,indent=2)+'\n')
p=Path('README.md');p.write_text('''2026-10-31 JST: 非零ac補正の元compact u11非零チャートを全分類。元Pfaffianから46二次必要条件と11正規形所属恒等式をQQで認証し、全P非零候補が既証B_rに尽くされることを証明した。全候補AS4、固定zで二類（z³=-1,-1/9では一類）、全iso/Autも確定。597主張。u11零、他補正・全体分類・独立監査は未完了。

'''+p.read_text())
p=Path('research/TASKS.md');p.write_text(p.read_text()+'''\n2026-10-31: 非零ac補正のu11非零全候補をB_rに完全帰着。46元QQ恒等式（各1800項）、11所属恒等式（101係数）、pivot112z5、元全12座標とPを厳密再生。次はu11零チャートの候補を平面二次分岐に還元し、元双対/Koszul性/全特殊値を調べる。全体分類・監査は継続。
''')
