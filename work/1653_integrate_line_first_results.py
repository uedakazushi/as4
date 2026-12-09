from pathlib import Path
import json
for name in ('as4_notes_ja_20261024_v1.tex','as4_paper_ja_20261024_v1.tex'):
 p=Path(name);t=p.read_text();needle='\\input{research/proofs/SCALAR_QUARTER_ZERO_COMMUTATORS_LINE_PROJECTION_GEOMETRY}';assert t.count(needle)==1;p.write_text(t.replace(needle,needle+'\n\\input{research/proofs/SCALAR_QUARTER_ZERO_COMMUTATORS_LINE_FIRST_RESULTS}'))
p=Path('as4_plan_ja_20261024_v1.tex');t=p.read_text();needle='\\end{document}';p.write_text(t.replace(needle,r'''\paragraph{直線基点五射影の最初の判定。}
二変数対称汎関数が階数二の射影は、479原始四次PfaffianとSS可逆条件の有理数上の単位計算で全排除した。
階数一で混合剰余が非零の射影には、全四つのPBW重なりとFrobenius対合を持つ正則例を得た。
従って零交換子層にも正次元可換基点を持つAS正則対象が存在する。
残る四射影の全候補、正則性と全同型の分類は未完了である。

'''+needle))
p=Path('research/CLAIMS.json');x=json.loads(p.read_text());base='C-SCALAR-QUARTER-ZERO-COMMUTATORS-LINE-'
for slug,title in [('binary_ranktwo_excluded','BINARY-RANKTWO-EXCLUDED'),('pbw_example','PBW-EXAMPLE')]:
 ident=base+title;assert all(c['id']!=ident for c in x['claims']);x['claims'].append({'id':ident,'statement':('Q2直線射影は全排除。全479原始PfaffianとSS可逆条件が有理数上で単位。'if slug.startswith('binary')else'Q11直線射影にスカラー中山iI・実交換子零のPBW AS4正則例が存在。全四diamondとFrobenius対合を検証。'),'proof_status':'proof_written','audit_status':'pending','computation_status':'passed','novelty_status':'unsearched','dependencies':[base+'PROJECTION-GEOMETRY'],'issues':[],'evidence':[{'path':'research/proofs/SCALAR_QUARTER_ZERO_COMMUTATORS_LINE_FIRST_RESULTS.tex','locator':title},{'path':'certificates/scalar_quarter_zero_commutators_line_'+slug+'_certificate.json','locator':'1650 exact QQ unit'if slug.startswith('binary')else'1652 all four PBW diamonds and exact top pairings'}],'limitations':['Whole remaining four-projection classification, algebra isomorphisms, independent audit and global AS4 goal remain incomplete.']})
p.write_text(json.dumps(x,ensure_ascii=False,indent=2)+'\n')
p=Path('research/STATE.json');x=json.loads(p.read_text());x['migration_status']['local_exact_verification']='1644fivec0lineprojectionorbits/fullQQkernelsPASS;1650Q2all479QQunitPASS;1652Q11PBWexistencePASS;1654PDFpending'
c=x['last_checkpoint'];c['kind']='milestone_c0_line_five_projection_geometry_one_exclusion_and_PBW_existence';c['summary']='正次元c0基点は一意直線を含み、全六次元射影を五GL4軌道へ帰着。1644全核17/20/17/20/18と全256式PASS。1650Q2は479原始八次Pfaffian+SS可逆QQ単位で全排除。1652Q11具体例は全四PBWdiamond+Frobenius14641で全次数AS4存在。有限長三31分類は既完了。全残四射影・低長さ/空・全体分類と独立監査は未完了。1654三PDF更新予定。'
c['next_action']='Q11 complete-candidate reduction:1647full-Pf QQ discovery basis dim7, linear necessary v12=v1=0,v13=-v15,2v9-v15=0 and v15*v16=0. cd-growth front=[v9,-v2/2-v6],not both zero or free two-generator quotient. On v9!=0 normalizev9=1, v15=2,v16=0,v4=-2v7,2v2=-3v6; explore stabilizer reducing remaining params. All necessary targets MUST get fresh strict original fullPf QQ replay;1647basis is discovery only. Other Q01/Q02/Q10 fullun-gaugedGB75sec timeoutsnotobstruction. Can use same cdfront linearforms v7/v14,etc to cutcharts. 1654PDF rebuild then diagnostics/sync;pushdeadline14:01:07UTC fromlastd30710a13:31:07UTC.'
c['verification'].extend(['1644fullfiveprojectiongeometryandallQQkernelsPASS.','1650Q2all479primitivequartics+SSsaturationstrictQQunitPASS.','1651PBWcyclecheckfailedunexpandedcomplexentrycomparisononly;1652expandedall256identitiesandfourdiamondsPASS.','1643border-onlyfiveQQ90sectimeout;1647fullPfQ11discoverydim7,Q2unit;otherthree75sectimeouts. No formal claim from discovery GB alone.'])
p.write_text(json.dumps(x,ensure_ascii=False,indent=2)+'\n')
p=Path('research/HANDOFF.md');t=p.read_text();p.write_text('''## Milestone 2026-10-29 13:57 UTC: c0 positive-dimensional base FIVE projections + Q2 excluded + Q11 PBW existence

1644 permanent full QQ geometry/kernel verifier PASS: all six-dimensional quadratic spaces with positive-dimensional projective base contain a UNIQUE line and exactly five normal forms Q2,Q10,Q11,Q01,Q02. Full cyclic kernels17,20,17,20,18; all256constraints/freecoordinates exact; invariant signatures separate GL4orbits. 1650 strict ORIGINAL all479Pfaffians+SSinvertibilityQQunit excludes entireQ2. 1652 Q11 example v0=v9=1,v13=-2,v15=2 has all4PBWdiamonds/topranks14641=>AS4, notjustfiniteHilbert. Relations ba=-iab,ca=iac,da=iad,cb=-bc+2a²,db=-bd,dc=cd-ib². Base reducedline a=b=0. Full remaining4candidate/projection/iso/Aut classification is OPEN; independent audits/globalgoal OPEN.

1646 geometry-onlyall3PDFbuilt. **1654 new first-results threePDF rebuild pending/active**; verify diagnostics and sync. Last successfulpush d30710a13:31:07UTC, deadline14:01:07UTC; checkpoint before deadline even ifPDFactive(exclude PDFs then followup sync). DoNOTstage26unrelatedcy_*timingchanges; doNOTtrim.sing exactbytes.

Next promising Q11 whole classification:1647 full primitivePfaffianQQ discoveryGB dim7. Linear necessary targets v12=v1=0,v13=-v15,2v9-v15=0,v15*v16=0. cdfront=[v9,-v2/2-v6] cannotbothzero forregularity(free2quotient). v9one =>v15=2,v16=0,v4=-2v7,2v2=-3v6. Need FRESH strict QQ target replays; 1647 discoverybasis alone notformal claim. Stabilizer ofQ11 likelydim7; use4 additive and3 torus directions to reduce thisbranch. Otherlineprojections un-gaugedGB75sectimeout; nextshortcdfrontcharts. Lowlength probes1640 eight exact fixedU kernels: empty6 PSSzero;one9 PSSnonzero;two12 PSSnonzero forrandom; no exhaustiveclassificationclaims. Sparse ±1support<=4 line search1645all5found0, butQ11 validcoeffsinclude2 so doesnotexcludeanything. 1642 CASinputfractionprintedafterexponent causedparserFAIL, quarantined;1643clearedintegeradapter valid buttimeouts. 1651 PBWmatrixliteralcomparefailedsolelyunexpandedcomplexentries,1652correctedexpandedall256PASS. Continue globalgoal;donotreopenfinite-three31.

'''+t)
p=Path('README.md');p.write_text('2026-10-29 13:57UTC: 実交換子零・正次元基点の全対称射影を五型へ帰着し、全巡回核を厳密検証。一型は全排除、別型では全次数PBW AS正則例の存在を証明した。残る四型の全分類と低長さ・空基点、全体分類・独立監査は継続中。\n\n'+p.read_text())
