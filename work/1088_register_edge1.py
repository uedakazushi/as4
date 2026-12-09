import json
from pathlib import Path
for f in('as4_notes_ja_20261024_v1.tex','as4_paper_ja_20261024_v1.tex'):
 p=Path(f);text=p.read_text();text=text.replace('\\input{research/proofs/SCALAR_QUARTER_FINITE_THREE_SIMPLE_EDGE0_COMPLETE}','\\input{research/proofs/SCALAR_QUARTER_FINITE_THREE_SIMPLE_EDGE0_COMPLETE}\n\\input{research/proofs/SCALAR_QUARTER_FINITE_THREE_SIMPLE_EDGE1_COMPLETE}');p.write_text(text)
p=Path('as4_plan_ja_20261024_v1.tex');t=p.read_text();k=t.rfind('\\end{document}');t=t[:k]+'''\\paragraph{非零持上げ辺方向旗の全分類。}
三単純点・非零辺旗を二変数開集合 $DE\\ne0$ の全族へ分類した。
全特殊値で同じ六イデアルKoszul濾過を厳密検査し、七つの原始有理所属・単位計算で全境界を覆った。
同型は明示対合の軌道で必要十分、固定直線上だけ自己同型群が
$\\mathbb G_m\\times C_2$ から $\\mathbb G_m\\times C_4$ へ拡大する。
長さ三の全三十一射影中二十八を処理した。残る二補空間と全面旗、
低長さ・空・正次元基点、独立監査と全体の完全分類は未了である。

'''+t[k:];p.write_text(t)
p=Path('research/CLAIMS.json');d=json.loads(p.read_text());d['claims'].append({'id':'C-SCALAR-QUARTER-FINITE-THREE-SIMPLE-EDGE1-COMPLETE','statement':'スカラー±iI,c0のU=<ab,ac,bc-ad,(b-a)d,cd,d²>を開平面DE!=0の二変数族H_(n,p)へ完全分類。D=(1-4n)^2-8np,E=1-6n+8n²-4np。同型必要十分は対合(n,p)->(n/D,2n+2n/D-p-2)の軌道。固定直線p=2n-1,n!=1/2でAut Gm×C4、他Gm×C2。七原始QQ再実行と全多変数localizedKoszulfiltrationで全係数・全境界・全特殊値を検証。','proof_status':'proof_written','audit_status':'pending','computation_status':'passed','novelty_status':'unsearched','dependencies':['C-SCALAR-QUARTER-FINITE-THREE-PROJECTION-GEOMETRY','C-SINGULAR-IDEAL-COLUMN-AUDIT','C-SCALAR-QUARTER-FINITE-THREE-SIMPLE-EDGE0-COMPLETE'],'issues':[],'evidence':[{'path':'research/proofs/SCALAR_QUARTER_FINITE_THREE_SIMPLE_EDGE1_COMPLETE.tex','locator':'Fullprimitivecoverage,explicitgraphpresentation,uniformmultivariateKoszulfiltration,fulliso/Aut'},{'path':'certificates/scalar_quarter_finite_three_simple_edge1_complete_certificate.json','locator':'SevenstrictQQreplays,allunitminors/colons,allgroupidentities'}],'limitations':['Otherthreefinite-threeprojections,length<=2,empty/positivebases,independentaudit,noveltysearch,andglobalclassificationremainopen.']});p.write_text(json.dumps(d,ensure_ascii=False,indent=2)+'\n')
p=Path('research/STATE.json');d=json.loads(p.read_text());d['migration_status']['remote_push']='success_main_d57b1db';cp=d['last_checkpoint'];cp['verified_remote_sha']='d57b1db089cbd4d68225df5b5a68c823ec99aca6';cp['last_successful_push_at_utc']='2026-10-29T00:11:10Z';cp['kind']='simple_edge1_complete';cp['summary']='長さ三31中28完了/3残。非零辺旗を開平面DE!=0の二変数族へ全分類。全7原始QQ/全多変数Koszul/全対合iso/固定直線上AutGm×C4、他Gm×C2。';cp['next_action']='Finish fullflag usingS3orbitv2rank6;lowzero/v2oneGFunit→QQreplay. v0one orderedtoruscharts GFoff3 proper finitepoints,off2 pending;others10unit. Two complement lambda2/lambda3 remain.';cp['verification'].append('1084 simpleedge1 complete verifier PASS:sevenprimitiveQQ,allprincipalplane filtration,explicitgraph,fullinvolution/Aut.1089 PDF pending.');cp['save_status']='Active28/31finite-threeprojections proofwritten,auditpending;threePDFrebuildpending;globalclassificationopen.';p.write_text(json.dumps(d,ensure_ascii=False,indent=2)+'\n')
p=Path('research/HANDOFF.md');p.write_text(p.read_text()+'''\n\n## 2026-10-29 00:16UTC 非零辺旗全分類28/31
前pushd57b1db089cbd4d68225df5b5a68c823ec99aca6は00:11頃remoteACK済。1084本番verifier全PASS、七原始QQ+全principalplaneKoszul+六graphrelations+全対合/Aut。新TeX SIMPLE_EDGE1_COMPLETEとCLAIMS登録済、PDF再生成へ。
全H_(n,p) domainD*E!=0。対合iota=(n/D,2n+2n/D-p-2)、D'=1/D,E'=E/D。fullstabはdiag(t,t,δ,δ)、Ga(a+d,b-d)、J:(a,b,c,d)->(b,a,-c+d,d)。正規形v8zeroでJ後もzero、v1nonzero⇒Ga必ずzero。diag不変ratio(n,p)、Jでiota、z²=-1/Dのdiag(1,1,z,z)*Jが明示iso。固定線p=2n-1,n!=1/2、J*=diag(1,1,i,i)*Jはorder4、squareflipcd。Aut固定線Gm×C4、他Gm×C2、n0p=-1も漏れ無し。
全7primitiveはv0one/v1zero/v5zero unit、v1one/v8zero10coretargets、bothzeroでv2one/v6zero unit、v4half/v6one後3Gaunit、v2zero/v4one/v6zero/Toneunit。x=m+2nnonzeroはPfのfactor、rzeroなら実d²。全case/Pfadj/Ga/toruschecked。
1085fullflag S3でv2orbitspanは全6weight(3,1)を覆う(rank6,pivots2,3,5,7,8,10)、low(v0,v1,v6)はsignedpermutation。従ってlowzero/v2oneのQQunitが取れれば、全lowzeroはP0で排除。1086GFv0oneのorderedoff[2,3,5,7,8,10,4,9,11,13,12,14]はoff3proper(16polys,dim0)、後10unit、off2計算中。off3basisはwork/1086...に保存、QQ再実行して有限点の正則性/成長を判定する。lambda2v0oneGFbasis161(dim2)は複雑、低次eq抽出1087は探索のみ。
''')
