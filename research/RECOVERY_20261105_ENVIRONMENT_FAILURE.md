# 復旧確認: 2026-11-05

実行環境が復旧し、ローカルの主張785一式を回収した。599入力pinと三PDFハッシュを再照合してPASS。救済二コミットを通常fast-forwardで取り込み、785一式とこの確認を含めて通常保存する。最新の作業状態は STATE.json と HANDOFF.md を優先する。以下は環境切断時の履歴と再生成手順である。

---

# 実行環境切断からの復旧記録 — 2026-11-05 11:38 UTC

完全分類は未達。これは実際の環境障害に備えた復旧記録であり、主張785の証明書・PDF一式をリモートへ保存できたという記録ではない。

## 保存境界と障害

- 最後に通常の commit/push とリモート先端の一致を確認した数学チェックポイントは `9a98865c674f53e1bb17dce8e06fd5742c0adb84`、2026-11-05T11:08:51Z。正式784、599ではなく571pinsの閉条件付き標識定理、PDF50/1384/1381がその時点で保存されている。
- その後、ローカル /workspace/as4 の main で主張785を完成・登録し、PDF三本の最終QAまで完了した。最後の通常の commit 操作を始めようとしたところ exec-server transport disconnected となり、環境が unavailable に変わった。再試行の読み取りも「No usable execution environment is available」。そのため新しい通常 commit/push は成功未確認。
- GitHub connector の compare_commits によって、救済記録作成直前の main は上記9a98865cと identical (ahead/behind 0) と確認した。したがって785のファイル一式はまだリモート main にない。
- 環境 status の制御面は running/connected と返すが、実行環境の readiness と実際のシェル利用可能性を意味しない。再起動の callable tool は発見できなかった。権限や認証設定は変更していない。
- この文書のみ、ユーザーが継続的な main 保存を明示許可した範囲で GitHub contents API によって救済保存する。PR/force push/Actions/外部メッセージは使わない。既存の数学ファイルを不完全に上書きしない。

## 復旧後に最初にすること

1. この文書と AGENTS.md、research/STATE.json、research/HANDOFF.md を読む。古い HANDOFF は784時点なので、この文書の保存境界を優先する。
2. /workspace/as4 が復元したら git status とログ、未保存ファイルを確認する。最新のローカル証明・PDF・証明書・6598引継ぎは切断直前にファイルへ書き終えてある。通常 commit 自体は実行開始失敗なので、保存済みと仮定しない。
3. リモートにこの救済記録の追加コミットがある。ローカルが9a98865cのままでも force/reset で履歴や未保存変更を捨てない。未保存成果を保持して通常の fast-forward/安全な統合で一致させる。
4. ローカル成果が残れば新入力599pinsを全照合し、既存の最終PDF QAのハッシュと三PDFを確認して、主張785と全ファイルを通常commit/pushする。新しい wrapper をむやみに再実行して古い runtime certificate のpinを壊さない。
5. ローカル成果が失われた場合、下記の数学と再生成手順から785を再構築する。証明書・PDF・整数係数リテラルがないまま、リモート CLAIMS の784を785へ昇格させない。
6. 保存後は次の元九座標 B 必要性に進む。完全分類・元候補の全包含はまだ未解決。通常の途中確認は不要。

## ローカルで完了した785の正確な範囲

First-I double-root coefficients x=r²+2/r, y=2r+r^-2, t=T, κ=r³, τ=T²。
S=κτ(κ²−1)(τ−4) !=0 の全閉係数を扱う。

**元の大域核・選択P可逆・階数六chartの候補が固定した六表示G6の像に属すると仮定すれば、その候補は既知の元の単純根標識平面に入り、対象AS代数ではない。** K=0を仮定せず、κ=-1/2も含む。全根と両中山符号を含む。

固定六表示への全元候補の包含は依然として仮定。元構成一次式L、追加三式Aの全閉必要性、A行の階数落ちでの全候補の包含、別P零chart、対象全体の網羅性、全同型判定、独立監査、新規性は未完。点数・被約性の新しい主張はない。

新slug:
scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_closed_flat_six_exclusion

ローカルファイル:
- code/first_I_double_cubic_closed_flat_six.py
- code/verify_<slug>.py
- research_inputs/<slug>.json — 最終599pins
- certificates/<slug>_certificate.json
- research/proofs/<SLUG_UPPER>.tex — QBDCF1..10
- research/experiments/checkpoint_6578 — 最終ソース・11個のK用リテラルと4個の半係数用リテラル
- research/experiments/checkpoint_6593 — 原稿/PDFQA/登録コード
- research/experiments/checkpoint_6598 — 全途中結果と次の実行手順
- work/6589_fresh_closed_flat_six_including_half_verification.txt

最終独立scratch統合検証:
PASS_FIXED_FLAT_SIX_ALL_CLOSED_BIVARIATE_BASE_GLOBAL_J_NECESSARY_AND_ORIGINAL_CANDIDATES_NON_AS
75.76212245700299秒、599pins。検証時に外部CAS/FireFlyを呼ばない。

ローカルでは CLAIMS を784→785へ登録済み、proof_written/computation_passed、audit_pending/novelty_unsearched。
三PDFの最終ページ数は50/1385/1382。参照安定、著者空欄、overfull hboxは既存基準0/3/3。
実際に目視したnotes1300..1304、plan49/50。QBDCF1..10、全証明・前後・計画が見えており、数式の切れや重なりなし。
最終QA: work/6591_closed_flat_six_PDF_QA.json と work/6591_closed_flat_six_visual_QA.json。
登録: work/6593_register_closed_flat_six.py、ログ6593_registration.txt。
make check と git diff --check も切断直前にPASS。

初回PDFは v_0-left のバックスラッシュ欠落で停止し、修正後に全PDFを再構築した。失敗ログ6590_initial_PDF_missing_left_failure.txtを保持。失敗でauxが途中になったため追加パスを要したが、最後は全三本安定した。未確認の失敗状態をPASS扱いしていない。

## 数学と再生成 — K仮定の除去

既存の正規化Kはκ=-1/2で未定義になるため、全域多項式
Ktilde=κ(κ+1/2)K=κJ
を使う。κ単元域で J のv5係数は常に1:

J=(κ+1/2)v0 − (τ/2+3/(2κ))v1
 +(κτ+2τ−1+2/κ)v2 +(τ−4−1/κ)v3 −2v4+v5.

元の三標識について厳密恒等式
8κKtilde=3κ²M0+M1−2M2
を確認する。

### 一般係数の小証明

remote checkpoint6569にある6552_general_K_small_quadric_integer_frame.pyを使用。
十本の元二次式から5標的
Ktilde*(κ²τ vj − qhat_j v0), j=1..5
を表す全21二次語行の整数恒等式。正例6553_general_K_small_quadric_integer_rows。
qhat0=κ²τ単元、P6(qhat)=0を元の主Pfから厳密確認。
qhat残成分:
q1=−κ(κ+1)(κτ+κ−1)/2
q2=−κ(κ²+κτ−1)/4
q3=κ³τ/4
q4=κτ[κ(κ−1)τ−κ³−κ²+5κ+1]/8
q5=−(κ+1)(κ²+κτ−1)/4.

Ktilde!=0ならvはqhatに比例しP6=0、P可逆性に反する。
実際の五分母のlcmは基底Sの単元以外に以下二因子だけ:
F1=κ²−κτ−2κ+1
F2=κ4−κ3τ+2κ3−6κ²−κτ+2κ+1.

### 二曲線の全閉処理

F1: τ=(κ−1)²/κ。
F2: τ=(κ4+2κ3−6κ²+2κ+1)/(κ(κ²+1))。
両方で分子Bと分母Aのgcdは1。従って曲線の有限閉点にA=0は存在せず、全点を覆う。

元六空間の348源=15Q*全21二次単項式+33Phi、標的P6*Ktilde。
τ=B/Aを代入して各多項式にA^deg_tauを掛け、QQおよびκ単項式だけを除く。
その正規化は全て記録し、Aは曲線全点で非零なので正当。

各曲線の3組の114実源・全126四次語行整数恒等式を使う:
- primary6554 builder (remote6569保存済み)、正例6557_F1 / 6559_F2
- alternate6561 builder (remote6569保存済み)、正例6565_F1 / 6566_F2
- GOLDEN6570 builder（未送信。6554ソースの出力prefix6554_を6570_へ変え、源選択順を次へ変更する）:
  order=sorted(range(ns), key=lambda j:(records[j][2][0]//4,(j*2654435761)%4294967296,records[j][2]))
  初期選択点は元6554と同じκ2、診断κ3/8。QQ/κ/Aの正規化は同一。
  フレーム6570_F1/F2_PK_actual_frame.bin。

6121一変数native復元器を使用、入力はκがserialized k、他変数なし。
GOLDENはnodes1025/maxprimes12:
- 6571_F1_PK_proposal/reconstruction: 約22.2043秒
- 6572_F2: 約28.0064秒
復元は発見だけ。必ず6099整数検証器で全126行を検査:
- 6573_F1_golden_PK_integer_rows
- 6574_F2_golden_PK_integer_rows

実際の三分母:
F1 次数84/84/170、gcd=(κ−1)^2。
F2 次数149/149/258、gcd=(κ−1)^2(κ+1)^3。
従ってS単元域の全閉κを覆う。二変数gcdから閉被覆を推測していない。

最初の2組だけだと次数80/143の未処理共通因子があった。全NNとの共通因子を消して除去できるものではなかった。GOLDENによる第三の源選択で除去できた。この否定的結果を無視して最初の2組を閉証明扱いしない。

一般21行証明と六曲線証明の各々に、実際の非選択標的行+1の負例を作る。6462_fixed_actual_frame_and_negative.pyを再利用。
全源bytesと同じNN係数を保持し、全7件を正しく拒否することが最終検証に含まれる。

閉分母監査6576は、実際の整数NNリテラルの分母から再計算する。
最終版は2κ+1を基底の単元へ含めない。J/Ktilde必要性はκ=-1/2を含むS全体で成立。

## κ=-1/2の標識処理

κ!=-1/2は既存正式784の条件付き定理へK=0を導いて適用する。
κ=-1/2ではJをv5で解いて、全五表示:

v0..v4=w0..w4,
v5=(τ/2−3)w1+(5−3τ/2)w2+(2−τ)w3+2w4.

自由部分I5なので全τで核全体。元の六Q15/Phi33/P/M3計52式を代入。
非零QQとτ単項式だけで正規化し、その各等式を再乗算して検査する。

6580_half_kappa_global_J_five_model.pyで上記を作る。
出力の形式は既存6480のfive marker field inputと同じ:
quadrics, Phi33, P, marker_linears（既知の52正規化も追加記録）。

二つの実源フレームは既存6482と6486のスクリプトを複製し、
入力JSONを6580_half_kappa_J_five_model.jsonへ、出力prefixを6581/6582へ変更するだけ:
- 6581_half_kappa_five_marker_power_actual_frames.py
- 6582_half_kappa_alternative_five_marker_actual_frames.py

各59実源、2標的、全70行。6121 nodes257/maxprimes12で発見し、
6099全行整数検査:
6585_half_marker_integer_rows / 6586_half_marker_integer_rows。
実際の二標的lcm分母次数14/24、そのgcd=τ(τ−4)^2。
従って全閉τ!=0,4でM0=M1=0。上の8κKtilde恒等式からM2=0。
ここも二つの実非選択行+1負例を同じ係数・全源不変で拒否。

元平面への帰着は正式784で再生成した6539の全36/27/9成分の等式
G9*Pi9=κPi、G6*Pi6=κPi9、M*Pi6=0、
および標識小行列式det(cols045)=−192κ³を使う。
これらの分母はSの単元だけでありκ=-1/2でも有効（追加2κ+1条件は旧Kの正規化と旧五pivotだけに必要だった）。
元PiはZ4/Z5/Z11行がI3でrank3、Pi9のrows3/4/8もI3。
従って全標識核=元平面。親768は元平面の全閉AS排除を既証。

最終検証器は親784を関数呼出しで独立scratchへ全再生成し（親certificateを書き換えない）、
そこへ上記7K証明+2半係数証明と全9負例を追加。
親の8証明/8負例も含む。scratchの実際の分母から全gcdを再計算する。
外部CAS/FireFlyは検証時には一切使用しない。

## 次課題786 — 元九空間でflat-six定義Bの必要性

重要: パイロットA0/A1/A2を全閉rank3と仮定しない。H=(κ+5)τ−6κ+6上でrankが落ちる。
代わりに固定G6そのものから全域の3定義式Bを作る。

G6のfree_indices=[0,1,3,6,7,8]、freeblock=κI6、残pivot=[2,4,5]。
各pivot pで
B_p = κ U_p − sum_j G6[p,j] U_free_j
を定義し、QQだけで整数primitiveへ正規化する。
B*G6=0の全18係数を確認。3pivot係数は非零QQ*κなので、
B=0の核は全κ単元・全τで厳密に固定flat-six全体。Hを割らない。

ローカル6594_original_nine_flat_B_targets.pyはこれを実装し、
5894_double_surface_conditional_708_plus9.binの元708消滅源をbytes不変で保持して、
共通Pを持つ9個のPwからP*B三標的(keys8000,8001,8002)を構成した。
全495四次語行を保持。
有限体のsource/augmented rankはいずれも466:
- κ8,τ9（一般）
- κ2,τ6/7（Aの階数落ち）
- κ3,τ3/2（同曲線）
これは発見診断のみで、標数零の必要性や全閉被覆ではない。

次は6308_two_parameter_unit_prefix.cpp（κτ単元のみ）または
6340_known_curve_unit_prefix.cpp（κ,τ,τ2,τ4,δ=κ²−κτ+2κ+1,κ±1の既知AS排除曲線の単元）を
この708+3 PB入力へ適用し、466rankから多くの単元行を除く。
30秒程度の有界処理→実際の小さな源部分集合を選ぶ→全残余行の整数NNへ。
κ2では312行除去後154源/183行が有効だった。一般でもこの程度へ縮小する可能性がある。
prefixの全操作・標的倍率を独立再実行し、元source binding、実非選択行負例、実分母の閉被覆が必須。

原L3の必要性自体は一般係数767と固定κ2の781のみがある。B必要性を得ても、
全元候補の帰着には原L3の全閉必要性が残る。これを省略して全係数面や完全分類と呼ばない。
必要なら全495元Pfを加えるが、6445はκ2専用なのでそのまま一般化しない。
元C/G9位相と主PのQQ/κτ単元比例をまず全係数で検証する。

## 常設運用

ユーザーは今後のcheckpointを含むmain直接commit/通常pushを明示許可している。
復旧したら成果の保存を優先し、最後の成功保存から約30分ごとにcheckpoint。
古いwrapper/full make verifyはruntime certificateを変えてpinを壊し得るためむやみに実行しない。
make check、git diff --check、関係する独立scratch再検証とPDFQAを使う。
PDFは source /workspace/as4-tools/activate.sh の後 make pdf。
著者空欄を維持。通常の途中確認は不要。新セッションの自動起動・常時研究を保証しない。
