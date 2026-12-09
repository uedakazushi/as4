# 595主張 — 追加閉AS例と有理族の一般点

2026-10-31 JST。ユーザーの研究再開・完全分類継続指示で研究中。全体の完全分類は未達。mainのみ、PR/force/Actions/新branch/agentsなし。

## 保存済み593主張
- d98a4c84b8c729dd04e2ff21c81aedfc6048c301: 第二形式の全a²直線Q=b²+bc+za²を全分類。z非零はP可逆rank6候補なし、z0は一AS類/中山符号・AutGm×mu3。元二つと商三つのQQ恒等式、全域核54/12、原稿/三PDF。
- 04496bb6a65d6af7919b6ba1c08b21274655bd7d: 実際のpush成功と全literal実行ログを保存。最後のリモート照合は21:24:32UTC。595主張と全三PDFは67114f526086e4878479d4dafb324e73731aedeeへpush成功、21:50:57UTCにls-remote一致を確認。
最初は環境既存work branch上でcommitし、oldmain pushが拒否された。リモート無変更確認後、mainを通常前進してswitch、既存workを元a108136bへ戻した。現在main。

## 今回追加の二主張（数学的監査pending、595件）
1. code/verify_scalar_quarter_two_point_balanced_nondeg_form_II_y_minus_one_extra_AS4.py
Q=b²+bc-acの追加AS4。元compact u=(3,0,4,-3,0,-1,1,-3,-2,-7/2,1,1)、P=-64。元54/12核、15Pf、256巡回、実双対146410、元apolarの九左ideal・全colon・159定数QQノルムを確認。前のy族と六関係結合rank11、全射影安定化群はスカラーだけなので非同型、全次数付きAutGm。約4秒再現。原稿QBGd19–21。
2. code/verify_scalar_quarter_two_point_balanced_nondeg_form_II_y_generic_extra_AS_family.py
明示Laurent族Q=b²+bc−r²ac/4。P=−(r³−8)^4(3r³+8)/(32r9)。r(r³−8)(3r³+8)非零で全15Pf/256巡回・正則な六関係基底。r−2に完全一致、上記閉AS繊維から有限平坦双対を作り各内部次数bar複体の階数比較で幾何学的一般点Koszul/AS4を証明。全閉値ASや共通閉Koszul開は主張しない。AS正則な元同士はiso iff rprime³=r³、全AutGm。mu3全係数作用とu9(r)−u9(−r)=5r/2を検証。前のy族u11=0と新族u11=1で分離。一般非零yに少なくとも三類/符号。約16秒で有限前提全再現。原稿QBGd22–24。

2639全三PDF構築完了。2643診断でundefined/rerunゼロ、新overfullゼロ（既存0/3/3だけ）。新証明ノート1081/1083頁の表・式・改頁を目視確認済み。595主張と三PDFをこのcheckpointで保存する。

## その後の実際の研究
新族の全閉値Koszul性を有限なfiltration証明書で示す。r−2ではnilpotent点(0,0,1,0),(0,1,-1,0)と二周期点(1,±i,1,±i)の四点から九idealフィルトレーションが閉じた。2633 GF発見→2635nativeQQ(i)159norm→永久2636。
- 二周期点を一般rへ持ち上げられるか、または四周期rankdrop点の補助体上で同種の有限filtrationを構成する。
- 2630/31/32はr−2のGF1009 apolar右乗法4×6 rankdrop。p0=1で長さ12、2つの四周期と1つの二周期を得た。全GF点座標は2632のjson。二周期(1,469,1,469),(1,540,1,540)が±i点。二つの四周期も代替法に使える。
- 2634のSymPy汎用colonは120秒TIMEOUTで未証。RationalField=fmpq、NativeQuadraticFunctionField(B,-1)=QQ(i)とnativecolonsで0.75秒PASS（2635）。この最適化を使う。
- 2627 generic24PBWは60秒TIMEOUT、結果なし。2629 r−2の全24順序は厳密に0件。標準PBWに限定して結論しない。
- 2626のr2点はP0のため無効。r1ではH1..5期待値までで遅いので中止。r−2はH0..6=1,4,10,20,35,56,84を約55秒で計算したがAS証明には使っていない。ASは実有限双対と九idealから。

## 未証の全候補被覆
2618の46全域二次式proposalはGF再構成のみ。QQ必要性未証。2624はそれらを仮定した条件付きQQGBであり、ambient被覆と呼ばない。このGBから新族を発見したが、族自体は元の全条件で独立に検証済み。全閉値正則性、候補網羅性、一般(x,y)・他形式/配置/基点/空基点、全体分類と独立監査を継続する。

実行不可避の制限に達したらWIPと次のコマンドを保存し、成功していないpush/PDF/AS結論を完了扱いにしない。通常の途中確認は不要。

## checkpoint直後の具体的な一手
work/2642_prepare_generic_two_cycle.py は保存時点で未実行。QQ(r)上でp=(1,i*l,m,i*n),q=(1,-i*l,m,-i*n)の二周期仮定を検査する準備スクリプト。元六関係の両向き12式を実部・虚部に分け、generic GBを30秒限定で走らせる。`timeout 60s .venv/bin/python -u work/2642_prepare_generic_two_cycle.py > work/2642_generic_two_cycle.log 2>&1`。単位ならこの仮定が一般rで不可能なだけで、AS不存在や全二周期不存在ではない。新しい関係基底と旧2637/2626入力が必要ならcheckpoint_2640内の対応json/pyをworkへコピーして再開。


## 最終追加：全域アフィン二周期障害（独立再生済み）
既存の595件目の有理族主張に、同じ族の追加性質として証拠を追記した（登録数595のまま）。
code/verify_scalar_quarter_two_point_balanced_nondeg_form_II_y_affine_two_cycle_obstruction.py が元十二双線形式の係数和=1を QQ(i)(r) 上で独立再生する。恒等式自体0.85秒、既存全族証明の再生を含め約8秒。
r(r³−8)(r³+8)(3r³+8)非零の全閉値で、p0=q0=1の二周期対はない。元の候補開部分の中では追加除外はr³=−8だけであり、そこでr−2の二周期対/九idealが存在する。AS不存在や全点スキームの分類ではない。
単独日本語ノート research/experiments/checkpoint_2651/NOTE_AFFINE_TWO_CYCLE.tex とPDFは2回LuaLaTeX構築、undefined/rerun/overfull無し、1頁を目視確認。六つの短い有理係数a_jを明示した。

失敗/修正の境界を混同しない：
- 2642は複雑なSymPy as_real_imagの入力準備で60秒TIMEOUT、CAS結果なし。2644はtyped QQ(i)(r) 分離に替え1.34秒で共役座標仮定のgeneric単位。
- 2645は多パラメータminpolyが不正。正の戻り値や単位表示を一切証拠にしていない。
- 2646ではQQ(r)多項式環にii²+1を追加し、係数分母を実有理式にして正規の体埋込みを実装。正の制御でii²+1→0を確認。全affine二周期がgeneric単位。
- 2647のideal J*matrix Wは型の暗黙変換で誤った検査。2648はmatrix(J)*Wに加え、全13入力を一つずつ足したpoly sum=1を確認。最後にCASを使わず元12式へ戻した2649/2650が独立PASS。誤検査のPASS風マーカーは採用していない。
- 負の5081flat GF探索はcheckpoint_2640/2628_y_extra_GF_filtration_search.json.gzへ可逆圧縮（元1536868byte→83440byte）。解凍すれば元の失敗情報は全保存。

次は四周期rankdrop点の有限補助体上で11ideal等のKoszulフィルトレーションを作るか、境界チャートを調べる。アフィン二周期をそのまま一般値へ変形する方法は上の恒等式で使えない。46二次式proposalのQQ必要性・全候補被覆も未解決のまま。
現在は有限チャット実行のcheckpointであり、継続するバックグラウンド研究や自動再起動は設定していない。ユーザーの研究継続目標は有効で、全体分類完了やユーザーによる停止と解釈しない。再開時は現在mainを確認し、ここに記録した次の数学へ進む。
