更新15:17UTC: 738統合検証器PASSにより全2+1+1射影の網羅性を閉じた。全十QQ elimination replay、二canonicalbadpointsの実化整数rank1934、四badfamiliesの厳密有理rank42factorization、conicから全十八Ore座標への逆変換を確認。研究原稿SCALAR_QUARTER_NONREDUCED_211_COMPLETE.tex。独立数学監査pending。初回737はCAS入力の分数後置表記をエラー検出して棄却し、係数前置の多項式生成に修正して全chainを再実行した。失敗実行をPASSと取り違えていない。

更新14:59UTC: Ore族の巡回topを直接検査し、推定符号を修正した。正しくはpq=i,t=ip²,r/p+s/q=2i。726 verifier PASS,全p非零でASreg。c0 domainと族内同型/Autの全証明は新SCALAR_QUARTER_JORDAN_ORE_FAMILY.tex参照。以下の以前の推定pq=-i等は採用していない。

# 非被約2+1+1基点: Jordan型PBW例

2026-10-28 14:51 UTC。別担当監査pending、novelty unsearched。

証明を書いた範囲はSCALAR_QUARTER_NONREDUCED_211_PBW.texの一つの代数JとAut_gr=Gm²×Ga×C2。714の独立再構成で四PBW重なり、明示巡回seedからのトップ、全相補次数の非退化pairingを確認。Gaとc→d,d→2cのトップ保存も全成分検査。幾何安定化群の網羅性とトップ一意性を用いて全自己同型群を決めた。

この例から全非被約射影を排除する方針は取れない。残る同じ射影の解析:

- 18次元核をSS自由座標でRREFし直すと、Pf(CSS)は標準15項のPfaffian。
- v0,v1,K_abの残る係数r=v8/2-v10+v11/2-v14が全て零なら、c=d=0の商がk<a,b>/(b²)となり指数成長で排除。
- v0またはv1非零では、Ga:a→a+λbでv2→v2+λv0,v3→v3+λv1とできる。片方だけ非零の正規化chartはQQ単位。両方非零を正規化しv3=0としたchartもQQ単位。v3非零を一、さらにv10=0/1の二chartへ進むと各一点の標準模型へ帰着できる可能性。両標準模型は厳密QQ(i) degree5 dimension57 (708)、必要な56を超える。全chart被覆の正式統合は未了。
- v0=v1=0,r非零はr=1へ正規化できる。705/706 exact QQ GB213は非空。このchartではv6(v11²+4v14²)=0が必要。Gaの全作用715を適用しλ²係数を取れば2v6³=0となりv6=0。
- v7非零はv7*v12=1/2を強制し、v4非零も従う。v7=v4=1へ正規化すると唯一のJの点(709)となる。v7=0ならv12=0。
- 残余v6=v7=v12=0のQQ GB103 (716)はv2=v3=0も必要とし、p=v4*v8*v11。さらにv4=1、v9=v13=v15=v16=v17=0の断面718は曲線。v10=x,v11=y,v14=zではy²+8xz-4yz-2y+4z²+4z=0。z非零でxを消去すると(y²+4z²)*(y²+4yz-2y-4z²-4z)=0。これは全残余の被覆ではない。
- 直線y=±2izのsampleはdegree3 dimension22、conicのendpoint(x,y,z)=(1,2,0)は四重なりPBW。後者ではv5=-1/2,v8=2,v4=1で他零。
- 次の有望な構造はJordan平面上のiterated Ore family:ab=ba+i*b², cb=p*bc, db=q*bd, ca=p*ac+r*bc, da=q*ad+s*bd, dc=t*cd。推定Nak条件pq=-i,t=-i*p²,r/p+s/q=2i。一次資料のOre formulaまたは巡回トップを直接構成して検証すべきで、まだこの一般族の主張は採用していない。

全2+1+1射影分類、他6非被約有限模型、退化/空/正次元基点の網羅性は未了。
