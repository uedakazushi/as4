# Scalar quarter-Nakayama exploration

2026-10-26. The zero symmetric-symmetric block exploration is now proved and independently recomputed by verifier255. The seven matrices are the complete remaining Jordan representatives after the universal semisimple determinant argument; they are not a sample-based regularity test. Only the semisimple3+1 representative survives all necessary ranks, and its actual relation image is a quantum polynomial algebra. The nonzero symmetric-symmetric block remains open.

The eleven pencil probes in256 are discovery only. Formal256 proves common-factor necessity by a universal cubic contraction syzygy, then checks the two exhaustive common-factor orbits. Both have unique cyclic extensions of ranks2/4, so c=4 is excluded. The nonzero-SS c<=3 cases remain open.

Exploration257 probes ten three-quadric systems. The path and twisted-cubic nets have three-dimensional cyclic kernels, generic flat rank6 and top rank4. Nets missing one variable have top rank at most3. The outside-common-factor net has a four-dimensional kernel and generic flat rank8; its rank6 locus remains to be analyzed. These are not an exhaustive net classification or regularity proof.

Formal257 proves the five projection list. Formal258 completes the c=3 coefficient classification: four Hilbert-obstructed representatives and three PBW survivors, plus the earlier zero-SS quantum class. The exploratory degree-seven Hilbert matches are not used alone to claim regularity; all four PBW ambiguities are resolved in the formal verifier.

Formal259 completes the common-factor symmetric-projection sublocus for scalar +/-i. The initial generic ten-parameter SymPy rank was stopped after about80seconds; an exact Schur complement on h!=0 and a universal bordered-skew argument on h=0 replaced it. The sample rank10 in the exploratory script is not used to exclude specializations.

Formal260 proves the c=2 height-two reduction. Formal261 proves the line-or-two-conic-projections exhaustion and excludes the other two conic projections by a universally zero row. The261 coefficient-rank charts and Hilbert samples are exploration for262; surviving Hilbert samples are not regularity proofs and the remaining coefficient orbits have not been formally classified.

Formal262 excludes I1 at every coefficient. It verifies all four cross-SS normalization charts; the last chart uses a constant unit six-Pfaffian and five saved polynomial cubic syzygies. Their generic independence implies polynomial vanishing of all44minors, so every specialization fails dimA3=20. The O0 coefficient classification is still open.

The263_outside_family files are preliminary: generic relation rows and one-variable minor gcds for two surviving candidate branches. Their Ore interpretation and full coefficient orbit coverage are not yet formal claims.

Formal263 now completes O0: all coefficient branches, exceptional parameters, two PBW survivor types, full ordinary isomorphism conditions and graded automorphism groups. The earlier generic Hilbert samples are superseded by full symbolic normalization and PBW proofs.

Formal264 proves the binary-cubic gcd formula and the exhaustive six transverse-line projection candidates, excluding two by universal Pfaffian identities and the syzygy bound. The four remaining kernels are not yet regularity or algebra-orbit classifications. Sample ranks in264_line_transverse are discovery only.

Formal265 excludes the entire binary-Veronese-containing c=2 projection by an isotropic-block rank argument. Its exploratory seven-variable Pfaffian ideal is not needed for the proof. The three transverse cubic Pfaffian ideals in265_line_rank remain preliminary data for266.

Formal266 excludes all three transverse cubic projections by exact polynomial identities: E² belongs to the full Pfaffian ideal and every symmetric4minor is divisible by E. The sample rank defects in266_cubic_samples are now explained at every coefficient. Only the Segre projection remains in the transverse-line part.

Formal267 classifies the entire7-dimensional Segre kernel via two trace-free2x2 operators and a scalar. All nine Jordan combinations, rank boundaries, quantum8-orbits and the nonsemisimple PBW survivor are handled. Exploratory scripts are preserved; formal verifier and manuscript are authoritative.

Formal268 completes the tangent binary-pencil part through eight exhaustive projection normal forms. Six universal square obstructions, one actual symmetric dimension defect, and the complete final coefficient orbits yield precisely two PBW algebras with full automorphism groups. Sample Hilbert computations were superseded by exact orbit and universal identity proofs.

Formal269 excludes the entire secant-pencil part. Exact matrix-pencil normal forms retain the continuous eigenvalue ratio; a rank43 minor isolates all possible kernel jumps, and each is recomputed. Every case has actual symmetric dimension<=3 or a square relation. Together with268 this completes intersection dimension2.

WIP270 (not a proved classification): six intersection-dimension1 graph charts and shear matrices, generic rank minors, all28 binary-support kernels in the first five charts, and an ongoing polynomial-obstruction search. The final chart retains a coefficient ratio; its nonzero locus and axes still require treatment. Formal268/269 remain the completed results.

The six-chart/support reduction from WIP270 is now formal270 PASS: all32 normalized kernels and the complete remaining nonzero ratio locus leave exactly five projection candidates. This does not assert their regularity or coefficient classification.

Formal271 excludes both S1/S2 candidates. Exploratory PBW/Hilbert-matching points in their E=0 cones have actual symmetric dimension3 and are not c2 survivors. The formal result uses universal symmetric minors and all remaining coefficient orbits, with exact cubic dimensions24/22.

Formal272 excludes P2/P3 through universal symmetric-rank identities and explicit transformations covering the four remaining coefficient orbits. Their exact cubic dimensions are22,22,22,21. Only P1 remains unclassified in the scalar quarter-turn c2 layer.

WIP273: the last P1 kernel has three coefficient-vector orbits under its candidate full stabilizer. Exact chart Pfaffian ideals and sample/normalized representative Hilbert/PBW calculations are preserved. A quantum family and two PBW representatives are candidates; full normalization, boundary and isomorphism proofs are still pending.

The final P1 exploration is now formal273 PASS: one quantum parameter family and two additional PBW classes, all coefficient boundaries, isomorphisms and automorphisms. This upgrades WIP273; the pending independent audit and global classification are unchanged.

277: 四独立共通点の十支持・全巡回核は正式検証器277と証明へ統合済。`cy0_277_four_points_fast.py` 等は探索履歴。道支持のPf8理想に対するSS5小行列式の二乗所属は24本失敗し、三乗・四乗でも同じ24本が残った。これは排除・正則性のいずれも証明しない未完探索である。

279: 道支持の七係数全分岐・三次障害を正式検証器279へ統合済。generic Hilbert計算は探索であり、正式排除では単位Pfaffianによる全パラメータ関係基底と多項式小行列式による普遍階数上限を検証。280: paw支持の二つの既約二次曲面と全境界の対称階数欠損を正式検証器280へ統合済。

281 WIP: 四閉路の汎用パラメータ計算。初版は同じPfaffian部分計算を繰り返し、165個の展開で数分かかるため、部分Pfaffianの共有と係数環演算へ切替予定。正則性・排除は未証明、全x特殊値も未処理。

281正式結果: 全非零xで二つの四閉路表示族の正則性を二段階Zhang twistと可換二次完全交差双対で証明し、正式検証器281へ統合。通常同型と四閉路全係数網羅は未完。`281_cycle_quadratic_witness.json` と `281_cycle_weight8.json` はそれぞれF²/H²と十二のdegree4条件の厳密線形結合を保存するが、その全境界の分類証明はまだWIP。weight8の分母はx,x-1,x+1。generic Groebnerの長い計算は停止し、共有Pfとweight付き線形代数へ切替。全24単純生成元順序のPBW失敗とdegree6までのHilbert一致は探索記録であり、正則性の証明には用いない。

282正式結果: 四閉路の全係数・x±1境界・追加Pのapolar Koszul filtration・全8単項作用を正式検証器へ統合。通常isoはεを同一視しx↔x^-1、各Nakayama符号でu∈kの一族と追加P。P明示六関係QCCPとrelation spaceの一致も厳密確認。全体分類・独立監査・新規性は未完。

283 WIP checkpoint: 五辺支持のglobal polynomial kernel7、x=1の全六cubic二乗所属、x=-1の全係数分岐、唯一候補(1,-1,0,-1,1,1,1)のapolar Koszul filtrationと全四monomial automorphismを探索コードで厳密確認。x=2,3ではgeneric34個のt_k H_j所属とH_j²所属を確認したが、有限標本を全パラメータの証明にはしていない。一般の34恒等式の証明書を162x199行列の有理関数rref、fraction-free QQ(i)[x]、実数係数へ列ごとに正規化したQQ[x]の三方法で計算中。どれもこのcheckpoint時点では完了していない。code/verify_scalar_quarter_five_edge_complete.pyとresearch/proofs/SCALAR_QUARTER_FIVE_EDGE_COMPLETE.texは未登録・未統合の草稿で、一般証明書research_inputs/scalar_quarter_five_edge_quartic_witness.jsonが未生成。正式PASSは282まで。全体分類・独立監査・新規性は未完。

283正式結果: 全五辺支持は各中山符号についてx=-1の一通常同型類のみ。34generic恒等式は二つの90列基底で有理補間から候補を構成後、元の全162行の多項式恒等式として直接検証した。共通分母はforwardでx^4(x-1)^4(x+1)^4(3x+1)(x^4-2x^3-2x²-2x+1)/3、reverseでx^3(x-1)^3(x+1)^2(2x-1)(x^6-4x^5-3x^4+4x^3+14x²-16x+6)/2。Bezout合成でg=x³(x-1)³(x+1)²のみへ降ろし、全34式を再検証。最終証明書はresearch_inputs/scalar_quarter_five_edge_quartic_witness.json。正式検証器283は元のB/Pfを再生成し、分母を払ったQQ[x]の恒等式として検証、x±1の全係数境界・唯一対象のapolar Koszul filtration・明示六関係・全四自己同型をPASS。独立監査・新規性・全体分類は未完。
失敗・計算方法: 全162x199のQQ(i)(x)rref約12分、QQ(i)[x] fraction-free約6分、QQ[x]約10分、90x124縮約QQ[x]約5分はいずれも未完のため停止。仮定分母x^4(x²-1)^4、最初の分母の二乗、30点の固定分子次数14の補間は元の恒等式検査で失敗し、不採用。60点による適応的分母復元と厳密多項式検証が成功。大きな中間数値サンプルは保存対象外。再構成にはworkへ基本B/Pf/cubics/annihilatorsを復元し、cy0_283_five_quartic_witness_adaptive.py forward/reverse、cy0_283_five_combine_witnesses_fast.pyを順に実行する。adaptiveはキャッシュ不在なら全60点を再計算できる。formal verifierはこれらの補間を信用せず最終全恒等式を直接検証する。
284 WIP: 六辺h=(1,1,1,1,x,y)について、十SS自由座標と三線形条件による全非零x,yの表示を得た。八未知数を解く小行列式は-2048*x*y²、B12の分母はx,yのみ。三条件はx=y=1で全消滅し、一般kernel7と例外kernel10を同一表示で扱える。階数六・正則性・通常同型は未解析。

284 WIP checkpoint: 六辺支持のglobal三chartを維持し、Pf8四次spanと全一次annihilatorを厳密標本で探索。一般と思われる(2,7),(3,11),(2,-3),(2,-2)ではPf4span91、全六Hの必要係数空間は各2次元で、Hが恒等零となるためその標本は排除。(2,3),(3,4),(2,-1)ではPf4span90、四つのHの必要空間が3次元に増える。数値標本から全パラメータの網羅・例外軌跡は未証明。三完全matching積の射影比は(1:x:y)でS4はS3置換として作用する見通し。
y=x+1上で全非零xのrank6/actualSym5候補族を構成。y!=1 chart自由座標(z0,z1,z2,z3,z5,z7,z9)=(1,-1,0,1,1/x,-1/x,1/x)。BとZはwork/284_six_line_family.json。SSradical r=(2/x²,2/x,2/x,2/x,0)、H=(0,4i/x,-4i/x²,-4i/x²,4i/x²,0)で全x非零。x=-1のトップは正式283のF5トップの1/4に一致。x=2,3のA Hilbert degree0..6は1,4,10,20,35,56,84、quadratic dualは1,4,6,4,1,0。一方x=1はA3=22、以後46,94,190、dual 1,4,6,6,6,6で非正則。トップFrob/rankだけからx=1を正則としない。
x2では自然順序のstrict PBW chart不可（全24順序を試したという主張ではない）。座標idealだけのKoszul filtration探索はEplusに届かず。colon closureに各idealのbasislineを加える探索は182idealsで打切りだが、既に11idealsの有限filtrationが見つかった。全選択colonの各次数の包含と次元を正確に検証済なので、x2のapolar EはKoszul、quadratic、dualはAS4となる。探索上限はその証明を妨げない。正式検証器・原稿への統合はまだ。
使用する線形形式u=a+c+x*d,v=b+c+dは、族全体のapolar Eでuv=vu=0を直接確認。x2での必要idealは0,Eplus,Ea+Ec+Ed,Ec+Ed,Ec,Ed,E(a+b+(1-i)c)+Ed,Eu+Ev,Eu,Ev,Eu+E(b+i(c+d)),Ea+E(b-d)+E(c+2d)。chosen stepsと全182ideal記録は284_six_colon_basisline_closure.json。次は284_six_symbolic_colons.jsonの関数体上colonを使い、この有限filtrationを全x!=0,1へ持ち上げる。全小行列式・分母を追跡し、追加例外があれば処理する。
全体分類・六辺係数網羅・族内外同型・x=y1の10係数層・独立監査・新規性は未完。正式PASSは283まで。保存した標本JSONは再生成可能な165個Pf8展開を省き、BとHと全annihilator/必要空間・計算結果を残した。

284正式結果: 明示した加法直線族はx!=0,1でAS4、x1のみA3=22で非正則。一般11ideal filtrationの最初の探索は選んだminorの因子x-iを正しく検知して停止したが、x=iで基底を取り直して同じ全colonを確認し、正式検証器284で全例外を処理した。x−1はF5の1/4top。通常iso x↔1/x、u∈k\{2}、全8monomialactionsとAut4componentsを確認。六辺全係数の網羅、他の例外軌跡とx=y1の10係数層は未完。独立監査と新規性は未確認。

285 WIP checkpoint（一般六辺網羅は未証明）: y!=1 chartをC=4*x*(y-1)*diag(1^5,-i^6)*B*diag(1^5,-i^6)で実係数多項式行列へ変換。全H内容は285_six_polynomial_chart.jsonに保存。標本(2,7)でH0の五つの一次積について45通りずつ列選択を試したが、最小支持は63,79,61,65,62で、少数列による簡単な関数体解法には至らなかった。全squarefree18係数の495個Pf8を55個の四生成元weightに分けても、495個すべてが線形独立で、短い因数分解は3本のみ。この探索だけでは排除も分類も主張しない。
次案はQ[x,y]上の係数加群。7係数tの四次単項式を自由加群の基底とし、165個Pf8の係数vectorからMを作る。N=t_j*H0の係数vectorに対し、Singularのmodulo(N,M)が {f : f*N in M} を返す（引数順に注意。M=<(x,0),(0,y)>,N=(1,1)のtoyでmodulo(N,M)=<xy>を確認）。Pfの内容から除くのは、このchartで単元のx,y,y-1および非零定数だけ。一般の例外直線が加法3本・matching対角3本に限るとの推測はまだ証明されていない。出力が得られても、元の全多項式恒等式の再検証と特殊値処理が必要。
実行環境: Singular4.4.1 (Debian1:4.4.1+ds-2)を公式Debianのパッケージから/workspace/as4-tools/singularへ展開した。システム設定・認証・承認設定は変更していない。呼出しは/workspace/as4-tools/singular-run。LD_LIBRARY_PATH=.../usr/lib/x86_64-linux-gnu、SINGULAR_PROCS_DIR=.../usr/lib/x86_64-linux-gnu/singular/MOD、SINGULARPATH=.../usr/share/singular/LIBをwrapper内で指定。バイナリ/依存パッケージはリポジトリへ含めない。Python側は従来の.venv/bin/python。再現はアーカイブの必要JSONをworkへ復元し、cy0_285_six_polynomial_chart.py、cy0_285_parameter_module.py、Singularで285_parameter_module_one.singの順。数値疎化探索は元のPf8を省略したアーカイブJSONを直接使わず、cy0_284_six_additional_samples.pyでworkの完全標本を再生成する。
正式登録・PASSは284まで。285は探索であり、独立監査・新規性・全体分類は未完。

285正式PASS: code/verify_scalar_quarter_five_point_frame_exclusion.py、proof/certificate対応。277の18核からh=(1,1,1,1,1,1)の制約rank8を再計算し、10核のSS10成分写像をinvertしてSS上三角=z0..z9を構成。C=4diag(1^5,-i^6)Bdiag(1^5,-i^6)はQQ[z]。Pf8は165個全非零。primitive H5=-z0*z8*z9+z2*z6*z8-z3*z4*z9-z3*z6*z7。H5²=Σq_J Pf8_primitiveの165個QQ二次係数をresearch_inputs/scalar_quarter_five_point_frame_witness.jsonへ保存、全恒等式を直接再検証PASS。S4の各H_jをH5へ送る六置換についてB(z')=PBP^TとH5(z')=nonzero_scalar*Hj(z)を厳密検証。rankB<=6⇒全H0、c1⇒SSrank4必要276なのでSSradicalが最初の5行を殺しactualSym<=4、矛盾。全係数・no localization。5点projective frameは4coords+(1,1,1,1)へ正規化、U5=全5点を消すquadricspaceなのでこれで全排除。非frame5点配置は含めない。
Singular4.4.1のkernel10 stdは384生成元、理想次元5、全六H²reduce0。lift全六の中間witnessは33MBとなったためcommitせず、H5一本約3.3MBとS4作用だけを最終証明書へ採用。formal verifierはSingular不要、元の全18核・Pfと恒等式をSymPy多項式環で再検証する。
一般二変数加群は未解決。186行moduloは約6分、QQ(x,y)lift約3.5分、91行縮約modulo約4分で未完のため停止。position-first(C,dp)の91行moduloも240秒timeoutで未完。いずれも証明を生成していない。数値の3additive lines/3matching diagonals推測を一般定理へ昇格しない。別案として残り4支持のPf/Hを生成し、triangle/adjacentでH²所属を調査したが、それぞれ(0,0,1,0,1,1)/(0,0,1,0,0,0)で全排除に至らず。star/edgeはまだGB未解析。

286正式PASS: star h=(1,1,1,0,0,0)の全10係数を排除。277完全核をD=diag(1^5,-i^6)と係数unit1/iで実係数化、SS10成分map det=-1048576/3で全係数可逆。CのSS上三角をu0..u9に取る。primitive H5=-u0*u8*u9+u2*u6*u8-u3*u4*u9-u3*u6*u7。H0²=ΣqPf8、H5³=ΣvPf8、q degree2/v degree5、全165本を元のC/Pfから再生成してQQ[u]恒等式検証。入力証明書scalar_quarter_star_support_witness.json約0.85MB。S3固定aのidentity,swapbc,cyclebcdで(H0,H5)が(H0,H5),(H1,H4),(H2,H3)へ正確に移る。全H消滅とSSrank4必要276からactualSym<=4でc1排除。局所化・例外係数なし。
探索: 旧star座標ではH0,H1,H2²所属だがH3,H4,H5²は非所属。adaptedSS座標でsat(I,H5)=1、H5³所属。Singular liftにredSB/redTailを付けて二つのwitnessを取得し、正式verifierはSingular不要で直接全恒等式を再検算した。SymPy grevlex GBの直接再計算は180秒timeoutで未完、証明には用いない。
残る小支持: edge12係数、adjacent10、triangle10。adapted C/全Pf/Hは286_adapted_small_supports.json。triangleのH0^kはk2..5でいずれも非所属、全排除はまだ主張しない。旧triangleH2,H4,H5²所属、他三成分は残る。旧adjacentH2²のみ所属。edge全六H²非所属。edgeは量子多項式代数の一交換子部分が含まれるはずで、機械的な全排除を目標にしない。各支持のstabilizerとrank6係数分岐、正則性・同型を解く。全体分類・独立監査・新規性は未完。

287正式PASS: code/verify_scalar_quarter_triangle_support_complete.py。triangle h=(1,1,0,1,0,0)全10核を実係数化し、selected C entries[(0,1),(0,3),(0,4),(1,2),(1,3),(1,4),(2,3),(2,4),(3,4),(1,8)]=u0..u9。非零Pf8は144本。H5²と16個F_l*H0²の17恒等式を元の全多項式環QQ[u]で直接検証、S3 abc作用でH2,H4,H5全消滅とH0nonzerochartの網羅を確認。input witness約0.5MB。v=u9。Fはu8,u5,u4,u1+u2+u7-2v等。v0ではu6u7=0,H0=u2u3²≠0からu3=2u2,u0=u2、B_inf。v1では(u7,u6)=(2,2),(2,-2),(-2,-2)の三branch A/B/Cで全係数を覆う。
標準形T_[alpha:beta]: x²+y²-z²,xy+yx,alpha[x,z]+beta[y,z],dx-i*xd,dy-i*yd,dz+i*zd。alpha²!=beta²全域AS4。枝A pair[t-2:-t-2],B[t+1:-1],C[t-4:-t],B_inf[1:0]。全constant G_A/G_B/G_Cは証明とcertificateにあり、元の全関係列のpolynomial包含とrank6により全値の関係空間一致を確認。初版のcontained()はgeneric columnspaceだけを走査したが、正式PASSでは元の全列に置換して再検証済。
一様存在はu=(-alpha-beta,alpha+beta,-alpha-beta,-2alpha,0,0,-2beta,2beta,0,beta)、G_B。H0=-4(alpha+beta)(alpha-beta)²非零でrank6/Sym5、元のiI巡回式。3D部分をrho=diag(-1,-1,1)でtwistするとsymmetric三関係、dualcommCI=(X²-Z²,Y²-Z²,Z(betaX-alphaY))。alpha²!=beta²でbase空⇒CI/Koszul/Gorenstein⇒AS3。sigma=diag(i,i,-i)のOre拡大でAS4。文献のNakayama/Ore conventionを流用せず、元の巡回トップでν=iを固定。bad[1:±1]はcanonical6relationsのA3=21。
基点は平面上4reducedpoints(1,0,±1),(0,1,±1)とisolatedd。唯一の4pointplaneとdlineが内在的。d-crossからG3はsigmaと可換、xy plane/zlineを保つ。projection2quadrics保存からxy signed permutation8個へ。全8作用を厳密確認、lambda↦±lambda,±1/lambda、theta=alpha²beta²/(alpha²-beta²)²∈k。AutidentityGm²、finite normalized groupはgenericC2、theta0 C2²、theta−1/4 C4。normalizedz=d=1の有限sectionなのでdirectproductを主張できる。cycle/five/sixconstructedとは5reducedbase対4reducedbaseで非同型。独立監査・新規性・全体分類は未完。
初版formalはSymPyのbeta関数名と変数betaのparse衝突で末尾aut検算が失敗したが、localsを明示して全工程を再実行、正式PASSを確認。数学的反例ではない。

288正式PASS: code/verify_scalar_quarter_adjacent_support_complete.py。隣接二辺10核の実係数Cをselected entries[(0,1),(0,3),(0,4),(1,2),(1,3),(1,4),(2,3),(2,4),(3,4),(1,8)]=u0..u9へ可逆変換。非零Pf8は144。H2²所属、P8linear*H0²/同じP8linear*H3²、Q6linear*H5²の全23恒等式を元のQQ[u]で直接確認。b↔cの係数合同変換と全component対応により全非零Hを覆う。
候補P=(0,-p,p,2p,0,0,-q,q,0,0),H=(4p³,4p³,0,4p²q,0,0)、p!=0。Q=(0,-p,p,0,-q,q,r,r,h,0),H=(0,0,0,0,2pqr,-2pqr)、pqr!=0。全線形核dim2/4、全Pf8zeroを確認。Qの6relation basisはpivot rows(1,3,6,7,11,13)でidentity、分母p,qのみ。元の全関係F=RQ*F[pivot,:]を普遍検証し、RQcol3−col4=(b-c)d、col5=d(b-c)を確認。非零H5で関係rank6なのでこれらは実Rに属し、relation-path lemmaにより全Q排除。有限標本A3=21には依存しない。
Pはp1,q2lambda、G columns(x,y,z)=(a,b-c,b+c)。全関係はy²-z²,xy+yx,[x+lambda*y,z],dx-i xd,dy-i yd,dz+i zd。H0constant4で全lambda同じrank6。rho=diag(-1,-1,1)で3D部分をtwistしdualcommCI=(X²,Y²-Z²,Z(lambdaX-Y))。全finite lambdaでbase空、CI/Koszul/Gorenstein⇒AS3、sigma=diag(i,i,-i)OreでAS4。元のiI巡回トップで中山を固定。
Base scheme doublex with tangent z plus reduced(0,1,±1)とisolatedd、四reducedsupportは独立。全G=diag(A,epsilon B,B,D)、lambda'=epsilon B/A*lambdaを普遍検証。通常isoはzero/nonzeroの二つ、Autlambda0=Gm³×C2(generator diag(1,-1,1,1))、lambda1=Gm²×C2(generator diag(-1,-1,1,1))。全finite sectionとtorusの交わり自明なので直積。基点nonreducedで既分類reducedbase族と非同型。独立監査・新規性・全体分類は未完。

289正式PASS: code/verify_scalar_quarter_edge_matrix_component_complete.py。edge全12核の実座標C、selected=SS全10+(0,9),(1,8)、変換det1048576。今回対象はu1=u3=u5=u6=u8=u9=0,F=2u0u7+u2u4-2u4u10-2u2u11-4u10u11=0,H0!=0だけ。P=u2-2u11+i(u4-2u10),Q=conjugateP、c/dswapは(P,Q)→(iQ,-iP)。H0!=0ならP,Q同時零なし、Q1に正規化。M=1/Q*[[-2(u10+u11)+i(u2-u4),-2iu0],[2iu7,-2(u10+u11)-i(u2-u4)]]、detM=P/Q。任意Mから逆写像は証明/証明書に全記載し、F,Q1と相互逆を厳密確認。元の全11関係列=R*F[pivot,:]を全行列4成分の多項式恒等式で確認。R=[ab-ba,cw-M(w)c,wd+i*dM(w),dc-i detM cd]のpivot[1,8,9,3,7,14]は常にidentity。H0=i(1-i)/32*(detM+i)*det(I-M)*det(M-iI)、非零ならrank6で関係空間一致。detM0は任意v∈kerM非零に対してdc=cv=vd0、5word d,c,v,d,cで有限Koszuldual障害。detM!=0は反復Ore、MとN=iM^-1が可換、dc=i detM cd。元のcyclictopで中山iIを固定。baseはlineab+isolatedc,dなので全同型はGL2W、c/d倍率とswap。通常isoは共役またはiM^-1へ共役。標準形unordered(r,s) modulo reciprocal、またはJordanr modulo i/r。条件r,s!=0,1,i,rs!=-i。Autの全式/finite sectionsは原稿。これはcomponent6だけの完全分類でありedge全体completeではない。
残る探索: work/289_edge_component*.txt/cross_component*.txtはSingular飽和/最小素イデアル探索出力、coverageの独立witness未作成。comp1 sampleはab=ba,ac=-(1-i)da,ad=-(1-i)/2 ca,bc=-(1-i)db,bd=-(1-i)/2 cb,cd=-dc。量子平面cd上の共通offdiagonal automorphismでa,bを加えるOre候補。cross1はA3=20,A4=35,E146410だが正則性未証明。comp2/3/4/5はsampleA3=22、cross2sample24、普遍排除未証明。comp4は2×4rank1determinantalprimeとして記述可能(詳細探索README)。独立監査・新規性・全体分類未完。

290正式PASS: code/verify_scalar_quarter_edge_nonzero_line_chart_complete.py。一辺支持H_ab!=0を全係数完全分類。27普遍恒等式はinput scalar_quarter_edge_nonzero_line_chart_witness.json。前21 F*H_ab²、後5 F*H_ab、H_cd^4=ΣPf8coeff+H_ab coeff。157Pfを元QQ[u]で直接確認。座標(α,p,s,e,t,q,f,g,h,j,r,v)=u0..11。Fはzℓ(z=p,q;ℓ=α,e,f,g,h,j,r,v)、z(s-t)、z(t²-2pq)の20個、F0=st+2αg-2pq-2tr-2sv-4rvとD(r+v),Dg,D(s-t),e²g-seh+teh+αh²,2seg+t²h-2αgh-4egv+4hv²、D=fh-ej。
p/q非零⇒α,e,f,g,h,j,r,v0,s=t,t²2pq,H_ab=-t³!=0。dscale2p/tとtopscale1/pで(p,t,q)=(1,2,2)、唯一swap例S。relationsab-ba,cd+dc,ac+(1-i)da,bc+(1-i)db,ad+(1-i)/2 ca,bd+(1-i)/2 cb。量子平面cd上sigma(c)=(i-1)d,sigma(d)=(i-1)/2 cでa,b二重Ore、ab可換。AutGL2W×Gm(cd共通)×C2、finitegen c→√2d,d→c/√2。R∩(Wc+cW),R∩(Wd+dW)とも0、一方matrix族はとも2なので全通常非同型。
p=q0ならVc=(e,h),Vd=(f,j)。両零⇒289matrix成分。どちらか非零⇒GL2Wとswapcdによりe0h1。この全係数作用はC合同変換として確認、H_ab→detG³(lc ld)³H_abなので非零を保つ。F末尾からα0,t²+4v²0、H!=0⇒s,t,v非零。t=-2eps i vとF0⇒s=2eps i r、f(r+v)=fg0。B_eps=(0,0,-2eps iv,0,-2eps iv,0,f,0,1,j,-v,v)、C_eps=(0,0,2eps ir,0,-2eps iv,0,0,g,1,j,r,v)の四族へ尽くす。全11列F=ZBで64×88のT=(I⊗F|F⊗I)をQQ(i)(v,f,j)又はQQ(i)(r,v,g,j)上で厳密rrefし全四族rank42。全43minors恒等零⇒全特殊値でrank<=42/A3>=22、固定6列の退化問題なし。成分の既約性や有限標本に依存しない。
H_cd^4∈(Pf8,H_ab)も確認したので残余はH_ab=H_cd0。work/289_edge_cross_component1/2.txtはまだ探索用minAssで普遍coverage未証明。cross1 generic sampleA3=20,A4=35,E146410だが正則性未証明、cross2sampleA3=24。次はこのcrosschart。独立監査・新規性・全体分類未完。

291正式PASS: code/verify_scalar_quarter_edge_complete.py。一辺支持全体を完了。290からH_ab0⇒H_cd0、SSrank4+actualSym5で交差四Hのどれか非零。rawHはdet(PS)*PKで変換、GL2Wとc/dswapによりH_ac非零へ移せることを全係数で確認。I=157 primitivePf8、(u2-2u11)H_ac²,(u4-2u10)H_ac²∈I+(H_ab)の二つの入力witnessをQQ[u]で直接確認。よってu2=2u11,u4=2u10。CのKab row5はcol4=-u10-u11+u2/2+u4/2とcol10=-u10/2+u11/2-u2/4+u4/4だけなので全零。pi(a,b,c,d)=(a,b,0,0)でkron(pi,pi)*ZB全11列zero。二次代数商A/(c,d)=free<a,b>でA7>=128、目標120に矛盾。全crosschartを一括排除し、290H_abnonnullのmatrix族+swap一例だけ残る。全ordinaryiso/Aut既に289/290。
探索上の注意: cross1 generic sampleはA3=20,A4=35,E146410を満たすが正則ではない。座標/線形変更のapolar filtration探索は失敗し、Singularletterplaceの次数10計算ではHilbert1,4,10,20,35,64,122,238,470,934,1862(探索用)。しかしこの計算に排除証明は依存せず、free quotientの次数7矛盾が完全な証明。rankV1sampleA3=21。これらを正則候補として再度追わない。freealgebra.soはwrapperの通常LIB探索で見つからず、LIB絶対パス /workspace/as4-tools/singular/usr/lib/x86_64-linux-gnu/singular/MOD/freealgebra.so を先に読むと使用可能。
次292: 一般六辺 x,y全係数。work/285_six_polynomial_chart.jsonの実C11×11とPf/HをQQ(x,y)[t0..6]に入れて、Singularで直接std/saturation/liftする。過去の186×165加群moduloは何分も停滞したが、特殊支持の直接Pfイデアルは瞬時だったので別手法として試す。一般点のH0冪所属のrational-function分母をclearingし、D(x,y)H0^n∈Pfの恒等式にすれば例外曲線を抽出できる見込み。三additive linesとmatching diagonalsが探索候補、x=y1excluded285、既構成y=x+1family284を誤排除しない。多変数gcd1からunitidealと誤推論しない。独立監査・新規性・全体分類未完。

292 WIP: 元t座標のQQ(x,y)[t0..6]で直接std(I)は90秒timeout、GB未取得。次はdegBound=4としてquartic linear spanだけを計算し、t1,t2,t3,t4,t6 times H0のliftを試行中。work/292_degree4_pfaffian.log。これも停滞したらwork/284_six_charts.jsonのSS自由座標z0,z1,z2,z3,z5,z7,z9へ変換する。291までの定理/検証/PDFは完成しておりこの探索とは区別する。

292正式PASS: code/verify_scalar_quarter_six_matching_diagonals_excluded.py。一般六辺h=(1,1,1,1,x,y)、matchingproducts[y:x:1]の二つが等しい三対角線を全部排除。S4はmatching3つへS3全射、対角正規化によりx1へ帰着。重要:277のgeneric Bはx-1やx+y-2を分母に持つのでx1への直代入不可。正式292はfull18 squarefree kernelを再構成し、SS10座標z0..9の残り8変数をminor -2048y²で解く。残る3constraintsはz4=-z1-z2-z5-y z3+y z9,z6=-z9,z8=-z3、minor -i(y-1)³/y。よって全y!=0,1に完全7係数basis。
実C=4(y-1)D B11 D、D=diag(1^5,-i^6)。全165Pf/Hのprimitive化で除いた多項式はyまたはy-1の冪だけと確認。GenericinputのD(y)=y(y-2)(3y-4)/3でD H0²,D H1²∈Pfを元QQ[y,z7]で直接検証。symmetries swapab,swapcd, G(a,b,c,d)=(c,d,ya,yb)によりH0→H5とH1→H2,H3,H4を全係数合同変換で確認、二軌道で全Hを覆う。y4/3は別のH0²,H1²所属witness。y2はH0²∈IとL=(z3-z9,z2+z5+z7,z1-z5+2z9,z0-z7-2z9) times H1^[2,1,2,2]∈I。H1nonnullならz3=z9,z2=-z5-z7,z1=z5-2z9,z0=z7+2z9のfull3変数線形族。全11relation列から64×88 degree3matrixをQQ(i)(z5,z7,z9)でrrefしrank42、全特殊値でA3>=22なので排除。y1は285のfull10核排除、y0はfullsix支持外。
探索292で失敗したもの: 元t座標QQ(x,y)のunbounded std、degBound4のstd/lift、SS自由座標QQ(x,y)のdegBound4 stdはいずれも90秒timeout、GB未取得。単に同じ二変数計算を繰り返さない。SSchart生成ではp.primitive()を係数環QQ[x,y]で使うと速いが、pf_contentsにx-yが現れるため全パラメータで勝手に除いてはならない。x1ではこれは1-yで既除外のy1のみなので安全。
次293: work/292_ss_chart.jsonまたはwork/284_six_charts.jsonのB11でy=x+1を代入。fullSS chart分母x(y-1)はx²、full18 elimination minor -2048x(x+1)²でx0,-1以外を覆えるはず。x1は292で全排除済。既構成284のtopはH0=H5=0、H1/H2/H3/H4nonzero。QQ(x)のPf飽和は292一変数と同様に速い可能性。3matching orbit代表H0,H1,H2を調べ、全coeffを284族か非正則枝へ尽くす。四辺/五辺/六辺constructed iso区別とglobal未解決範囲を維持。独立監査・新規性・全体分類未完。

293正式PASS: code/verify_scalar_quarter_six_additive_locus_complete.py。完全18巡回核からy=x+1上の全7coeffを再構成。8minor=-2048x(x+1)²、3minor=-ix³/(x+1)、全x!=0,-1で網羅。x1は292全排除済。C=4x²DBD、165Pfの原始化内容はx冪のみ。13ann identitiesのDelta=x^5(x-1)^5(x+1)^2(x²-x+1)(2x²-2x+1)(2x²-x-2)/4。H0ann=z1,z2,z3,z5,z9でH0自己零。H1ann=-x²z9+(x+1)z3+z1,z2,z5-z9,z7+z9。H2ann=z1-xz7,z2,z3+xz7,z5-xz7-(x+1)z9。H1制限でx⁴(z3-xz9)z9³,x⁴(z0-xz9)z9³∈I。H2制限でx⁷(x-1) times {z7³z9+z7²z9²,z7⁴-z7²z9²,z0z7³+xz7²z9²}∈I。いずれもz=z9(x,-x,0,x,1,-1,1)へ。
284の四安定化作用を全7coeffC合同変換で検証、H0/1/2の三軌道で全6Hを覆う。全8作用で射影そのものの変換を確認し、x↔1/xを任意の候補へ適用可能。Deltaとx18Delta(1/x)のgcd=(x-1)^5(x+1)^2(x²-x+1)。従って本当の追加境界はα²-α+1だけ。QQ[α,z]/minpolyでH0²∈I、L=(z0-αz9,z1+αz9,z2,z3-αz9,z5-z9,z7+z9) times H1^[2,2,1,2,1,1]およびH2^[2,2,1,2,2,2]∈Iを13exact identitiesで確認。全二根が同じline。B=line=xz9 B284を全行列で確認、regularity/alliso/Autは284から継承。三matchingproductsのS3で全3additivelinesへ移る。全六辺でu=x+1/x∈k\{-2,2};五辺F5boundaryを加えると既284のu∈k\{2}。
探索: QQ(x)unboundedstdは90秒timeout、degBound4stdは約80秒で90quartics得た。forwardlift完成。逆順liftは150秒timeout、不要なので反復しない。二次fieldαでsatはH0=unit,H1/H2=line、lift完了。正式verifierはSingular依存なしで全係数恒等式を直接検算。証明書入力1.7MB程度。全体分類・独立監査・新規性未完。
次294は一般六辺二変数残余。QQ(x,y)上の165Pfを直接GBする3回は90秒で失敗済。H0≠0ならprincipal6pf(SS5+Kab)≠0なので、そこをpivotとする10個のPf8だけでrank6条件を表せる。Schur補元/特別な係数線形関係を先に用いる方法を試す。多変数gcd1からunitidealとは結論しない。既283/284/292/293の境界を誤排除しない。

294正式PASS: code/verify_scalar_quarter_six_support_complete.py。一般六辺全体を完了。full18→7の8minor=-2048xy²、3minor=-i(y-1)³/y。SS三制約は既284implicitのQ1,Q2,Q3、全P=xy(x-1)(y-1)(x-y)!=0で網羅。C=4x(y-1)DBD、165Pf/Hの除いた内容はx,y-1,x-yのみ。matching三対角線は292排除済。
突破口: 165Pf四次係数の186×165行列をpython-flint fmpq_mpolyで疎なMarkowitz pivot消去。各行の多項式gcdを除き、さらに先頭係数という非零有理数で行全体を正規化すると約52秒でrank91まで完了。数値content正規化なし版は57pivot/135秒後停滞、240秒timeout。後者の反復不要。元SingularQQ(x,y)stdの3試行90秒、10SchurPf saturation120秒、GF32003degree4std150秒もtimeout。専用exact消去が解決した。
三pivotスコア(次数重み2,4,1)で生成した三witnessの余分な分母F1,F2,F3の次数は6,6,20。L1=x-y-1,L2=x+y-1、既知因子K1=x²y(x-1)^4(y-1)²(x-y)³L1L2、K2=x²y(x-1)³(y-1)³(x-y)³L1L2/3、K3=x²(x-1)³(y-1)³(x-y)²L1L2/32。各rとzj=z1,z2,z3,z5,z9でKrFr zj H0∈Iという15exact identitiesを元QQ[x,y,z7]で確認。P²=A1F1+A2F2+A3F3の実際のBezout恒等式も直接確認、Pnonnullなら少なくとも一つFrnonnull。多変数gcd1をunitと誤推論していない。従ってPL1L2nonnullでH0nonnullなら5座標zero、そこでH0自己zeroとなり矛盾。
任意の非零H成分をabへ送る6実生成元置換と対角正規化を確認。全射影PQE=Eprime PS、PKのab行は元非零成分の列だけnonnull、detPSとdenomsはxy冪のみ。Omega=P(y-x-1)(x-y-1)(x+y-1)の変換比もxy単項式なので、このopen集合は保存される。よって全6Hzeroの矛盾で3additivelines以外を排除。293と292で全境界処理済。全六辺は284族x!=0,±1のみ。u∈k\{-2,2}、iso xprime=x or1/x、Aut Gm恒等成分四成分。
探索から証明への注意: backsub初版の最終W書出しにcommon/DのDを前ループ末尾から使う実装バグがあった。全5恒等式の独立直接検算が検出し、common/sol[j][1]へ修正。正式入力は修正後3組全15PASS。有理数regexでx**3/3の指数を分数扱いしないよう負lookbehindに*を含める。正式verifierは元full18からsourcePfを再構成し、全saved多項式恒等式をFLINTで掛け合わせるので探索消去への信頼不要。SymPy1.14/python-flint0.9はrequirements既存。
次295は四独立基点の全10支持を統合、ordinaryisoの重複が基点配置・辺数/weightedmatchingで分離済か監査する。未完は四独立基点を持たないc1射影、c0、scalar -I Clifford外、他大域スペクトルと独立監査・新規性。単一の局所分類完了で停止しない。

296正式PASS: code/verify_scalar_quarter_smooth_conic_complete.py。U=(a²,ab,ac,ad,bc-d²)、全55交代係数の巡回行列rank41でfull14核。Dinv=diag(1^5,i^6)、B=Dinv C Dinv、Cのselectedcoordinatesは(01),(02),(03),(04),(08),(09),(0,10),(12),(13),(14),(1,10),(23),(24),(29)=u0..13。qrow=(-u3,-u9,-u12,-u10-u13,0,-u9/2,-u12/2,-(u10+u13)/2,0,0,0)。beta=(u9,u12,u10+u13)、norm4βbβc-βd²。beta0ならqcolumn=u3 e_a²、u3nonnullでa²実関係、u3zeroでSymdim<=4。全排除。
GO3(q)でbeta非zeroは非等方(0,0,1)と等方(1,0,0)の二軌道。shears b/c/dへvb/vc/vd aを加えるとu3→u3+β·v、beta固定なのでu3zero可。10coef chartN: u3=u9=u12=0,u13=1-u10。chartI:u3=0,u9=1,u12=0,u13=-u10。Nの16identities: H0,H1,H3,H2+u8H5+u11H4∈I; L=(2u10-1,u7,2u6+u11,2u5+u8,u4,u8u11+u2) each timesH4,H5∈I。actualSym5でどちらかnonnull、よってL0。全4vargraph(u0,u1,u8,u11)へ。
Iの16identities: L=(u11,u10,u6,u1-2u4²,u4(u7+2u4),u4(2u5+u8)) eachtimesH0,H4∈I、H1,H2,H3²,H5∈I。u4zero branchAはu1zero,full5var polynomialfamilyで全11relation列degree3rank43⇒全specializationA3>=21。u4nonnull branchBはu1=2u4²,u7=-2u4,u5=-u8/2、full4var。pi(a,b,c,d)=(0,0,c,d)で全relation像はd²倍のみかつd²自身を含む。商free<c,d>/(d²)のdegree13は610、target560より大で全排除。domain仮定不要。
Nのgraphはb→b+u11 a,c→c+u8 aでu0,u1を固定したままu8=u11=0へ。残る(s,t)=(u0,u1)のH4=s/2,H5=-t/2なので(s,t)!=(0,0)。対角G=diag(A,B,D²/B,D)、topをAD³で割ると(s,t)→(A²B s/D³,A² t/(BD))。bc swapでs,t交換。2orbit(one nonzero,bothnonzero)で代表(s,t)=(1,tau),tau=0,1。
全tauでrelations ab=-i ba,ac=-i ca,ad=i da,bc+cb=2d²,cd-dc=-2i a²,bd-db=-2i tau a²。quantumplane(a,b)からdのOre拡大(sigma_d a=-ia,b=b;delta_d b=2i tau a²)、次cのOre拡大(sigma_c a=ia,b=-b,d=d;delta_c b=2d²,d=-2i a²)。全4criticaloverlapsもa<b<d<cで恒等零、全Pf8zeroとunitPf6でsource全関係空間一致、全tauAS4regular。中山は元cyclictopからi。
全iso必要性: actualbaseはsmoothconicなのでplanea0intrinsic、全GLnormalizer=a scaling+GO3 onbcd+shears。top最低a次数のbeta noniso線dを保つのでb/cblock orthog2になりdiagまたはbc swap。u3,u8,u11zero保持でshears全zero。残り正確に上記torus+swap、stzero/nonzero不変。Auttau0=diag(A,D³/A²,A²/D,D),Gm²。Auttau1=commonD*diag(epsilon,epsilon²,epsilon²,1),epsilon4=1,およびbc swap、全可換finite8⇒Gm×C4×C2。全行列合同変換確認。負符号は共役。
探索注意: 14coef smoothの直接stdは90秒timeout。beta正規化後10coefは即時GB(N28元dim4,I33元dim5)、lift32ids完成。N/A3は20で正則候補、I-A21排除、I-B20だがfreequotientで非正則。低次数一致のみで正則と結論していない。fullkernel構築でMatrix.rankをgeneric multivarで繰返すと75秒、正式はconstant55column rank41+14指定座標+cyclic恒等式で完全性を検証する。
次297可約conic q=bc。work/296_planar_conic_kernels.jsonと296_conic_pf.jsonのreducibleにfull14核、142Pf、H6がある。double q=b²もfull14/142Pf。これらのbaseを保つ群でbeta3-vectorの軌道を正規化し同様にrank6条件を解く。一般linebaseU5⊂LVはk=dim(U∩Sym²L)=1,2,3でまだ未分類。高さ3finite基点が四独立点を持たないケースも残る。全体分類・独立監査・新規性未完。

297正式PASS: code/verify_scalar_quarter_reducible_conic_complete.py。U=(a²,ab,ac,ad,bc)、full14 cyclic核、142Pf。qrow/selectedcoordinatesは296と同じ。beta0は平方実関係/実Sym不足。q=bcの全stabilizerはb→Bb,c→Cc,d→rb+sc+Ddとbc交換。beta→scalar*Mbetaより非zero三軌道T=(0,0,1),M=(1,1,0),A=(1,0,0)。shearsでu3=0、chartsubはwork/297_normalized_beta.json。
Tの16恒等式は296Nと同型だが142Pfから新たにliftし直接検証。L=(2u10-1,u7,2u6+u11,2u5+u8,u4,u8u11+u2)各成分*H4/H5、H0,H1,H3,H2+u8H5+u11H4。L0の全4vargraphを同じshearでcanonicalu0=s,u1=t,u10=u13=1/2のみへ。H4=s/2,H5=-t/2。
Aの8恒等式:u10 H0²,u11² H0,u6² H0,H1²,H2²,H3²,H4²,H5∈I。従ってH0nonnull,u10=u11=u6=0。残る全7var族の全11関係列はa,bを殺すと零なので商free<c,d>、degree7 128>120で排除。
Mの15恒等式:L=(u10,u6²,(u8-u11)²,4u5-4u6+u8-u11)。L_j Hk^e(k=0,1,3)、e0=e1=(2,1,1,1),e3=(1,1,1,1)、H2²,H4²,H5²∈I。従ってu10=u6=u5=0,u8=u11。全6var族でpi=(a→0,b→v,c→-v,d→w)は全関係をv²倍に送りv²そのものあり、商free<v,w>/(v²)のdegree13 610>560。探索初期はさらにA/Bに分岐したが不要、広い族全体で同じ商。両branch低次数rankも保存しているが正式証明不要。
Tのregularfamilyは296のbc+cb=2d²だけbc+cb=0に替えたもの。Oreもdelta_c b=0に替えれば全tau正則、全4overlaps恒等零。fullsourceR一致とunitPf6。全GLnormalizerからbeta d線保持でr=s0、u3/u8/u11保持でshears0。diag(A,B,C,D),topfactorABCDで(s,t)→(A²s/(CD),A²t/(BD))、bc交換でswap。代表tau0/1の二class。Auttau0=diag(A,B,A²/D,D),Gm³。Auttau1=diag(A,A²/D,A²/D,D)とbc交換、Gm²×C2。smoothconicと基点集合で分離。proof_written/auditpending/noveltyunsearched。
次298はwork/296_conic_pf.json[2]のdouble q=b²、full14核142Pf。q stabilizerはb→Bb,c/dにGL2とb加算、beta非zeroはbaxisと横断の二軌道。一般linebase全体の分類ではない点に注意。一般U5⊂LV(dim7),k=dim(U∩Sym²L)=1,2,3とheight3finite低spanが残る。

298正式PASS: code/verify_scalar_quarter_double_conic_excluded.py。q=b²では選択座標が296/297と異なる！(01),(02),(03),(04),(08),(09),(0,10),(12),(13),(14),(18),(19),(1,10),(23)=u0..13。beta=(u9,u10,u11)。qrow=(-u3,-u9,-u10,-u11,0,-u9/2,-u10/2,-u11/2,0,0,0)、Kcdrow=(-u6,-u12,0,0,0,-u12/2,0,0,0,0,0)。全55巡回matrixrank41で14核、142Pf。
Beta0は平方a²/actualSym不足で排除。qstabilizer上のbeta非zeroはbaxisと横断の二軌道。全shearでu3zero、T: u3=u9=u10=0,u11=1、A: u3=u10=u11=0,u9=1。freeu0,u1,u2,u4,u5,u6,u7,u8,u12,u13。正しい探索は298b_*. 12恒等式u12*Hj^e∈I、T e=(1,1,2,1,1,1)、A e=(3,2,2,1,1,1)。何らかHnonnullなのでu12zero。
全11関係列のKcd列=i u6 a²。u6nonnullは実平方関係で排除、u6zeroはpi(a,b,c,d)=(0,0,c,d)が全relationを零に送るためfree<c,d>商、degree7 128>120。u6zero自体をPf帰結とするのは誤り。axisにu6/u13=-1±sqrt2/2のrank6候補があるが実平方で排除される。
重要な失敗履歴: 最初のwork/298_*は296/297と同じ座標と誤認してbeta=(u9,u12,u10+u13)とした不正な被覆。初回正式verifierのqcolumnassertが検知。全て298bとして正しい座標で再構築、12identities/全核/全商/平方列を再検証してPASS。旧298データは結論に使っていない。形式検証を通すためassertを弱めず、座標定義を修正した。
aV⊂U全体のcorollary: U=aV+q、q onV/a rank1,2,3。rank1は298排除、rank2/3は297/296により各二class/signで合計四。一般reducedlinebase全体を排除したわけではない。
299着手: line L=(a,b),U5⊂LV(dim7),k=dim(U∩Sym²L)=3ならU=Sym²L+P,P2⊂L⊗<c,d>。2x2matrixpencilの四GL2xGL2軌道はleft-ruling span(ac,ad)(298),right-ruling span(ac,bc),secant span(ac,bd),tangent span(ac,ad+bc)。work/299_line_k3.jsonに後3型の全12核、Pf(1,110,112),Hを保存。right-ruling全Kcdrowzero、killabでfreecdなので即排除。tangentKcdrow=(-u6,0,..)、u6nonnullでa²実関係、u6zerofreecdなので即排除。secantKcdrow=(0,-u10,0,..)、u10zeroはfreecd、nonnullはab+ba実関係なので平方排除は不可。u10=1のPf GBをwork/299_secant_nonzero.logに保存、次はそれを解析。

299正式PASS: code/verify_scalar_quarter_line_full_binary_excluded.py。L=(a,b),W=(c,d),Sym²L⊂U5⊂LV(dim7)⇒U=Sym²L⊕P2、P⊂L⊗Wの2x2matrixpencil。全GL2L×GL2W軌道4: commonleft span(ac,ad)(298double),commonright span(ac,bc),secant span(ac,bd),tangent span(ac,ad+bc)。det|P identicallyzeroの二ruling、二相異根、二重根で網羅。
後三型は全cyclic55行列rank43→12核、Uの順序(a²,ab,b²,P1,P2)。全C/selectedcoordinateはresearch_inputs/scalar_quarter_line_full_binary_excluded_witness.json。right-ruling全Kcdrowzero、killabで全11relation零→freecd排除。tangent Kcdrow=(-u6,0,...): u6nonnullでFcol10=i u6 a²、u6zerofreecd、全排除。
secant Kcdrow=(0,-u10,0,...): u10zeroはfreecd。全110Pf Iにu10^e Hj∈I、e=(3,2,2,2,2,1)の6明示恒等式。actualSym5⇒someHnonnull⇒u10zero、全排除。u10nonnull時のab+baを平方関係と取り違えない。探索ではu10=1 GBがH全zeroを示し、正式はhomogeneous fullIのlift6本に戻した。全係数と特殊化込み。独立監査/newness未了。
次300: k2でW0=U∩Sym²L=<a²,b²>（消滅双対形式nondegenerate）。mixed Pは3dimhyperplane inL⊗W。graph P→Sym²L/W0はshearHom(W,L)で全消去可（非退化polarformにより4dimからP*3dimへ全射）。W0 stabilizerはdiag/swap onL、GL2W。hyperplane dual 2x2 rank2は一orbit、rank1はLdualのcoordinateorbothnonzeroで二orbit。代表U=(a²,b²,ad,bc,bd),(a²,b²,(a-b)c,ad,bd),(a²,b²,ac-bd,ad,bc)。work/cy0_300_line_k2.pyでfullkernels9,9,7、Pf87,151,113をwork/300_line_k3.jsonに保存（filenameのk3は生成template由来で実際k2）。GB/Hreductionはwork/300_{coordinate,mixed,invertible}_gb.log。
後続k2退化W0=<a²,ab>: mixedhyperplane rank2代表(ac-bd,ad,bc)、graph残余adのb²係数tau0/1。rank1P=aW+bdのgraphは(ac+p b²,ad+q b²,bd)で(p,q)=(0,0),(1,0),(0,1)候補、(0,0)はaV+bdで297既分類。rank1P=(ad,bc,bd)はgraph残余ad+p b²のp0/1。これら計7代表の被覆はさらに厳密確認が必要。最後k1は混合射影full4なのでgraph4→binaryquadraticquotient2、shearsで4params除去した残りを扱う。

300正式PASS: code/verify_scalar_quarter_line_nondegenerate_pencil_excluded.py。k2でW0=<a²,b²>。mixedP3⊂L⊗W、graph intoquotientabはc→c+xa+yb,d→d+za+wbで全消去可。W0stabilizerはdiag/swap onL。Pannihilator rank1 Ldualcoordinate/rank1両nonzero/rank2で三orbit、代表C=(a²,b²,ad,bc,bd)、M=(a²,b²,(a-b)c,ad,bd)、R=(a²,b²,ac-bd,ad,bc)。sheargraph係数(w,x,z),(y-x,w,z),(y-z,w,x)で全rank3。全cyclickernel9/9/7、Pf87/151/113。
Cで6恒等式u6 Hj^e∈I,e=(1,1,1,1,2,1)⇒u6zero。FcolKcd=i u5 b²なのでu5nonnullsquare、u5zeroはfreecd。Mで8恒等式u3²H0,u6²H0²,u7²H0²,H1²..H5²⇒H0nonnull,u3=u6=u7zero⇒freecd。Rで7恒等式u3H0,u6H0,H1²,H2³,H3³,H4²,H5²⇒H0nonnull,u3=u6zero⇒freecd。合計21明示係数恒等式、全11関係列の多項式商を検証。全体分類/監査/新規性未完。
301現在: W0=<a²,ab>, preservingL a→Aa,b→ra+Bb。mixedP3 hyperplane rank2とrank1のfixed/openの3orbit。graphへのshear像を割った残余はrank2のad一係数tau0/1、fixedP=aW+bdではac/ad二係数(p,q)の(0,0),(1,0),(0,1)、openP=(ad,bc,bd)ではad一係数p0/1。計7Uはwork/301_line_k3.json。左3基底の実際順序は各record Uを使用。rank2_zero U=(a²,ab,ac-bd,ad,bc),kernel10/Pf112; rank2_one=(a²,ab,ac-bd,ad+b²,bc),kernel7/Pf0; fixed_zero=(a²,ab,ac,ad,bd),kernel14/Pf142; fixed_c=(a²,ab,ac+b²,ad,bd),kernel12/Pf129; fixed_d=(a²,ab,ac,ad+b²,bd),kernel10/Pf102; open_zero=(a²,ab,ad,bc,bd),kernel12/Pf133; open_one=(a²,ab,ad+b²,bc,bd),kernel9/Pf113。
fixed_zero=aV+bdは297のreducedconicで既分類。rank2_oneは全Kcdrowzero、killabfreecdで即排除。rank2_zero/fixed_d Kcdrow=(-u6,-u9,0,..)、u9Hj^e∈I,e=(2,1,2,1,1,1)所属確認済(work/301_*_members.log)。u9zero⇒FcolKcd=i u6 a²、square/freeで排除。open_one Kcdrow=(0,-u7,0,..,u7/2,0,..): u7Hj^e∈I,e=(2,1,1,1,1,1)確認済⇒u7zerofreecd。
fixed_c Kcdrow=(-u6,0,..,-u10/2,..)。u10zeroならu6square/freeで排除。fullhomogeneous12varstdは90sec停止した、同じ手法を反復しない。u10nonnullをtopscaleで1にするとstd(I,u10-1)は即時18元、H全zero！work/301_fixed_c_nonzero_gb.txt/log。正式化はchartnormalizeしてH6のliftを取る（fullIのstdに戻す必要なし）。
open_zero Kcdrow=(0,-u8,0,..,(u8-u9)/2,..)。両zerofreecd。u8zero,u9nonnullはu9=1でstd(I,u8,u9-1)15元、H全zero。u8nonnullはu8=1でstd(I,u8-1)27元、H非zero、非自明に残る。正規化GBはwork/301_open_zero_u8_gb.txt。必須u1=u11=0、u6(u9-1)=0、u7((u9-1)²+1)-u6u10=0など。u9は4distinctletter係数比で残余パラメータ。fullH/Gbはlog参照。
open_zero actualbase line(a=b=0)+pointbaxis、uniqueplanea0。Ufullstabilizerはa→Aa,b→Bb,c→Cc+Ed+x a,d→Dd+z a。bへのa加算はbcにacを生むため不可。work/cy0_301_open_action.pyでu8=1,u1=u11=0上のe,x,z actionを計算、work/301_open_action.log。次はこのshearで係数を減らし、u9=1や1±i等の境界を分けてrank6/正則性を解く。まだ301全分類を主張していない。

301正式PASS: code/verify_scalar_quarter_line_degenerate_pencil_complete.py、入力slug同名。七射影全核/41恒等式/全sourceR/全4Ore重なり/全normalizer合同作用/自己同型を検証。proof_written,auditpending,noveltyunsearched。
七射影の被覆: W0=<a²,ab>、mixedP3⊂L⊗W。graph into b²はshearでbW成分を全消去し、残余(P∩aW)*。hyperplane dualrank2にはad残余0/1でR0/R1、rank1固定因子ann(a)にはac/ad残余(0,0),(1,0),(0,1)でF0/Fc/Fd、rank1openにはad残余0/1でO0/O1。各Uとkernelは前300引継ぎ/301_line_k3.json参照。
R1は全係数freecd、F0=aV+bdは297既分類。R0/Fdでu9Hj^e,e=(2,1,2,1,1,1)⇒u9zero、u6square/free排除。O1でu7Hj^e,e=(2,1,1,1,1,1)⇒freecd。Fc:u10zeroならu6square/free、nonnullを1にして全H6∈I。fullhomogeneous12varstdは90sec失敗したがu10=1なら18元GB即時。正式はこの正規化全Pfに6lift。
O0=(a²,ab,ad,bc,bd)、full12。u8=u9zeroはfreecd。u8zero/u9nonnullはu9=1、H5恒等零と他5Hのliftで排除。u8nonnullは1にする。3恒等式u1,u11,f=2u4u9-u2u10+u3-2u4∈I。y=u9。c→c+e d+x a,d→d+z aでu2→u2+yz,u10→u10+ey,u5→u5-u10z-yx、u3→u3+e(u2+yz)+u10z、2u4→2u4+e(u2+yz)+u10z。u8,y固定。
y≠0はz=-u2/y,e=-u10/y,x=u5/y+u10u2/y²でu2=u5=u10=0、fでu3=2(1-y)u4。全Pfの中に-u0y²,2u4y(y²-2y+2),-2u4u6y²。u0zero、actualSym条件でu4nonnull、従ってy=1±i,u6zero。残るu4,u7全2var族は元11列T3rank42⇒全specializationA3>=22で排除。途中y2/u0nonnullを候補に見たが別Pf -u0y²に反するので採用していない。
y0では9恒等式u6,u7,u3-2u4,u2H2,H0,H1,H3,H4,H5∈I、H2nonnull⇒u2zero。全候補u0=t,u3=2p,u4=p,u5=q,u8=1,u10=r,others0。H2=2Delta,Delta=2pq+rt、他H0。全Pf8zero、principalPf6(1,3,4,6,7,10)=unit。全parameterでR6がOre関係に一致。
Ore familyQ(t,p,q,r): ba=iab,da=ad,db=-ibd;ca=ac+2ip a²+i r ad;cd=dc-i t a²+i q ad;cb=-i bc-i(4p+q)ab-r bd。base3dimquantum(a,b,d)、cのsigma(a,d,b)=(a,d,-ib)、deltaは上記quadratic、全4overlaps恒等零。全paramsAS4regular/νi、c1正確にDelta≠0。DeltazeroはactualSym低下で既存c2/c3側だがここでは分類対象外。
O0baseはlinea=b0と孤立bpoint。fullGLnormalizerG=[[A,0,X,Z],[0,B,0,0],[0,0,C,0],[0,0,E,D]],ABCDneq0。line/pointidealの交差からa固定、U∩aVからdにcなし、bcの像にacが出るためbへのa加算なし。全GでtopfactorABCD、p'=(Ap+rZ/2)/C,q'=(Aq-rZ)/C,r'=Dr/C,t'=(A²t+A(2p-q)Z+rZ²)/(CD)。X,E作用trivial。
rneq0ならz=Z/A=-2p/rでp0、t→Delta/r,q→T=2p+q。torusでr=t=1、残余lambda=q modulo±、theta=lambda²∈k。代表I_lambda=(1,0,lambda,1)。r0ではp,qnonnull、rho=q/(2p)完全不変。rho≠1はshearでt0、2p1。rho1はt0/nonnull二軌道。D_rho=(0,1/2,rho,0),rho∈k*、J=(1,1/2,1,0)。I/D/J相互非同型、F0conic二類とも基点geometryで非同型。
Aut全行列上記Gのうち:I_lambdanonzero A=C=D,Z0 ⇒Gm²×Ga²。I0 A=±C,D=C,Z0、extraC2がa加算をnegate。D_rho≠1 A=C,Z0、B,D自由X,E自由。D1 A=C、B,D自由X,E,Z自由(Heisenberg unipotent3)。J A=C=D、B自由X,E,Z自由 ⇒Gm²×U3。全fixedconditions+congruences検証、単なる部分群ではない。
302開始: k1、mixedP4全L⊗W、graph intoSym²L/W0は8coef、shear4で4へ。W0=ab(nonzero binaryrank2)ならnormal U=(ab,ac+P b²,ad+Q b²,bc+R a²,bd+S a²)。GL2WとLのdiag/swapで2x2matrix(P,Q;R,S)はrank0、rank1one row、rank1both rows、rank2の四候補。rank1両row比はLtorusのcubeで正規化(algclosed)可能。rank0はedge基点(line+2points)で291既分類。
W0=a²(rank1)ならnormal U=(a²,ac+P b²,ad+Q b²,bc+R b²,bd+S b²)。L b→b+s a後のsheargaugeで(P,Q)固定、(R,S)→(R,S)-3s(P,Q)となる見込み（要exactverify）。GL2W等でrank0、P0/Rnonnull、Pnonnull/Rdependent(消去)、rank2の四候補。work/cy0_302_line_k1.pyは計8Uのfullkernels/Pfをwork/302_line_k3.jsonへ構築。次は残余作用の厳密確認と各型のrank6/成長判定。一般finite低span基点、c0と他global spectraは引き続き残る。

302正式PASS。四射影N0,N1,Nb,N2はproof/SCALAR_QUARTER_LINE_RANKTWO_BINARY_COMPLETE.texと同名入力/検証器参照。36恒等式、全二例外根u1,h族A3>=21、全Ore関係/重なり/normalizer合同作用を検証。N0は291edge、Nb全H恒等零。N1はlambda!=0,(-1±i)/2、h任意。M=lambda(1+i)+1,N=lambda(1+i)+i,k=M/N。ba=kab,da=-ad,db=ibd;ca=-(i/k)ac-(2i lambda/M)b²+(2h/M)ad;cb=kbc+(2h/N)bd;cd=dc。CAのad係数は正。normalizer aAa,bBb,c(B²/A)c+Ed,dDd、lambda不変、h'=(Dh+E(lambda+1))/(B²/A)。lambda≠-1はh0、lambda-1はh0/1。全AutはE0、Efree、D=B²/Aの各固定条件。N2唯一u4=-1,u5=1、relations ba=-ab,da=-ad,db=ibd+(i-1)a²,ca=iac+(i-1)b²,cb=-bc,cd=dc+2ab、Aut diag(A,B,B²/A,A²/B)⋊同時swap。全H=(2,0,0,0,0,-2)。追加assert初回はこの定数を[-1,0,0,0,0,1]と誤記し失敗、再導出して修正。
303の詳細再開メモはresearch/experiments/scalar_quarter_exploration/302_next_notes.txt。DG四射影Uと全kernels/Pfは302_line_k3.json後半。dg_p_only全H0、dg_fullKcdrow=-u3a²でsquare/free。dg_r_onlyでu3,u5+u6をH2/H4局所化により零⇒freecd。303_dg_r_only_lift.singで8恒等式。dg_zeroはκ=u8-u9/2。κ0ならu4square/free、κnonnullは1に。全Pf+2u8-u9-2上、H0..H4零、H5=2u4、u4nonnullでu0u1u2u3u11零,u7=u9,u9²-u6u10=2。303_dg_zero_lift.singで13恒等式。正規化候補u4=1,u5=eta,u6=1,u8=1,u10=-2,others0、全A3=20。次は四PBWoverlaps、fullsourceR、topflatteningrank4とmiddlepairingrank6からKoszuldualFrobeniusを確かめ全ASregularを証明。fullnormalizerはaAa,bRa+Bb,WへM、W→Lshearなし。予想u4,u5→(A/B)倍、S→MSMᵀ/detM、S=[[u6,u9],[u9,u10]],det=-2。eta=u5/u4 exactinvariant。Aut A=B,Rfree,M=[[x,y],[2y,x]],detneq0 ⇒Gm³×Ga。graph四型網羅の残余b→b+h a後(R,S)→(R,S)-3h(P,Q)もexactcheck要。global未完、proof_written/auditpending/noveltyunsearched。

303正式PASS。proof/SCALAR_QUARTER_LINE_RANKONE_BINARY_COMPLETE.tex、同名入力・検証器・証明書。階数一W0=a²の四graph標準形を網羅し、21Pf所属、全sourceR、全PBWoverlaps、flatteningunitminor、全normalizer作用を検証。独立監査pending/新規性unsearched。
D0=(a²,ac,ad,bc,bd)、Dr=(a²,ac,ad,bc+b²,bd)、Dp=(a²,ac+b²,ad,bc,bd)、Df=(a²,ac+b²,ad,bc,bd+b²)。全核次元12,9,7,6。graph残余b→b+h a,c→c+(-2hR+2h²P)a-2hPb,d同様で(P,Q)固定,(R,S)→(R,S)-3h(P,Q)。全グラフ等式確認。
Dp全H恒等零。Df Fcol10=iu3a²⇒square/freecd。DrでL=(u3,u5+u6)各H2/H4冪所属4本、H0²,H1²,H3²,H5²所属4本⇒L0⇒freecd。D0κ=u8-u9/2。κ0ではFcol10=iu4a²⇒square/free。κ1chart全J+2u8-u9-2上でH0..H4,H5-2u4、およびu4*(u0,u1,u2,u3,u11,u7-u9,u9²-u6u10-2)の13所属。従ってu4nonnull、u0u1u2u3u11zero,u7=u9,u8=1+u9/2,S=[[u6,u9],[u9,u10]],detS=-2,u5free。
D0fullnormalizerG=[[A,z,0,0],[0,B,0,0],[0,0,x,y],[0,0,v,t]],ABdetMnonnull。topfactorABdetMでu4,u5→A/B倍,S→MSMᵀ/detM。ztrivial。u4one,eta=u5/u4exactinvariant,Sdiag(1,-2)へ全正規化。canonicalu4=1,u5=eta,u6=1,u8=1,u10=-2,otherszero。fullFのrowsba,ca,cb,da,db,dcとcols0,1,2,3,4,10のdet=-2、全source一致。
注意work/302_next_notes.txtの予想relationはda/dbを誤っていた。正式導出の正しい六関係はba=ab+ia²,ca=(1-i)ad,da=(1-i)/2 ac,cb=-(1+i)(eta+2)/2 ac+(1+i)ad+(1-i)bd,db=(1+i)/2 ac-(1+i)(eta+2)/2 ad+(1-i)/2 bc,dc=cd。自然順a<b<c<dの全四overlap恒等零、全etaPBW/Koszul。巡回topflatten4x64のcols2,3,11,27det1、H5=2でmiddle6。dualHilbert(1+t)^4とapolarの完全対からFrobenius⇒ASregular4/νi。PBWだけでAS性を結論していない。
AutはA=B,zfree,M=[[x,y],[2y,x]],x²-2y²nonnull。S0J中心化群と等価、Gm³×Ga、全etaで例外なし。eta普通同型必要十分。正規化でパラメータ分母の例外なし。
304次:直線基点はk=dim(U∩Sym²L)が1,2,3。k3全排除299。k2の非退化二次式束排除300、退化束301で可約conic二類とI_lambda,D_rho,J。k1rank2は302edge既存+Blambda0,B_-1,1+T、k1rank1は303Deta。各lineはconic2linesを除いて唯一、kとbinaryrankとbaseisolatedpoint数で型間分離可。edge291にtwoisolated、301O0はoneisolated/k2、302N1oneisolated/k1rank2、302N2onlyline/k1rank2、303D0oneisolated/k1rank1。可約conicは二直線で区別。smoothconic296二類を加えると全height2を閉じられる見込み。任意正次元baseがP3をspanすれば四独立点295へ。plane内curveがdegree>=3なら全quadはplane因子持ちI2dim<=4となりU5矛盾。line含むなら上述、smoothconicならU=aV+q正確に5で296。次の有限base低spanは別課題。height4空baseは既存ONE_COMMUTATOR_HEIGHTで排除済み。全体c0/他spectraは未完。

304正式PASS。positive_dimensional_base_completeの証明・検証器・証明書。c1height2は七行: smoothconic二類、reducibleconic二類、edgeA_M+S、301I_lambda/D_rho/J、302B_lambda0+B_-1,1、302T、303D_eta。全parameter/Autは依存定理を参照。unique-line五射影について(a1,b1)全chartGBとk=dimU∩Sym²L、k1binaryrankを確認し異型間分離。全直線はk1/2/3で網羅、k3は299排除、k2二軌道300/301、k1二軌道302/303。正次元baseがP3spanなら295四独立点へ、唯一の正次元行edge。spanplane以下でlineなければ既約planecurve、degree>=3はU⊂aVdim4矛盾、degree2は296smoothconic。非被約性を仮定していない。global未完、auditpending/noveltyunsearched。
次305: work/cy0_305_ternary.pyでU⊂Sym²<a,b,c>超平面のdualrank1,2,3を計算、全核12,10,10、Pf各1。しかし個別Pf消去は不要と思われる。一般lemma: scalarνiでSymprojectionがW3に収まると、wのdを含む任意の隣接二字に関して反対称となる（Rにd対称成分なし、巡回性で全位置へ）。dを右へ三回交換すれば符号-、巡回eigeniと不一致なのでdを含む係数全零。dd係数も零、反復dも移動で隣接させ零。ゆえw∈W^⊗4、flatten1|3rank≤3でAS4rank4に反する。全Sym²W6+K6の12列に対してcyclicw全核dim18、d係数全零を直接verify予定。証明はc1に限らずscalar±i全部に効く。
finitebase既存: research/proofs/SCALAR_QUARTER_NONDEGENERATE_BASE_GEOMETRY.tex。J=(U)^satでJ1=0ならfiniteZ長さ4または5。length5はI=J、Hilbert1,4,5,5、linearsyz5。length4はI非飽和、dimJ2=6。3var5quadArtinreductiondualrank2/3⇒length5。曲線ならline+length2sheafで既に304分類。J1=0はschemeがP3spanする条件、四reduced独立点とは違う。length4localalgebraとhyperplaneI2(6)の分類、length5非reduced分類が今後対象。J1!=0finitebaseも未処理。
今後候補: 四相異なるcoplanar points no3collinearを含むとI2=aV+<q1,q2>dim6。Uhyperplane、finiteではU∩aVdim3。annihilatorのa²係数非零をshearでnormalizeするとU=(ab,ac,ad,q1+t a²,q2+s a²)、q1=b²-c²,q2=b²-d²。t=s0はplane4points+outsidepoint=295triangle既分類、(t,s)≠0はplane4pointsのみで未分類。t=s0と非零全係数を巡回核/Pfで分析し、他chart（a²∈U）も処理する。これは提案段階、まだ未検証。
303 push eb3151e7062ce759cb049813b11413a5de84b5a6 confirmed2026-10-27T11:50:59Z。

305正式PASS。SCALAR_QUARTER_FULL_VARIABLE_SUPPORT。scalarν±i全cでU⊄Sym²W3を証明。R⊂Sym²W+Λ²Vならwのd隣接二字は反対称、dを三回動かす符号-とτeigen±iが不一致⇒全d係数zero、flatten1|3rank≤3矛盾。全12方向の交代66係数の巡回rank48、核18、全核のd成分zeroを検証。初回assertは未展開complex式の構造比較で失敗、展開してPASS。飽和idealJ1=0とは別の条件であり混同しない。
306進行詳細はresearch/experiments/scalar_quarter_exploration/306_next_notes.txt。finiteplane4pointsを含む全Uhyperplane⊂aV+<b²-c²,b²-d²>dim6。h(a²)nonzerochartはU=(ab,ac,ad,q1+t a²,q2+s a²)、t=s0は既分類triangle。nonnullpairはt1,z=s/t。generic7核全H0、核pivotminorはconst*z*(z-1)^2、z0/z1各fullkernel7。全境界Hをconstantkernelsで確認する予定。
h(a²)=0chart: p∈P²、signedpermutationでp=(1,x,y)。通常shearでgraph2係数消去、U=(a²,a(c-xb),a(d-yb),q1,q2)。gradientrank1はpcoordinatevertexのみで、追加graph代表r1:U=(a²,ac,ad,q1,q2+ab)。generic2var7核全H0、kernelminor const*y^4*(x²-1)*(y²-1)^3。p=(1,0,0),(1,1,0)各fullkernel7、p=(1,1,1)は10。
有限signedpermによるopenchart被覆: genericopen条件p1p3!=0,p2²!=p1²,p3²!=p1²。三座標平方がall distinct、または二equalとnonzero uniqueでequalもnonnullなら座標順選択でopenへ。残りは(1,0,0)軌道3、(1,1,0)軌道6、(1,1,1)軌道4。これら全13specialpointsをconstantkernelsで処理できる。p四basepointsの10核はlength5非被約Z（plane4の一つに面外tangent追加）でAS候補がある可能性。まだ未結論。
304 push4b0848646180a7cc81968848e3221e29b40ed2d1 confirmed11:59:40UTC。次checkpoint12:30頃。

306正式PASS。SCALAR_QUARTER_PLANE_FOUR_POINTS_COMPLETE。finitebaseが四coplanarreducedpointsを含む全場合を三角形Tthetaへ帰着。finitebaseで3collinearは全quadがline上zero⇒不可。plane4pointsをa0,b²=c²=d²にしI2=aV+<q1,q2>dim6、Uhyperplane。aVsubsetならconicheight2なのでfiniteでなく、dimU∩aV3。
h(a²)nonzeroはshearでU=(ab,ac,ad,q1+t a²,q2+s a²)。nonzeropairはt1,z=s/t。generic7kernel、constraint48minor const*z、kernel7minor const*z(z-1)²、z!=0,1全H0。z0/z1別full7kernels全H0。t=s0は可逆G=[[0,-1,-1,-1],[0,1,1,-1],[0,1,-1,1],[1,0,0,0]]でtriangleU=(ac-ab,ad,bc-ab,bd,cd)へ。
h(a²)=0はp=(1,x,y)、U=(a²,a(c-xb),a(d-yb),q1+t0ab,q2+s0ab)。shearbcda加算でt'=t0+2(vb-xvc),s'=s0+2(vb-yvd)。xneq0またはyneq0で両graphkill。p=(1,0,0)はresidualq2+r ab,r0/1。genericgraphzero2var全7kernel、constraintminor const*y²(x²-1)³、kernelminor const*y⁴(x²-1)(y²-1)³。open y(x²-1)(y²-1)neq0で全H0。signedperm48(projective24)で全pをこのopenまたは(1,0,0)orbit3,(1,1,0)orbit6,(1,1,1)orbit4へ。平方座標の一致型を使うproof。前二点とgraph1は全7kernel/allH0。p=(1,1,1)の全10kernel/Pf140はHj²∈I六恒等式によりactualSym5不可。全核制約minorもinput保存したため一般核を特殊点に流用していない。
結論finitebase≥4distinctなら、fourindependentがなければ全点plane内、今定理でoutsidefifthを得て矛盾。従ってfourindependent存在、295tableのedge以外で分類済み。c1残余finitebaseはsupport≤3。proof_written/auditpending/noveltyunsearched。正式306初回はslugに余分なlineが残ってinputnotfound、修正後全PASS。
次307候補（未計算）: 支持3points非共線、planea0のcoordinateb,c,dへ。U⊂aV+<bc,bd,cd>dim7、U5なのでk=dimU∩aV2/3/4。k4はconicheight2不可。k3plane射影2dim超平面<bc,bd,cd>はannsupport1/2/3。support1は共通line含み不可、support3は四planeptsになり306でsupport5へ移るのでsupport3の対象外。support2唯一P=<b(c-d),cd>、plane schemeはb二重とc,d単純。
k3 h(a²)nonzeroはU=(ab,ac,ad,b(c-d)+t a²,cd+s a²)。plane安定化diag(B,C,C)とa倍率でnonzeropair(t,s)は(1,0),(0,1),(1,1)の三型。zero pairはfourindependent/adjacent295。h(a²)=0はp∈P²。graphzero U=(a²,a kerp,q1,q2)。normalizerdiag(B,C,C),c/dswapでpは(1,1,r),(0,1,r),または(1,0,0)。gradient(q1,q2)rankdropはp=(1,0,0),(0,1,1)のみ。前者extraU=(a²,ac,ad,q1,cd+ab)、後者extraU=(a²,ab,a(d-c),q1+ac,cd)。残りgraphkill。一般2oneparamkernels+全specialvalues+threeconstantoutside+criticalgraphsを調査する。k2とsupport2/1は未着手。
305 push738bf974eda0b3036d739a77018ae04023083b6c confirmed12:06:06UTC。

307 in progress: finitebase exactly3reduced support, spanplane a=0; k=dim(U∩aV). k4 impossiblefinite; k3 planeP2⊂<bc,bd,cd>. annsupport1 producesline,annsupport3 producesfourplanepts (306, impossibleexactly3); henceannsupport2 P=<q1=b(c-d),q2=cd>. Want prove k3 entirelyexcluded whenonly3support. Outside t=s0 gives295adjacent withfourindependentpoints.
Allnormalforms:
Outside h(a²)neq0: U=(ab,ac,ad,q1+t a²,q2+s a²). diag(A,B,C,C) normalizesnonzeropair(t,s) to(1,0),(0,1),(1,1). Allthreefull7kernels/allH0 (work/307_constant.json indices0,1,2).
Tangent h(a²)=0 p∈P², U=(a²,a kerp,q1+graph,q2+graph). q1,q2 gradientrank2 exceptp=(1,0,0) and(0,1,1). graphkillgeneric. normalizerdiag(B,C,C),c/dswap yields p=(1,1,r),p=(0,1,r),p=(1,0,0). Firstfamily U=(a²,a(c-b),a(d-rb),q1,q2); second U=(a²,ab,a(d-rc),q1,q2). Two extra graph1 reps atcritical points: b_graph=(a²,ac,ad,q1,cd+ab),mid_graph=(a²,ab,a(d-c),q1+ac,cd). Allgraphnormalizationmustprove/verify.
work/cy0_307_generic.py generated7kernels forbothoneparamfamilies. p_nonzero Nminor const*r^5, M48minor const*(r-1)^2, soopenrneq0,1 full7/allH0. p_zero Nminor const*r(r-1)^2,Mminorconst*r³(r-1),sameopen/allH0. Allr0,1 separateconstantkernels work/307_boundary.json: indices0,1(nonzero0/1),3(zero1) all7/allH0; index2(zero0)kernel10/Pf127, allHj²∈I. Nootherroots hidden.
work/307_constant.json: bcritical index3 kernel10/Pf103 nonzeroH, b_graph index4 kernel10/Pf127 allHnilpowers(3,3,3,2,2,2), midgraph index5 full7allH0.
Crucial bcritical completeexclusion: U=(a²,ac,ad,b(c-d),cd). Ccoordsu0..9 selected(01),(02),(03),(04),(0,10),(12),(13),(14),(19),(24). FullC saved. H0,H3,H4 nilpowers2. NonzerochartsH1,H2,H5 force L=(u6+2u8,u2²u8)zero via6membershipidentities. Together3nil=9ids. work/307_tangent_b_lift.sing/log/witness.txt produces all9; powerslookup log. Ifu2neq0⇒u8zero⇒u6zero, fullFcolumn3=u2a² actualsquare excluded. Ifu2zero thenu6=-2u8, C_Kabrowzero. Projectionc=d=0 sendsallR into span(a²), soA surjectsfree<a,b>/(a²). Atdegree13freequotientdimF15=610>target560, exclusion. Doesnotrequiredomain/PBWassumption.
Earlier bcritical positive-looking model: u2u4zero,u6=-2x,u7=u9=r,u8=x,u3=t,u0=p,u1=v,u5=q witht²=2(p+v)r. Hnonzeroforcesx,r≠0. FullnormalizerG=[[A,X,Y,Y],[0,B,0,0],[0,0,C,0],[0,0,0,C]],swapcd. topfactorABC², p'=(A²p-AYq+AYt+Y²r)/(BC),v'=(A²v+AYq+AYt+Y²r)/(BC),t'=(At+2Yr)/B,q'=Aq/B,r'=Cr/B,x'=x. Canreducecanonicalp1,v-1,t0,r1,qλ,x1 but unnecessary: abovefreequotientkillsall. DO NOTclaimnewregularfamily! actionexploration work/cy0_307_b_action.py/log reusable butnotformalneeded.
Explicitlifts currently work/307_prepare_lifts.py; b9ids,b_graph6ids,p_zero_zero6ids =>21total. Needpackinput, formalverifier, TEXproof, integrate307, rebuildPDF/push. Nothingformal307createdyet. GenericrawjsonkeysU,N,kernel_pivot,kernel_determinant,constraint_rows,constraint_cols,constraint_determinant,C,H. Constantfulljsonsame302format. Verifiercanadapt306: assembleconstantlist6+boundary4; allH0 indices0,1,2,5,6,7,9; membershipindices3,4,8. Bothgenericopenrneq0,1 andstoredminors. VerifyfullFsquare/quotientcases. Remainingoutsidezero U=(ab,ac,ad,b(c-d),cd) has3planeptswithdoubleb +outsidea, fourindependent =>295adjacent; canexplicitmap supportadjacent ifneeded or fourindependent theorem enough. Claimonlynecessityfiniteexactly3=>k2, noAS classificationbeyondthis.
306 integrateexecuted/formalPASS/PDF663–664checked, committed9ee380c; pushconfirmationpendingnexttoolcall atnote. 305 latestconfirmed738bf974...12:06:06Z.
Next308 k2 threepointplane: U∩aV=aW2, planeprojectionfull<bc,bd,cd>. NeedclassifyW2 understabilizerthreepoints (S3diag andbcd+=a). Casesa∈W2 vsnot; 3dimgraph intoaV/aW2 (6params). Shears3 mayremove3, residualtorus canreducecoeffs. Notyetworkedout. Supports2/1 stilllater. ExistingNONDEGENERATE_BASE_GEOMETRY saysJ1=0finiteZ length4or5, couldusealgebraclasses toorganize remaining.

307 now正式PASS。code/verify_scalar_quarter_three_point_plane_pencil_excluded.pyと同名入力/証明書/証明。全10constantkernels、2genericfullkernelと明示minor、21memberships、全graphshears、全source平方/quotient障害を検証。proof_written/auditpending/noveltyunsearched。integrate307実行後にPDFbuild。bcriticalを正則候補と思った探索は最終採用せず、free<a,b>/(a²)商によって全排除した。
308 k2 preliminary: U⊂aV+<bc,bd,cd>,U∩aV=aW2、planeprojectionfull3。a∈W2ならW2=<a,l>でl support1/2/3→l=b,b+c,b+c+d。a∉W2ならshearでW2⊂<b,c,d>にでき、annihilatorp support1/2/3→W2=<c,d>,<b-c,d>,<b-c,b-d>。計6軌道、各graph3→aV/aW2dim2なので6coeff。まだfullkernel未計算。a∈W2,l=bのgraphはa²,abを含み、shearb+=ta,c+=va,d+=waでbc/ad,bd/ac,cd/acad残余6から3へ。代表U=(a²,ab,bc+βad,bd+γac+δad,cd)（αacをbshiftでkill、cdのac/adをd/cshiftでkill）見込み。残余torusとc/dswapでtracefree2x2graph行列mod scalarIに類似。a∉W2,p support1ならW2=cd、U=(ac,ad,bc+ta²+uab,bd+va²+wab,cd+xa²+yab)、残余b+=zaが3a²係数をabcoef倍だけshift。これらは未証明未検証の次候補。
有限非退化schemeJ1=0の既存定理ではlength4or5。三点支持length4はdouble+simple+simple、length5はtriple+simple+simpleまたはdouble+double+simple。これを今後normalformsの補助に使えるが、J1=0全般は未証明。
306 push9ee380cf0008743c4dc325e7c8989eccc6cf223b confirmed12:15:21UTC。次checkpoint12:45頃。

308 formalPASS: code/verify_scalar_quarter_three_point_coordinate_flag_excluded.py; input/cert same slug; proof TEXwritten. Scope finite3pointbaseplanea0 coordinatesb,c,d, U∩aV=<a²,ab>. Fullgraph6 coeffshear→U=(a²,ab,bc+βad,bd+γac+δad,cd). shear b+=ta,c+=va,d+=wa sendsα,δ,ε,ζ→α+t,δ+t,ε+w,ζ+v. Setαεζ0. DiagA,B,C,D givesβAD/BC,γAC/BD,δA/B;swapc,d+regauge gives(β,γ,δ)→(γ,β,-δ). βγnonnullnormalize1,1 andδ=r arbitrary; boundary4=(0,0,0),(0,0,1),(1,0,0),(1,0,1).
Genericfullkernel5 forallr: work/308_l_b_nonzero_generic_unit.json storesconstantM50minor=-2-2i, N5minor128i; allH0. OriginalgenericMminorproportionalr waschartartifact, secondminoratr0 isconstant. All4boundaryfullkernels10,10,7,7 withPf141,164,111,122. One-zero7kernels allHj²∈I (12ids). Bothzero0 H0²H1²H2²∈I; L=(u1,u5,u6), L*H3²,L*H4²,L*H5 ∈I (9+3=12ids). Bothzero1 H0²H1²∈I;L=(u1,u3,u6+u7), allL*Hk² k2..5 (12+2=14ids). total38. Residualbothzeros projectb=d=0 allF inspan(a²), Kacrowzero ⇒free<a,c>/(a²) quotienth13=610>560. All excluded, no正則族。
308 notintegratedyet atnote time. Needintegrate308, PDFs, push; noPDFbuildcurrently. 307 alreadyintegrated/PDF665–667checked and pushed34386c8fc4209744c839fc86273c5195952bfa62 confirmed2026-10-27T12:24:29Z, nextcheckpoint12:55. Currenttime~12:29.
309 (next of6 W2types) started: W2=<a,b+c>. Fullgraphmoda²,a(b+c): bc+αab+βad,bd+γab+δad,cd+εab+ζad. shear b+=u a,c+=v a,d+=w a givesα+v-u,βfixed,γ+w,δ+u,ε-w,ζ+v. Setu=-δ,v=-δ-α,w=-γ; normalU=(a²,a(b+c),bc+βad,bd,cd+Pab+Qad),P=ε+γ,Q=ζ-δ-α. DiagA,B,B,D givesβ'=AD/B² β,P'=A/D P,Q'=A/B Q. βPnonnullnormalizeβ=P1,Qr. boundary6 βP0: (β,P,Q)=(0,0,0),(0,0,1),(1,0,0),(1,0,1),(0,1,0),(0,1,1). No needprove pairwiseorbitdistinct forcoverage. work/cy0_309_l_bc_constant.py→309_l_bc_constant.json andwork/cy0_309_l_bc_generic.py→309_l_bc_nonzero_generic.json running. Needallkernel/Pf,H andboundaryanalysis. Possibleallβnonnullbase3reduced,βzeroonefatpoint(length4). NoASexistclaim.
Other4W2cases remain after309: a∈W2 support3 l=b+c+d; a∉W2 annsupport1/2/3. Forl=b+c+d, complementab,ac,graph6 alpha,beta forbc,gamma,delta forbd,epsilon,zeta forcd. Shear b+=u a,c+=v a,d+=w a givesα+v,β+u,γ+w-u,δ-u,ε-v,ζ+w-v. Setu=-β,v=-α,w=-γ-β, normalU=(a²,a(b+c+d),bc,bd+P ac,cd+Q ab+R ac),P=δ+β,Q=ε+α,R=ζ-γ-β+α. DiagA,B,B,B scalesP,Q,R byA/B, soP² pluszero underS3 finiteaction; genericfullkernelcanbecalculated3vars orchartoneparam2vars, butspecialrankloci needcompletecoverage. Notyetstarted.
a∉W2 types byprojectionhyperplaneQ2⊂planeW3 aftershear: Q2=<c,d>,<b-c,d>,<b-c,b-d>. FirstnormalU=(ac,ad,bc+ta²+uab,bd+va²+wab,cd+xa²+yab)6coeff, residualb+=za shiftsall3a²coef byabcoef*z. Needcyclickernelconstraintsbefore furtherorbitnormalization.

308統合済み、PDF再構築中。正式検証PASS、独立監査pending、新規性unsearched。


309 ACTIVE, notformalized yet. Scope c1 finite3support b,c,d onplanea0, U∩aV=<a²,a(b+c)> (support2 flag). Allgraph→U=(a²,a(b+c),bc+βad,bd,cd+Pab+Qad). Shears b+=u a,c+=v a,d+=w a givegraphα+v-u,βfixed,γ+w,δ+u,ε-w,ζ+v; chooseu=-δ,v=-δ-α,w=-γ toreduce. DiagA,B,B,D givesβ AD/B²,P A/D,Q A/B. βPnonnullnormalizeβ=P1,Qr. Boundary6=(β,P,Q) zero0(0,0,0),zero1(0,0,1),beta0(1,0,0),beta1(1,0,1),p0(0,1,0),p1(0,1,1).
Datawork/309_l_bc_constant.json, scriptscy0_309_l_bc_constant/generic.py. Constantkernels7,7,5,5,7,7;Pf125,144,21,22,163,165. beta0/beta1 allH0 identically. p1 allHj²∈I (needlift). GenericβPnonnull allr kernel4! M51minor8-8i,N4minor64 constant, allrfull. RealCcoords viaconstantminor-64i givesv0..3; work/309_generic_pf.json generated46Pf, containsv1^4 exactly. H=(v1³-2v1²v3,-v1³-2v1²v3,0,0,0,0). Thusrank6⇒v1zero⇒H0, excludesallgenericr. No extra membership needed, directPf.
Boundaryzero0 U=(a²,a(b+c),bc,bd,cd). Full7 selected(01),(03),(13),(14),(23),(24),(34). H0,H1 nil2. satH2: u6,u4+u5,u3,u2,u0. satH3:u6,u3,u2,u1; satH4:u5,u3,u2,u1;satH5:u4,u3,u2,u1. OnH3/4/5 necessaryu1,u2,u3zero⇒K_adrowzero⇒projectb=c=0 allR inspan(a²), free<a,d>/(a²) h13=610>560 exclude. H2 candidate u0u2u3u6zero,u4=-u5;u1u5nonnull sinceH2=-2u1²u5. FullF relationrows inwork/309_candidates.log. Letk=u5/u1, relations:
 a²+i k bc=0;bc+cb=0;a(b+c)=i(b+c)a; da=ad; db=-i c d; dc=-i b d.
NOTE earlier misreadrowsbd=i dc asbd=i db falselysuggestedOreinvalid; corrected db/dc swap. A3=20,A4=35,A5=56 (onlyevidence, regularityproofbelow).
Boundaryzero1 U=(a²,a(b+c),bc,bd,cd+ad). H0,H1,H3 nil2. satH2/H5 L=(u4,u3,u2-u5,u1). Candidatesu0,u5,u6 free,H2=-2u0u5u6,H5=-4u0u5u6. FullT3rank42⇒A3>=22 allspecializations (work/cy0_309_candidates.py/log). satH4 L=(u5,u3,u2,u1), candidatesu0,u4,u6 free,H4=-4u0u4u6; fullT3rank42⇒A3>=22. Bothalsoactuala² inR atnonnull butuniformT3safe. NeedL*H2/H5 andL*H4 plus3nil lift; nofullUgenericbasisdrop.
Boundaryp0 U=(a²,a(b+c),bc,bd,cd+ab). H0,H1,H4,H5 nil2. satH2 L=(u5,u4+u6,u3,u1,u0+u2). candidateu2,u6 nonzero,H2=8u2²u6. satH3 L=(u5,u3,u2,u1)⇒K_adrowzero⇒projectb=c0 free<a,d>/(a²) exclude. Candidate k=u6/u2 relations:
 a²-i k bc=0;bc+cb=0;a(b+c)=i(b+c)a; da=ad; db=-i c d+i c a; dc=-i b d+a c.
A3=20,A4=35,A5=56. Formalpositive proofbelowunifies withzero0 byk sign.
Allsurvivingpositivefamilies normalizek nonzero toone viaa/b ratio. zero0fullprojectionstabdiag(A,B,B,D),plusb/cswap; noadditions:bc forcesb/c a-additionequal,bd forcesadadditionzero andabadditionfromd zero. Fixk diagonalA²=B²; swapA²=-B². ThusAutGm²×C4, generatora→ia,b↔c,d→d. p0diagonalstabdiag(A,B,B,A) (cd+abforcesD=A), swapcomponentG columns aAa,bBc,cBb,d=Aa-Ad (D=-A,Z=A), nootheradditions. Fixk diagonalA²=B²,swapA²=-B². AutGm×C4, gen a→ia,b↔c,d→i(a-d). NeedverifyfullCcongruence/relationsandproofnormalizer. zero0/p0projectiondistinct becausegraphPzero/nonzero underfullnormalizerofbase3points+flag; b/cswap sendsP to-P, cannotzero; alternatively normalizercalculation/reduced base doublepointd distinguishespointperms. Bothhavebaseb,c simple,d double, schemesprojectivelyequivalent? U spaces aredifferent hyperplanesinI2 andP notzero invariant givenflag. Fullreducedpointset forcesd fixed(double),b/cperm only, soderiveG andcomparison. Noothercrossflag equivalencepossibleuniqueplaneandl support2.
POSITIVEASregularproof (mustimplementexact): defineBκ(a,b,c), κneq0, relationsbc+cb=0,a²+iκbc=0,a(b+c)=i(b+c)a. Letx=b+c,y=b-c. Thenx²-y²=0, ax=i xa, yx-xy=4i/κ a² (check:bc=i a²/κ, yx-xy=4bc). Automρ(a)=-i a,ρx=x,ρy=-y (equiv b↔c). ZhangtwistB^ρ hasALLSYMMETRIC relationsx²+y², ax+xa, xy+yx-t a² witht=i*(4i/κ)=-4/κneq0. Itsquadraticdual commutativeE=k[α,ξ,υ]/(αυ,ξ²-υ²,α²+t ξυ) (confirmtensorpairingfactors). Commonzero onlyorigin:υ0⇒ξ0⇒α0;α0⇒ξυ0 fromtneq0⇒ξυ0. Thus3quadraticCI, Koszul andFrobeniusHilbert(1+t)^3 ⇒dualASregular3, untwistgivesBκAS3. NeedexacttwistmappinganddualRorthogonalitycheck; citeexistingquadraticCI/KoszulFrobeniuslemmas notexternalunverifiedcitation.
AdddOre withσ(a)=a,σ(b)=-i c,σ(c)=-i b andδ(a)=0,δ(b)=h i c a,δ(c)=h a c. σauto becausebc signswapcompensates(-i)²;δpreservesall3baseR:
 δ(a²+iκbc)=iκ[(-i c)(h ac)+(hi ca)c]=0.
 δ(bc+cb)=h(bca+acb)=0 usingbc commutesa (a²relation)andcb=-bc.
 δ(a(b+c)-i(b+c)a)=h(a²c+ca²)=0 sincea²~bc anticommutesc.
Soallκnonnull,h∈k AS4Ore. h0zero0, h1p0 afterκ=-k. Fullsourceequalityallκ/h0/1 mustverify. κrescaleA²/B² nonzero, hrescaleA/D, soonlytwoordinaryclasses h0/h1 (projectionP0/nonzero). Topcyclicgivesνi. Expectcanonicalκ1,h0/1, actualCmodels choosezero0 u1=u5=1; p0 u2=1,u6=-1,u0=-1,u4=1 givesκ1. Candidateh normalizationperfullprojectiongraphP originally1 fine.
Nextstep extractallmemberships bySingularlift fromsats. Thenimplementformal309 fullgeneric4kernelPf/H, boundary6fullkernels, nilandL identities, uniformtwoA3badfamilies,freequotients, positiveOre+Cliffordtwist+allnormalizer/aut. TEX/integrate309/PDFpush.
308integratedalready, formalPASS/PDF668–669visuallychecked. Commit e? justcreatedlatestnexttoolconfirm. Prior307push34386c8...12:24:29. NoPDFbuildrunning, nootherlongjobsatnotes.
Update12:42: regularproof exactwork/cy0_309_regular.py PASS: sourceallκ forzero0/h0 andp0/h1, allOreσ/δidentities, Cliffordtwist anddualorthogonality, proposedfullAutgenerators andconnectedtori. Sourcepositiveκ1 Cmodels zero0u1=u5=1,u4=-1; p0u0=-1,u2=1,u4=1,u6=-1 (otherzero). Newformal309 verifierbuilt andrunning session26475, logwork/309_formal.log. Inputpacked atresearch_inputs/scalar_quarter_three_point_two_coordinate_flag_complete_witness.json. Formalincludes50lifts (zero0=16,zero1=15,p0=13,p1=6), fullgenericrealC/Pfv1^4, twoA3badfamilies, freequotients, source/Ore/twist/Aut, ArtinCIHilbert1,3,3,1, exactgraphshear. NeedproofTEX/integrate/PDF. NoPDFbuildrunning.
308 push e58cfa6e2391c1f06faaec2b2b4f1dd378505527 confirmed2026-10-27T12:38:49Z; nextcheckpoint13:09UTC. STATElast_checkpoint updatedexactSHA/time.
Important baseσ formulasδ exactidentities implemented; twistCIdual isE=(αυ,ξ²-υ²,α²-4ξυ/κ), notfactor2. Twistedall-symmetric R=(x²+y²,ax+xa,xy+yx+4a²/κ). Bsource variabletransformb=(x+y)/2,c=(x-y)/2; explicitformalcheckadded. δRbc=h/(iκ)(Raa*a-a*Raa)+h*a*Rbc;δRaa=0;δRax=h(Raa*c+c*Raa-iκ Rbc*c).
Autnecessity: base3points hasunique doublepointd, simpleb,c, planea0. GeneralG aAa,bBb+Xa,cCc+Ya,dDd+Za (orbc swap). U∩aV=a(a,b+c) forcesB=C; bc forcesX=Y; bd adcoefficientforcesX=Y0. zero0 no-swap forcesZ0, unrestrictedD. p0 no-swap Z0,D=A. zero0swap sameZ0,unrestrictedD. p0swap requiresD=-A,Z=A. Fixκ demandsA²=B²(no-swap) orA²=-B²(swap). GroupsstatedGm²×C4/Gm×C4. Crosszero0→p0: no-swapbdforcesZ0 butcdcannotacquireab;swapbdimage forcesZ=-D whilecdimageforcesZ0⇒impossible. Theseprovefullordinarynonisomorphism, notjustpartialautomorphism.

309正式PASS、証明完成原稿。二通常同型類Q_h h0/1 relationsbc+cb0,a²+ibc0,a(b+c)=i(b+c)a,da=ad,db=-icd+hi ca,dc=-ibd+hac。Aut h0 Gm²×C4,h1 Gm×C4。fullregular/normalizerproofはSCALAR_QUARTER_THREE_POINT_TWO_COORDINATE_FLAG_COMPLETE.tex。50lifts,全generic4核Pf v1^4,6constantkernels,全badboundary,allOre/twist/aut exact PASS。独立監査pending/newnessunsearched。integrate309後PDFbuild。
次310: support3flag l=b+c+d。normalU=(a²,a(b+c+d),bc,bd+P ac,cd+Q ab+R ac)。全6graphcoefからshear3で上記へ（308notes参照）。diagonal A,B,B,BはPQRをA/B同倍率、S3planepermutationが残る。三点全てでl非零なので基点schemeは常に平面内の被約3点、厚みなし（a²とa*lで局所a0）。だがJ1=aからAS不可能という一般lemmaは未証明なので計算排除が必要。P1,Q=x,R=yの2paramchart、P0,Q1,R=rの1paramchart、P=Q0,R1とallzeroの2constで全係数被覆できる。全kernel/rank特殊曲線は未計算。


310正式PASS。U=(a²,a(b+c+d),bc+p ac,...)ではなく、正しくU=(a²,a(b+c+d),bc,bd+p ac,cd+q ab+r ac)。全pqrのkernel4、M51minor-2+2i、N4minor1。v0=-i u0+fへ全多項式可逆変換でC real。Pf120、14ids。H0,H2nil2、H1/H5forces u1=q=p+r=0、H3forcesu3=q=p=0、H4forcesu2=q-r=p=0、全3残余族のfull11sourceT3rank42⇒A3≥22。従ってa²含有三旗型は308排除/309二ASclasses/310排除で完了。独立監査pending。
311未着手: a²notinUの三旗はW2=<c,d>,<b-c,d>,<b-c,b-d>。annsupport1の全graphU=(ac,ad,bc+t a²+u ab,bd+v a²+w ab,cd+x a²+y ab)。normalizerはdiag(A,B,C,D), c/dswap, b+=z a（c,d shears不可）。このshearは(t,v,x)にz(u,w,y)を加える。a≠0追加基点はc=d=0, t+u b=v+w b=x+y b=0に対応する。有限ちょうど3supportではこの共通affine根を排除しなければならない。b支持点はy!=0でreduced、y0でfatの可能性。c,d点は常にreduced。J1=aの一般排除lemmaは未証明、fullvariablesupport305と混同しない。


311正式:被約3点かつU∩aV=<ac,ad>を排除。全6coef U=(ac,ad,bc+t a²+u ab,bd+v a²+w ab,cd+x a²+y ab)。被約性iff y!=0。b+=zaでx0、有限3pointは(t,v)neq(0,0)、cdswapでvneq0、diagでv=y1。全3coef y1_v1 kernel4, Mminor-(1+i)(tw-u)^3,Nminor-256i、Ccoordinate minor-256、66Pf H1²,H2²所属。Δ0再計算kernel5、t!=0 Mminor t²/4,Nminor(4+4i)t²,H all0。t0はw0/1で各kernel5,H0、Mminor-1/4,Nminor1/1024。証明とformalverifier完成、auditpending。

312探索中（全annsupport1の非被約境界y0、証明未完了）:
U=(ac,ad,bc+t a²+u ab,bd+v a²+w ab,cd+x a²)。diag(t,u,v,w,x)→(A²/BC t,A/C u,A²/BD v,A/D w,A²/CD x), b+=z a adds z(u,w) to(t,v)。
x!=0 normalize x1。
(u,w)neq0はcdswapでu!=0、u1にし、bshift t0。x1,u1を保つ残余diag C=D=Aにより v→(A/B)v,w fixed。v=0or1、w=lambda任意の2族:
x1_e0 U=(ac,ad,bc+ab,bd+l ab,cd+a²);
x1_e1 U=(ac,ad,bc+ab,bd+a²+l ab,cd+a²)。
(u,w)=0は(t,v)=(0,0),(1,0),(1,1)の3const x1_zero,x1_one,x1_two。
x=0: 全a!=0基点は t+u b=v+w b=0。
Δ=tw-uv!=0ならcdswapでu!=0、shift t0, vneq0、diag u=v1, w0or1。2const x0_delta_w0/1 U=(ac,ad,bc+ab,bd+a²+h ab,cd)。
Δ0で(u,w)neq0なら共通affine根がありoutside4thpoint⇒現在の3point対象外。
Δ0でu=w0なら(t,v)neq0が必要（両0はline）。2const(t,v)=(1,0),(1,1):x0_zero_one/two。
つまり2oneparam+7constで被覆（y0）。cy0_311_remaining.pyのfullkerneldataでx1_zero7/Hall0、x1one/two7、x0delta2つ7、x0zero2つ10。
x1_e0generic7 Mminor lambda³(-1+i)/128,Nminor (1+i)(lambda+1)²/33554432。lambda0と-1でfullkernel別計算必要（Nminor-1はbasisdegenerationで真のrankjumpとは限らない）。
x1_e1generic7 Mminor lambda³(1-i)/128,Nminor -i lambda(1-i)/33554432。lambda0別計算必要。
work/cy0_312_pf.pyが全2generic+6constのCを実係数化・Pf計算中。coordinate変換の追加除外因子/分母を必ず確認。まだ正則性・orbit・排除は未証明。

他の平方非包含2旗の探索（未証明）:
ann2 W2=<b-c,d>, shear b,c+=z aでu_ab(bc)を0にして
U=(a(b-c),ad,bc+t a²,bd+v a²+w ab,cd+x a²+y ab)。残余diag(A,B,B,D)。
a!=0基点条件s²+t=v+w s=x+y s=0。
全5param generic kernel4、Mminor(1+i)(-v y+w x)^3,Nminor-256i v y²(-v y+w x)^3。全H非零の大きな式。work/311_ann2.jsonあり。
Δ=-v y+w x!=0ならcdではなくb/cswapで(v,w)↔(x,y)、v y!=0chartへ移せる。diagでv=y1⇒3param(t,w,x),Δ=w x-1。
Δ0かつ(w,y)neq0ならswapでy!=0を選べる。y1としてx=k,v=w k。有限3点条件t+k²!=0。残余A/Bでk!=0を1にでき、t,w2params(t!=-1)。k0はt1,wparam。w=y0なら(v,x)neq0必要、swapでv1、t0or1,xparam。これらでann2被覆見込み、未実装未証明。
ann3 W2=<b-c,b-d>は同時shearでbcのab係数0にしてU=(a(b-c),a(b-d),bc+t a²,bd+v a²+w ab,cd+x a²+y ab)。a!=0基点条件s²+t=s²+v+w s=s²+x+y s=0。fullgeneric kernel4まで計算したがminorが90sec timeout、未完了。work/cy0_311_otherflags.py。大きい5paramminor再試行を無制限にしない。別chart正規化、kernel制約minorの疎構造・小ブロック化を試す。


312正式PASS: scalar ±i c1 finiteexactly3supportのU∩aV=<ac,ad>は全て排除（311reduced+312nonreduced）。全95originalPf identities,4free quotients, E0A3>=22, E1±1degree4/5obstructions。compressedinputjson.gz7.2MBはessentialcoefficient証明書、raw20MB。flintflatparserで厳密検証PASS。独立監査pending。
二一変数族E0λ=(ac,ad,bc+ab,bd+λab,cd+a²)、E1λ=(ac,ad,bc+ab,bd+a²+λab,cd+a²)の全核7。M0minor±(1-i)/128constant。M0のfreecolumnsでN=Nfree^-1Nを正規化、Nminor1,Ccoordminor-1,分母1。以前のλ0,-1exceptionはbasis/chart由来で真のrankjumpでない。新minimaljson/pfが全λを一括被覆。
E0全Pf163,H0,H1,H2,H5nil2。H3,H4nonzeroはL=(u5+u6,u2-u3,u1-u3,u0,λ+1)0、全L*H²。残余λ=-1,u5=-u6,u1=u2=u3,u00の全3coefT3rank42⇒A3>=22。
E1全Pf165,H0,H2nil2。H1,H3,H4nonzeroはL-=(u5+u6,u4,u3,u2,u1-u6,u0,λ+1)0。H5nonzeroはL+=(u4-u5-u6,u3,u2,u1+u6,u0,(u5+u6)^2,(λ-1)^2)0。全30ids。結局λs=±1,u0u2u3u40,u1=-s u6,u5=-u6,u6nonnull。topscaleu61。λ-1はA3=20,A4=35だがA5=59>56、λ1はA4=37>35（A5=66 exploratory）。fullRrank6全columnsからdegree matricesexact。
7constantformsはproof表。Z=(ac,ad,bc,bd,cd+a²)full7/Hall0。D0/D1full7各H²nil。F1/F2full7、T1/T2full10は95idsの条件下で全11columnsをcd0へ射影すると(a²)に入る。自由商k<a,b>/(a²), h13=610>560。残余conicを扱う必要なし。T2H1,H2^4∈I証明の直接lift/multiplyA*Vは60/90sec timeout。代わりG=liftstd(I,A),V=lift(G,T)をfactored保存しI*A=G,G*V=TをFLINTで再検証（271intermediateG）。成功。巨大expandedWを再生成しない。

次313: a²非包含の残るannsupport2 flag W2=<b-c,d>。全graphはshearでU=(a(b-c),ad,bc+t a²,bd+v a²+w ab,cd+x a²+y ab)。5coef。a!=0基点条件s²+t=v+w s=x+y s=0。Delta=-v y+w x。Delta!=0はbc交換でv yneq0chart、diagでv=y1、3params(t,w,x),Delta=w x-1。Delta0で(w,y)neq0はy1としx=k,v=w k。kneq0はk1で2params(t,w),t!=-1。k0ならt1,wparam。w=y0なら(v,x)neq0、swapでv1,t0or1,xparam。よって1三変数族+1二変数族+3一変数族でfinite3point被覆。これを全kernel/minors/Pfから解析する。上記swapはb/cでありc/dではない。
残るannsupport3 W2=<b-c,b-d>はU=(a(b-c),a(b-d),bc+t a²,bd+v a²+w ab,cd+x a²+y ab)。全5paramgenerickernel4だがMminor計算90sectimeout。無制限再試行せず正規化chart/疎matrixminorを使う。両annsupport2/3ではW2がどのsupportpointでも同時零にならず、局所a0なので全基点はreduced3points。J1=aの一般AS排除lemmaは未証明。a²含有3flagsは308排除/309二ASclasses/310排除、annsupport1は311/312排除。残る2flagsを排除できれば全3pointが309二classesになる。


313正式PASS: scalar±i c1 finite3support U∩aV=<a(b-c),ad>全排除。18普遍originalPf identities,5genericpolyfamilies+13boundarykernels。独立監査pending。
全6graphcoefからb,c+=za shearでbcのabcoef0。U=(a(b-c),ad,bc+t a²,bd+v a²+w ab,cd+x a²+y ab)。diag(A,B,B,D)とbc交換。outsidea1条件s²+t=v+w s=x+y s0。
Delta=-v y+w x!=0ならv=y1にnormalize⇒A(t,w,x),wx!=1。kernel4,Nminor-256i(wx-1)^3,Mminor(1+i)(wx-1)^3。Pf155,GCDPはcommonlinearpolynomialf(z0..3)、Pf/GをSingularで使いliftH²/Gを取得するが、formalcheckerは元のPf*W=H²全6本を直接検証（因子の非零仮定なし）。
Delta0,(w,y)neq0はy1,x=k,v=wk,t+k²!=0。kneq0⇒k1族B(t,w),t!=-1。k0⇒t1族C(w)。w=y0なら(v,x)neq0、v1,t=0/1⇒D0(x),D1(x)。
B/C generic4,Nminor256w、Mminor(1+i)w³(w-1)(w+1) times(t+1)^3 forB。Dgeneric4,Nminor256x²,Mminor-(1+i)x(x-1)(x+1)。B/C Pf80,D0/1Pf77、H3..5identzero,H0..2²originalIの所属各3本。これらuniversalpolyidentitiesは全params。
全boundary12+extra1: B/Cw0/1,D0/1x0/1はfull5,H all0。B w0はNminor定数*t,Mminor(t+1)^3/4、t0をextra full5で再計算(Nminor1,Mminor1/4)。B w1Nminorconst,Mminor(-1+i)/2*(t+1)^3。B/C/Dのminus1はfull4、BのMminor6(1+i)(t+1)^3、他const6(1+i)。genericNをminus1specializeしてNminor非零なのでgenericbasisがfullkernelを尽くし、genericHnilidsが適用できる。formal全PASS。
全three-pointの既済flags: a²-containing 308excluded/309twoASclasses/310excluded; no-a² annsupport1 311+312excluded; annsupport2 313excluded。残りannsupport3が最後。これを排除できれば全3pointは309二classesで完了。

314active: U∩aV=<a(b-c),a(b-d)>。同時shearb,c,d+=zaでbcのabcoefを0にしてU=(a(b-c),a(b-d),bc+t a²,bd+v a²+w ab,cd+x a²+y ab)。outsidea1b=c=d=s条件s²+t=s²+v+w s=s²+x+y s0。差を取ってDelta=(v-t)*y-w*(x-t)。Delta!=0はbinary restrictions span3、Delta0はbasefreepencilの場合などに分岐できる。残余diag(A,B,B,B)はt,v,xを(A/B)²,w,yをA/Bでscale、S3permutationはbcのabcoefを再度shearで消して作用。
旧cy0_311_otherflags.pyと新cy0_314_sparse.pyはgenerickernel4のprint後に時間切れ。以前のnotesはMminorだと書いたが、ログとコードを再点検するとNの4×4detがSymPy general .detで停滞していた。次にcy0_314_polydet.pyでDomainMatrix over QQ(i)[t,v,x,w,y]の多項式detへ変更し、Nをdet前に314_ann3_raw_kernel.jsonへ保存する。Mのpivotはsparsepoint(t,v,x,w,y)=(0,1,0,0,1)へ変えている。同じ失敗を無制限再試行しない。小行列式がなお重ければM0^-1*MのSCCブロック分割や、Uのq4-q3,q5-q3による単純化を試す。


314追記: numeric-pivot版で全5param kernel4を保存成功。以前の停止はgeneric fraction-field rrefによるpivot選択にもあり、Nを数値点(1,2,3,5,7)で評価してpivot[0,1,2,4]を選び、多項式環detを計算するとNminor=256i*v*(-t*w+t*y-v*y+w*x)*(t*v-t*x-v*x+v*y²-w*x*y+x²)²。Nは314_ann3_raw_kernel.json、minor付は314_ann3_early.json。次はM51minorが重く、cy0_314_minor_blocks.pyで数値M0の逆行列を掛けてSCCブロック分割中。genericrankの完全性はこの時点ではまだ未証明。

314追記2: M0^-1*MのSCCは15次ブロック一つと36個の1次ブロックに分解され、15次det=-(-t*w+t*y-v*y+w*x)^3。他は全1。よって元のM51minor=(1+i)*(-t*w+t*y-v*y+w*x)^3を取得。314_ann3_with_minors.jsonへ保存。Delta!=0の全核を覆うためNの余分なvとQ因子を除く正規化（Mのfree columnsでNを単位化）を次に行う。

314正式PASS。scalar Nakayama±i,c1,有限基点の被約支持がちょうど三点の場合を完全分類した（独立監査pending）。六旗型のうち最後のU∩aV=<a(b-c),a(b-d)>を全排除。残るのは309の二通常同型類Q0,Q1、AutそれぞれGm²×C4,Gm×C4。非被約成分も含む。全体分類の完了ではない。
全graph6係数は同時shearでbcのab係数を消し、U=(a(b-c),a(b-d),bc+t a²,bd+v a²+wab,cd+x a²+yab)。Delta=-tw+ty-vy+wx。Delta!=0全5param核4、NminorDelta³、Mminor(1+i)Delta³。M51minorは定数基準行列の逆を掛けてSCC分解、一つの15blockと36個の1blockで厳密計算。Nfree正規化で人工的な追加因子を除去。Pf163、全6H²元イデアル所属。
Delta0はP(t,k,y)で(v,w,x)=(t+k,1,t+ky),K=t+k²!=0と、Z(t,x)で(v,w,y)=(t+1,0,0)に全被覆。Pgeneric y!=0,1,-1、Zgeneric q=x-t!=0,1,-1は核4、Pf各92、H3..5恒等0、H0..2²所属。合計12identities。minusoneは全核4でgeneric核特殊化が完全なので恒等式適用可。zero境界は核5,H全0、Nminor定数4+4i。PのMminor m1=(-1+i)ktK²/4,m2=iK²(K+kt)/4、4m2/i-4m1/(-1+i)=K³。Zのm1=(-1+i)t/4,m2=i(t+1)/4、同結合1。この二patchで全特殊曲線も覆う。
one境界Pはa→-a,b→b+a/2,c→d+a/2,d→c+a/2でP(t,k,0)→P(t+k-1/4,1/2-k,1)、K保存、対合。Zはa→ia,c↔dでZ(t,t+1)→Z(-t-1,-t-1)。元5列の可逆変換を検証済み。
次315: scalar±i,c1有限基点の二点支持、次に一点支持。三点以上は314と295/306で完了。positive-dimensionalは304完了、空基点はONE_COMMUTATOR_HEIGHTで排除済み。NONDEGENERATE_BASE_GEOMETRYのlength4/5はJ1=0を仮定するため一般に使わない。二点をb,cに取り、支持直線の理想(a,d)への制限はbcの非零一方向になる。従ってU∩(a,d)Vは4次元。まずその幾何的帰着と全flag正規化を調べる。全平方零方向やfatpointを最初から落とさない。
計算上の注意: 5param4x55行列のfractionfield rrefによるpivot選択とSymPy一般detはstallした。数値点でpivot選択し、多項式小行列式をDomainMatrixで厳密計算する。Nのbadminorだけを真のrankjumpと呼ばない。constraint minorも検証し、freecolumnsによるNfree^-1Nを試す。大きなPfにはFLINTflatparserと圧縮JSONを使用。再現用inputは全係数を含みSingular不要で検証可能。

315正式PASS。scalar±i,c1,有限二点支持について、二点を含む平面a0でdim(U∩aV)=3となる全対象を排除。全十九代表（七次元核14,H全0、十次元核5）、40元Pf所属恒等式、全11列の平方/自由商障害。従って任意の二支持点を含む平面で交差次元は1または2。独立監査pending。
平面pencilはP22=(d²,bc),P31=(bd,bc+d²)の二型。局所長2+2/3+1を使用。h(a)!=0のoutsidegraphはP22三代表(t,s)=(1,0),(0,1),(1,1)、P31二代表(1,0),(0,1)。h(a)=0はa²含有、p=(h(b):h(c):h(d))。P22 directions111,101,110,100,001、rank1の後3はgraph0/1、それ以外graph0で8。P31directions101,001,110,100,010、最後だけrank1graph0/1で6。合計19。
非零H五代表A=(a²,ac,ad,d²,bc),B=(a²,ac,ad,d²+ab,bc),C=(a²,ac,ad,bd,bc+d²),D=(a²,ab,ad,bd,bc+d²),E=(a²,ab,ad,bd+ac,bc+d²)。C全H²nil、E全H指数3,2,3,2,2,2nil。A:H3,H4²nilかつu8 H0,H1,H2,H5所属⇒u8=0⇒killacは全11列d²だけ。B:H1³,H3H4H5²nil、H0/H2でu9u8u7=0,u3=-2u4⇒H=(8u4²u5,0,-4u4u5u6,0,0,0)、Fcol4=-2u4 a²⇒実平方。D:H1..5²nil、H0でu8=0,u9=2u7,u1²=u3²=u4²0⇒killbdは全11列a²だけ。自由商degree13=610>560。全40証明書PASS。
316未完探索: 二点支持b,cの平面a0への制限が三次元net P⊂<bc,bd,cd,d²>の場合、消滅汎関数h=(r,s,t,u)を用いる。二点保持群b→Bb+Xd,c→Cc+Yd,d→Ddは四次元空間を保つ。u!=0ならX,Yでs,tを消し、h=(r,0,0,1)。r0はbc,bd,cdで三点になるので対象外、r!=0はN1=(bd,cd,bc+d²)へ。u0,s/t両非零はrをshearで消しN2=(bc,d(b-c),d²)。u0,s/t片方非零はN3=(bc,cd,d²)（bc交換可）。u=s=t0はP=d< b,c,d >でlineなので対象外。従って二点netはN1,N2（共にreduced2points）とN3（double+simple）の三標準形になる見込み。消滅汎関数変換の方向・係数を厳密確認して正式化すること。次は各netに対するaW2旗と全グラフ係数の分類。交差次元1の平面は全I_two2となる。
別の全二点構造: 支持直線L=(a,d)に制限するとUの像はbc方向一つ。T=U∩(a,d)Vは4次元、ambient7次元=<a²,ad,d²,ab,ac,bd,cd>。任意ℓ∈<a,d>についてdim(T∩ℓV)=1or2（315で3除外、4はcurve）。Tのbinarymatrixpencil/GL2a,d,diagonalbc,bcへのa,d加算による分類も候補。J1=0の仮定は未証明なので使わない。

316正式PASS。二点支持の平面三次元netをN1=<bd,cd,bc+d²>,N2=<bc,d(b-c),d²>,N3=<bc,cd,d²>の三射影同値類へ帰着。N1/N2reduced2pointsでN1no square,N2hasd²、N3doubleb+simplec。完全群b→Bb+Xd,c→Cc+Yd,d→Ddの消滅汎関数h=(R,S,T,U)作用を厳密検証。U!=0ではS,T消去、R-ST/U=0はthirdpointで対象外、それ以外N1。U0 S,T両非零N2、片方N3、両零lineで対象外。
N1のnormalizerはdiag(B,C,D),BC=D²とbc交換。平方包含旗U∩aV=<a²,aℓ>でℓが両支持点で非零の場合、ℓ=b+c+r dへ。全6graphcoefを3shearsでU=(a²,a(b+c+r d),bd,cd+p ac,bc+d²+q ac+t ad)全4paramsに帰着、全排除。
四普遍核で全係数を被覆: rp!=0核1,Nminor r,Mminor-512i p r4。p0r!=0核2,Nminor r²,Mminor(-64-64i)r4。r0p!=0核3,Nminor1,Mminors m1=-32p³(p+t),m2=(32-32i)p³t、-m1/32-m2/(32-32i)=p4。r=p0核5,Nminor32,Mminorconstant-2-2i。全核上Hall0。初期q/t例外は人工的pivot因子、補完minorで全値被覆済。原Pf計算不要。独立監査pending。
317探索（まだ正式証明なし）: N1平方旗でℓが一支持点だけで非零ならnormalizerでℓ=bまたはb+d。全graphnormalはU_e=(a²,a(b+e d),bd+p ac,cd,bc+d²+q ac+t ad),e0/1。全6→3shearはq1d,q2c,q2dを消す（gradient係数vb-e vd,vd,vc）。e0/1generic kernel3,Nminor1,Mminor-32p³tでHall0。t0のe0kernel3,Mminor-32i p4、e1kernel3,Mminor-32i p³(p+q)、Hall0。p0のe0kernel5,den2,Nminor32,Mminor(2-2i)q³t,Hall0。p0e1kernel4,Nminor1,Mminor8q³、H非零。work/317_n1_bd_pzero_full.json。ここはCr実座標化後Pf計算必要、q0境界も完全確認する。work/cy0_317_patch_minors.pyが人工的minor除去を計算中。結果を確認。
N1ℓ=d（両支持点零）: U=(a²,ad,bd+p ac,cd+q ab+t ac,bc+d²)、generic kernel5,Nminor1,Mminor(2+2i)p²q³t,Hall0。境界p0/q0/t0未調査。前3flag全排除後に調べる。N2,N3平方旗・全平方非包含旗・交差次元1は未着手。

317正式PASS。scalar±i,c1,有限二点支持の第一平面net N1=<bd,cd,bc+d²>で平方a²を含む旗を全排除した。316のℓ両支持点非零と、今回ℓ=b,b+d,dの全三旗で完全被覆。五全多項式核と二全定数核、12元Pf恒等式。独立監査pending。初期ファイル名one_supportは統合前のもの、正式slugはscalar_quarter_two_point_first_net_square_flags_excluded。
ℓ=b+e d,e0/1の全6graph→3はUe=(a²,a(b+ed),bd+p ac,cd,bc+d²+qac+tad)。e0p!=0kernel3 Nminor1 Mminor-32i p4。e0p0kernel5 Nminor32 Mminor2-2i。e1p!=0kernel3 Nminor1 Mminor32i p³。ここまでHall0。e1p0kernel4 Nminor1 Mminor-8i（全q,tに定数）。実座標変換minor-64i、Pf80、全6H²∈I。余分なq/t/p+q非零条件は全て人工的で除去済。
ℓ=d全6graph→3はV=(a²,ad,bd+p ac,cd+q ab+t ac,bc+d²)。kernel5 Nminor1、Mminor(-2-2i)p³,(2+2i)q³で(p,q)neq0全t被覆、Hall0。p=q0はa倍率でt0/1、全核7。t0Hall0。t1Pf118,全6H²∈I。work/318_n1_d*の探索はこの317に吸収した。318として別定理を重複作成しない。
次318探索: N1の平方非包含旗、まずW2=<b,c>すなわちU∩aV=<ab,ac>。全6graphはbd+αa²+βad,cd+γa²+δad,bc+d²+εa²+ζad。d+=zaでζ0、残りU=(ab,ac,bd+t a²+u ad,cd+v a²+w ad,bc+d²+x a²)。a1追加基点はb=c0,t+u d=v+w d=d²+x0。Δ=tw-uv。
N1normalizer diag(A,B,C,D),BC=D²とbc交換。weights t:A²/BD,u:A/B,v:A²/CD,w:A/C,x:A²/D²。Δ!=0ならbc交換でu*v!=0を選びu=v1（cube root使用可）、3param(t,w,x),tw!=1。Δ0,(u,w)neq0ならu1、t=k,v=kw、finite条件x+k²!=0。残余A/Dはk→s k,w→s²w,x→s²x。k!=0はk1で2param(w,x),x!=-1；k0はx1,wparam。u=w0なら(t,v)neq0、swapでt1、x0or1,vparam。この五族で全有限二点対象を被覆する。
work/cy0_318_transverse.pyの五全kernel計算: trans_d_delta kernel2,Nminor1,Mminor(-32+32i)(tw-1)³,Hall0。k1kernel5,Nminor32,Mminor(-1+i)w²x²(x+1)/2,Hall0。k0kernel5,Nminor32,Mminor(-1+i)w4/2,Hall0。x0/x1kernel5,Nminor32,Mminor(-1+i)v4/2または(-1+i)v²/2,Hall0。後4族はzero境界で人工minor除去をwork/cy0_318_transverse_minors.pyで計算中。結果を確認し、全核の正確性・全有限条件を証明して318を仕上げる。
他のN1平方非包含旗の消滅方向pは(1,1,r)全r、(1,0,0),(1,0,1),(0,0,1)で被覆（最後が現在のW2=<b,c>）。残る三方向は未処理。N2,N3全旗、平面交差次元1、一点支持も未完。J1=0を仮定しない。

318正式PASS。scalar±i,c1,二点支持N1の平方非包含旗U∩aV=<ab,ac>を全排除。全6graphからd方向shearで5coef、全有限条件を五族に被覆。全核次元2,5,5,5,5でHall0。Delta族Nminor1,Mminor(-32+32i)(tw-1)³。k1族Nminor32,Mminor-(1+i)(x+1)³/2。k0/x0族Nminor32,Mminor-(1+i)/2、x1族Nminor32,Mminor-i/2。従って全人工零境界除去済。独立監査pending。
319探索ほぼ排除可能、まだ正式検証器/証明なし。N1の次の平方非包含旗U∩aV=<ac,ad>（消滅方向p=b）。全graph U=(ac,ad,bd+t a²+u ab,cd+v a²+w ab,bc+d²+x a²+y ab)。残余b+=z aで(t,v,x)→(t,v,x)+z(u,w,y)。N1対角をalpha=A/D,beta=B/Dと書くとweights(t,u,v,w,x,y)=(alpha²/beta,alpha,alpha² beta,alpha beta²,alpha²,alpha beta)。平面外追加基点はa1 c=d0,t+u b=v+w b=x+y b0。b点はw!=0ならreduced、c点は常にreduced。
全正規化被覆:
w!=0: shear v0、finiteは(t,x)neq0。x!=0ならw=x1⇒3param(t,u,y) reduced_x1。x0ならw=t1⇒2param(u,y) reduced_x0。
w0,y!=0: shear x0、finiteは(t,v)neq0。y=v1なら(t,u)2params y1v1。v0ならy=t1,uparam y1v0。
w=y0,u!=0: shear t0、finiteは(v,x)neq0。u=v1,xparam u1v1。v0ならu1,x!=0,param u1v0。
u=w=y0: (t,v,x)neq0。x!=0はx1でt!=0ならt1,vparam zero_x1t1（v0はextra constant101）、t0ならv1or0（constants011,001）。x0は(t,v)=(1,0),(0,1),(1,1)（constants100,010,110）。BCswapはannp=bを固定しないのでt/vを不用意に交換しない。この7poly+6constで全対象を被覆。
全核データと改善minor:
reduced_x1: work/319_trans_b_reduced_x1_minimal0.json、全3paramkernel3,Nminor1,Mminor8i,Hall0。minimal1はbadchartなので使用不要。
reduced_x0: minimal0全kernel3,Nminor8,Mminor-16i,Hall0。
y1v1: minimal0全kernel4,Nminor1,Mminor-2i、C realcoordinate minor1、Pf135、H0=0,他5H²所属とGB確認済。
y1v0: minimal0全kernel5,Nminor32,Mminor(1+i)/2、Hall0。
u1v1: full全kernel4,Nminor16,Mminor-4i、realminor16、Pf112、H0=0,他5H²所属GB確認済。
u1v0: full全kernel5,Nminor32,Mminor(1+i)x³/2、x!=0なので完全、Hall0。
zero_x1t1: fullkernel5,Nminor32v5,Mminor(1-i)v4/2、v!=0、Hall0。v0は7kernelでextra101。
constant319_constant.json五行＋319_extra.json一行。011kernel5Hall0,001kernel7Hall0,100kernel7Pf122全6H²nil,010kernel5Hall0,110kernel5Hall0,101kernel7Pf140全6H²nil。したがって22lifts（5+5+6+6）を作ってformalverificationすれば全annp=b旗が排除できる見込み。現在GB所属確認のみ、明示lift未作成。
実座標の注意: 任意pivotを選ぶとy1v1でminor256(u+1)となって人工例外が生じた。Nfreeの選択列rec['kernel_pivot']に対応するC座標を選ぶとminor1（u1v1は16）で全パラメータ有効。work/cy0_319_pf.pyは修正済、失敗ログは上書きされ最終成功状態。今後この方法を優先。
次のN1平方非包含旗は消滅方向p=(1,0,1)とp=(1,1,r)全r。未着手。N2/N3全旗、平面交差次元1、一点支持も残る。

319正式PASS。scalar±i,c1,二点支持N1でU∩aV=<ac,ad>を全排除。全6graph係数を七多項式族＋六定数型に完全被覆し、全核と22元Pf恒等式を検証。証明原稿SCALAR_QUARTER_TWO_POINT_FIRST_NET_TRANSVERSE_COORDINATE_FLAG_EXCLUDED.tex。独立監査pending。全正規化・各minimal核・人工例外修正は318_next_notes.txt参照。今回は全22liftsも完成、formal PASS。
七族は(t,u,v,w,x,y)でA=(t,u,0,1,1,y),B=(1,u,0,1,0,y),C=(t,u,1,0,0,1),D=(1,u,0,0,0,1),E=(0,1,1,0,x,0),F=(0,1,0,0,x,0)x!=0,G=(1,0,v,0,1,0)v!=0。全kernel3,3,4,5,4,5,5。C/EだけH非零、H0=0と他5H²∈I。定数u=w=y0,(t,v,x)=011,001,100,010,110,101は核5,7,7,5,5,7、100/101のみH非零で各6H²∈I。全他Hall0。
次320探索: N1平方非包含旗の消滅方向p=(1,0,1)、W2=<c,d-b>。全6graphはbd+αa²+βab,cd+γa²+δab,bc+d²+εa²+ζab。b,dへ同時za加算で(α,β)→(α+βz+z²,β+2z)、(γ,δ)→(γ+δz,δ)、(ε,ζ)→(ε+ζz+z²,ζ+2z)。β0にしてU=(ac,a(d-b),bd+t a²,cd+v a²+wab,bc+d²+x a²+yab)、全5係数。残余N1normalizerはplane共通倍率B=C=Dのみ、a倍率alpha=A/Dでt,v,xはalpha²、w,yはalpha。
a1の追加基点はc0,d=b=s、s²+t=v+w s=s²+x+y s0。K=t w²+v²、Delta=w(x-t)-v y。
full5generic: kernel1,Nminor1,Mminor256K Delta²,Hall0。K0Delta!=0は真にkernel2、Delta0K!=0は真にkernel3（numeric rankで確認）。有限2point条件を以下六範囲で覆える見込み:
1 K Delta!=0: full5genericで処理済。
2 K0 Delta!=0: 必ずw!=0、alphaでw1、t=-v²。3params(v,x,y)、Delta=x+v²-v y!=0。work/320_trans_bd_K0_full.jsonはfullkernel2,Nminor1,Mminor(32-32i)Delta³、Hall0、完成。
3 Delta0 K!=0,w!=0: w1,x=t+v y、3params(t,v,y),K=t+v²!=0。work/cy0_320_boundaries.pyでkernel3,Nminor8まで計算。sample(t2,v3,y5)のconstraintminorは24blockで計算中、110sec timeout設定。遅い場合sample(t1,v0,y0)へ変更して小ブロックを選び直す（Nraw保存あり）。同じ24blockを無制限再試行しない。
4 Delta0 K!=0,w0: v!=0,y0、alpha²でv1。2params(t,x)、全有限。U0(t,1,0,x,0)。
5 K=Delta0の有限対象はw=v0に限る。y!=0はy1、2params(t,x)、L=t+(x-t)²!=0。U0(t,0,0,x,1)。
6 w=v=y0: finite iff x!=t、alpha²でx=t+1、tparam。U0(t,0,0,t+1,0)。
ここでU0(tt,vv,ww,xx,yy)=(ac,a(d-b),bd+tt a²,cd+vv a²+ww ab,bc+d²+xx a²+yy ab)。work/cy0_320_boundaries.pyは2～6を順に計算、現在3のminor中。各H/境界完全性を未確認、320は未証明。
この旗の次、N1の最後の平方非包含方向p=(1,1,r)全rが残る。N2,N3全旗、平面交差次元1、一点支持も未完。全分類ではない。

320正式PASS。scalar±i,c1,二点支持N1でU∩aV=<ac,a(d-b)>を全排除。六全多項式核dim1,2,3,3,5,5、四つの小行列式被覆恒等式（K³,1,L5,1）で全有限範囲を被覆。全核Hall0。formalの一箇所は展開式と未展開式の構造比較で一度失敗したが、差の展開零で修正し全PASS。数学的反例ではない。独立監査pending。
全5coef U=(ac,a(d-b),bd+t a²,cd+v a²+wab,bc+d²+x a²+yab)、K=tw²+v²,Delta=w(x-t)-v y。genericKDelta!=0 N1,Mminor256KDelta²。K0Delta!=0はw1,t=-v²、N2,Mminor(32-32i)(x+v²-vy)³。Delta0K!=0,w1はx=t+v y,N3,Nminor8、k=t+v²,l=tv+kyに対しMminors -16i k²(l-k),(-16-16i)k²lの結合k³。w0v1y0 N3、-16i(x-1),(-16-16i)xの結合1。wv0y1 N5、f=x²-tx+t,g=t(x-t),L=f-g=t+(x-t)²、minors if³/2,(1+i)g³/2の二項式結合L5。w=v=y0,x=t+1 N5、minors i(t+1)³/2,(1+i)t³/2のBezout結合1。全graphshear/倍率/有限条件も検証済。
次321: N1最後の平方非包含旗の消滅方向p=(1,1,r)、W2=<c-b,d-rb>。r!=0とr0を別扱い。321は探索中、未証明。
r!=0: 同時shear(b,c,d)+=(1,1,r)zaでbdのab係数を消すとU=(a(c-b),a(d-rb),bd+t a²,cd+v a²+wab,bc+d²+x a²+yab)、全6params r,t,v,w,x,y。a1はc=b=s,d=rs、条件r s²+t=(v-t)+ws=[r x-(r²+1)t]+r y s0。A=v-t,B=r x-(r²+1)t,K=rA²+tw²,Delta=wB-r y A。
6param全nullspaceは110sec timeout。代わり共通因子を持つ最初の2sym方向とKだけの28列（rのみ依存）からN1候補を構成し、全M N=0を確認。work/cy0_321_targeted.py成功、work/321_targeted_full.jsonにN1,Nminor1と54minor256KDelta²がある。M24block6paramsdetは時間内に終了。C/Hはまだ保存していないがNはSSの最初2方向だけに支持するためH全0になる見込み、正式検証が必要。
r!=0の全有限候補の被覆案: genericKDelta!=0。K0Delta!=0はw1,t=-r k²,v=k-r k²（k=A）、params(r,k,x,y),delta=x+(r²+1)k²-y k!=0。Delta0K!=0,w1はv=t+k,x=(r+1/r)t+y k、params(r,t,k,y),K=t+r k²!=0。w0A!=0のDelta0はy0,A1(v=t+1)、params(r,t,x)。w=A0,y!=0はy1,v=t、params(r,t,x),L=[r x-(r²+1)t]²+r t!=0。w=A=y0はB1,x=((r²+1)t+1)/r、params(r,t)。r!=0を保持。
最初のK0曲面を直接高次代入した4param nullspaceも110sec timeoutした。work/cy0_321_boundaries.pyは最初のmodelで停止し、後続未実行。別正規化を実施中: 共通affine根を0に移すshear z=-kでK0はU=(W,bd+h ab,cd+(h+1)ab,bc+d²+x a²+yab)、params(r,h,x,y),x!=0。元h=-2r k、新x=oldx-oldy*k+(r²+1)k²、newy=oldy-2(r²+1)k。D0はU=(W,bd+K a²+h ab,cd+K a²+(h+1)ab,r(bc+d²)-(r²+1)bd+y ab)、params(r,K,h,y),K!=0。このthirdbasisは元q3からq1倍を引いて高次a²係数を除いたもの。work/cy0_321_shifted_boundaries.pyで計算中。変換式/被覆は未正式検証。
残る三r!=0族はwork/cy0_321_other_boundaries.pyで独立計算中（w0A1,wA0y1,wAy0）。rで分母を払う場合q3列をr倍しているので、元netとの同値はr!=0で列変換det rを確認すること。
r0: W2=<c-b,d>、shearb,c+=zaでq3ab係数0としてU=(a(c-b),ad,bd+t a²+u ab,cd+v a²+wab,bc+d²+x a²)。work/321_trans_full_rzero_full.jsonは全genericN1,Nminor1,Mminor-256(u-w)(tw-uv)³,Hall0。有限条件はt+u s=v+w s=s²+xに共通根なし。全被覆案: (u-w)Delta!=0generic；u=w!=0かつDelta!=0はu=w1,t!=v,3params(t,v,x)；Delta0,(u,w)neq0はswapでu1,v=tw、3params(t,w,x),t²+x!=0；u=w0はswapでt1,params(v,x)。まだ境界核未計算。
N1最後のこの方向族を閉じれば第一netは全排除となる見込み。N2/N3全旗、平面交差次元1、一点支持、他大域層は依然未完。

321正式PASS: scalar±i,c1,N1=<bd,cd,bc+d²>,W2=<c-b,d>すなわち最後の方向p=(1,1,r)のr0を全排除。八全核dim1,2,3,3,5,3,3,5、Nminor1,1,1,1,32,1,1,32。equal_slopes相補minorの差は(t-v)^4を生成、残る全minorは各有限範囲で非零。C1,D1の本当のkernel5境界もHall0。formal/全graphshear/swap/scalingPASS、独立監査pending。
次322はr!=0残部。320_next_notes.txtおよび321探索のJSON/Pythonに全六パラメータと境界案あり。genericKDelta!=0はtargeted共通因子核1と54minor256KDelta²。K0shifted(r,h,x,y)はN2,Nminor r²,Mminor(32-32i)r²x³(h+1)、h=-1で相補minorを計算中。D0shifted(r,k,h,y),r*k!=0はN3だがNden2r(r²-1)、26blockdetが110sec timeout。rawNはwork/321_rnonzero_D0_shifted_raw.json。別pivot/定数ピボット消去で小行列式計算を変える必要。
w0A1のN3もr±1で分母あり。r±1で本当に核が増える可能性があり、全核を別に計算する。wA0y1,wAy0はN5,Nminor32,Hall0だがconstraintminorに余分な因子がある。相補minorの計算work/cy0_322_patch_minors.pyが進行中。
r!=0のD0正規形はU=(a(c-b),a(d-rb),bd+k a²+h ab,cd+k a²+(h+1)ab,r(bc+d²)-(r²+1)bd+y ab)。k!=0。元w1,v=t+q,x=(r+1/r)t+yqから共通root移動z=-qでk=t+r q²,h=-2r qへ移る。第五列はr倍後に(r²+1)第三列を引く（det r）。この変換の正式検証は未了。

322正式PASS: scalar±i,c1,有限二点支持の第一平面型N1=<bd,cd,bc+d²>を全旗で排除。316–321で平方包含全旗と横断p=(0,0,1),(1,0,0),(1,0,1),(1,1,0)を排除済、322で最後のp=(1,1,r),r!=0を全六グラフ係数・全境界で排除。十全核dim1,2,3,3,5,5,3,3,3,3、八つの相補minor恒等式、全Hall0。r±1の見かけの分母を四つの別全核で完全処理。最初のformal失敗はrawNに残った相殺可能有理式をexpandのみで比較したため。全N,Cをcancelして多項式化し、全成分の分母が定数であることを確認後に全PASS。数学的例外ではない。独立監査pending。
計算法改善: poly_det_units.pyで非零定数entryを最小fill-in順に消去し、残りのDomainMatrix.detを取る。6変数54minorは47定数pivot後7×7になり1秒以内、以前24blockでは約100秒。D0の26block時間切れも39unit消去で13×13以下へ縮約して解決。正式検証器にもこの厳密なアルゴリズムを内蔵。
次323: N2=<bc,d(b-c),d²>の全平方包含旗。N2安定化群はb→B b+X d,c→B c-X d,d→D dとbc swap。a²,aellのellでb,c係数が異なる場合ell=b+q c(q!=1)に帰着（ellcは交換でq0）。同じ場合ell=b+c,b+c+d、両方0ならelld。
ell=b+q c,q!=1: 全graphをa方向shearでU=(a²,a(b+q c),bc+p ad,d(b-c)+s ac,d²+u ac)へ。元graph=(p0ac+v0ad,s0ac+t0ad,u0ac+z0ad)に対しB-C=-t0,B-qC=-p0,D=-z0/2でp=v0,s=s0+(q+1)z0/2,u=u0。a²を含むので追加平面外基点はなく全係数有限二点支持。work/cy0_323_N2_square.pyで4paramgenerickernel1,Nminorq,Mminor-512i q³ u(q+1)^4,Hall0。q0,q-1,u0が未被覆。
work/cy0_323_N2_boundaries.pyでu0,q0,q-1,elldの全核を計算中。elld正規形は(a²,ad,bc,d(b-c)+p ac,d²+q ab+s ac)。work/cy0_323_N2_exceptional_flags.pyでell=b+c（U=(a²,a(b+c),bc+p ad,d(b-c)+s ac+t ad,d²+u ac)）とell=b+c+d（U=(a²,a(b+c+d),bc,d(b-c)+s ac+t ad,d²+u ac)）を計算中。これらの正規形被覆/群変換はまだ正式検証していない。全N2/N3および平面交差次元1/一点支持/大域残部は未完。

323正式PASS: scalar±i,c1,N2=<bc,d(b-c),d²>の全平方包含旗を排除。安定化群b→Bb+Xd,c→Bc-Xd,d→Ddとbc swapからell=b+q c(q!=1),b+c,b+c+d,dへ帰着。全六graphと可逆shearを正式検証。22全核、20Hall0、1族で5Pf平方恒等式、1族で実平方関係。独立監査pending。
Gq=(a²,a(b+q c),bc+p ad,d(b-c)+s ac,d²+uac)。q(q+1)!=0はu!=0N1,u0s!=0N2,s=u0N2；q0はsu!=0N3,s0u!=0N3,u0s1N4,u=s0N4；q-1はsu!=0N3,s0u!=0N5,u0s!=0N3,s=u0N5。全minor指定で全境界被覆、pは全値。q0u0s1のrealPf56本で5H²∈I、q0su0は全Hがz1で割れFcol3=2i z1 d²なので実平方関係障害で全排除。q1には追加ad係数tを持つJ(p,s,t,u)、b+c+dにはL(s,t,u)、dにはE(p,q,s)を使い、全境界含めて残り11核で覆う。Eのq=s0はN7だが再基底化でNminor1,Mminor-4iを得て全p0も被覆した。
次324はN2平方非包含旗。a方向加算でU∩aV=aW,W⊂bcdにできる。N2群の消滅方向pへの作用は(pb,pc,pd)→((pb-Xpd/D)/B,(pc+Xpd/D)/B,pd/D)。pd!=0ではpb+pc0ならp=(0,0,1)、非零ならp=(1,1,1)。pd0ではp=(1,q,0)（必要ならbc swap）。従って平方非包含全旗はW=<b,c>、W=<b-c,d-b>、W=<c-q b,d>の三型。完全群作用/被覆はまだ正式検証していない。
まず軸旗W=<b,c>の全graphはU=(ab,ac,bc+t a²+u ad,d(b-c)+v a²+w ad,d²+x a²+y ad)。d→d+z aで(t,v,x,y)→(t+u z,v+wz,x+yz+z²,y+2z)、z=-y/2で5params(t,u,v,w,x)。追加基点はa1,b=c0,d=sでt+us=v+ws=s²+x0。work/cy0_324_N2_axis.pyで全5paramのgenerickernelを計算中。Delta=tw-uvは自然な判別式。原稿/証明統合はまだない。
全体ではN1を全排除済（322）、N2の平方包含全旗を全排除済（323）、N2平方非包含、全N3、平面交差次元1、一点支持、c0他大域層が未完。positive-dimensional c1は304までで完全、有限3点は314までで二つのQクラス、4点以上は295/306で完全。

324正式PASS: scalar±i,c1,N2=<bc,d(b-c),d²>でW2=<b,c>横断軸旗を全排除。全六graph、shear d+=zaと二つの相対倍率、有限支持条件、七全核を正式検証。Ndim1,2,3,3,5,5,5、全Hall0。詳しい式と全被覆は323_next_notes.txt末尾および正式原稿。独立監査pending。
325はN2釣り合い旗W=<b-c,d-b>。U=(W,bc+t a²,d(b-c)+v a²+wab,d²+x a²+yab)。K2=v²-vwy+w²x,Delta=w(x-t)-vy。全6case案: genericK2Delta!=0、K2zero(w1,x=vy-v²,t+v²!=0)、Deltazero(w1,x=t+vy,t+v²!=0)、w0v1y0、w=v0y1 finiteL=t+(x-t)²!=0、w=v=y0x=t+1。6generic全核dim1,2,3,3,5,5でHall0。
325K0はN2,Ndet1,Mminor(64+64i)(t+v²)³。D0はN3,Nden4⇒Ndet64、Mminor(32+32i)K*(tv-K)*(tv+Ky-K),K=t+v²。w0v1はN3,Ndet1,Mminor(32+32i)(t-1)(x-1)。wv0y1はN5,Nden2(4x-1)、Mminor(1-i)(4x-1)*(x²-tx+t)³/2。wvy0はN5,Nden2(t+1)、Mminor(2-2i)(t+1)^4。
work/cy0_325_patch_minors.pyでD0とw0v1の3相補minor、およびwv0y1の(t4,x2)minorを計算中。work/cy0_325_last_boundaries.pyでwv0y1のx1/4境界（finite iff t!=-1/4）とwvy0のt=-1境界（有限）を全核再計算中。全322/323型の定数unitpivot消去を使用。325は正式検証器なし、被覆恒等式と本当に核が増える境界の確認が必要。
N2平方非包含最後の型は消滅方向p=(1,q,0)、W=<c-qb,d>。まだ手つかず。N2群の作用と三旗型被覆は323_next_notes.txt参照。N1全排除、N2平方包含全排除、N2軸旗全排除済。全N3、平面交差次元1、一点支持、c0他大域層は未完。

325正式PASS: scalar±i,c1,N2=<bc,d(b-c),d²>でW=<b-c,d-b>釣り合い横断旗を全排除。七全核dim1,2,3,3,5,5,5、全Hall0、五つの明示相補minor恒等式。Eの4x1境界とFのt-1境界も全被覆。詳細は324_next_notes.txt末尾と正式proof。独立監査pending。
326研究中: N2最後の平方非包含旗p=(1,q,0),W=<c-qb,d>。q!=0とq0を分ける。全graphはbc+t a²+u ab、d(b-c)+v a²+w ab、d²+x a²+yab。N2の安定化shear(b,c)→(b+X d,c-Xd)を施して平面基底を戻すと(t,u)→(t+Xv-X²x,u+Xw-X²y)、(v,w)→(v-2Xx,w-2Xy)、(x,y)不変。全graph共通shear(b,c)+=(1,q)zaは(t,u)→(t+uz+qz²,u+2qz)、v→v+wz,x→x+yz、w,y不変。
q!=0での全被覆案: y!=0ならX=w/(2y)でw0、次にz=-u'/(2q)でu0。y1にでき、v!=0はv1も同時正規化可能（aα,dδでy→αy/δ²,v→α²v/δ、δ³=y²/v,α=δ²/y）。v0はy1のみ。y0w!=0ならX=-u/wでu0,w1とする。y=w0ならzでu0、x!=0はX=v/(2x)でv0,x1；x0v!=0はX=-t/vでt0,v1；x=v0はq!=0のとき追加根が必ずあり有限二点支持でない。正規化と被覆は未正式検証。
共通G(q,t,v,w,x,y)=(a(c-qb),ad,bc+t a²,d(b-c)+v a²+wab,d²+x a²+yab)。q!=0の五正規形: A=G(q,t,1,0,x,1),B=G(q,t,0,0,x,1),C=G(q,t,v,1,x,0),D=G(q,t,0,0,1,0),E=G(q,0,1,0,0,0)。B有限 iff t+q x²!=0。C有限 iff x!=0 OR t+q v²!=0。他三族有限全値。
work/cy0_326_N2_last.pyで全核計算済。A N1,Ndet1,Mminor-256q²(q-1)。B N3,Ndet1,Mminor(-8-8i)(q-1)²(t+q x²)³。C N2,Nden2(q-1),Mminor-128q³x4(q-1)。D N3,Ndet1,Mminor(-8-8i)q³(q-1)²。E N5,Nden3(q-1),Mminor(6+6i)q5(q-1)。全Hall0。従ってq!=0,1でCのx0だけ追加処理が必要。
work/cy0_326_boundaries.pyで五族のq1、およびCのx0(q,t,v)を計算中。q0の全元graphはまだ未着手。326はformal/proofなし。N2全体を閉じるにはq1,Cx0、q0を全被覆する。N1全排除、N2平方包含・軸旗・釣り合い旗排除済。N3全旗、平面交差次元1、一点支持、c0他大域層は未完。

326正式PASS: scalar±i,c1,有限二点支持の第二平面型N2=<bc,d(b-c),d²>を全旗で排除。323平方包含、324軸旗、325釣り合い旗、326最後p=(1,q,0)の全q/全係数を合わせた。23全核、18Hall0、5Pf族で計20恒等式、最後のD0族はacとcaの実関係閉路で排除。全group/shear/scaling/有限条件/消滅方向の三型被覆を正式検証。初回formalはHHの展開済み対未展開の構造比較で停止し、差の展開零に直して全PASS。独立監査pending。
326のq!=0部分は11全核、すべてHall0。q0は12核（10正規形の一つをx0,1で分けた）。H非零の5族: C0=y0w1t1 genericx!=0,1 n4/Pf103/5平方恒等式；C01=x1 n4/Pf68/5恒等式；D0=y0w1t0,x!=0 n4/Pf87/1恒等式H4²；E0=yw0u1x1 n4/Pf75/3恒等式；H0=全slope0x0v1 n7/Pf117/6恒等式。D0 realH=(0,-u0u2A,-u0u3A,u0u2u3,u0u3²,0),A=u0x-u0+2u1。必要H非零⇒u0!=0、H4²からu3=0、H1からu2!=0。F=Z diag(1×5,i×6) Cの列2,8はac,caのみ、係数det8i u2²なのでac,ca∈R。関係経路障害lem:no-relation-pathでa c a c aが有限双対次数5に入り矛盾。domain仮定なし。
次327はN3=<bc,cd,d²>の全平方包含旗。平面基点はbが二重点、cが単点。安定化群はb→B b+Xd,c→C c,d→Dd（B,C,D非零）、支持点の交換なし。平方旗ellはb,b+c,c,c+d,dの5型へ帰着。完全性/群作用は未正式検証。
ell=b+e c(e0/1):全graph(Pac+Vad,Sac+Tad,Uac+Zad)からa方向加算でG_e=(a²,a(b+e c),bc+p ad,cd+s ac,d²+u ac)。γ=-T,δ=-Z/2,β=-P-eT、新(p,s,u)=(V,S-Z/2,U)。ellcでは(ac=0)graphab/adを使い、G_c=(a²,ac,bc+p ad,cd+s ab+t ad,d²+u ab)。c+dではG_cd=(a²,a(c+d),bc,cd+s ab+t ad,d²+u ab)。elldではG_d=(a²,ad,bc,cd+p ab,d²+q ab+s ac)。詳細正規化は次に正式確認。
work/cy0_327_N3_square.pyで5generic全核を計算中。全族3params（ellcのみ4params）。これらの被覆/全境界/Pf障害/存在分類はまだ未着手。
次の平方非包含N3旗の方向分類案: N3群でpd!=0ならpbをXで消せるのでp=(0,0,1),(0,1,1)。pd0ならp=(1,0,0),(0,1,0),(1,1,0)。5型。まだ計算せず。
全体: c1 positive-dimensionalは304までで完全、有限3支持点は314までで二Qクラス、4点以上は295/306までで完全。二点の制限次元3ではN1/N2を排除済、N3が残る。平面交差次元1（平面制限次元4）、一点支持、c0他スペクトル等は未完。完全分類ではない。

327正式PASS: 第三平面型N3=<bc,cd,d²>の混合平方旗<a²,a(b+c)>を全グラフで排除。B(p,s,u)=(a²,a(b+c),bc+p ad,cd+s ac,d²+u ac)。s1全p,uのn4核+ s0のp,u∈{0,1}四核、計5完全核。s1の実係数xi0..xi3、L=p xi2+xi0-xi1、H4²∈I,p L xi2³∈I,u L xi1³∈(I,xi3)からHnonzero⇒xi3=p=u=0,xi1xi2L!=0。Fcol1=-2L a²。s0u1二核は5+6個H²恒等式、s0u0二核は全Hがxi0倍でFcol1=-2xi0a²。計14多項式恒等式。正式verifier327はPASS。独立監査pending、全N3排除ではない。
328継続: 残るN3平方旗b,c,c+d,d。全探索ファイルはresearch/experiments/scalar_quarter_explorationにも保存。327 prefixファイルのうちmixed以外は探索段階、正式証明と混同しない。
全平方旗はN3安定化群b→Bb+Xd,c→Cc,d→Ddでell=b,b+c,c,c+d,dの5型のはず。全旗分類/一部graph作用は未正式検証。
G_b=(a²,ab,bc+p ad,cd+s ac,d²+u ac)。genericN4,Mminor16pu³、非零H0,H2だけ。Fcol4=4p z3a²なのでp u!=0は排除できる。トーラス3独立weightにより(p,s,u)bits8定数に帰着。b001,b011はH0、b101,b111は上のsquare。b110全H²nil。b000,b010,b100のPfaffian探索は一部Hのみnil、未処理。
G_c=(a²,ac,bc+p ad,cd+s ab+t ad,d²+u ab)。s!=0ではu!=0 genericN5,Mminor(-2+2i)s^5u、u0別核Mminor-4i s^6、全H0。b→b+Xdとgraph復元でt→t+2sX,p→p-Xt-sX²（未正式検証）。s0ではt!=0ならp0,t1,u0/1、t0ならp,u0/1。定数名N3_c_ptu。c010,c011,c000,c001,c100,c101の6個、各Pf保存。c100は全H非nil、正の候補を含む可能性。
G_cd=(a²,a(c+d),bc,cd+s ab+t ad,d²+u ab)。genericN4,Mminor16s³(s+u)、Fcol2=2(s+u)(z2-z3)a²。s(s+u)!=0除外可能。X作用t→t+(4s+u)X/2（未正式検証）。境界4定数cd_0_0_1,cd_1_0_-1,cd_0_0_0,cd_0_1_0。cd_1_0_-1はHall0、cd_0_0_1は全H²nil。残り未処理。
G_d=(a²,ad,bc,cd+p ab,d²+q ab+s ac)。genericN5,Mminor(12+12i)p²q²s³、全H0。トーラス3独立weightでp,q,sbits8定数。d100,d101,d111Hall0、d001,d011全Hnil（d001H5は3乗）、d000,d010未処理。d110はxi5^4∈I、xi5=0でHnonzero⇒xi2!=0、Fcol2=-2xi2a²、よって1恒等式で排除できるはず。327_d_patchの45-minorは核10点のものでgenericN5証明には使えない。
各定数の完全核: work/327_<name>_full.json、Pfaffian:同_pf.json、Singular入力同_data.sing。実係数はxi変数（graph u0と衝突回避）。各inspect/pf6ログは探索結果。全Pf6 excludingindex0nilだったのはd110、他は一部のみ。これは一般にa²の実関係包含をまだ示さない。
重要な次候補: U_c100=(a²,ac,bc+ad,cd,d²)。局所基点はb長さ4CIfat、c単点。generic線形切断のArtin型(1,3,1)積形式rank3。c000はrank2。一般にbaseがAG必要という定理は未証明なので使わない。先の非退化basegeometry定理もJ1=0仮定付き。
327_c100_components.singでminAssGTZ(I)を探索すると9成分。これは正式証明書でない。logに各GB/Hmod、txtにlist保存。成分2,4,6,7はH=0。成分3はxi4..9=0、Hnonzero⇒xi1xi2!=0、Fcol2=2xi2a²。成分8はxi2,3,4,5,6,8=0、Hnonzero⇒xi0xi9!=0、Fcol2=2xi9d²。
成分1はxi2=xi6=xi9=0とquartic系。Fの列0,2,4,7,8はac,ca,cd,dcだけ。4×5blockのrankはcomponentquarticsで3以下、H1/H5だけ残る。3×3cofactor法で同一v∈<a,d>に対しvc,cv∈Rを示せる可能性（未検証）。例xi3=-1,xi4=xi7=1,他0ではac,caが実関係。
成分5はxi1=xi4=xi6=xi9=0,xi7=xi8,xi2xi5+xi0xi8=0。Hnonzero⇒xi8!=0。例xi2=xi7=xi8=1,他0はrank条件を満たし、関係式: a²-2i dc=0, ab-ba+2i d²=0, ac-i ca=0, ad+bc=0, cb+da=0, cd+dc=0。これを新たな正則性候補として調査する。存在証明未了、全体の排除と決めつけない。
成分9はxi0=xi2=xi6=xi8=0,xi3=-xi4,xi1xi4+xi5xi9=0。成分5とa,d交換で対応する可能性。U_c100はa,d交換で保存される。未確認。
328_c100_F.json,cy0_328_c100_sources.py,328_c100_sources.log,cy0_328_c100_block.py,328_c100_block.log,cy0_328_sample*.pyが次の解析入口。
全体分類は未完了。第一・第二平面型N1,N2は全排除済。N3平方非包含5旗、平面交差次元1、1支持、c0、他スペクトルが残る。次の節目またはpushから約30分で必ず保存する。

328追加探索: component5でxi8=xi7=1,xi2=x,xi3=y,xi5=z,xi0=-xz,xi1=xi4=xi6=xi9=0の全11関係列を用い、QQ(i)(x,y,z)上で厳密Hilbert計算。次数0..5は[1,4,10,20,35,62]。期待次数5は56なので、この多項式族は一般階数の上半連続性から全特殊値でもA5>=62となる。正式定理化/全c100被覆はまだ未了。代表x=1,y=z=0もA5=62、dualは[1,4,6,4,1,0]で、低次数/dualの一致だけでは正則と判定できない。cy0_328_component5_hilbert.pyと328_component5_hilbert.json参照。

328正式PASS: scalar±i,c1,U=(a²,ac,bc+ad,cd,d²)模型（327_N3_c_100）を全テンソル/全境界で排除。10次元完全核、Nminor1、Mminor(1-i)/32、実係数変換det-1、非零Pf141。28個の非零多項式恒等式（zero targetを含む32slots）、3変数族A5=62、境界のrank3 crossblockによる共通vc/cv閉路を完全検証。
座標xi0..9=Cの(0,6),(4,10),(5,6),(6,7),(6,8),(6,10),(7,8),(7,10),(8,10),(9,10)。global (xi6H_j)^e∈I,e=(1,2,2,1,1,2)と(xi6²+xi2xi9)²∈I。Hnonzero⇒xi6=0,xi2xi9=0。a,d交換の厳密係数作用(-xi1,-xi0,xi9,-xi7,xi8,-xi5,-xi6,-xi3,xi4,xi2)でxi2!=0か両xi2xi9zeroに帰着。
xi2=1,xi6=xi9=0でxi8*(xi4,xi1,xi7-xi8,xi5+xi0xi8)∈I2。xi8=0ではxi4H_j∈(I2,xi8)⇒xi4=0⇒Fcol2=2a²。xi8!=0では全体xi8倍を除きxi=(-xz,0,x,y,0,z,0,1,1,0)の3変数多項式族。全11関係列の6×6定数minor512+512i、パラメータ全域で6関係基底を選べる。QQ(i)(x,y,z)上の厳密商は[1,4,10,20,35,62]、一般階数上半連続性で全特殊値A5>=62>56。先の正の候補は全排除された。
閉じたxi2=xi6=xi9=0ではCのrows[1,3,6,10],cols[0,2,4,7,8]が4×5blockB。他行はその5列で零。全4minor∈I0、全Hは3minor定数係数一次結合なのでHnonzeroならrankB3。各3列の符号付cofactor nの二次式n0n3+n1n2は7非零target（6個そのまま/1個平方）∈I0。順序基底(ac,ca,cd,dc)法線λ=(n0-i n2/2,n0+i n2/2,n1-i n3/2,n1+i n3/2)。行列[[λ0,λ3],[λ1,λ2]]のdet=-i(n0n3+n1n2)=0⇒同じv∈span(a,d)でvc,cvが実関係⇒v c v c vで有限双対に矛盾。domain仮定なし。素成分分解の出力に依存する証明ではない。
329開始: 第三平面型のell=c平方旗の残り。s!=0はgeneric/u0の2核Hall0。s0の定数6個中c100は328で排除。c000,c001,c010,c011,c101を処理すればellc全旗が完了する。これらのPf/全核は327_*ファイル。329_<model>_components.singによる探索用素成分分解を開始、log/txt参照。これ自体は正式証明でない。
注意GL簡約: c010=(a²,ac,bc,cd+ad,d²)はa,d交換でcd000=(a²,a(c+d),bc,cd,d²)と同値。厳密な行列確認はまだ。他の定数間の同値や正規化完全性は未確認。残るc101等を初めから存在と決めつけず、A3/A5の厳密下界と実関係閉路を使う。
全N3平方旗はまだ完了していない。ell=b+cのみ327完全、ell=cの特定模型328完全。ellb,c+d,dのgeneric/定数の詳細は327_next_notes。平方非包含5旗、平面交差次元1、一点支持、c0、他スペクトルも未完。独立監査/新規性未了。

329進行中（未正式検証）: c000=(a²,ac,bc,cd,d²)に正のOre族が見つかった。次の優先課題はこの固定U模型の完全分類。c101のminAssGTZは90秒でtimeout、同じ再試行はしない。他模型は後回し可。
c000探索のgood component5: xi2=xi4=xi5=xi8=xi9=0、xi6!=0。xi6=1に正規化、p=xi0,q=xi1,r=xi3,s=xi7,K=pq-rs!=0。全関係は
ba=ab+i r a²-i q d²,
bd=db-i p a²+i s d²,
ac=-i ca, ad=da, cd=i dc,
bc=-i cb-2i(r a+s d)c.
基底B=k[a,d][c;tau],tau(a)=ia,tau(d)=idは量子多項式AS3。B上sigma(a)=a,sigma(d)=d,sigma(c)=-ic；delta(a)=i(r a²-q d²),delta(d)=i(-p a²+s d²),delta(c)=-2i(r a+s d)c。deltaがsigma微分であることは量子可換則から手計算で成立、これを正式検証する。A=B[b;sigma,delta]でAS4/(1-t)^4。sourceCは全Pf0、H2=K、他H0。トップ巡回からnu=iI。K!=0で対称射影U全5、c1。K0境界をこの層に含めない。
全PGL安定化群案: Uの平方l²はa²,d²だけ（b²,c²,ad係数から）。よってa,dを各々スケールまたは交換。ac,cdの像からc→C c。bcの像からb→B b+u a+v d（c加算不可）。従って交換なしの全群a→A a,d→D d,b→B b+u a+v d,c→C c、ABCD!=0。p,q,r,s作用はl=A/B,m=D/Bとして(p,q,r,s)→(l²p/m,m²q/l,l r,m s)。a,d交換は(p,q,r,s)→(q,p,s,r)。b加算は全族の自己同型、c倍率も自由。関係空間一致/逆向き必要性を正式検証する。
普通同型の正規形案（各nu別、Bell-Zhangの存在同値を適用）:
(1) r s!=0: r=s=1、p=P,q=Q、PQ!=1。T(P,Q)≅T(P',Q') iff unordered{P,Q}={P',Q'}。
(2) r s=0,(r,s)!=0:必要ならa,d交換してr!=0,s0；r=p=1,q=h!=0に正規化。V_h≅V_h' iff h=h'。元h=p²q/r³。
(3) r=s0: p=q1に正規化、一つのW類。p,q非零(K条件)なのでcube rootsで可能。
異なる3strata間の同型なし。Aut_gr案: T(P,Q),P!=QとV_hはGa²×Gm²。T(P,P)はこれにa,d交換C2（Ga²の2座標を交換）が加わる。Wは(Ga²⋊S3)×Gm²、S3はa→omega a,d→omega²d（b,c固定）、a,d交換で生成。共通(a,d,b)倍率とc倍率のGm²は中心。これらは未正式検証だが手計算済。
c000全候補被覆に使う計算: 329_c000_xi2_data.singはxi2=1を代入（他全変数保持）。g=xi4,xi6,xi8,xi9の各々についてg H_j∈I2（4×6全てpower1）がinspectで確認。あるH非零なら全g0、Fcol2=2a²になり排除。a,d交換でxi9!=0も排除できるはず、係数作用の再確認必要。
残るxi2=xi9=0でxi6!=0を1に正規化。329_c000_xi6_data.singでg=xi4,xi5,xi8に対しg H_j∈I6（3×6全てpower1）を確認。Hnonzeroなら全g0、上の正のOre族へ帰着。これら42slotsの明示lift証明書はまだ作っていない。
閉じたxi2=xi6=xi9=0: 329_c000_block_cert.json（328の方法を流用）でB=C[rows1,3,6,10;cols0,2,4,7,8]。H_IN_MIN3 rank18=18なので全Hは3minorの定数線形結合。各cofactor nのn0n3+n1n2は10個全て恒等零。4minorは[-32K*(xi3xi8-xi4xi7),0,32(xi0xi8-xi3xi4)*(xi3xi8-xi4xi7),0,-32(xi1xi4-xi7xi8)*(xi3xi8-xi4xi7)]、I0に属するはず、liftとHminor係数を保存する必要あり。328の共通vc/cv閉路の論証をそのまま使える。
他のc旗模型探索: c001はH2以外nil、good成分xi1,3,4,5,6,8,9=0、H2=-xi7³、Fcol2=xi7 a²で排除可能。c010のgood成分2個は(a)xi4,5,6zero、H0/H2非零⇒xi2!=0,Fcol2=2xi2 a²、(b)xi2,3,5,6zero、H1=xi0xi1xi4、Fcol3=2xi1d²。c010はa,d交換でcd000に同値。
c011はgood成分2個:(a)xi1,3,4,5zero、H2=-xi6³,Fcol2=xi6a²；(b)xi5=0,xi1=xi3=xi6/2,xi2=3xi4、H1=2xi4xi6²,H2=-4xi6³、generic Hilbert[1,4,10,20,42,84]、次数4で排除可能。これらも成分被覆の明示恒等式化はまだ。
328はformal PASS、PDF全3本再構築、paper714–715視覚確認済。新328と327のF長式overflowをdisplay化して除去（古い他3overflowのみ残存）。329は証明/正式検証が未完成なので成果状態を区別する。

329正式PASS: scalar±i,c1で固定U=(a²,ac,bc,cd,d²)（c000模型）を完全分類。正の4係数Ore族A(p,q,r,s),K=pq-rs!=0のみ。六関係/全正規形/Aut_grは正式TEXと証明書を参照。全10次元核(Nminor1,Mminor-1/32)、114非零Pf、47多項式恒等式slots（零を含む）、全境界/全族/通常同型の必要十分条件まで検証済。独立監査/新規性未了。
正の族: ba=ab+i r a²-i q d²; bd=db-i p a²+i s d²; ac=-i ca;ad=da;cd=i dc;bc=-i cb-2i(r a+s d)c。B=k[a,d][c;tau],tau(a,d)=i(a,d)。sigma(a,d,c)=(a,d,-ic)、delta(a)=i(ra²-qd²),delta(d)=i(-pa²+sd²),delta(c)=-2i(ra+sd)c。全sigma微分を量子PBW正規形で検証、真のOre拡大でAS4。sourceC全Pf0,H2=K、nu iI、-iは係数共役。K0はc1層外。
全安定化群a→A a,d→D d,c→C c,b→B b+u a+v d、またはa,d交換。ABCD!=0。パラメータ作用l=A/B,m=D/Bで(p,q,r,s)→(l²p/m,m²q/l,lr,ms)、交換(p,q,r,s)→(q,p,s,r)。全安定化はUの平方がa²,d²のみという事実から証明。四係数は正規化関係基底から一意に復元できる。
最終名称: O^(2)_(P,Q)=(P,Q,1,1),PQ!=1、同型 iff 順序を忘れた対(P,Q)一致。O^(1)_h=(1,h,1,0),h!=0、同型 iff h一致。O^(0)=(1,1,0,0)一類。三型間は非同型。Aut_grはO2P!=Q/O1がGa²×Gm²、O2P=Qが(Ga²⋊C2)×Gm²、O0が(Ga²⋊S3)×Gm²。Ga²はb→b+ua+vd、中心Gm²はabd共通倍率/c倍率、S3生成はa,d交換とdiag(omega,1,1,omega²)。通常同型はBell-Zhangの存在同値のみを使い、全通常自己同型写像の次数保存は主張しない。
330次課題: ell=c平方旗の残りc001,c010,c011,c101。genericG_c=(a²,ac,bc+p ad,cd+s ab+t ad,d²+u ab)のs!=0は327generic/u0全核でHall0。s=t0のc000正族329/c100全排除328は完了。他3定数c001,c010,c011は下の簡単な境界障害で排除できる見込み、c101は未処理。
c001 good唯一成分: xi1,3,4,5,6,8,9=0、H2=-xi7³、Fcol2=xi7a²。元HはH2以外nil（exponents: H0²,H1⁴,H3²,H4²,H5³）。H2openで7個linear条件をH2の冪倍恒等式にする。c010 good2成分: (a)xi4,5,6zero、H0/H2非零⇒xi2!=0,Fcol2=2xi2a²;(b)xi2,3,5,6zero、H1=xi0xi1xi4、Fcol3=2xi1d²。c010とcd000はa,d交換同値（要正式確認）。c011 good2成分: (a)xi1,3,4,5zero、H2=-xi6³,Fcol2=xi6a²;(b)xi5=0,xi1=xi3=xi6/2,xi2=3xi4、H1=2xi4xi6²,H2=-4xi6³、genericHilbert[1,4,10,20,42,84]、次数4で全族排除可能（特殊化階数）。いずれも成分出力のままでは証明にならないため、明示Pfaffian ideal membershipsへ変換する。
c101: minAssGTZ(I)を90秒timeout（329_N3_c_101_components.logはDATA_READYまで）。同じ大きな分解の再試行はしない。Hの因子/局所化/saturation、必要Hごとの小さいchartで条件を抽出する。A3/A4/A5下界やOre構成を併用し、排除と決めつけない。
ellc全グラフのa方向加算とX群作用の完全確認も残る。329_progressには手計算の全平方旗概況、327_next_notes/328_next_notesにも詳細がある。
全N3平方旗、平方非包含旗、平面交差次元1、一点支持、c0他スペクトルは未完了。第一第二平面型N1,N2は全排除済。支持3点以上と正次元基点のc1層は以前の結果で完了。全体分類を完成と呼ばない。

330探索（未正式証明）: c001,c010,c011を明示恒等式で排除する手順を構築中。work/330_*_inspect.sing/log参照。
c001: H2以外nil（H0²,H1⁴,H3²,H4²,H5³）、g=xi1,3,4,5,6,8,9について(g H2)^e∈I、e=(2,2,2,2,2,2,1)が確認できた。good局所条件でH2=-xi7³、Fcol2=xi7 a²。これで全排除にできるがlift証明書/正式検証は未作成。
c010: g=xi5,xi6,xi3xi4について(gHj)^2∈I（18slots全て、低いpower1でもよいtargetあり）。H3²∈I。Hnonzeroからxi5=xi6=xi3xi4=0。残るHは(-xi1xi2²,xi0xi1xi4,(xi2+2xi4)xi1xi3,-xi1xi2xi4,0,0)。Hnonzero⇒xi1!=0、H3nil⇒xi2xi4=0。xi2!=0ならxi4zeroFcol2=2xi2a²。xi2zeroならxi4!=0、xi3zero、Fcol3=2xi1d²。全排除できる。
注意Singular size(ideal)は非零項の個数を返し、内部零のあるtargetリストの最後をループし損ねる。全slotsを走査するにはncols(matrix(T))を使う。c010inspectは修正済。正式verifierは保存全targetを再計算するので、この探索側問題は過去正式PASSには影響しない。
c011: (xi5 Hj)^powers∈I、powers=(1,2,1,1,1,1)。これでxi5=0。残H1,H2はxi6因子⇒xi6=1に正規化可能。330_c011_mid_data.singでxi1(2xi1-1)H1,同H2がそのままI'に属する。よってxi1=0or1/2。xi1=0でxi3,xi4∈I（power1）、Fcol2=a²。xi1=1/2で2xi3-1,xi2-3xi4∈I（power1）。後者2自由変数族の一般Hilbertは[1,4,10,20,42,84]（329_families.log）なのでA4>=42>35で全特殊値も排除。全lift/正式化はまだ。
c101: 大きなminAssGTZ90秒失敗に代わりH_j飽和を計算したら成功。H0,H4は既に平方nil。H2(index2)/H3(index3)/H5(index5)/H1(index1)のsat出力は330_c101_H3,H4,H6,H2_sat.sing/log/txt。Singular添字は1-based。
H3またはH5非零の飽和は同一7生成元: xi9,xi7+5xi8,xi6,xi4,3xi2+19xi3,3xi1+2xi8,34xi3²+3xi0xi8-26xi5xi8。xi8!=0で全体xi8=1とすると自由y=xi3,z=xi5、xi0=(26z-34y²)/3,xi2=-19y/3,xi1=-2/3,xi7=-5,その他指定zero。全Pf0、H=[0,-128(2y²-z)/3,256/3,128/3,0,256y/3]。全11列の一般Hilbert[1,4,10,20,37,67]なのでA4>=37>35、全パラメータを排除できる。330_c101_family.jsonとscript/log参照。RREFには1/yがあるがHilbertは全11多項式列で計算しているのでy0も下界で覆う。
H2非零のsatは11生成元で、上の7条件に加えxi8zeroの枝を含む。xi8zeroではxi1xi4xi6xi9zero、34xi3²=0⇒xi3zero、xi5xi7=xi2xi5=0。H2=-xi7³だからxi7!=0⇒xi5zero。残xi0,xi2,xi7の枝は実a²関係を調べる（未計算）。
H1非零のsatは24生成元。xi8!=0では上の二変数族に帰着。xi8zeroではxi6²=0,xi4+xi6=0⇒xi6xi4zero;残式から2xi1+xi7=0,xi2+xi3=0,xi9zero。H1=8xi1xi3²。xi1=1に正規化しxi3=y,xi0=x,xi5=z,xi2=-y,xi7=-2,その他zeroという3変数多項式族をcy0_330_c101_closed_family.pyで計算開始。全Pf/全H/一般Hilbertをチェックする。飽和GBの出力自体を証明の代用にせず、必要generator times H powersの明示I-liftsへ変換すること。
329はformal PASS、PDF3本再生成・paper716–718視覚確認済、新規overflowなし（過去3箇所のみ）。push前状態はSTATE/HANDOFF参照。

330正式PASS: scalar±i,c1の第三平面型N3でac平方旗U∩aV=<a²,ac>を完全分類。残る対象は329のOre模型O2(P,Q),O1(h),O0だけ。6完全核、90恒等式slots/79非零恒等式、3多項式族の全特殊値Hilbert下界を検証。全グラフ変換/全rankjump/全係数を含む。独立監査/新規性未了。
全graphは(a²,ac,bc+Pab+Vad,cd+Sab+Tad,d²+Uab+Zad)。c→c-Pa,d→d-Za/2でG(p,s,t,u)=(a²,ac,bc+pad,cd+sab+tad,d²+uab)、新(p,s,t,u)=(V,S,T-P,U)。b→b+Xd,c→c+sXa,d→d-uXa/2で(p,s,t,u)→(p-Xt-sX²,s,t+2sX,u)。aα,bβ,cγ,d固定で(p,s,t,u)→(αp/(βγ),αβs/γ,αt/γ,αβu)。全作用正式確認済。
s!=0はu!=0/u0の2完全核でHall0。s0t!=0はX=p/tでp0,t1,u0/1、s=t0ではp,u0/1の4形。E000は329Ore正族、E100は328全排除、残E001/E010/E011/E101は330全排除。
E001: 5個Hnilと7個(g H2)^eからxi1,3,4,5,6,8,9zero、H2=-xi7³、Fcol2=xi7a²。E010: (gHj)² for g=xi5,xi6,xi3xi4とH3²により二枝でa²/d²実関係。E011: xi5zero,xi6=1、xi1(2xi1-1)H1/H2∈Iでxi1=0or1/2。zeroはxi3xi4zero実a²、halfはxi3=1/2,xi2=3xi4、2変数族A4>=42>35。E101: (xi4/xi6/xi9*Hj)²で3変数zero。xi8!=0を1にし4個gHj恒等式から2変数族A4>=37>35。xi8zeroではH1/H2のxi7因子でxi7=1、xi1(2xi1+1)H1/H2でxi1=0or-1/2、zero枝はxi3xi5zero実a²、half枝はxi2=-xi3、3変数族A3>=22>20。全て正式検証、sat/minAss出力を証明の前提にしていない。
次331: 残るN3平方旗ell=c+dを処理すると短い見込み。G_cd(s,t,u)=(a²,a(c+d),bc,cd+sab+tad,d²+uab)。generic s(s+u)!=0の完全核n4,Nminor1,Mminor16s³(s+u)、全Hに(s+u)(z2-z3)因子、Fcol2=2(s+u)(z2-z3)a²。これでgenericは実平方排除。
cd全graph案: a(c+d)modでac=-ad、lift(Pab+Vad,Sab+Tad,Uab+Zad)からc→c-Pa,b→b+Va,d→d-Za/2でG_cd(S,T-P+Z/2,U)。planeX b→b+Xd後graph復元でt→t+(4s+u)X/2、s,u固定。直接合成の変数作用案b→b+Xd-X(t+sX+uX/2)a,c→c+sXa,d→d-uXa/2。すべて未正式確認。torus aα,bβ,c/d固定で(s,t,u)→(αβs,αt,αβu)。
境界s(s+u)=0は4定数: (s,t,u)=(0,0,1),(1,0,-1),(0,0,0),(0,1,0)。前2はs0u!=0/u=-sで4s+u!=0なのでXkillt、倍率正規化。s=u0はt0/1。
既存データ327_N3_cd_0_0_1_full/pf.jsonはN7全H²nil（6恒等式lift未作成）。cd_1_0_-1はN5Hall0。cd_0_0_0はa,d交換で330のc010に同値（行列確認を足す）。最後cd_0_1_0はN7/全H部分nil、331_cd010_components.singを開始しlogで探索。正の族が残ると決めつけず/全排除と決めつけずに実関係・Hilbertを解析する。
残るN3平方旗b,dのデータと境界は327_next_notes参照。bは3定数b000,b010,b100が未処理、b110は全H²nil。dはd000,d010が未処理、d110はxi5^4∈IでFcol2からa²、d001/d011は全Hnil。他genericHall0。まだ全N3平方旗の5軌道分類の完全証明も必要。N3平方非包含5旗、平面交差次元1、一点支持、c0他スペクトルも未完了。

331進行（未正式検証）: N3のell=c+d平方旗は全排除できる見込み。全graph/作用案は330_next_notes参照。genericG_cd(s,t,u)完全核N4,Nminor1,Mminor16s³(s+u)、H=(0,-16z2(s+u)(z2-z3)²,-8(s+u)(z2-z3)²(3z2-z3),0,0,0)、Fcol2=2(s+u)(z2-z3)a²。generic s(s+u)!=0は非零平方。
4境界：(0,0,1)N7,Nminor128,Mminor(1-i)/4、Pf/Hファイル327_N3_cd_0_0_1_pf.json、6個全H²∈I liftが331_N3_cd_0_0_1_witness.txtにできた。(1,0,-1)N5,Nminor32,Mminor4+4i、Hall0。(0,0,0)はa,d交換で330のc010=(a²,ac,bc,cd+ad,d²)に一致するので全排除済。(0,1,0)は下で全排除。
cd010=(a²,a(c+d),bc,cd+ad,d²)、N7,Nminor1,Mminor(1-i)/2、Pf122。good2成分は共通xi6=xi3=0,xi2=-xi4、さらにxi0=0またはxi1=-xi4。探索minAssは331_cd010_components.log。
明示証明へ変換済み: g=xi6,xi3,xi2+xi4の各々について(g H_j)²∈I（18slots）、さらにH2²∈I、計19targetのliftが331_N3_cd_0_1_0_witness.txt。これでHnonzero⇒shared3conditions。代入するとH0,H3,H4zero、H1=H5=-xi5*(xi0xi1+xi1xi4+xi4²)、H2=-2xi0(xi1+xi4)xi5。H2nilかつHnonzero⇒H1nonzero⇒xi5!=0、従ってxi0(xi1+xi4)=0。2分岐が全てを覆う。
分岐A:xi0=0,xi6xi3zero,xi2=-xi4、free xi1,xi4,xi5。分岐B:xi1=-xi4,xi6xi3zero,xi2=-xi4、free xi0,xi4,xi5。全11多項式関係列による一般Hilbertは両方[1,4,10,22,46,95]、A3>=22>20で全特殊値も排除可能。331_cd010_hilbert.log/生成script参照。RREFではAにd²、Bにa²が出るが、全特殊値の証明には3次下界を使う方が容易。
331には4完全核、6+19=25多項式恒等式、2族A3下界、cd000/c010同値、全グラフ変換を検証する新verifier/TEXを作ればよい。まだ未作成。330はformal PASS、PDF3本再構築、paper719–721視覚確認、新規overflowなし。

331: N3のell=c+d平方旗を全排除。四完全核、25恒等式、二つの3変数族の全特殊値A3>=22。formal PASS。331のlift生成時にxi2+xi4の括弧欠落でSingular lift失敗したが、(xi2+xi4)*Hへの修正で全19targetを厳密検証した。探索の失敗と修正済みscript/logを保存。
次は332としてell=bまたはd。既存327_N3_b_***および327_N3_d_***の完全核/Pfデータはworkとresearch/experiments/scalar_quarter_exploration。bの全graphはG_b(p,s,u)=(a²,ab,bc+pad,cd+sac,d²+uac)、8bit定数。b000,b010,b100の3模型が主な残り。b001,b011はHall0、b110は全H²nil、b101,b111は実a²。
dの全graphはG_d(p,q,s)=(a²,ad,bc,cd+pab,d²+qab+sac)、8bit定数。d000(N10),d010(N10)が主な残り。d001,d011は全H冪nil。d100,d101,d111はHall0。d110はxi5^4∈Iからxi5=0、Hnonzeroならxi2!=0、Fcol2=-2xi2a²。全graph正規化とトーラス被覆は正式検証待ち。
平方旗五軌道b,b+c,c,c+d,dの全安定化群/軌道証明も統合時に必要。b+c排除327、c分類330、c+d排除331。平方非包含旗は全未処理。N1とN2は全旗排除済み。全体分類/独立監査/新規性確認は未完了。

332: N3のab平方旗を全排除。Gb(p,s,u)=(a²,ab,bc+pad,cd+sac,d²+uac)。全graph正規化とトーラスで八bit模型を被覆。八完全核、90所属恒等式、一つの4変数族の全特殊値A4>=36、残り実平方。formal PASS。
333の次対象はad平方旗。d010の唯一可能なH2(1based)について飽和がxi9,xi8,xi6,xi5,xi3,xi2²+4xi2xi7+2xi7²を与える。代入後Fcol2=-2xi2a²。H2=-2xi2²(2xi2+xi7)なのでHnonzero⇒xi2!=0、全排除見込み。各gH2冪と他五H冪の所属liftで証明化する。
d000のH別飽和は332_d_000_H{2,3,5,6}_sat.txt。H1²,H4²は既存nil。H2飽和はxi8,xi6,xi2+2xi7,xi0。H3はxi8,xi6,xi5(xi2+2xi7),xi0xi5,(xi2+xi7)(xi2+2xi7),xi0(xi2+xi7)。H5はxi8,xi6,xi5,xi2+xi7。H6はxi6と12個の積・二次条件。minAssまたは場合分けが次。全source10変数・Pfデータ既存327。
d001/d011全H冪nil、d100/d101/d111 Hall0、d110はxi5^4∈I⇒xi5=0、Hnonzero⇒xi2!=0、Fcol2=-2xi2a²。
平方旗全五軌道の安定化群証明を合わせればN3の平方包含旗は329Ore族のみに完結する可能性がある。平方非包含旗全五候補は未処理。全体分類/独立監査/新規性調査は未完了。

333: N3のad平方旗を全排除。8完全核、65所属恒等式、実平方とcd/dc閉路。formal PASS。D000はglobal g=(xi6,xi8xi9,xi8xi5,xi8xi2)の全(gH)²∈Iから開xi8!=0をcd/dc閉路で排除。閉xi6xi8zeroはg=(xi0xi5,xi0(xi2+xi7),xi5(xi2+2xi7))の(gH)²∈I+(xi6,xi8)。Hnonzeroならxi0またはxi5nonzero、二枝ともxi9nonnull、Fcol2=2xi9d²。D010は五Hの冪と五gH1²でactuala²。D110xi5^4∈Iからactuala²。
重要: SingularでI=I+ideal(xi6,xi8)は既存の重複Pf生成元を取り除き順番が変わるため、formalでの係数照合が失敗した。int np=ncols(matrix(I));I[np+1]=xi6;I[np+2]=xi8;として順番を維持してliftを再計算し、全65恒等式PASS。元の失敗は記録し、修正済生成script保存。minAss/SAT出力自体を証明には使用しない。
334: N3の全安定化群b→Bb+Xd,c→Cc,d→Dd、BCD!=0を証明し、平方旗全五軌道b,b+c,c,c+d,dを被覆。個別定理と合わせ全平方旗を329Ore族のみへ分類。平方非包含全五旗<b,c>,<b,c-d>,<c,d>,<b,d>,<b-c,d>も双対群作用で被覆。formal334 PASS、原稿作成済み。
335: 平方非包含五旗の一般全6係数核を探索中。work/cy0_335_generics.pyと335_generics_ring.log。最初のW=<b,c>は核4,Nminor1、Mminor=-4i(tw-uv)^2(2tv-twy-uvy+2uwx)。H計算を最初SymPy展開/因数分解で試したが遅かったため、行別primitive化とQQ_I多項式環の直接積へ変更。原始化前の巨大共通因子は不要。work335raw/logは探索でformal未済。

334完了: 第三平面型N3の全平方包含旗を329のOre族O2/O1/O0のみへ完全分類。全安定化群と五旗被覆、通常同型/全次数付き自己同型への参照を統合。平方非包含五旗の網羅的リストも証明済み。
次335は平方非包含旗。平面netはN3=<bc,cd,d²>。5代表W=<b,c>,<b,c-d>,<c,d>,<b,d>,<b-c,d>。全グラフはaWに加えbc,cd,d²それぞれにta²+uae,va²+wae,xa²+yaeを足す。eはWの補空間に取り、順にd,d,b,c,b。一般6係数核をwork/cy0_335_generics.pyで探索。完全核/Pf証明化はまだ。
N1全旗322,N2全旗326は排除済み。N3平方包含全旗334は完全分類、平方非包含は全未処理。二点支持で平面制限四次元(交差次元1)、一点支持、c0、他のスカラー/スペクトル全体は未完了。独立監査、新規性調査は未了。

335完了: N3で有限二点支持、U∩aV=<ac,ad>の全グラフV(t,u,v,w,x,y)=(ac,ad,bc+ta²+uab,cd+va²+wab,d²+xa²+yab)を分類。正則対象が生じる射影は正確にt=u=v=w=y=0,x!=0で、全対象は329Ore族O2/O1/O0。六全核、30所属恒等式、一例外A4=37、全グラフ作用と平面変更をformal335で検証。
重要な有効な正規化: b→b+Xd+Laにより(t,u,v,w,x,y)→(t+uL-Xv-XwL,u-Xw,v+wL,w,x+yL,y)。トーラスは(t,u,v,w,x,y)→(α²t/(βγ),αu/γ,α²v/γ,αβw/γ,α²x,αβy)。探索初期にuの重みを誤認したため、335_cd_finite_boundariesのw=y=0の有限定数標準形案は被覆として採用しない。正式証明ではこの全層を任意t,u,vで平面変更へ帰着し、抜けなく検証した。
w!=0はu=v0,w1へ、二点支持で(t,x)!=(0,0)。x!=0は全t,yのw1x1核4,Nminor1,Mminor2iで全H²∈I。x0はt1,y0/1の二核5,Hall0。w0y!=0はv1,t=x0,u任意一族とv0t1u0/1二定数。後二つは全H²nil。一族v1はH0²,H1²,H2³,H3³,H4²nil、g=(xi0,xi1,xi2,xi3,xi4+xi5,xi6,u),e=(2,2,1,2,2,2,3)の(gH5)^e∈I。唯一候補u0,xi=(0,0,0,0,-1,1,0)はA4=37。
w=y0,x0はa,d交換とcずらしでvnonnullなら333ad平方旗、v0なら315平面pencilへ。xnonnullはx1、old a=(a+d)/2,old d=(a-d)/2,old c=c+v(a-d)/2でU=(a²,d²,ac,dc,bc+λab+μbd+pad)、λ=(u+v)/2,μ=(u-v)/2,p=t/2。c→c-μdでμnonnullは331混合旗、μ0は330ac旗G(p,0,-λ,0)。λ=p0だけ残る。
次336はW=<b,d>。同じgraph型だがuのトーラス重みはα/β、wはα、yはαγで異なる。全graph=(ab,ad,bc+ta²+uac,cd+va²+wac,d²+xa²+yac)。b→b+Xd,c→c+Laのcombined shearで335と同じ六係数作用。w1部分はt,yを零/非零で0/1にでき、x一変数が残る4族。w0y1は(v,t,u)=(1,0,0/1),(0,1,0/1)。w=y0u1は(v,x)の3非零bit。w=y=u0は(t,v,x)=(0,1,0),(0,1,1),(1,0,0),(0,0,1),(1,0,1)。候補の正規化はformal未検証。work/cy0_336_bd_normalforms.pyで16完全核を探索済み。336_bd_normalforms.log参照。各一変数族のminorの例外値を別途処理し、Pfaffian/Hを計算すること。
335の一般六係数核探索でmixed W=<b,c-d>は数分経っても核が出なかったため中断。3係数以下に正規化して再計算する方針。W=<b,c>,<b,d>の一般6係数4核もPf/H探索データが335に保存済み。一般係数体上では全H²nilだが、多項式分母と境界の証明は別途必要。W=<b,c>は大きな多項式因数分解で停止した探索あり。全体分類・独立監査・新規性調査は未完了。

336正式検証完了: N3で有限二点支持、U∩aV=<ab,ad>旗全体を全排除。13完全核、98所属恒等式、7成長障害（2つの既約二次錐を含む）、全トーラス/shearと全例外平面変更を検証。formal336 PASS。証明書はresearch_inputs/...transverse_bd_flag_excluded_witness.json.gz（元JSON約11MBを圧縮）で、verifierが解凍後の全係数を厳密照合する。work/cy0_336_pack.py、write_verifier.pyはgzip形式にも対応済み。raw witnessの重複アーカイブは作らず、正式入力に統合。
具体的な場合分けは336_progress.txtのとおりで、forcingも全て成功。多項式factorDはB_x=x-1、D_x=x(x-1)。gDH_jの1乗または2乗所属と他H_j²nilで全good成分を被覆。zero101の2錐はHessian rank4で既約、係数全体の同時倍率不変性とdense chartから全関係行列の閉rank条件でA4>=42を延長。全原稿/TEXに証明済み。
次337はN3のW=<b,c>（U∩aV=<ab,ac>）旗。全graph Vbc=(ab,ac,bc+ta²+uad,cd+va²+wad,d²+xa²+yad)。d→d+Laにより(t,u,v,w,x,y)→(t+uL,u,v+wL,w,x+yL+L²,y+2L)なのでy0へ。torusは(t,u,v,w,x,y)→(α²t/(βγ),αu/(βγ),α²v/γ,αw/γ,α²x,αy)。平面外a1,b=c0ではt+ud=v+wd=d²+x=0、解があれば二点支持外。
正規化案（まだformal未検証）：u=w!=0はu=w1。残る(t,v,x)重み(1,1,2)。t!=vならt=v+1へ、kernel一般領域J=x+v(v+1)!=0の2変数族とJ0の1変数族に分ける。t=v!=0ならt=v1,x!=-1の1変数族、t=v0ならx1定数。u0w1は(t,v)=(1,1)でx任意、(1,0)でx0/1、(0,1)でx!=-1、(0,0)でx1。w0u1は同じく(v,t)=(1,1)でx任意、(1,0)でx0/1、(0,1)でx!=-1、(0,0)でx1。u=w0はt,v,xを各0/1にし(t,v)!=(0,0)の6定数。計20族。
335で6係数一般Vbc核4/Pf146を保存済み、一般係数体では全H²nil。ただし旧因数分解探索は大きく遅く中断したため、上記小パラメータ族で再計算する。残り二旗W=<b,c-d>,<b-c,d>も未処理。全体分類/独立監査/新規性調査は未了。

337進行: N3 W=<b,c>（U∩aV=<ab,ac>）は全排除できる見通し。336_next_notesの20族正規化案を完全核とHで計算した。20族のうち8族はHall0、他12族は全H_j²∈PfイデアルがSingularのliftで恒等的に確認できた（72slots）。正式verifier/TEX/全正規化チェックが次。
work/cy0_337_bc_normalforms.pyは全20族、337_bc_normalforms.log。3族の元のminorにあった不要な因子を別ピボットで除いた。正式にはu0w1_01_xの代わりにu0w1_01_patchを使い、Kminor2,Mminor=-(x+1)^3、全x!=-1を被覆。u1w0_01_xの代わりにu1w0_01_patch、Kminor-2,Mminor4i(x+1)^3。uw1_J0の代わりにuw1_J0_patch、Kminor-4,Mminor8で全vを被覆。全て337_*_full.json保存済み。
12のPf/Hデータは337_*_pf.jsonと*_data.sing。uwnonzero差分族uw1_diffは(t,u,v,w,x)=(v+1,1,v,1,x)、J=v²+v+x!=0、N4 K8J³ M-8iJ。J0は上記patchで全v。equalは(t,u,v,w)=(1,1,1,1),x!=-1、N4 K4 M8i(x+1)^3。zeroはt=v0,u=w1,x1、N4 K4 M8i。
その他u0w1/u1w0_11_xはN4定数非零minorで全x。10_0,10_1もN4定数minor。uw0_110/111 N4。全12核のH²liftはwork/337_bc_*_witness.txt、生成cy0_337_lifts.py。全生成logにエラーなし。Pf純多項式、係数環はモデルパラメータとxiを全てQQ上の変数に取っている。全6係数の旧generic係数体上の探索とは別に、全有限値の恒等式が得られた。
正規化は336_next_notesの通りだが、正式証明で根と非零条件を明記すること。yをd→d-ya/2で消去。u,wnonnull→u=w1、残る重み(t,v,x)=(1,1,2)、t-v!=0なら差を1へ、J0分岐とJnonnull分岐。t=vnonnullなら両1,x!=-1、両zeroならx1。u0w1とu1w0は各5族。u=w0は(t,v)!=(0,0)の6bit。平面外a1,b=c0でt+ud=v+wd=d²+x=0があれば追加点なので二点支持の仮定で除外。
残る他の平方非包含旗はW=<b,c-d>,<b-c,d>の二つ。全体分類、独立監査、新規性確認は未完了。

337正式verifier PASS。原稿の二十完全核と72所属式の証明を追加。次は338としてW=<b,c-d>を処理する。全グラフ(ab,a(c-d),bc+ta²+uad,cd+va²+wad,d²+xa²+yad)。c,dを同時にLa移すことでy=0へ。残るトーラスaα,bβで(t,u,v,w,x)=(α²t/β,αu/β,α²v,αw,α²x)。u,wの非零正規化を先に使う。平面外a1,b0,c=dではt+ud=d²+v+wd=d²+x=0が追加点の条件。続く339はW=<b-c,d>。全体分類、監査、新規性は未完。

338正式verifier PASS。W=<b,c-d>全排除。十九完全核・60H²所属式、九H恒等零核。大きい入力はgzip圧縮し、FLINTの有理多変数多項式で厳密検証。原稿Q3MX。
339は最後のW=<b-c,d>。全グラフV=(a(b-c),ad,bc+ta²+uab,cd+va²+wab,d²+xa²+yab)。b→b+Xd+La,c→c+Laで(t,u,v,w,x,y)→(t+uL+L²-X(v+wL),u+2L-Xw,v+wL,w,x+yL,y)。トーラスaα,bβ,cβで(t,u,v,w,x,y)→(α²t/β²,αu/β,α²v/β,αw,α²x,αβy)。平面外a1,b=c,d0でb²+t+ub=v+wb=x+yb=0が追加点条件。
w!=0ではL=-v/w,X=(u+2L)/wでu=v0,w1。y!=0をy1、y0でt0/1。t=x0は二点支持に反する。w0,y!=0ではL=-x/yでx0。v!=0はXでt0、α³vy1でv=y1,u自由。v0ではt!=0、α⁴y²t1,β=1/(αy)でt=y1,u自由。w=y0,v!=0はL=-u/2,Xでt0、v1,x0/1。w=y=v0はL=-u/2でu0、二点支持よりx!=0、x1,t0/1へ。
339原始九族の核・Pfはcy0_339_bcdiff_normalforms.pyと_pf.py。追加境界五族は_boundary.py。合計14核、五H零・九H²証明で全排除の見通し。全九lift完了、log末尾zero確認が必要。339正式verifier/TEXはこれから。主要族w1y1はt,x自由、Kminor=-2x²(t+x²-x)^3,Mminor4ix²(t+x²-x)。x0はt!=0、J0=t+x²-xはx!=0で完全核あり。w1y0t1ではx0,x1の別核、w1y0t0はx!=0,x1別核。全詳細はwork/339_*log。
339が完了すればN3全旗が334--339で揃い、正則対象は329Ore三層のみになる。平面制限四次元の場合、基点一点支持、c0その他の全体分類は未完。独立監査、新規性も未完。

339正式verifier PASS。W=<b-c,d>の十四完全核・54H²所属式を全係数で検証。TEX Q3MD。334平方旗全分類、335sfcd完全分類、336sfbd、337sfbc、338sfbcd、339sfbcdiff排除が揃ったため、N3全対象は329Ore三層だけ。340でN1/N2も含めて、ある支持二点を含む平面への制限が三次元である全場合を統合する。
残りは任意の支持二点を含む平面への制限が四次元になる場合。315により交差次元三以上は全排除。正則Ore射影U=<a²,ac,bc,cd,d²>では全ての当該平面ℓ=Aa+Ddに対し交差次元が二で、基点は長さ4の局所k[a,d]/(a²,d²)と単純点の和。
単なる幾何学だけで交差次元二の平面が必ず存在するという仮説は偽。反例候補U=<bc,ab,ac+bd,cd+a²,d²>は二単純点支持で全平面交差次元一。未検証のため次に具体的に確認。残余の一般構造:二点をb,c座標点とするとS=<a,d>,U0=U∩SVは四次元。U0⊗O→O(2)⊕O(1)^2が全点で全射となる場合で、核O(-4)。追加のAS条件・一次シジジーを使って排除または分類する必要がある。
全グラフ直接法では平面E=<bc,bd,cd,d²>、U∩aV=aℓ、ℓ=a,b,b+c,dの四旗（b,c交換許容）。各旗は四リフト×三補空間=12係数。平方旗の基点局所長は各点最大2。これらの構造を先に使い、12変数一般核を盲目的に計算しない。独立監査・新規性・全体分類は未完。

339正式verifier PASS。W=<b-c,d>の十四完全核・54H²所属式を全係数で検証。TEX Q3MD。334平方旗全分類、335sfcd完全分類、336sfbd、337sfbc、338sfbcd、339sfbcdiff排除が揃ったため、N3全対象は329Ore三層だけ。340でN1/N2も含めて、ある支持二点を含む平面への制限が三次元である全場合を統合する。
残りは任意の支持二点を含む平面への制限が四次元になる場合。315により交差次元三以上は全排除。正則Ore射影U=<a²,ac,bc,cd,d²>では全ての当該平面ℓ=Aa+Ddに対し交差次元が二で、基点は長さ4の局所k[a,d]/(a²,d²)と単純点の和。
単なる幾何学だけで交差次元二の平面が必ず存在するという仮説は偽。反例候補U=<bc,ab,ac+bd,cd+a²,d²>は二単純点支持で全平面交差次元一。未検証のため次に具体的に確認。残余の一般構造:二点をb,c座標点とするとS=<a,d>,U0=U∩SVは四次元。U0⊗O→O(2)⊕O(1)^2が全点で全射となる場合で、核O(-4)。追加のAS条件・一次シジジーを使って排除または分類する必要がある。
全グラフ直接法では平面E=<bc,bd,cd,d²>、U∩aV=aℓ、ℓ=a,b,b+c,dの四旗（b,c交換許容）。各旗は四リフト×三補空間=12係数。平方旗の基点局所長は各点最大2。これらの構造を先に使い、12変数一般核を盲目的に計算しない。独立監査・新規性・全体分類は未完。

340正式verifier PASS。依存証明書は過去のPASS記録を読み、全依存を再実行したとの主張はしない。Ore模型の全支持平面交差二次元・局所長4+1を新規厳密検証。次の341は上記全平面四次元残余。

341: 全支持平面で交差次元1となる残余の幾何学を一括パラメータ化する。S=<a,d>は二支持点を結ぶ直線の方程式空間。U0=U∩SVは4次元。P(S)上U0⊗O→O(2)⊕O(1)^2は全射、核O(-4)。乗法M(s,t):V→SV/U0(3次元)は全点で階数3、核線束O(-3)。核の三次多項式ベクトルの四係数は独立（r<4ならr-1次以下の小行列式による核を作り次数に矛盾）。従って基底e0..3,Q0..2を取ってMa=[I3|0],Md=[0|I3]。Ma*d=Md*aよりa=(r0,r1,r2,r3),d=(r1,r2,r3,r4)。両行独立が必要十分。これはbinary quartic風の5係数表示だがGL2作用・根重複による軌道分類はまだ正式に示していない。
任意のこの5係数について、SV→Q3の写像をa v→Ma v,d v→Md vで定める。adの一致でwell-defined。U0=kerは4次元、全平面交差1。U0の被約基点は正確に直線Z(S):外の点pではρ in Q*がMa^Tρ=a(p)p,Md^Tρ=d(p)pを満たすが(d(p)Ma^T-a(p)Md^T)ρ0は階数3なのでρ0⇒p0。よってq modU0を加え、q|Z(S)が非退化二次式なら基点は正確に二支持点。これは重複を許す全残余対称射影のパラメータ化であり、AS分類ではない。
m=2の収縮支持Wの場合、imSS=Q4⊂WV。qを加えたUの基点は直線Z(W)とqの交点を含む。全支持平面交差1なら二支持点はともにZ(W)に載る。片方が外ならZ(W)と外点の張る平面ℓ∈W上でQ4の制限はw times外点で消える一次式(2次元以下)、したがってU∩ℓV次元≥2と矛盾。よってW=S,imSS=U0,唯一の実交換子はad-da。m=3,4の場合未処理、線形シジジー次元≤2が常に成り立つとはまだ証明していない。
次342の線形化案:固定U0に対しwSS∈Λ²U0,radq。q∧(ad-da)の係数を1へ正規化し、qの6補空間係数をトップの未知数として直接入れる。qはq∧adとしてしか現れないので巡回式はq係数と他のトップ係数に線形。A6+ω24+C15+q6=51未知数。SS Pfaffian≠0,全トップ階数6,base q|line非退化をその後確認。この方法で12グラフ係数を先に固定する必要がなくなる。
試す5係数の族r=(1,0,λ,0,1)では新基底a=e0+λe2,d=λe1+e3,b=e1,c=e2を使いU0=<ab-cd,ad-λab,a²-bd-λac,d²-λbd-ac>。qの補空間はb²,bc,c²,ab,ac,bd。これが全quartic型を覆うとはまだ主張しない。退化型の候補r1のみ,r2のみ,r0+r1なども別途。
幾何学だけで残余が空という仮説の反例U=<bc,ab,ac+bd,cd+a²,d²>を厳密確認。全平面a+zdで核(0,1,z,z²,-z⁴),d平面で核d²。基点二単純点。線形シジジー2。全巡回核3次元,Nminor2,Mminor32,H恒等零なのでAS候補はなし。work/cy0_341_chain.py,341_chain.log,341_all_plane_four_chain_full.json。
340原稿タグQ2NCは326と重複が判明しQ2NSへ修正済み。次PDF再ビルドで反映。340本体PASS,339本体PASS、統合済み。最新確認push6e01f1c at19:19頃。

341正式verifier PASS。原稿Q2RFに全表示・収縮支持二次元の命題・幾何学的反例のAS排除の証明を記載。まだ残余のAS分類ではない。

342正式verifier PASS。有限二点支持c1,ν±iの全分類完了、329Ore三層だけ。340三次元平面層と341/342四次元残余の排除を統合。341に重要追加:canonicalMの関係de0=ae3=0,aej=de(j+1)=Qjから全12積Qj ek=0を示し、VU0=(S)3・U0一次シジジー0・U一次シジジー2を証明。したがって収縮m3/4は除外され、全てm2W=Sとなる。
341の五係数は二元四次式F=r0X4+4r1X3Y+6r2X2Y2+4r3XY3+r4Y4。核三次式の基底変換でGL2作用を厳密確認。独立二行なら四乗を除く全型はF=X4+6λX2Y2+Y4、4X3Y、X4+6X2Y2で被覆。qを補空間六係数で残しq∧adとしてトップの線形未知数に取ると51列巡回制約が六次元核。lambda核Nminor4096,Mminor−128i(λ²−1)、λ±1は別制約minor128で同じNが全値完全。tripleN512,M256i;double_simpleN4096,M−128(1+i)。位相Cのq,ad成分1、SS4のPfH、残りK5の対の十6PfをPjとして全三族でP2=-z0H,P3+P5=-z1H,P6=-z2H。ランク6ならP=0、SSrank4ならH!=0⇒qbar=4(z0b²+z1bc+z2c²)=0⇒直線基点、矛盾。三核/九式で全排除。
次343は有限一点支持。既にc1正次元基点304全分類、>=4支持295/306、三点314、二点342まで完了。高さ4(空基点)排除済みなので一点支持がc1有限基点の残り。c0とその他大域スペクトルは未完。独立監査・新規性は未完。

343次課題:一点支持で、ある支持平面a=0への制限が二次元(交差U∩aV次元3)となる部分を先に分類する案。二つのplane quadricsはCI長さ4で支持一点b。勾配両zeroなら局所Hilbert(1,2,1)でP_C=<c²,d²>、勾配rank1ならcurvilinear4でP_T=<c²,bc+d²>が全型の見通し。正式証明は未作成。Cはbinarypencilの無共通因子⇒二つの平方、Tはc²とbc+d²に帰着。
a²∉UならU∩aV=<ab,ac,ad>、U=(ab,ac,ad,q1+t a²,q2+s a²)、(t,s)!=(0,0)は余分なa点を避ける条件。Cは(1,0),(1,1)(交換込み)、Tは(1,0),(0,1)へ正規化できる見通し。Tでt!=0ならb→b+Zcによりs消去。
a²∈UならU∩aV=<a²,aW2>。C安定群はb→Bb+Xc+Yd,c→Cc,d→Ddとc,d交換。W2軌道は<c,d>,<b,c>,<b,c+d>。T安定群c→Cc,d→Dd+Xc,b→(D²/C)b−(2DX/C)d+Zc。W2軌道は<c,d>,<b,c>,<b,d>。係数作用と軌道被覆を正式チェックすること。
C_cd:U=(a²,ac,ad,c²+uab,d²+vab)は(u,v)=(0,0),(1,0),(1,1)へ。C_bc:(a²,ab,ac,c²+uad,d²+vad)はd→d−va/2でv0,u0/1。C_bcd:(a²,ab,a(c+d),c²+uad,d²+vad)はc→c+ua/2,d→d−va/2でu=v0。T_cd:(a²,ac,ad,c²+uab,bc+d²+vab)はc→c−vaでv0,u0/1。T_bc:(a²,ab,ac,c²+uad,bc+d²+vad)はd→d−va/2でv0,u0/1。T_bd:(a²,ab,ad,c²+uac,bc+d²+vac)はc→c−ua/2,b→b−vaでu=v0。全15固定モデルの完全核を探索してから証明する。
他の一点支持部分は平面制限次元3,4,5(交差2,1,0)が残る。J1=0なら既存NONDEGENERATE_BASE_GEOMETRYでscheme長さ4/5だが、J1=0を全対象へ仮定してはいけない。一般の有限baseでもgeneric hyperplane restrictionが単射かは未証明。

探索結果15核すべて計算完了。10模型はHall0、C_cd00はH非零だがU⊂Sym²<a,c,d>なので既存FULL_VARIABLE_SUPPORT定理で全排除。残る4模型C_cd10,C_cd11,T_cd0,T_cd1は全核次元10でPf探索へ。C_cd10 local長さ5 k[c,d]/(c³,c²d,d²)、C_cd11 k[c,d]/(c³,c²d,d²−c²)、T_cd0 k[a,d]/(a²,ad,d⁴)、T_cd1 curvilinear k[d]/d⁵の見通し。これらの局所同定は正式検証まだ。

重要な双対作用の訂正:旗代表の集合は上記のままでよいが、軌道の分岐はh_bでなくh_c,h_dを見る。Cはs=t0→<c,d>;一方だけ非零→<b,c>(交換込み);両非零→<b,c+d>。b→Bb+Xc+Ydの双対h=(r,s,t)は(r/B−Xs/(BC)−Yt/(BD),s/C,t/D)。Tはs!=0→<b,d>,s0t!=0→<b,c>,s=t0→<c,d>。T L=[[D²/C,0,0],[Z,C,X],[-2DX/C,0,D]]をh→L^{-T}hに適用。s!=0ではX=Ct/s,Z=Cr/sでr′=t′0、s0t!=0ではX=−Cr/(2t)でr′0。正式証明でこの正しい作用を使う。
四つの残存模型も全排除できる見通し。T_cd1全H冪(2,4,3,2,2,2)∈I。C_cd10は(xi6 H)^e,(xi8 H)^e∈I、さらにI+(xi6,xi8,xi2)に全Hが属す⇒H非零ならxi2!=0、xi6=xi8=0で実関係F列5=xi2*a²/2。C_cd11はxi5=xi6=0をgH冪所属で強制、全Hはxi2+xi4で割れ、F列5=(xi2+xi4)*a²/2。T_cd0はxi7=xi8=xi9=0を強制、全Hはxi5で割れ、F列4=2xi5*a²。合計54slotの明示lift完了、全ログzero。work/cy0_343_lifts.py。正式verifierとTEX作成が次。

343正式verifier PASS。15模型全排除、54所属式、全グラフ/旗/特殊値を確認。次344はwork/344_next_geometry.txt参照。ただし同ファイル冒頭の五net仮説は六netへ訂正する:rank1かつker=<c²,d²>のℓはcとc+dの二軌道、両方長さ2だが平方二本との相対位置で異なる。従ってnetはfat3=<c²,cd,d²>、curv3=<c²,cd,bc+d²>、double_axis=<c²,d²,bc>、double_balanced=<c²,d²,b(c+d)>、reduced_square=<c²,bd,bc+d²>、reduced_nonsquare=<cd,bc+d²,bd+c²>の六型が候補。まだ正式証明/検証器なし。
