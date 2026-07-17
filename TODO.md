# TODO: 推定・再ランダム化検定・信頼区間の責務分離

## 目標

- 各推定量について、推定量と標準誤差（SE）だけを計算する関数を用意する。
- 各推定量について、再ランダム化検定を実行する関数を用意する。
- `rbci()` は推定量に依存しない共通の信頼区間作成関数にする。
- 現行の `rerandtest()` は、必要なら後方互換用のディスパッチ関数として残す。

## 0. 共通 API を決める

- [ ] 推定関数の共通戻り値を決める。
  - 必須: `estimate`, `se`, `statistic`
  - 任意: `fit`, `sub_estimate`, `sub_se`, `case`, `note`, `nlos`
  - `statistic` は原則として `estimate / se` とし、score 型は定義を文書化する。
- [ ] 検定関数の共通戻り値を決める。
  - 必須: `estimate`, `se`, `statistic`, `p_value`, `alternative`, `margin`
  - 再ランダム化結果: `rerand_estimate`, `rerand_se`, `rerand_statistic`, `rerand_trt`
  - デザイン情報: `rand`, `m`, `rform`, `cform`, `switch_ratio`
- [ ] 内部オブジェクトの命名を統一する。
  - `stat` → `estimate`
  - `z` / `zstat` → `statistic`
  - `rdist` → `rerand_statistic`
  - `se_trt1` / `se_rdist` → `rerand_se`
- [ ] 公開関数と内部関数（非 export）の境界を決める。
- [ ] 欠損値、モデル不収束、SE = 0、推定不能時の共通エラー／警告方針を決める。

## 1. 推定量と SE の計算関数を作る

各関数は観測割付と再ランダム化割付のどちらにも同じ形で使用できるようにする。

- [ ] 調整済み RMST 差: `estimate_adj_drmst()`
  - [ ] `check_rmst()` による `tau` と打切り処理を含める。
  - [ ] `estimate`, `se`, `statistic`, `fit` を返す。
- [ ] 層別 RMST 差: `estimate_str_drmst()`
  - [ ] 重み `n`, `invvar`, `equal`, `mh` を扱う。
  - [ ] 層別の `sub_estimate`, `sub_se` と診断情報も返す。
- [ ] 共変量調整 log-HR: `estimate_adj_loghr()`
  - [ ] Cox 回帰から log-HR と SE を返す。
- [ ] 層別 log-HR: `estimate_str_loghr()`
  - [ ] 層別 Cox 回帰から log-HR と SE を返す。
- [ ] log-OR: `estimate_logor()`
  - [ ] ロジスティック回帰から log-OR と SE を返す。
- [ ] risk difference: `estimate_risk()`
  - [ ] 現行の `rqlm` ベースの推定量と SE を返す。
- [ ] 層別 weighted log-rank: `estimate_str_logrank()`
  - [ ] score に対応する「推定量」と SE を定義できるか確認する。
  - [ ] 定義しない場合は score 検定専用であることを API に明記する。
- [ ] 層別 MaxCombo: `estimate_str_maxcombo()`
  - [ ] 単一の推定量と SE を持たない検定であるため、CI 対象外とするか決める。

## 2. 各推定量の検定関数を作る

共通処理（引数検証、割付生成、p 値計算、結果整形）は内部ヘルパーへ分離する。

- [ ] 共通内部処理を作る。
  - [ ] `generate_rerandomizations()`：再ランダム化割付を生成する。
  - [ ] `run_rerandomization_test()`：観測値と再ランダム化分布から p 値を計算する。
  - [ ] `new_rerand_test()`：共通クラスの結果を構築する。
- [ ] RMST 用検定関数を作る。
  - [ ] `rt_adj_drmst()`
  - [ ] `rt_str_drmst()`
- [ ] log-HR 用検定関数を作る。
  - [ ] `rt_adj_loghr()`
  - [ ] `rt_str_loghr()`
- [ ] `rtlogor()` を新しい推定関数と共通検定処理へ接続する。
- [ ] `rtrisk()` を新しい推定関数と共通検定処理へ接続する。
- [ ] `rtlogrank()` を新しい共通検定処理へ接続する。
- [ ] `rtmaxcombo()` を新しい共通検定処理へ接続する。
- [ ] 既存の `rtloghr()` と `rtrmst()` を互換ラッパーにするか、新関数名へ統一するか決める。
- [ ] `rerandtest(est = ...)` を各検定関数へのディスパッチに置き換える。

## 3. `rbci()` を共通信頼区間関数にする

- [ ] `rbci()` が個々の生存時間モデルを直接 fit しない構造を維持する。
- [ ] 入力を共通検定結果オブジェクト、または次の最小情報に統一する。
  - 観測 `estimate`, `se`, `statistic`
  - 再ランダム化 `rerand_estimate`, `rerand_se`, `rerand_statistic`
  - 割付変更率 `switch_ratio`
- [ ] `use_z`, `shift_adj`, `denom_se` の意味と対応可能な組合せを整理する。
- [ ] `denom_se = "se_obs"` と `"se_rdist"` の計算を共通化する。
- [ ] 二分法の上下限探索を内部関数に分け、収束判定を明確にする。
- [ ] 初期区間に解がない場合の自動拡張または明示的エラーを実装する。
- [ ] `NA`、無限大、SE = 0、再ランダム化失敗を処理する。
- [ ] 片側／両側 CI と `alternative` の対応方針を決める。
- [ ] 戻り値に収束フラグ、反復数、探索ログを含める。
- [ ] `print.rbci()` を新しい戻り値仕様へ対応させる。

## 4. テスト

- [ ] 各 `estimate_*()` の単体テストを追加する。
  - [ ] 既存実装と `estimate`, `se`, `statistic` が一致する。
  - [ ] 観測割付と再ランダム化割付で同じ関数が使える。
  - [ ] 不収束、欠測、SE = 0、推定不能を検証する。
- [ ] 各検定関数の単体テストを追加する。
  - [ ] seed 固定で結果が再現する。
  - [ ] `greater`, `less`, `two_sided` を検証する。
  - [ ] `margin = 0` と非劣性マージンを検証する。
- [ ] `rbci()` の単体テストを追加する。
  - [ ] 既知の単調な分布で上下限が正しい。
  - [ ] `use_z`, `shift_adj`, `denom_se` の全対応パターンを検証する。
  - [ ] 二分法の収束／非収束と初期区間エラーを検証する。
- [ ] 現行の公開関数との回帰テストを追加する。
- [ ] `R CMD check` を実行し、警告・エラー・note を確認する。

## 5. ドキュメントと移行

- [ ] 各公開関数に roxygen2 ドキュメントと使用例を追加する。
- [ ] 各推定量について、効果方向、単位、SE、帰無仮説を明記する。
- [ ] `rbci()` が利用可能な推定量と利用不可の score 型検定を明記する。
- [ ] `NAMESPACE` とパッケージ概要を再生成する。
- [ ] 旧 API を残す場合はライフサイクルと非推奨メッセージを定める。
- [ ] `NEWS.md` に API 変更と移行例を記載する。

## 推奨実装順

- [ ] 1. 共通戻り値と命名を確定する。
- [ ] 2. log-HR の推定関数を抽出し、共通処理の基準実装にする。
- [ ] 3. log-HR 検定を新構造へ移し、`rbci()` まで通す。
- [ ] 4. RMST、log-OR、risk difference を順に移行する。
- [ ] 5. log-rank と MaxCombo の推定量・CI 対応方針を確定して移行する。
- [ ] 6. `rerandtest()` をディスパッチ化し、後方互換性を検証する。
- [ ] 7. ドキュメント生成と `R CMD check` を完了する。
