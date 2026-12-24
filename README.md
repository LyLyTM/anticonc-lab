# anticonc-lab

Anticoncentration của tổng các biến uniform rời rạc: tính chính xác xác suất
điểm lớn nhất, đo độ sắc của hằng số `sqrt(8/pi)`, và kiểm tra điều gì xảy ra
khi nới lỏng từng giả thiết (cỡ tập khác nhau, tập không liên tiếp, hệ số,
phụ thuộc).

Bối cảnh: Maria Axenovich và Raphael Yuster, *A short proof of an
anticoncentration inequality for sums of discrete uniform random variables*
(arXiv:2612.38687, nộp 23/12/2026) chứng minh tổng của `l` biến độc lập, mỗi
biến uniform trên cùng một tập `N >= 2` số nguyên liên tiếp, nhận bất kỳ giá
trị nào với xác suất tối đa `sqrt(8/pi)/(N sqrt(l))`, và hằng số là tối ưu.
Lab này chỉ đọc abstract: **không** tái lập chứng minh của tác giả. Mọi con số
dưới đây tự tính bằng thư viện chuẩn Python (số nguyên/`Fraction` chính xác)
và kiểm chứng bằng test.

## Định nghĩa

Đặt `S = X_1 + ... + X_l`, `X_i` độc lập uniform trên `{0, ..., N-1}` (dời tâm
không đổi xác suất điểm), `p_max = max_s P(S = s)` và tỉ số chuẩn hoá

```
R(N, l) = p_max * N * sqrt(l)   <=   sqrt(8/pi) ≈ 1,5958.
```

Phân phối của `S` tính bằng chập cửa sổ trượt trên số nguyên chính xác, đối
chiếu với công thức bao hàm–loại trừ
`#{S=s} = sum_j (-1)^j C(l,j) C(s-jN+l-1, l-1)`. Bất đẳng thức được chứng nhận
chính xác trên lưới kiểm tra bằng cận trên hữu tỉ của `pi`:
`p_max^2 <= 8/(pi N^2 l)` tương đương `pi <= 8/(p_max^2 N^2 l)`.

## Phát hiện chính

1. **Tính sắc nằm trọn ở đồng xu `N = 2`.** Trên lưới `N = 2..30, l = 1..200`,
   `R` lớn nhất là `1,593776` tại `(2, 200)`, tiến về cận từ dưới với
   `l*(sqrt(8/pi) - R(2,l)) -> sqrt(8/pi)/4 ≈ 0,3989` (đo được 0,3988 tại
   `l = 400`). Với `N >= 3`, giới hạn địa phương
   `R_inf(N) = sqrt(6/pi) * N/sqrt(N^2-1)` đã thấp hơn cận ít nhất `0,1300`
   (tại `N = 3`: 1,4658 so 1,5958) và giảm về `sqrt(6/pi) ≈ 1,3820` khi
   `N -> ∞`. Chứng nhận chính xác bằng cận trên của `pi`: 1140/1140 ô
   `N = 2..20, l = 1..60`.
2. **`l` nhỏ có công thức đóng, `N` lớn là Irwin–Hall.** `R(N,1) = 1` và
   `R(N,2) = sqrt(2)` với mọi `N` (đỉnh tam giác đúng `1/N`). Ở `l` cố định,
   `N -> ∞` cho `sqrt(l)` nhân mật độ cực đại Irwin–Hall: `l=3: sqrt(3)*3/4
   = 1,2990`, `l=4: 2*(2/3) = 1,3333`, `l=5: sqrt(5)*115/192 = 1,3393` —
   khớp `R(100, l)` tới 4 chữ số. Hai đầu mút của bức tranh: đồng xu
   (`N = 2`, hằng số 1,5958) và liên tục (`N = ∞`, hằng số 1,3820).
3. **Dao động chẵn–lẻ do tâm nguyên hay nửa nguyên.** Tâm `l(N-1)/2` nguyên
   khi và chỉ khi `l(N-1)` chẵn. `N` lẻ: tâm luôn nguyên, `R` tăng đơn điệu
   từ `l = 3` (census `N = 3..19` lẻ, `l <= 200`). `N` chẵn: `l` lẻ cho tâm
   nửa nguyên và `R` tụt xuống ở mỗi bước chẵn→lẻ, biên độ giảm dần; nhưng
   từng dãy con cùng chẵn lẻ (lẻ `>= 3`, chẵn `>= 4`) vẫn tăng đơn điệu mọi
   `N = 2..20`. Argmax luôn là 1 điểm (tâm nguyên) hoặc 2 điểm kề tâm.
4. **Tốc độ hội tụ là Edgeworth cộng lệch tâm.** `l*(R_inf - R)` hội tụ về
   hằng số dự đoán bởi độ nhọn dư `gamma2` của uniform
   (`gamma2 = -2` tại `N = 2`, `-3/2` tại `N = 3`, tiến về `-6/5`) và số hạng
   lệch tâm `delta^2/(2 sigma^2)` với `delta ∈ {0, 1/2}`: tại `l = 399/400`
   đo được khớp dự đoán tới `0,003` ở mọi `N ∈ {2,3,4,5,10,50}` — kể cả bước
   nhảy gấp ba của đồng xu giữa `l` lẻ (1,1937) và `l` chẵn (0,3988).
5. **Cỡ tập khác nhau: cận `sqrt(sum N_i^2)` sống, cận phương sai chết.**
   Census toàn bộ 1.715 đa tập `N_i ∈ [2..8]`, `l <= 6`: cận ứng viên
   `p_max <= sqrt(8/pi)/sqrt(sum N_i^2)` không vi phạm lần nào (tỉ số xấu
   nhất 0,9594 tại toàn 2 — đúng trường hợp sắc của bài báo), cận yếu hơn
   theo trung bình `sqrt(8/pi)/(mean(N) sqrt(l))` cũng sống; nhưng cận
   phương sai thuần tuý `sqrt(6/pi)/sqrt(sum(N_i^2-1))` bị phá 4 lần, xấu
   nhất tỉ số 1,0153 tại `(8,8)` — chuẩn hoá theo phương sai đúng tiệm cận
   nhưng sai ở `l` hữu hạn, đúng như `R(N,2) = sqrt(2) > R_inf(N)` với
   `N >= 5` đã báo trước.
6. **Tập không liên tiếp không bao giờ thắng tập liên tiếp.** Census mọi tập
   con cỡ `N` của `[0..M]` chứa 0 (`N=3,M=9,l=4`; `N=4,M=12,l=3,4`;
   `N=5,M=10,l=3,4`): `p_max` lớn nhất luôn bằng đúng giá trị tập liên tiếp,
   và mọi tập đạt cực đại đều là cấp số cộng (bất biến theo phép co giãn).
   Giả thiết "liên tiếp" trong abstract vì thế không phải ràng buộc chịu lực
   cho phía cực đại — nó chỉ cố định thang đo.
7. **Hệ số nguyên làm sụp `p_max`, phụ thuộc phá vỡ cận.** Với hệ số
   `a_i >= 1` không đồng nhất, `p_max * N * sqrt(l)` tụt từ 1,43 (toàn 1,
   `N=3, l=8`) xuống tối đa 0,4591 trên 200 mẫu hệ số ngẫu nhiên 1..9, và
   0,0221 với hệ số lũy thừa 2 (`N=2`: tổng đều trên `0..255`, `p_max =
   1/256`). Ngược lại độc lập là chịu lực: hỗn hợp sốc chung (xác suất `q`
   mọi biến bằng nhau) với `q = 1/10`, `N = 5`, `l = 50` đã cho `R = 1,9724
   > 1,5958`, và `R` tăng như `sqrt(l)` khi `l` lớn.
8. **Cận Fourier là đẳng thức khi `l` chẵn và tâm nguyên.** Cận
   `(1/2pi) ∫ |phi|^l` với `phi(t) = sin(Nt/2)/(N sin(t/2))` bằng đúng
   `p_max` trong trường hợp đó (`phi^l >= 0`, pha tại tâm bằng 1); `l` lẻ
   vượt `p_max` tối đa 13,2% (`N=2, l=3`) và tỉ lệ vượt giảm nhanh theo `N`.
   Entropy thỏa `exp(H) * p_max -> sqrt(e) ≈ 1,6487` như phân phối chuẩn
   (đo 1,6446 tại `N=2, l=100`), TV tới chuẩn rời rạc hoá giảm dưới 0,004 ở
   `l = 20`.

## Chạy

```bash
python3 -m unittest discover -s tests   # 21 test
python3 -m benchmarks.bench             # 10 bảng, ~9 giây
```

## English summary

Exact computation of the largest point probability of a sum of `l` iid
discrete uniforms on `N` consecutive integers, normalised as
`R(N,l) = p_max * N * sqrt(l)` against the Axenovich–Yuster bound
`sqrt(8/pi)` (arXiv:2612.38687, abstract only; their proof is not
reproduced). Findings: sharpness lives entirely at the coin `N = 2`
(`R(2,200) = 1.593776`, gap `~ sqrt(8/pi)/(4l)`), while `N >= 3` converges
to the local-limit constant `sqrt(6/pi) * N/sqrt(N^2-1) <= 1.4658`;
parity oscillation is governed by whether the centre `l(N-1)/2` is an
integer, with monotone subsequences in each parity class; convergence
rate matches an Edgeworth-plus-centre-offset prediction. Relaxations:
with unequal set sizes the candidate bound `sqrt(8/pi)/sqrt(sum N_i^2)`
survives a 1,715-multiset census while the pure variance normalisation
fails (worst ratio 1.0153 at `(8,8)`); over arbitrary `N`-subsets the
consecutive set (and its arithmetic-progression rescalings) maximises
`p_max` in every census; integer weights collapse `p_max`, but a common
shock breaks the bound, so independence is load-bearing. Standard library
only; 21 tests, 10 benchmark tables.
