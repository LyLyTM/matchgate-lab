# matchgate-lab

Mô phỏng chính xác quy mô nhỏ của mạch Clifford matchgate pha tạp
(doped Clifford matchgate circuits), dựa trên abstract của
arXiv:2612.28837 (Tirrito, Lami, Paviglianiti, Turkeshi, nộp 17/12/2026):
không doping, tiến hóa rút gọn thành mô hình khuếch tán cặp Majorana
(arc); doping SWAP tốc độ `q` phá tính Gauss nhưng giữ cấu trúc Clifford,
tạo thứ bậc thang thời gian ở doping thấp — phi Gauss extensive trước
`t_NG ~ q^-1`, entropy tham gia cân bằng muộn hơn cỡ `q^-1 ln N`,
entanglement bão hòa luật thể tích ở `t_sat ~ N/sqrt(q)`.

Lab này chỉ đọc abstract (link toàn văn trên trang abs bị lệch hướng) nên
mô hình dưới đây là **tái dựng tường minh**, không tuyên bố tái lập thí
nghiệm/chứng minh của tác giả. Toàn bộ tính toán dùng thư viện chuẩn
Python; phân phối trạng thái tiến hóa chính xác bằng `Fraction` ở quy mô
nhỏ và bằng float cho chạy dài.

## Mô hình tái dựng

- `N` site Majorana trên vòng, gom thành `N/2` qubit `(2i, 2i+1)`.
  Trạng thái Gauss stabilizer được biểu diễn bằng một ghép cặp hoàn hảo
  (arc pairing) của các site, cộng tập qubit đã bị doping.
- Mỗi bước: với xác suất `1-q`, một nước đi tự do (Gauss) chọn bond kề
  `(i, i+1)` đều và hoán đổi đối tác arc của hai đầu mút với xác suất
  1/2 (đầu mút arc khuếch tán); với xác suất `q`, một doping SWAP chọn
  cặp qubit kề đều, hoán vị đầu mút arc bằng cách đổi hai qubit và đánh
  dấu cả hai qubit là đã doping.
- Proxy theo dõi: tỉ lệ qubit đã doping (phi Gauss), xác suất mọi qubit
  đã doping (cân bằng kiểu coupon-collector cho entropy tham gia), số arc
  cắt lát cắt nửa hệ (entanglement), số arc cắt lát cắt mà cả hai đầu đã
  doping (entanglement của phần đã doping), entropy ensemble của phân
  phối ghép cặp, và proxy độ tinh khiết `E[2^-crossing]`.

## Phát hiện chính

1. **Thống kê dừng chính xác của ghép cặp đều.** Số arc cắt lát cắt nửa
   hệ có kỳ vọng `(N/2)^2/(N-1)` (N=8: `16/7`, phân phối
   `0:3/35, 2:24/35, 4:8/35` — chẵn lẻ của số arc cắt bị khóa theo
   `N/2 mod 2`), số cặp arc giao nhau kỳ vọng `C(N/2,2)/3`, độ dài arc
   trên vòng **đều** trên mọi khoảng cách `d < N/2` (xác suất `2/(N-1)`)
   và bằng một nửa ở đường kính `d = N/2`. Số ghép cặp không giao nhau
   là số Catalan (2, 5, 14, 42, 132 cho N=4..12), độ tinh khiết dừng
   `E[2^-crossing]` là `19/70` ở N=8.
2. **Phi Gauss có dạng đóng chính xác.** Mỗi qubit được phủ bởi 2 trong
   `N/2` cặp doping nên bị đánh dấu với xác suất `4q/N` mỗi bước, độc lập
   với ghép cặp: `E[ng] = 1 - (1 - 4q/N)^t`. Kiểm chứng khớp tuyệt đối
   DP `Fraction` từng bước (N=6, q=1/20, t≤40). Thời gian đạt ng=1/2 ở
   N=8 thỏa `t_NG * q ≈ 1,39` không đổi trên q=0,01..0,2 — đúng thang
   `q^-1` của abstract.
3. **Cân bằng coupon-collector chậm hơn theo hệ số ~ln N.** Xác suất mọi
   qubit đã doping có dạng đóng bao hàm–loại trừ chính xác (khớp DP
   `Fraction` tuyệt đối). Tỉ lệ `t_all/t_NG` ở q=0,05 là 2,00 / 2,21 /
   2,57 cho N=6/8/10, bám theo `ln N` (1,79 / 2,08 / 2,30) nhưng lớn hơn
   một chút ở quy mô nhỏ này — cơ chế tổ hợp cụ thể của thang
   `q^-1 ln N` cho entropy tham gia.
4. **Thứ bậc thang thời gian chỉ hiện ở tài nguyên đã doping.**
   Entanglement thô bão hòa bằng khuếch tán arc ở t≈20 (N=8, đạt 90%
   giá trị dừng) gần như không phụ thuộc q ở doping thấp, và entropy
   ensemble của phân phối ghép cặp đạt 90% cực đại ở t≈13 — cả hai đều
   *trước* phi Gauss khi q nhỏ. Nhưng entanglement của phần đã doping
   đạt 90% giá trị dừng muộn nhất: N=8, q=0,05 cho thứ tự
   `t_NG=28 < t_all=62 < t_doped-ent,90%=116`, và mọi thang đã-doping
   đều tỉ lệ `1/q` ở quy mô này (giới hạn bởi tốc độ đánh dấu), chưa
   thấy thang `N/sqrt(q)` — thang đó cần chế độ mà khuếch tán arc, chứ
   không phải đánh dấu, là nút cổ chai.
5. **Entanglement đã doping bám `ng^2`.** Tỉ lệ arc cắt lát cắt đã doping
   so với giá trị dừng xấp xỉ bình phương tỉ lệ doping (N=8, q=0,05:
   t=28 cho 0,298 so ng²=0,258; t=100 cho 0,855 so 0,847) — cần cả hai
   đầu mút của arc đều đã doping, và tương quan đánh dấu chỉ gây lệch
   nhỏ. Đây là lý do thang bão hòa entanglement dài hơn thang phi Gauss
   dù cùng bị giới hạn bởi đánh dấu.

## Chạy

```bash
python3 -m unittest discover -s tests -v   # 21 test, ~3 giây
python3 benchmarks/benchmark.py            # 9 bảng, ~34 giây
```

## Giới hạn

Chỉ abstract được đọc; định nghĩa nước đi tự do/doping và các proxy là
tái dựng của lab. N≤10 cho động lực học đầy đủ (N=12 chỉ thống kê dừng),
thời gian đo bằng bước đơn lẻ chứ không phải lớp cổng song song, và
không có biên độ trạng thái thật — entropy tham gia/phi Gauss ở đây là
proxy tổ hợp, không phải hàm phi tuyến của trạng thái lượng tử.

---

## English summary

Exact small-system arc model of doped Clifford matchgate circuits
(arXiv:2612.28837, abstract only; the model is an explicit
reconstruction). A Gaussian stabilizer state is a perfect matching of N
Majorana sites plus a doped-qubit set; free moves diffuse arc endpoints,
doping SWAPs permute endpoints and mark qubits. Exact stationary
statistics (mean crossing arcs `(N/2)^2/(N-1)`, uniform arc lengths
except the diameter, Catalan noncrossing counts), a closed form
`E[ng] = 1-(1-4q/N)^t` for non-Gaussianity and an inclusion-exclusion
coupon-collector law for full doping — both verified against exact
Fraction DP. At low doping the timescale hierarchy
`t_NG < t_all-doped < t_doped-entanglement,90%` holds with all doped
scales ∝ 1/q and `t_all/t_NG` tracking ln N, while raw entanglement and
ensemble entropy saturate earlier by arc diffusion alone; doped
entanglement tracks `ng^2`. Standard library only; 21 tests.
