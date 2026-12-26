# essedge-lab — cạnh thiết yếu và APSP nhạy theo m\*/m0

Mô hình exact quy mô nhỏ cho các đại lượng trong bài *Essential-edge-sensitive
algorithms for all-pairs shortest paths in the path-comparison model*
(Domenico Cantone, Stefano Savino, arXiv:2612.38045, nộp 22/12/2026).
**Chỉ đọc abstract** — lab này không tái lập thuật toán Pruned
Report-and-Run, không kiểm chứng cận `O(n^2 + n·m* + m·log(m+1))` của tác
giả; nó hình thức hoá `m`, `m*` (cạnh tự nó là một đường ngắn nhất giữa hai
đầu mút, kể cả hoà), `m0` (cạnh là đường ngắn nhất *duy nhất*), chu trình
trọng số 0, co SCC chi phí 0, tái trọng số từ điển max-hop, chứng chỉ
subgraph và chứng nhận theo lô, rồi đo chúng bằng census toàn bộ đồ thị nhỏ
+ họ cấu trúc, số học `Fraction`, thư viện chuẩn thuần.

Định nghĩa vận hành (abstract không chốt chi tiết): cạnh `(u,v,w)` thiết yếu
iff `w = dist(u,v)`; thiết yếu nghiêm ngặt (đếm vào `m0`) iff bỏ cạnh làm
`dist(u,v)` tăng nghiêm ngặt. Đường chính tắc = dãy đỉnh nhỏ nhất theo thứ
tự từ điển trong các đường ngắn nhất đơn.

## Phát hiện chính (exact, kiểm chứng bằng oracle/test)

- **Trọng số bị chặn bởi 2× trọng số tối thiểu thì mọi cạnh đều thiết yếu.**
  Census n=4, trọng số {1,2}: `E[m*] = E[m] = 8` ở cả 531.441 đồ thị (đường
  thay thế ≥ 2 hop ≥ 2 ≥ w), nhưng `E[m0] = 7,1605` — khoảng hở m\*−m0 hoàn
  toàn do hoà `2 = 1+1`. Thêm trọng số 0 phá vỡ: census n=4 {0,1} cho
  `E[m*] = 7,0288`, `E[m0] = 4,6091`, chu trình 0 ở 300.529/531.441 đồ thị,
  `m0 = 0` (m > 0) ở 1.069 đồ thị, max(m\*−m0) = 12 = m.
- **m0 = 0 không có nghĩa bài toán dễ.** Đồ thị đầy đủ w=0: m\* = m = n(n−1),
  m0 = 0 (n ≥ 3), nhưng số đường ngắn nhất đơn 0→n−1 là 2, 5, 16, 65, 326
  (n = 3..7) — tăng siêu đa thức trong khi m0 đứng yên ở 0, đúng tinh thần
  khẳng định "cận chỉ theo m0 không thể đúng" trong abstract. Chu trình 0 +
  dây cung 0 cũng m0 = 0, m\* = m ở mọi n.
- **Hoà tách m\* khỏi m0 mà không cần chu trình 0.** Họ lớp L×W + cạnh tắt
  hoà: m\* = m, m0 = m − W² (cạnh tắt không bao giờ duy nhất); lưới DAG thì
  m0 = m\* = m dù số đường ngắn nhất là hệ số nhị thức (4×4: 20 đường) —
  nhiều đường không đồng nghĩa cạnh không duy nhất.
- **Tái trọng số từ điển là đẳng thức tập hợp, không chỉ cận.** Census n=3:
  cạnh strict theo max-hop **bằng đúng** tập m0 ở 3.321/3.321 đồ thị không
  chu trình 0, và strict theo min-hop bằng đúng tập m\* ở 4.096/4.096. Lý
  do: đường thay thế cho một cạnh luôn có ≥ 2 hop > 1 hop của chính cạnh,
  nên max-hop luôn ưu tiên đường thay thế khi hoà. Đây là cơ chế đứng sau
  việc thay m\* bằng m0 trong abstract, nhìn từ phía census.
- **Chứng chỉ subgraph nhỏ nhất nằm sát m0.** Census n=3 {0,1,2}:
  E[chứng chỉ nhỏ nhất] = 3,6277 so E[m0] = 3,5625 và E[m\*] = 4,1250;
  chứng chỉ = m0 ở 3.855/4.096 (mọi cạnh m0 bắt buộc có mặt), nhỏ hơn m\*
  ở 1.692/4.096. Greedy bỏ cạnh gần tối ưu: tệ hơn ở chỉ 7/4.096.
- **Giới hạn lan truyền vào cạnh thiết yếu không đổi khoảng cách** (census
  n=3, mọi nguồn: khoảng cách Dijkstra chỉ-qua-m\* = Floyd–Warshall), tiết
  kiệm relaxation trung bình 12,5156 → 11,4551 mỗi đồ thị; ở họ mà m\* = m
  (đầy đủ w=0, lớp, lưới, chu trình 0) tiết kiệm đúng 0 — cận n²+n·m\* chỉ
  thắng n³ khi đồ thị thiết yếu thưa thật (lưới 7×7: 6.517 so 117.649).
- **Co SCC chi phí 0 giữ nguyên khoảng cách thương** nhưng E[m0 thương] =
  3,2051 < E[m0] = 3,5625 (cạnh trong SCC bị loại), E[n thương] = 2,7732.
- **Nhạy cảm cục bộ bị chặn:** đổi trọng số một cạnh ±1 (30.720 nhiễu,
  census n=3) chỉ đổi m\* tối đa ±2 và m0 tối đa ±2; Δ = 0 ở 74,5% (m\*)
  và 69,5% (m0) số nhiễu.
- **Proxy chứng nhận theo lô** (tự định nghĩa, ghi rõ là proxy): số vòng =
  số mức trọng số phân biệt, census n=3 {0,1,2,3} đạt 4 vòng ở 3.360/15.625
  — tuyến tính theo số mức, cùng tinh thần "batch có thể cần số vòng tuyến
  tính" trong abstract. Chi phí sắp xếp m·log₂m nhỏ hơn n²+n·m\* ở cả 4 họ
  đo, nên tránh sắp xếp chỉ đáng khi m\* rất nhỏ.
- **Trọng số âm:** thế Johnson giữ nguyên tập m\*/m0 exact (test census);
  census n=3 {−1,0,1,2}: 9.820 đồ thị hợp lệ, 5.805 có chu trình âm,
  E[khoảng thế] = 0,6379.

## Chạy

```bash
python3 -m unittest discover -s tests     # 27 test, ~7 giây
python3 -m benchmarks.run_benchmarks      # 10 bảng, ~91 giây (census n=4)
```

## Cấu trúc

- `essedge/core.py` — Floyd–Warshall `Fraction`, m\*/m0, chu trình 0, SCC
  chi phí 0 + đồ thị thương, khoảng cách từ điển max/min-hop, đường chính
  tắc, đếm đường ngắn nhất đơn bằng DP tập con, proxy lan truyền Dijkstra,
  chứng chỉ subgraph (tối ưu vét cạn + greedy), proxy chứng nhận theo lô,
  thế Johnson, census, họ cấu trúc, đường nhanh nguyên cho census.
- `tests/test_core.py` — 27 test đối chiếu oracle/census.
- `benchmarks/run_benchmarks.py` — 10 bảng số liệu exact.

## English summary

Exact small-scale models of essential edges for all-pairs shortest paths
(m, m*, m0, zero-weight cycles, zero-cost SCC contraction, lexicographic
max-hop reweighting, subgraph certificates), inspired by Cantone & Savino
(arXiv:2612.38045, abstract only — their algorithm and bounds are not
reproduced). Full censuses show: weights within a factor 2 force m* = m
with the m*−m0 gap purely from ties; m0 = 0 coexists with super-polynomial
numbers of shortest paths; max-hop-strict edges equal the m0 set exactly
and min-hop-strict edges equal the m* set; minimum APSP certificates sit
just above m0; restricting propagation to essential edges preserves
distances but saves nothing when m* = m.

## Giấy phép

MIT — xem `LICENSE`.
