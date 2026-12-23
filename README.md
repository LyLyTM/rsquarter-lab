# rsquarter-lab

Đồ thị Ruzsa–Szemerédi ở ngưỡng một phần tư, theo hướng bài
"Ruzsa-Szemerédi graphs at the quarter threshold" của Juntao Jin,
Zhun Xiao, Xuting Li và Zihan Xiao (arXiv:2612.34390, nộp
21/12/2026). Abstract khẳng định: nếu cạnh của đồ thị đơn trên `N`
đỉnh (`N` là bội của 4) được phân hoạch thành `t` matching cảm sinh,
mỗi matching có đúng `N/4` cạnh, thì

```
t + Var(deg)/24 <= 2 log2(N) + 2,
```

và đồ thị đạt `t = 2 log2(N) + 2` chính xác là thương đối cực của
khối lập phương lẻ `Q_{2u+1}` (nên `N = 4^u`), với phân hoạch duy
nhất sai khác đổi tên các matching. Chỉ đọc abstract nên đây là tái
dựng tường minh ở quy mô kiểm chứng được trọn vẹn:

- Tô màu tường minh cho thương đối cực: cạnh lật toạ độ `i` nhận màu
  `(i, phi_i(x))` với `phi_i(x) = sum_{j != i} x_j mod 2`. Hàm này
  không đổi khi lật toạ độ `i` và khi lấy đối cực, còn cạnh chéo giữa
  hai cạnh cùng màu sẽ phải lật một toạ độ `j != i` nên làm đổi
  `phi_i` — mỗi lớp màu là matching cảm sinh.
- Hai bộ kiểm chứng độc lập (định nghĩa từng cặp cạnh; lân cận đóng
  bitmask), census matching cảm sinh, đếm exact cover, tìm kiếm chính
  xác cho `N` nhỏ, phương sai bậc chính xác bằng `Fraction`, entropy
  tập màu kề, và các xây dựng so sánh (khối lập phương chưa lấy
  thương, hợp rời, bản sao `K4`, greedy tuần tự). Thư viện chuẩn thuần.

## Phát hiện chính (benchmark 8 bảng, test 20 ca)

- **Thương đối cực chạm cận tuyệt đối**: `u = 1..4` cho
  `N = 4/16/64/256`, `t = 6/10/14/18`, đồ thị `(2u+1)`-đều nên
  `Var = 0` và hai vế bằng nhau chính xác; tập màu kề của mọi đỉnh
  đều khác nhau, entropy tập màu đúng `log2(N)`.
- **Lấy thương là bước chịu lực**: khối lập phương `Q_d` chưa lấy
  thương (cùng cách tách matching toạ độ) luôn hụt đúng 2
  (`t = 2d` so cận `2d + 2`). Với `d` lẻ, hai đỉnh đối cực có cùng
  tập màu kề nên entropy chỉ `d - 1`; lấy thương đối cực xoá đúng
  sự trùng lặp đó và biến hụt 2 thành đẳng thức.
- **Tính duy nhất cứng hơn phát biểu**: ở `u = 2` (`N = 16`) và
  `u = 3` (`N = 64`), matching cảm sinh cỡ `N/4` duy nhất trong đồ
  thị cực trị là chính `t` lớp màu (10 và 14), và không tồn tại
  matching cảm sinh cỡ `N/4 + 1`. Đếm exact cover ở `u = 2` cho đúng
  1 phân hoạch. Hoán đổi màu của bất kỳ hai cạnh khác màu nào cũng
  phá phân hoạch: 0/720 hoán đổi giữ được tính hợp lệ.
- **`N` nhỏ hụt xa cận**: census toàn bộ 64 đồ thị có nhãn ở `N = 4`
  không vi phạm, đẳng thức duy nhất là `K4`. Ở `N = 8`, tìm kiếm
  chính xác chứng tỏ `t = 7` không thể (22.037 nút) nên `t` tối đa
  là 6, trong khi cận cho phép tới 8. Ở `N = 12` tìm được `t = 7`
  (`Var = 1/4`, vế trái 7,0104 so cận 9,1699), hơn baseline bản sao
  `K4` (`t = 6`, dùng được cho mọi `N` bội của 4).
- **Hạng tử phương sai rất nhỏ ở gần cực trị**: bỏ 1 lớp màu khỏi
  đồ thị cực trị `u = 3` cho `Var = 1/4`, đóng góp `Var/24 ≈ 0,0104`;
  bỏ cả hai màu của một hướng toạ độ thì đồ thị đều trở lại
  (`Var = 0`). Phương sai chỉ có thể cắn khi độ lệch bậc lớn, mà
  cấu trúc matching cảm sinh không cho phép ở gần ngưỡng.
- **Dạng entropy khớp mọi xây dựng trong lab** (quan sát thực nghiệm,
  không phải định lý): `t + Var/24 <= 2H + 2` với `H` là entropy tập
  màu kề, đẳng thức cho thương đối cực, khối lập phương lẻ, hợp rời
  các đồ thị cực trị và bản sao `K4` — những trường hợp hụt cận gốc
  đều do `H < log2(N)`, tức tập màu kề bị trùng lặp.
- **Cấu trúc cứng ở cực trị**: ở `u = 2` mọi cặp không kề đều có hợp
  tập màu kề đúng 7/10 màu và hiệu đối xứng đúng 4; cặp kề có hiệu
  đối xứng đúng 8. Ở `u = 3` hợp là 9 hoặc 11 trên 14 màu, hiệu đối
  xứng cặp kề đúng 12.
- **Greedy tuần tự sụp nhanh**: xây lớp từng lớp ngẫu nhiên chỉ đạt
  `t = 5–6` cho `N = 8..64` trong khi cận tăng theo `log2(N)` và
  xây dựng cấu trúc đạt `t = 10` ở `N = 16/32/48`, `t = 14` ở
  `N = 64/128`. Ngưỡng một phần tư là hiện tượng cấu trúc, không
  phải thứ tìm kiếm tham lam chạm được.

## Chạy

```
python3 -m unittest discover -s tests
python3 -m benchmarks.bench
```

## English summary

Explicit reconstruction of Ruzsa–Szemerédi graphs at the quarter
threshold (arXiv:2612.34390, abstract only). If the edges of a graph
on `N` vertices split into `t` induced matchings of `N/4` edges each,
then `t + Var(deg)/24 <= 2 log2(N) + 2`, with equality exactly for
antipodal quotients of odd cubes `Q_{2u+1}`. This lab colours the
quotient explicitly (edge flipping coordinate `i` gets colour
`(i, sum_{j != i} x_j mod 2)`), verifies it with two independent
checkers up to `N = 256`, proves by census that the only quarter-size
induced matchings at `u = 2, 3` are the colour classes themselves,
shows exact search gives max `t = 6` at `N = 8` (bound allows 8) and
`t = 7` at `N = 12`, and measures the variance term, colour-set
entropy, rigidity under colour swaps (0/720 valid), and structured
versus greedy constructions. Standard library only.
