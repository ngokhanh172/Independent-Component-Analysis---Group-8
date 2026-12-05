# Phân tích Thành phần Độc lập (ICA) — Nhóm 8

Thành viên bao gồm:
- Ngô Quốc Khánh(202516814)
- Nguyễn Quang Khánh (202516818)
- Trần Tuấn Kiên (202516830)
- Hoàng Mạnh Lân (202516834)
- Đặng Trần Nhật Nam (202516858)
- Cao Minh Khuê (202516826)


Cài đặt thuật toán **Phân tích Thành phần Độc lập (Independent Component Analysis - ICA)** bằng Python cho bài toán tách mù 2 nguồn tín hiệu, dựa trên Mục 9.3 của sách *Introduction to Scientific Computing and Data Analysis* (tác giả Mark Holmes).

## Tổng quan
Cho hai tín hiệu nguồn độc lập thống kê chưa biết, được trộn tuyến tính thông qua một ma trận trộn chưa biết $A$:
- $S_1(t) = \sin(\pi t)$
- $S_2(t) = \cos(1.7\pi t)$

Thuật toán khôi phục lại các nguồn gốc từ dữ liệu quan sát đã trộn $X = S A^T$ theo quy trình gồm 4 bước:
1. **Quy tâm (Centering):** Trừ giá trị trung bình theo từng cột để thu được dữ liệu có trung bình bằng 0 ($X^{\ast}$).
2. **Làm trắng (Whitening):** Tính ma trận hiệp phương sai $C = \frac{1}{n}(X^{\ast})^T X^{\ast}$ và áp dụng phân rã giá trị suy biến (SVD) để khử tương quan và chuẩn hóa phương sai về đơn vị ($Y^{\ast} = X^{\ast} Q D^{-1/2}$).
3. **Cực đại hóa Kurtosis:** Tìm góc xoay tối ưu $\theta$ làm cực đại hàm tương phản kurtosis $K(\theta) = |\kappa_1| + |\kappa_2|$ bằng `scipy.optimize.minimize_scalar`.
4. **Khôi phục tín hiệu:** Xây dựng ma trận tách nguồn $W = V(\theta_{\text{opt}}) D^{-1/2} Q^T$ và tính lại các tín hiệu nguồn đã chuẩn hóa $S_{\text{rec}} = X^{\ast} W^T$.

## Thư viện yêu cầu
- Python 3.x
- `numpy`
- `matplotlib`
- `scipy`

## Cách chạy chương trình
**Yêu cầu:** Python 3.x và các thư viện `numpy`, `matplotlib`, `scipy`.

1. Tải mã nguồn về máy:
   ```bash
   git clone [https://github.com/ngokhanh172/Independent-Component-Analysis---Group-8.git](https://github.com/ngokhanh172/Independent-Component-Analysis---Group-8.git)
   cd Independent-Component-Analysis---Group-8
   ```
2. Cài đặt các thư viện cần thiết:
   ```bash
   pip install numpy matplotlib scipy
   ```
3. Chạy chương trình (thay `ten_file_code.py` bằng tên file `.py` của nhóm):
   ```bash
   python ten_file_code.py
   ```

## Kết quả
- Giá trị cực đại của hàm tương phản kurtosis đạt được: $K(\theta_{\text{opt}}) \approx 2.998$ (rất sát với giá trị lý thuyết là $3.0$).
- Sau khi dịch góc $\theta_{\text{opt}}$ đi $-\pi/2$ để xử lý tính bất định về thứ tự và dấu của ICA, cả hai sóng khôi phục (`Recovered 1`, `Recovered 2`) đều khớp sát với hai sóng gốc ($S_1, S_2$) về pha và tần số (biên độ chuẩn hóa về phương sai đơn vị $\approx \sqrt{2}$).

### Ảnh kết quả 2 sóng
![So sánh 2 sóng khôi phục và 2 sóng gốc](Figure_1.png)
