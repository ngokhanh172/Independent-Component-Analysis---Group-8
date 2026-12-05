# Phân tích Thành phần Độc lập (ICA) — Nhóm 8

Cài đặt thuật toán **Phân tích Thành phần Độc lập (Independent Component Analysis - ICA)** bằng Python cho bài toán tách mù 2 nguồn tín hiệu, dựa trên Mục 9.3 của sách *Introduction to Scientific Computing and Data Analysis* (tác giả Mark Holmes).

## Tổng quan
Cho hai tín hiệu nguồn độc lập thống kê chưa biết, được trộn tuyến tính thông qua một ma trận trộn chưa biết $A$:
- $S_1(t) = \sin(\pi t)$
- $S_2(t) = \cos(1.7\pi t)$

Thuật toán khôi phục lại các nguồn gốc từ dữ liệu quan sát đã trộn $X = S A^T$ theo quy trình gồm 4 bước:
1. **Quy tâm (Centering):** Trừ giá trị trung bình theo từng cột để thu được dữ liệu có trung bình bằng 0 ($X^*$).
2. **Làm trắng (Whitening):** Tính ma trận hiệp phương sai $C = \frac{1}{n}(X^*)^T X^*$ và áp dụng phân rã giá trị suy biến (SVD) để khử tương quan và chuẩn hóa phương sai về đơn vị ($Y^* = X^* Q D^{-1/2}$).
3. **Cực đại hóa Kurtosis:** Tìm góc xoay tối ưu $\theta$ làm cực đại hàm tương phản kurtosis $K(\theta) = |\kappa_1| + |\kappa_2|$ bằng `scipy.optimize.minimize_scalar`.
4. **Khôi phục tín hiệu:** Xây dựng ma trận tách nguồn $W = V(\theta_{\text{opt}}) D^{-1/2} Q^T$ và tính lại các tín hiệu nguồn đã chuẩn hóa $S_{\text{rec}} = X^* W^T$.

## Thư viện yêu cầu
- Python 3.x
- `numpy`
- `matplotlib`
- `scipy`

Cài đặt các thư viện cần thiết:
```bash
pip install numpy matplotlib scipy
