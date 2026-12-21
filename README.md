# fortran-sum

方柏崴 414210780 — 目標達成評分制作業

- `sum.f90`：Fortran 程式，計算 1 加到 N（含逐行註解）
- `fortran/`：第一題 `xgaussj.f` + `gaussj.f`（Gauss-Jordan 求 4x4 反矩陣）、第二題 `xrk4.f` + `rk4.f` + `rkdumb.f` + `problems.f`（隆格-庫塔法求解二、三、四階 ODE）
- `fortran/demo_gaussj/`：`main.f90` + `gaussj.f`，列出 Solution x 與 Inverse of A（`gfortran -std=legacy main.f90 gaussj.f -o gauss`）
- `fortran/demo_rk4/`：單一檔 `rk4.f`，列出 x、rk4、exact、error 對照表（`gfortran *.f -o rk4`）
- `index.html`：個人網站（GitHub Pages）：第一題 gaussj 反矩陣、第二題隆格-庫塔法求解二、三、四階常微分方程與驗算
- `grader.html`：任務達成評分系統

## 上傳截圖

把截圖上傳到對應資料夾，網頁會自動顯示（檔名不限，依檔名排序）：

| 資料夾 | 對應題目 |
|---|---|
| `screenshots/q1/` | 一、Fortran 程式 |
| `screenshots/q2/` | 二、隨機驗證 |
| `screenshots/q3/` | 三、Git 版本控制 |
| `screenshots/q4/` | 四、GitHub |
| `screenshots/q5/` | 五、評分系統 |
| `screenshots/total/` | 評分總表 |

## 編譯 fortran/ 內的程式

```
cd fortran
gfortran -std=legacy -fdefault-real-8 xgaussj.f gaussj.f -o xgaussj && ./xgaussj
gfortran -std=legacy -fdefault-real-8 xrk4.f problems.f rk4.f rkdumb.f -o xrk4 && ./xrk4
```
