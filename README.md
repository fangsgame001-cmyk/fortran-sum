# fortran-sum

方柏崴 414210780 — 目標達成評分制作業

- `sum.f90`：Fortran 程式，計算 1 加到 N（含逐行註解）
- `fortran/`：第一題 `xgaussj.f`（呼叫 NR 的 gaussj）、第二題 `xrk4.f` + `problems.f`（呼叫 NR 的 rk4、rkdumb），`gaussj.f90` 是我另寫的追蹤版；`gaussj.f`、`rk4.f`、`rkdumb.f` 為老師提供的 Numerical Recipes 檔案，未放入本儲存庫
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

先把老師的 `gaussj.f`、`rk4.f`、`rkdumb.f` 放到同一資料夾：

```
gfortran -std=legacy -fdefault-real-8 xgaussj.f gaussj.f -o xgaussj
gfortran -std=legacy -fdefault-real-8 xrk4.f problems.f rk4.f rkdumb.f -o xrk4
```
（拿掉 `-fdefault-real-8` 就是老師程式原本的單精度 REAL）
