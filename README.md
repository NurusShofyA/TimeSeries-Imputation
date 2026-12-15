# TimeSeries-Imputation
Kode untuk mengevaluasi dan membandingkan kinerja lima metode imputasi pada data deret waktu sintetis, yaitu Linear Interpolation, Kalman Smoothing, Random Forest, XGBoost, dan SAITS (Self-Attention-based Imputation for Time Series)

## 1. Jalankan Code untuk Generate Data Terlebih Dahulu (01_generate_data.R)
Data dibangkitkan dengan 3 komponen variasi

**1. Pola Data**
- Statsioner (dari AR(1))
- Non Statsioner (Cumulative sum dari AR(1))
- Seasonal (Fungsi Sin + AR(1))
- Trend (Efek drift + AR(1))

**2. Proporsi Missing Values**

Digunakan 2 proporsi missing values (10% dan 30%)

**3. Panjang Data Time Series**

Digunakan 3 jenis panjang data (short, medium, long)

## 2. Jalankan Code untuk Imputasi dengan LI, Kalman, RF (02_impute_kalman_rf.R)
## 3. Jalankan Code untuk Imputasi dengan XGBoost (02b_impute_xgb.R)
## 4. Jalankan Code untuk Imputasi SAITS (03_saits.ipynb)
## 5. Jalankan Analisis Lanjutan (04_analisis.R)
Analisis lanjutan meliputi visualisasi metrik evaluasi
Uji Friedman untuk mendapatkan model optimal di masing-masing skenario data
Uji ANOVA dengan respon berupa log(RMSE) dan Faktor berupa metode, skenario data, maupun kombinasinya
