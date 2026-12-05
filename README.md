# BRK-B Forecasting and Volatility Modeling for Financial Risk Management

R code for the senior project *Machine Learning and Time-Series Forecasting of Berkshire Hathaway Stock with Volatility Modeling for Financial Risk Management* (2603497 Senior Project in Insurance, Chulalongkorn University).

โค้ด R ประกอบโครงงาน "การพยากรณ์หุ้น Berkshire Hathaway ด้วยการเรียนรู้ของเครื่องและอนุกรมเวลา ร่วมกับแบบจำลองความผันผวนเพื่อการบริหารความเสี่ยงทางการเงิน" รายการสคริปต์และหน้าที่ของแต่ละไฟล์อยู่ในภาคผนวก ก ของรายงาน (ตารางที่ ก.1)

## Folders

| Folder | Purpose |
|---|---|
| `restart/` | Main analysis (training from 2000; common test window 2019-09-25 to 2026-09-23) |
| `restart_val/` | Validation-period run (2015-01-02 to 2018-12-31), report section 4.8 |
| `restart_s11/` | Sensitivity run with training starting in 2011, report section 4.9 |

`restart/common.R` loads the data and shared helpers used by every script. `restart/30_TUNING_PROTOCOL.md` is the hyperparameter-tuning protocol written before `30_nested_tuning.R` was run.

## Data

Raw data files are **not** included. Yahoo Finance terms do not allow redistribution, so the scripts expect you to download the data yourself. Each `data/` folder must contain:

- `ohlcv_brk_aapl_vix.rds`: a list with `brk` (BRK-B daily OHLCV and adjusted close from Yahoo Finance, 2000-01-03 to 2026-09-30), `aapl` and `vix`
- `extra_series.rds`: a named list of daily series from Yahoo Finance: `TNX IRX FVX DXY GOLD OIL HYG LQD XLF XLK IWM SPY VIX V9D V3M VVIX SKEW`
- `returns7.rds`: created by `restart/04_download_prices.R` (BRK-B, AAPL, AXP, BAC, KO, SPY, TLT)

`restart/14_news_vol.R` also needs `news_data/daily_news_features.csv`, daily headline features built from the FNSPID dataset with the Loughran–McDonald dictionary.

Data downloaded later can differ slightly from the report, because Yahoo Finance revises adjusted prices.

## Running

Run every script from the repository root, for example:

```sh
Rscript restart/02_direction_ladder.R
sh restart_val/run_all.sh
```

R packages: `xts`, `zoo`, `quantmod`, `TTR`, `tseries`, `forecast`, `rugarch`, `xgboost`, `ranger`, `nnet`, `quadprog`, `jsonlite`.

## Authors

Pontakorn Watcharasom and Witsavet Dechcharoen. Advisor: Assoc. Prof. Dr. Thitivadee Chaiyawat.
