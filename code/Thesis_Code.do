* ==============================================================
* Exploring the Second Dimension of Inequality:
* A GARCH Analysis of U.S. Income Shares, 1913-2024
* Abdelhamid El Hamrani - Master's thesis, UM6P-FGSES
*
* Set the folder that holds the 15 Excel files (one per quantile
* group, downloaded from the World Inequality Database) below.
* ==============================================================
global datadir "data"

/////////////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////////////
**                    P0-P5 (Bottom 5%) — REVISED
/////////////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////////////

* ==============================================================
* PART 1: INITIALIZATION, VISUAL INSPECTION & STATIONARITY DIAGNOSIS
* ==============================================================

clear all
import excel "${datadir}/Bottom 5%.xlsx", firstrow clear
describe
rename sptinc_992_j_~l IS_B5
rename Year year
tsset year

* --------------------------------------------------------------
* 1A. VISUAL INSPECTION — LEVELS
*    (Look for: drift, breaks, regime-like behavior, bounds)
* --------------------------------------------------------------
gen lev_IS_B5 = IS_B5
summarize lev_IS_B5, detail
tsline lev_IS_B5, title("Bottom 5% Income Share — Levels") ///
    yline(0) name(plot_lev_B5, replace)

* --------------------------------------------------------------
* 1B. VISUAL INSPECTION — FIRST DIFFERENCES
*    (Compare visually: does differencing look like it 
*     produces something stationary, or does it look 
*     over-differenced / artificially noisy?)
* --------------------------------------------------------------
gen D_lev_IS_B5 = d.lev_IS_B5
tsline D_lev_IS_B5, title("Bottom 5% — First Differences") ///
    yline(0) name(plot_diff_B5, replace)

* --------------------------------------------------------------
* 1C. UNIT ROOT TESTS ON LEVELS — FULL BATTERY
*    We run three complementary tests:
*    (i)   DF-GLS (higher power, Enders Ch.4 recommendation)
*    (ii)  ADF with constant + trend
*    (iii) ADF with constant only
*    (iv)  Zivot-Andrews (break-aware)
*
*    For ADF: we start at maxlag 12, but we also check 
*    sensitivity to lag choice (the fragility diagnostic 
*    from your Enders notes, Section 23.3)
* --------------------------------------------------------------

* (i) DF-GLS — the higher-power test (your Enders Section 25.6)
dfgls lev_IS_B5, maxlag(12)

* (ii) ADF with constant + trend — multiple lag specifications
*      to check fragility
dfuller lev_IS_B5, trend lags(10) reg
dfuller lev_IS_B5, trend lags(4) reg
dfuller lev_IS_B5, trend lags(1) reg

* (iii) ADF with constant only (no trend) — same lag sensitivity
dfuller lev_IS_B5, lags(10) reg
dfuller lev_IS_B5, lags(4) reg
dfuller lev_IS_B5, lags(1) reg

* (iv) Zivot-Andrews — endogenous structural break
zandrews lev_IS_B5, break(both) maxlags(12) lagmethod(TTest)

* --------------------------------------------------------------
* 1D. UNIT ROOT TESTS ON FIRST DIFFERENCES
*    (Confirm that if we difference, the result is I(0))
*    If we can't reject I(1) in levels but reject in 
*    differences, that's consistent with I(1).
*    If we can't reject even in differences, we have 
*    a deeper problem.
* --------------------------------------------------------------
dfuller D_lev_IS_B5, lags(4) reg
dfuller D_lev_IS_B5, lags(1) reg
dfgls D_lev_IS_B5, maxlag(12)

* --------------------------------------------------------------
* 1E. PRELIMINARY CORRELOGRAMS — BOTH LEVELS AND DIFFERENCES
*    (These are not for model selection yet — they help us 
*     understand the memory structure before we decide 
*     how to stationarize)
* --------------------------------------------------------------
corrgram lev_IS_B5, lags(12)
corrgram D_lev_IS_B5, lags(12)




* ==============================================================
* PART 2: MEAN EQUATION ON FIRST DIFFERENCES
* ==============================================================

* --------------------------------------------------------------
* 2A. CANDIDATE MEAN EQUATIONS
*     The differenced correlogram suggests MA(1) as primary
*     candidate. We also estimate MA(1) competitors for 
*     comparison using same-sample AIC/BIC.
* --------------------------------------------------------------

* Ensure all models use the same sample window
quietly arima D_lev_IS_B5, arima(0,0,0)
estimates store wn

quietly arima D_lev_IS_B5, arima(0,0,1)
estimates store ma1

quietly arima D_lev_IS_B5, arima(1,0,0)
estimates store ar1

quietly arima D_lev_IS_B5, arima(1,0,1)
estimates store arma11

estimates table wn ma1 ar1 arma11, stats(N ll aic bic) b(%9.6f) star

* --------------------------------------------------------------
* 2B. LOCK THE BEST MEAN EQUATION & EXTRACT RESIDUALS
*     (We expect MA(1) to win — confirm with the table above)
* --------------------------------------------------------------
quietly arima D_lev_IS_B5, arima(0,0,1)
cap drop res_B5
predict res_B5, residuals

* --------------------------------------------------------------
* 2C. RESIDUAL WHITE NOISE CHECK (Enders Gate 3)
*     (i)  Ljung-Box Q test
*     (ii) Full correlogram of residuals
*     (iii) Summary stats of residuals (skewness, kurtosis)
* --------------------------------------------------------------
wntestq res_B5, lags(6)
wntestq res_B5, lags(12)
wntestq res_B5, lags(20)
corrgram res_B5, lags(20)
summarize res_B5, detail

* --------------------------------------------------------------
* 2D. SPLIT-SAMPLE DIAGNOSTIC FOR THE LAG-10 SPIKE
*     (Enders Section 16.4 protocol: check if the spike 
*      is stable across subperiods or break-driven)
*     We split at 1970 (your variance break candidate)
* --------------------------------------------------------------
corrgram res_B5 if year <= 1970, lags(12)
corrgram res_B5 if year > 1970, lags(12)

* --------------------------------------------------------------
* 2E. FORMAL ARCH-LM TEST ON RESIDUALS
*     (The proper Engle test, not the informal OLS you ran before)
*     Run at multiple lag orders to check robustness
* --------------------------------------------------------------


* 2. Generate squared residuals (Variance proxy)
gen res_B5_sq = res_B5^2

* 3. The Formal ARCH-LM Test (e.g., testing 4 lags)
quietly regress res_B5_sq L1.res_B5_sq L2.res_B5_sq L3.res_B5_sq L4.res_B5_sq
test L1.res_B5_sq L2.res_B5_sq L3.res_B5_sq L4.res_B5_sq

* ==============================================================
* PART 3: VARIANCE BREAK DETECTION & VOLATILITY MODELING
* ==============================================================

* --------------------------------------------------------------
* 3A. VARIANCE PROXY AND SUP-WALD STRUCTURAL BREAK TEST
*     (Identify the break date endogenously)
* --------------------------------------------------------------
tsline res_B5_sq, title("Variance Proxy (Squared Residuals): Bottom 5%") ///
    yline(0) name(plot_var_B5, replace)

quietly regress res_B5_sq
estat sbsingle

* --------------------------------------------------------------
* 3B. GENERATE BREAK DUMMY
*     (Use the Sup-Wald date — we expect ~1970 based on 
*      the visual and split-sample evidence)
*     D_break = 1 for pre-break (high volatility era)
* --------------------------------------------------------------
* We'll confirm the exact date from 3A output, but provisionally:
gen D_1970_B5 = (year <= 1970)

* --------------------------------------------------------------
* 3C. PURE VOLATILITY MODELS (NO BREAK)
*     Baseline models to see what happens without accounting
*     for the regime shift
* --------------------------------------------------------------

* ARCH(1) — Gaussian
arch D_lev_IS_B5, arima(0,0,1) arch(1)

* GARCH(1,1) — Gaussian
arch D_lev_IS_B5, arima(0,0,1) arch(1) garch(1)

* --------------------------------------------------------------
* 3D. BREAK-ADJUSTED MODELS (WITH REGIME DUMMY)
*     These allow the variance intercept to shift at the 
*     break date
* --------------------------------------------------------------

* ARCH(1)-X — Gaussian
arch D_lev_IS_B5, arima(0,0,1) arch(1) het(D_1970_B5)

* GARCH(1,1)-X — Gaussian
arch D_lev_IS_B5, arima(0,0,1) arch(1) garch(1) het(D_1970_B5)

* --------------------------------------------------------------
* 3E. STUDENT-t ALTERNATIVES
*     (Motivated by kurtosis = 7.28 in residuals)
*     Re-estimate the break-adjusted models with t-distribution
* --------------------------------------------------------------

* ARCH(1)-X — Student-t
arch D_lev_IS_B5, arima(0,0,1) arch(1) het(D_1970_B5) distribution(t)

* GARCH(1,1)-X — Student-t
arch D_lev_IS_B5, arima(0,0,1) arch(1) garch(1) het(D_1970_B5) distribution(t)

* --------------------------------------------------------------
* 3F. MODEL COMPARISON SUMMARY
*     Collect log-likelihoods for all 6 models
* --------------------------------------------------------------
quietly arch D_lev_IS_B5, arima(0,0,1) arch(1)
estimates store arch1

quietly arch D_lev_IS_B5, arima(0,0,1) arch(1) garch(1)
estimates store garch11

quietly arch D_lev_IS_B5, arima(0,0,1) arch(1) het(D_1970_B5)
estimates store archX

quietly arch D_lev_IS_B5, arima(0,0,1) arch(1) garch(1) het(D_1970_B5)
estimates store garchX

quietly arch D_lev_IS_B5, arima(0,0,1) arch(1) het(D_1970_B5) distribution(t)
estimates store archX_t

quietly arch D_lev_IS_B5, arima(0,0,1) arch(1) garch(1) het(D_1970_B5) distribution(t)
estimates store garchX_t

estimates table arch1 garch11 archX garchX archX_t garchX_t, ///
    stats(N ll aic bic) b(%9.6f) star

	

	
	
/////////////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////////////
**                    P0-P10 (Bottom 10%) — REVISED
/////////////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////////////

* ==============================================================
* PHASE 1: INITIALIZATION, VISUAL INSPECTION & STATIONARITY
* ==============================================================
clear all
import excel "${datadir}/P0-P10.xlsx", firstrow clear
describe
rename sptinc_992_j_~l IS_B10
rename Year year
tsset year

* 1A. Summary stats & levels plot
gen lev_IS_B10 = IS_B10
summarize lev_IS_B10, detail
tsline lev_IS_B10, title("Bottom 10% Income Share — Levels") ///
    yline(0) name(plot_lev_B10, replace)

* 1B. First differences plot
gen D_lev_IS_B10 = d.lev_IS_B10
tsline D_lev_IS_B10, title("Bottom 10% — First Differences") ///
    yline(0) name(plot_diff_B10, replace)

* 1C. Unit root tests on LEVELS — full battery with lag sensitivity
dfgls lev_IS_B10, maxlag(12)
dfuller lev_IS_B10, trend lags(10) reg
dfuller lev_IS_B10, trend lags(4) reg
dfuller lev_IS_B10, trend lags(1) reg
dfuller lev_IS_B10, lags(10) reg
dfuller lev_IS_B10, lags(4) reg
dfuller lev_IS_B10, lags(1) reg
zandrews lev_IS_B10, break(both) maxlags(12) lagmethod(TTest)

* 1D. Unit root tests on FIRST DIFFERENCES
dfuller D_lev_IS_B10, lags(4) reg
dfuller D_lev_IS_B10, lags(1) reg
dfgls D_lev_IS_B10, maxlag(12)

* 1E. Correlograms — levels and differences
corrgram lev_IS_B10, lags(12)
corrgram D_lev_IS_B10, lags(12)

* ==============================================================
* PHASE 2: MEAN EQUATION SELECTION & FULL DIAGNOSTICS
* ==============================================================

* 2A. Model comparison (same sample)
quietly arima D_lev_IS_B10, arima(0,0,0)
estimates store wn
quietly arima D_lev_IS_B10, arima(0,0,1)
estimates store ma1
quietly arima D_lev_IS_B10, arima(1,0,0)
estimates store ar1
quietly arima D_lev_IS_B10, arima(1,0,1)
estimates store arma11
estimates table wn ma1 ar1 arma11, stats(N ll aic bic) b(%9.6f) star

* 2B. Lock MA(1) and extract residuals (adjust if table says otherwise)
quietly arima D_lev_IS_B10, arima(0,0,1)
cap drop res_B10
predict res_B10, residuals

* 2C. White noise checks
wntestq res_B10, lags(6)
wntestq res_B10, lags(12)
wntestq res_B10, lags(20)
corrgram res_B10, lags(20)
summarize res_B10, detail

* 2D. Split-sample correlogram (split at candidate break — try 1970 first)
corrgram res_B10 if year <= 1970, lags(12)
corrgram res_B10 if year > 1970, lags(12)

* 2E. ARCH-LM test (manual Engle procedure)
gen res_B10_sq = res_B10^2
regress res_B10_sq L.res_B10_sq
scalar archlm1 = e(N) * e(r2)
display "ARCH-LM(1) = " archlm1 " | p-value = " chi2tail(1, archlm1)
regress res_B10_sq L(1/4).res_B10_sq
scalar archlm4 = e(N) * e(r2)
display "ARCH-LM(4) = " archlm4 " | p-value = " chi2tail(4, archlm4)

* ==============================================================
* PHASE 3: VARIANCE BREAK & VOLATILITY MODELS
* ==============================================================

* 3A. Sup-Wald break test
tsline res_B10_sq, title("Variance Proxy: Bottom 10%") name(plot_var_B10, replace)
quietly regress res_B10_sq
estat sbsingle

* 3B. Break dummy (adjust year after seeing Sup-Wald output)
gen D_1970_B10 = (year <= 1970)

* 3C. Pure models
arch D_lev_IS_B10, arima(0,0,1) arch(1)
arch D_lev_IS_B10, arima(0,0,1) arch(1) garch(1)

* 3D. Break-adjusted models
arch D_lev_IS_B10, arima(0,0,1) arch(1) het(D_1970_B10)
arch D_lev_IS_B10, arima(0,0,1) arch(1) garch(1) het(D_1970_B10)

* 3E. Student-t alternatives
arch D_lev_IS_B10, arima(0,0,1) arch(1) het(D_1970_B10) distribution(t)
arch D_lev_IS_B10, arima(0,0,1) arch(1) garch(1) het(D_1970_B10) distribution(t)

* 3F. Model comparison table
quietly arch D_lev_IS_B10, arima(0,0,1) arch(1)
estimates store arch1
quietly arch D_lev_IS_B10, arima(0,0,1) arch(1) garch(1)
estimates store garch11
quietly arch D_lev_IS_B10, arima(0,0,1) arch(1) het(D_1970_B10)
estimates store archX
quietly arch D_lev_IS_B10, arima(0,0,1) arch(1) garch(1) het(D_1970_B10)
estimates store garchX
quietly arch D_lev_IS_B10, arima(0,0,1) arch(1) het(D_1970_B10) distribution(t)
estimates store archX_t
quietly arch D_lev_IS_B10, arima(0,0,1) arch(1) garch(1) het(D_1970_B10) distribution(t)
estimates store garchX_t
estimates table arch1 garch11 archX garchX archX_t garchX_t, ///
    stats(N ll aic bic) b(%9.6f) star


/////////////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////////////
**                    P10-P20 — REVISED
/////////////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////////////

* ==============================================================
* PHASE 1: INITIALIZATION, VISUAL INSPECTION & STATIONARITY
* ==============================================================
clear all
import excel "${datadir}/P10-P20.xlsx", firstrow clear
describe
rename sptinc_992_j_~l IS_P10_20
rename Year year
tsset year

* 1A. Summary stats & levels plot
gen lev_IS_P10_20 = IS_P10_20
summarize lev_IS_P10_20, detail
tsline lev_IS_P10_20, title("P10-P20 Income Share — Levels") ///
    yline(0) name(plot_lev_P10_20, replace)

* 1B. Unit root tests on LEVELS — full battery with lag sensitivity
dfgls lev_IS_P10_20, maxlag(12)
dfuller lev_IS_P10_20, trend lags(10) reg
dfuller lev_IS_P10_20, trend lags(4) reg
dfuller lev_IS_P10_20, trend lags(1) reg
dfuller lev_IS_P10_20, lags(10) reg
dfuller lev_IS_P10_20, lags(4) reg
dfuller lev_IS_P10_20, lags(1) reg
zandrews lev_IS_P10_20, break(both) maxlags(12) lagmethod(TTest)

* ==============================================================
* PHASE 1B: STATIONARITY VIA DETRENDING
* (Prior analysis: broken-trend I(0). We detrend with a 
*  structural break. The ZA output above will confirm the 
*  break date — we use it provisionally below.)
* ==============================================================

* Generate time trend and break components
gen time = _n

* Provisional break from prior analysis — ZA output will confirm
* (Adjust if ZA gives a different date)
gen D_break_P10_20 = (year >= 1967)
gen DT_break_P10_20 = (year - 1967) * D_break_P10_20

* Detrending regression: levels on trend + break intercept + break slope
quietly regress lev_IS_P10_20 time D_break_P10_20 DT_break_P10_20
predict detrended_P10_20, residuals

* Confirm detrended series is stationary
dfuller detrended_P10_20, lags(4) reg
dfuller detrended_P10_20, lags(1) reg
dfgls detrended_P10_20, maxlag(12)

* Visual check
tsline detrended_P10_20, yline(0) ///
    title("P10-P20 — Detrended (Break-Adjusted)") ///
    name(plot_detrended_P10_20, replace)
corrgram detrended_P10_20, lags(12)

* ==============================================================
* PHASE 2: MEAN EQUATION SELECTION & FULL DIAGNOSTICS
* ==============================================================

* 2A. Model comparison on detrended series
quietly arima detrended_P10_20, arima(0,0,0)
estimates store wn
quietly arima detrended_P10_20, arima(1,0,0)
estimates store ar1
quietly arima detrended_P10_20, arima(2,0,0)
estimates store ar2
quietly arima detrended_P10_20, arima(3,0,0)
estimates store ar3
quietly arima detrended_P10_20, arima(1,0,1)
estimates store arma11
estimates table wn ar1 ar2 ar3 arma11, stats(N ll aic bic) b(%9.6f) star

* 2B. Lock AR(2) and extract residuals
quietly arima detrended_P10_20, arima(2,0,0)
cap drop res_P10_20
predict res_P10_20, residuals

* 2C. White noise checks
wntestq res_P10_20, lags(6)
wntestq res_P10_20, lags(12)
wntestq res_P10_20, lags(20)
corrgram res_P10_20, lags(20)
summarize res_P10_20, detail

* 2D. Split-sample correlogram
* (Split at candidate variance break — check Sup-Wald below)
corrgram res_P10_20 if year <= 1963, lags(12)
corrgram res_P10_20 if year > 1963, lags(12)

* 2E. ARCH-LM test (manual Engle procedure)
gen res_P10_20_sq = res_P10_20^2
regress res_P10_20_sq L.res_P10_20_sq
scalar archlm1 = e(N) * e(r2)
display "ARCH-LM(1) = " archlm1 " | p-value = " chi2tail(1, archlm1)
regress res_P10_20_sq L(1/4).res_P10_20_sq
scalar archlm4 = e(N) * e(r2)
display "ARCH-LM(4) = " archlm4 " | p-value = " chi2tail(4, archlm4)

* ==============================================================
* PHASE 3: VARIANCE BREAK & VOLATILITY MODELS
* ==============================================================

* 3A. Sup-Wald break test on variance proxy
tsline res_P10_20_sq, title("Variance Proxy: P10-P20") ///
    name(plot_var_P10_20, replace)
quietly regress res_P10_20_sq
estat sbsingle

* 3B. Break dummy (adjust year after Sup-Wald — prior analysis suggests ~1952)
gen D_var_break_P10_20 = (year <= 1963)

* 3C. Pure models (on detrended series with AR(2) mean)
arch detrended_P10_20, arima(2,0,0) arch(1)
arch detrended_P10_20, arima(2,0,0) arch(1) garch(1)

* 3D. Break-adjusted models
arch detrended_P10_20, arima(2,0,0) arch(1) het(D_var_break_P10_20)
arch detrended_P10_20, arima(2,0,0) arch(1) garch(1) het(D_var_break_P10_20)

* 3E. Student-t alternatives
arch detrended_P10_20, arima(2,0,0) arch(1) het(D_var_break_P10_20) distribution(t)
arch detrended_P10_20, arima(2,0,0) arch(1) garch(1) het(D_var_break_P10_20) distribution(t)

* 3F. Model comparison table
quietly arch detrended_P10_20, arima(2,0,0) arch(1)
estimates store arch1
quietly arch detrended_P10_20, arima(2,0,0) arch(1) garch(1)
estimates store garch11
quietly arch detrended_P10_20, arima(2,0,0) arch(1) het(D_var_break_P10_20)
estimates store archX
quietly arch detrended_P10_20, arima(2,0,0) arch(1) garch(1) het(D_var_break_P10_20)
estimates store garchX
quietly arch detrended_P10_20, arima(2,0,0) arch(1) het(D_var_break_P10_20) distribution(t)
estimates store archX_t
quietly arch detrended_P10_20, arima(2,0,0) arch(1) garch(1) het(D_var_break_P10_20) distribution(t)
estimates store garchX_t
estimates table arch1 garch11 archX garchX archX_t garchX_t, ///
    stats(N ll aic bic) b(%9.6f) star
	
	
/////////////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////////////
**                    P20-P30 — REVISED
/////////////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////////////

* ==============================================================
* PHASE 1: INITIALIZATION, VISUAL INSPECTION & STATIONARITY
* ==============================================================
clear all
import excel "${datadir}/P20-P30.xlsx", firstrow clear
describe
rename sptinc_992_j_~l IS_P20_30
rename Year year
tsset year

* 1A. Summary stats & levels plot
gen lev_IS_P20_30 = IS_P20_30
summarize lev_IS_P20_30, detail
tsline lev_IS_P20_30, title("P20-P30 Income Share — Levels") ///
    yline(0) name(plot_lev_P20_30, replace)

* 1B. First differences plot
gen D_lev_IS_P20_30 = d.lev_IS_P20_30
tsline D_lev_IS_P20_30, title("P20-P30 — First Differences") ///
    yline(0) name(plot_diff_P20_30, replace)

* 1C. Unit root tests on LEVELS — full battery with lag sensitivity
dfgls lev_IS_P20_30, maxlag(12)
dfuller lev_IS_P20_30, trend lags(10) reg
dfuller lev_IS_P20_30, trend lags(4) reg
dfuller lev_IS_P20_30, trend lags(1) reg
dfuller lev_IS_P20_30, lags(10) reg
dfuller lev_IS_P20_30, lags(4) reg
dfuller lev_IS_P20_30, lags(1) reg
zandrews lev_IS_P20_30, break(both) maxlags(12) lagmethod(TTest)

* 1D. Unit root tests on FIRST DIFFERENCES
dfuller D_lev_IS_P20_30, lags(4) reg
dfuller D_lev_IS_P20_30, lags(1) reg
dfgls D_lev_IS_P20_30, maxlag(12)

* 1E. Correlograms — levels and differences
corrgram lev_IS_P20_30, lags(12)
corrgram D_lev_IS_P20_30, lags(12)

* ==============================================================
* PHASE 2: MEAN EQUATION SELECTION & FULL DIAGNOSTICS
* ==============================================================

* 2A. Model comparison (same sample)
quietly arima D_lev_IS_P20_30, arima(0,0,0)
estimates store wn
quietly arima D_lev_IS_P20_30, arima(0,0,1)
estimates store ma1
quietly arima D_lev_IS_P20_30, arima(1,0,0)
estimates store ar1
quietly arima D_lev_IS_P20_30, arima(1,0,1)
estimates store arma11
estimates table wn ma1 ar1 arma11, stats(N ll aic bic) b(%9.6f) star

* 2B. Lock MA(1) and extract residuals
quietly arima D_lev_IS_P20_30, arima(0,0,1)
cap drop res_P20_30
predict res_P20_30, residuals

* 2C. White noise checks
wntestq res_P20_30, lags(6)
wntestq res_P20_30, lags(12)
wntestq res_P20_30, lags(20)
corrgram res_P20_30, lags(20)
summarize res_P20_30, detail

* 2D. Split-sample correlogram (split at variance break candidate)
corrgram res_P20_30 if year <= 1952, lags(12)
corrgram res_P20_30 if year > 1952, lags(12)

* 2E. ARCH-LM test (manual Engle procedure)
gen res_P20_30_sq = res_P20_30^2
regress res_P20_30_sq L.res_P20_30_sq
scalar archlm1 = e(N) * e(r2)
display "ARCH-LM(1) = " archlm1 " | p-value = " chi2tail(1, archlm1)
regress res_P20_30_sq L(1/4).res_P20_30_sq
scalar archlm4 = e(N) * e(r2)
display "ARCH-LM(4) = " archlm4 " | p-value = " chi2tail(4, archlm4)

* ==============================================================
* PHASE 3: VARIANCE BREAK & VOLATILITY MODELS
* ==============================================================

* 3A. Sup-Wald break test on variance proxy
tsline res_P20_30_sq, title("Variance Proxy: P20-P30") ///
    name(plot_var_P20_30, replace)
quietly regress res_P20_30_sq
estat sbsingle

* 3B. Break dummy (provisional at 1952 from presentation — adjust after Sup-Wald)
gen D_break_P20_30 = (year <= 1952)

* 3C. Pure models
arch D_lev_IS_P20_30, arima(0,0,1) arch(1)
arch D_lev_IS_P20_30, arima(0,0,1) arch(1) garch(1)

* 3D. Break-adjusted models
arch D_lev_IS_P20_30, arima(0,0,1) arch(1) het(D_break_P20_30)
arch D_lev_IS_P20_30, arima(0,0,1) arch(1) garch(1) het(D_break_P20_30)

* 3E. Student-t alternatives
arch D_lev_IS_P20_30, arima(0,0,1) arch(1) het(D_break_P20_30) distribution(t)
arch D_lev_IS_P20_30, arima(0,0,1) arch(1) garch(1) het(D_break_P20_30) distribution(t)

* 3F. Model comparison table
quietly arch D_lev_IS_P20_30, arima(0,0,1) arch(1)
estimates store arch1
quietly arch D_lev_IS_P20_30, arima(0,0,1) arch(1) garch(1)
estimates store garch11
quietly arch D_lev_IS_P20_30, arima(0,0,1) arch(1) het(D_break_P20_30)
estimates store archX
quietly arch D_lev_IS_P20_30, arima(0,0,1) arch(1) garch(1) het(D_break_P20_30)
estimates store garchX
quietly arch D_lev_IS_P20_30, arima(0,0,1) arch(1) het(D_break_P20_30) distribution(t)
estimates store archX_t
quietly arch D_lev_IS_P20_30, arima(0,0,1) arch(1) garch(1) het(D_break_P20_30) distribution(t)
estimates store garchX_t
estimates table arch1 garch11 archX garchX archX_t garchX_t, ///
    stats(N ll aic bic) b(%9.6f) star
	

	
/////////////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////////////
**                    P30-P40 — REVISED
/////////////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////////////

* ==============================================================
* PHASE 1: INITIALIZATION, VISUAL INSPECTION & STATIONARITY
* ==============================================================
clear all
import excel "${datadir}/P30-P40.xlsx", firstrow clear
describe
rename sptinc_992_j_~l IS_P30_40
rename Year year
tsset year

* 1A. Summary stats & levels plot
gen lev_IS_P30_40 = IS_P30_40
summarize lev_IS_P30_40, detail
tsline lev_IS_P30_40, title("P30-P40 Income Share — Levels") ///
    yline(0) name(plot_lev_P30_40, replace)

* 1B. Unit root tests on LEVELS — full battery with lag sensitivity
dfgls lev_IS_P30_40, maxlag(12)
dfuller lev_IS_P30_40, trend lags(10) reg
dfuller lev_IS_P30_40, trend lags(4) reg
dfuller lev_IS_P30_40, trend lags(1) reg
dfuller lev_IS_P30_40, lags(10) reg
dfuller lev_IS_P30_40, lags(4) reg
dfuller lev_IS_P30_40, lags(1) reg
zandrews lev_IS_P30_40, break(both) maxlags(12) lagmethod(TTest)

* ==============================================================
* PHASE 1B: STATIONARITY VIA DETRENDING
* (Prior analysis: broken-trend I(0) with break ~1942 from presentation)
* ==============================================================
gen time = _n
gen D_break_P30_40 = (year >= 1942)
gen DT_break_P30_40 = (year - 1942) * D_break_P30_40

quietly regress lev_IS_P30_40 time D_break_P30_40 DT_break_P30_40
predict detrended_P30_40, residuals

* Confirm detrended series is stationary
dfuller detrended_P30_40, lags(4) reg
dfuller detrended_P30_40, lags(1) reg
dfgls detrended_P30_40, maxlag(12)

* Visual check
tsline detrended_P30_40, yline(0) ///
    title("P30-P40 — Detrended (Break-Adjusted)") ///
    name(plot_detrended_P30_40, replace)
corrgram detrended_P30_40, lags(12)

* ==============================================================
* PHASE 2: MEAN EQUATION SELECTION & FULL DIAGNOSTICS
* ==============================================================

* 2A. Model comparison on detrended series
quietly arima detrended_P30_40, arima(0,0,0)
estimates store wn
quietly arima detrended_P30_40, arima(1,0,0)
estimates store ar1
quietly arima detrended_P30_40, arima(2,0,0)
estimates store ar2
quietly arima detrended_P30_40, arima(3,0,0)
estimates store ar3
quietly arima detrended_P30_40, arima(1,0,1)
estimates store arma11
estimates table wn ar1 ar2 ar3 arma11, stats(N ll aic bic) b(%9.6f) star

* 2B. Lock AR(2) and extract residuals
quietly arima detrended_P30_40, arima(2,0,0)
cap drop res_P30_40
predict res_P30_40, residuals

* 2C. White noise checks
wntestq res_P30_40, lags(6)
wntestq res_P30_40, lags(12)
wntestq res_P30_40, lags(20)
corrgram res_P30_40, lags(20)
summarize res_P30_40, detail

* 2D. Split-sample correlogram (split at variance break from presentation ~1948)
corrgram res_P30_40 if year <= 1948, lags(12)
corrgram res_P30_40 if year > 1948, lags(12)

* 2E. ARCH-LM test (manual Engle procedure)
gen res_P30_40_sq = res_P30_40^2
regress res_P30_40_sq L.res_P30_40_sq
scalar archlm1 = e(N) * e(r2)
display "ARCH-LM(1) = " archlm1 " | p-value = " chi2tail(1, archlm1)
regress res_P30_40_sq L(1/4).res_P30_40_sq
scalar archlm4 = e(N) * e(r2)
display "ARCH-LM(4) = " archlm4 " | p-value = " chi2tail(4, archlm4)

* ==============================================================
* PHASE 3: VARIANCE BREAK & VOLATILITY MODELS
* ==============================================================

* 3A. Sup-Wald break test on variance proxy
tsline res_P30_40_sq, title("Variance Proxy: P30-P40") ///
    name(plot_var_P30_40, replace)
quietly regress res_P30_40_sq
estat sbsingle

* 3B. Break dummy (from presentation: ~1948)
gen D_var_break_P30_40 = (year <= 1948)

* 3C. Pure models
arch detrended_P30_40, arima(2,0,0) arch(1)

* 3D. Break-adjusted GARCH-X with Student-t
arch detrended_P30_40, arima(2,0,0) arch(1) garch(1) het(D_var_break_P30_40) distribution(t)

* 3E. Additional models for comparison
arch detrended_P30_40, arima(2,0,0) arch(1) garch(1)
arch detrended_P30_40, arima(2,0,0) arch(1) het(D_var_break_P30_40)
arch detrended_P30_40, arima(2,0,0) arch(1) garch(1) het(D_var_break_P30_40)
arch detrended_P30_40, arima(2,0,0) arch(1) het(D_var_break_P30_40) distribution(t)

* 3F. Model comparison table
quietly arch detrended_P30_40, arima(2,0,0) arch(1)
estimates store arch1
quietly arch detrended_P30_40, arima(2,0,0) arch(1) garch(1)
estimates store garch11
quietly arch detrended_P30_40, arima(2,0,0) arch(1) het(D_var_break_P30_40)
estimates store archX
quietly arch detrended_P30_40, arima(2,0,0) arch(1) garch(1) het(D_var_break_P30_40)
estimates store garchX
quietly arch detrended_P30_40, arima(2,0,0) arch(1) het(D_var_break_P30_40) distribution(t)
estimates store archX_t
quietly arch detrended_P30_40, arima(2,0,0) arch(1) garch(1) het(D_var_break_P30_40) distribution(t)
estimates store garchX_t
estimates table arch1 garch11 archX garchX archX_t garchX_t, ///
    stats(N ll aic bic) b(%9.6f) star
	
/////////////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////////////
**                    P40-P50 — REVISED
/////////////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////////////

* ==============================================================
* PHASE 1: INITIALIZATION, VISUAL INSPECTION & STATIONARITY
* ==============================================================
clear all
import excel "${datadir}/P40-P50.xlsx", firstrow clear
describe
rename sptinc_992_j_~l IS_P40_50
rename Year year
tsset year

* 1A. Summary stats & levels plot
gen lev_IS_P40_50 = IS_P40_50
summarize lev_IS_P40_50, detail
tsline lev_IS_P40_50, title("P40-P50 Income Share — Levels") ///
    yline(0) name(plot_lev_P40_50, replace)

* 1B. Unit root tests on LEVELS — full battery with lag sensitivity
dfgls lev_IS_P40_50, maxlag(12)
dfuller lev_IS_P40_50, trend lags(10) reg
dfuller lev_IS_P40_50, trend lags(4) reg
dfuller lev_IS_P40_50, trend lags(1) reg
dfuller lev_IS_P40_50, lags(10) reg
dfuller lev_IS_P40_50, lags(4) reg
dfuller lev_IS_P40_50, lags(1) reg
zandrews lev_IS_P40_50, break(both) maxlags(12) lagmethod(TTest)

* ==============================================================
* PHASE 1B: STATIONARITY VIA DETRENDING
* (Slides: broken-trend I(0), AR(1) mean, break ~1941)
* ==============================================================
gen time = _n
gen D_break_P40_50 = (year >= 1941)
gen DT_break_P40_50 = (year - 1941) * D_break_P40_50

quietly regress lev_IS_P40_50 time D_break_P40_50 DT_break_P40_50
predict detrended_P40_50, residuals

* Confirm detrended series is stationary
dfuller detrended_P40_50, lags(4) reg
dfuller detrended_P40_50, lags(1) reg
dfgls detrended_P40_50, maxlag(12)

* Visual check
tsline detrended_P40_50, yline(0) ///
    title("P40-P50 — Detrended (Break-Adjusted)") ///
    name(plot_detrended_P40_50, replace)
corrgram detrended_P40_50, lags(12)

* ==============================================================
* PHASE 2: MEAN EQUATION SELECTION & FULL DIAGNOSTICS
* ==============================================================

* 2A. Model comparison on detrended series
quietly arima detrended_P40_50, arima(0,0,0)
estimates store wn
quietly arima detrended_P40_50, arima(1,0,0)
estimates store ar1
quietly arima detrended_P40_50, arima(2,0,0)
estimates store ar2
quietly arima detrended_P40_50, arima(1,0,1)
estimates store arma11
estimates table wn ar1 ar2 arma11, stats(N ll aic bic) b(%9.6f) star

* 2B. Lock AR(1) and extract residuals (slides specification)
quietly arima detrended_P40_50, arima(1,0,0)
cap drop res_P40_50
predict res_P40_50, residuals

* 2C. White noise checks
wntestq res_P40_50, lags(6)
wntestq res_P40_50, lags(12)
wntestq res_P40_50, lags(20)
corrgram res_P40_50, lags(20)
summarize res_P40_50, detail

* 2D. Split-sample correlogram (variance break from slides ~1945)
corrgram res_P40_50 if year <= 1942, lags(12)
corrgram res_P40_50 if year > 1942, lags(12)

* 2E. ARCH-LM test (manual Engle procedure)
gen res_P40_50_sq = res_P40_50^2
regress res_P40_50_sq L.res_P40_50_sq
scalar archlm1 = e(N) * e(r2)
display "ARCH-LM(1) = " archlm1 " | p-value = " chi2tail(1, archlm1)
regress res_P40_50_sq L(1/4).res_P40_50_sq
scalar archlm4 = e(N) * e(r2)
display "ARCH-LM(4) = " archlm4 " | p-value = " chi2tail(4, archlm4)

* ==============================================================
* PHASE 3: VARIANCE BREAK & VOLATILITY MODELS
* ==============================================================

* 3A. Sup-Wald break test on variance proxy
tsline res_P40_50_sq, title("Variance Proxy: P40-P50") ///
    name(plot_var_P40_50, replace)
quietly regress res_P40_50_sq
estat sbsingle

* 3B. Break dummy (slides: ~1942)
gen D_var_break_P40_50 = (year <= 1942)

* 3C. Pure models — Gaussian
arch detrended_P40_50, arima(1,0,0) arch(1)
arch detrended_P40_50, arima(1,0,0) arch(1) garch(1)

* 3D. Pure ARCH(1) — Student-t
arch detrended_P40_50, arima(1,0,0) arch(1) distribution(t)

* 3E. Break-adjusted models — Gaussian
arch detrended_P40_50, arima(1,0,0) arch(1) het(D_var_break_P40_50)
arch detrended_P40_50, arima(1,0,0) arch(1) garch(1) het(D_var_break_P40_50)

* 3F. Break-adjusted — Student-t
arch detrended_P40_50, arima(1,0,0) arch(1) het(D_var_break_P40_50) distribution(t)
arch detrended_P40_50, arima(1,0,0) arch(1) garch(1) het(D_var_break_P40_50) distribution(t)

* 3G. Model comparison table
quietly arch detrended_P40_50, arima(1,0,0) arch(1)
estimates store arch1
quietly arch detrended_P40_50, arima(1,0,0) arch(1) garch(1)
estimates store garch11
quietly arch detrended_P40_50, arima(1,0,0) arch(1) distribution(t)
estimates store arch1_t
quietly arch detrended_P40_50, arima(1,0,0) arch(1) het(D_var_break_P40_50)
estimates store archX
quietly arch detrended_P40_50, arima(1,0,0) arch(1) garch(1) het(D_var_break_P40_50)
estimates store garchX
quietly arch detrended_P40_50, arima(1,0,0) arch(1) het(D_var_break_P40_50) distribution(t)
estimates store archX_t
quietly arch detrended_P40_50, arima(1,0,0) arch(1) garch(1) het(D_var_break_P40_50) distribution(t)
estimates store garchX_t
estimates table arch1 garch11 arch1_t archX garchX archX_t garchX_t, ///
    stats(N ll aic bic) b(%9.6f) star
	
/////////////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////////////
**                    P50-P60 — REVISED
/////////////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////////////

* ==============================================================
* PHASE 1: INITIALIZATION, VISUAL INSPECTION & STATIONARITY
* ==============================================================
clear all
import excel "${datadir}/P50-P60.xlsx", firstrow clear
describe
rename sptinc_992_j_~l IS_P50_60
rename Year year
tsset year

* 1A. Summary stats & levels plot
gen lev_IS_P50_60 = IS_P50_60
summarize lev_IS_P50_60, detail
tsline lev_IS_P50_60, title("P50-P60 Income Share — Levels") ///
    yline(0) name(plot_lev_P50_60, replace)

* 1B. Unit root tests on LEVELS — full battery with lag sensitivity
dfgls lev_IS_P50_60, maxlag(12)
dfuller lev_IS_P50_60, trend lags(10) reg
dfuller lev_IS_P50_60, trend lags(4) reg
dfuller lev_IS_P50_60, trend lags(1) reg
dfuller lev_IS_P50_60, lags(10) reg
dfuller lev_IS_P50_60, lags(4) reg
dfuller lev_IS_P50_60, lags(1) reg
zandrews lev_IS_P50_60, break(both) maxlags(12) lagmethod(TTest)

* ==============================================================
* PHASE 1B: STATIONARITY VIA DETRENDING (break at 1941 from ZA)
* ==============================================================
gen time = _n
gen D_break_P50_60 = (year >= 1941)
gen DT_break_P50_60 = (year - 1941) * D_break_P50_60

quietly regress lev_IS_P50_60 time D_break_P50_60 DT_break_P50_60
predict detrended_P50_60, residuals

* Confirm detrended series is stationary
dfuller detrended_P50_60, lags(4) reg
dfuller detrended_P50_60, lags(1) reg
dfgls detrended_P50_60, maxlag(12)

* Visual check
tsline detrended_P50_60, yline(0) ///
    title("P50-P60 — Detrended (Break-Adjusted)") ///
    name(plot_detrended_P50_60, replace)
corrgram detrended_P50_60, lags(12)

* ==============================================================
* PHASE 2: MEAN EQUATION SELECTION & FULL DIAGNOSTICS
* ==============================================================

* 2A. Model comparison on detrended series
quietly arima detrended_P50_60, arima(0,0,0)
estimates store wn
quietly arima detrended_P50_60, arima(1,0,0)
estimates store ar1
quietly arima detrended_P50_60, arima(2,0,0)
estimates store ar2
quietly arima detrended_P50_60, arima(1,0,1)
estimates store arma11
estimates table wn ar1 ar2 arma11, stats(N ll aic bic) b(%9.6f) star

* 2B. Lock AR(1) and extract residuals
quietly arima detrended_P50_60, arima(1,0,0)
cap drop res_P50_60
predict res_P50_60, residuals

* 2C. White noise checks
wntestq res_P50_60, lags(6)
wntestq res_P50_60, lags(12)
wntestq res_P50_60, lags(20)
corrgram res_P50_60, lags(20)
summarize res_P50_60, detail

* 2D. Split-sample correlogram (at variance break: 1946)
corrgram res_P50_60 if year <= 1946, lags(12)
corrgram res_P50_60 if year > 1946, lags(12)

* 2E. ARCH-LM test (manual Engle procedure)
gen res_P50_60_sq = res_P50_60^2
regress res_P50_60_sq L.res_P50_60_sq
scalar archlm1 = e(N) * e(r2)
display "ARCH-LM(1) = " archlm1 " | p-value = " chi2tail(1, archlm1)
regress res_P50_60_sq L(1/4).res_P50_60_sq
scalar archlm4 = e(N) * e(r2)
display "ARCH-LM(4) = " archlm4 " | p-value = " chi2tail(4, archlm4)

* ==============================================================
* PHASE 3: VARIANCE BREAK & VOLATILITY MODELS
* ==============================================================

* 3A. Sup-Wald break test on variance proxy
tsline res_P50_60_sq, title("Variance Proxy: P50-P60") ///
    name(plot_var_P50_60, replace)
quietly regress res_P50_60_sq
estat sbsingle

* 3B. Break dummy (variance break: 1946)
gen D_var_break_P50_60 = (year <= 1946)

* 3C. Pure models — Gaussian
arch detrended_P50_60, arima(1,0,0) arch(1)
arch detrended_P50_60, arima(1,0,0) arch(1) garch(1)

* 3D. Pure ARCH(1) — Student-t
arch detrended_P50_60, arima(1,0,0) arch(1) distribution(t)
arch detrended_P50_60, arima(1,0,0) arch(1) garch(1) distribution (t)
* 3E. Break-adjusted models — Gaussian
arch detrended_P50_60, arima(1,0,0) arch(1) het(D_var_break_P50_60)
arch detrended_P50_60, arima(1,0,0) arch(1) garch(1) het(D_var_break_P50_60)

* 3F. Break-adjusted — Student-t

arch detrended_P50_60, arima(1,0,0) arch(1) het(D_var_break_P50_60) distribution(t)
arch detrended_P50_60, arima(1,0,0) arch(1) garch(1) het(D_var_break_P50_60) distribution(t)

* 3G. Model comparison table
quietly arch detrended_P50_60, arima(1,0,0) arch(1)
estimates store arch1
quietly arch detrended_P50_60, arima(1,0,0) arch(1) garch(1)
estimates store garch11
quietly arch detrended_P50_60, arima(1,0,0) arch(1) distribution(t)
estimates store arch1_t
quietly arch detrended_P50_60, arima(1,0,0) arch(1) garch(1) distribution (t)
estimates store garch11_t
quietly arch detrended_P50_60, arima(1,0,0) arch(1) het(D_var_break_P50_60)
estimates store archX
quietly arch detrended_P50_60, arima(1,0,0) arch(1) garch(1) het(D_var_break_P50_60)
estimates store garchX
quietly arch detrended_P50_60, arima(1,0,0) arch(1) het(D_var_break_P50_60) distribution(t)
estimates store archX_t
quietly arch detrended_P50_60, arima(1,0,0) arch(1) garch(1) het(D_var_break_P50_60) distribution(t)
estimates store garchX_t
estimates table arch1 garch11 arch1_t garch11_t archX garchX archX_t garchX_t, ///
    stats(N ll aic bic) b(%9.6f) star
	
/////////////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////////////
**                    P60-P70 — REVISED
/////////////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////////////

* ==============================================================
* PHASE 1: INITIALIZATION, VISUAL INSPECTION & STATIONARITY
* ==============================================================
clear all
import excel "${datadir}/P60-P70.xlsx", firstrow clear
describe
rename sptinc_992_j_~l IS_P60_70
rename Year year
tsset year

* 1A. Summary stats & levels plot
gen lev_IS_P60_70 = IS_P60_70
summarize lev_IS_P60_70, detail
tsline lev_IS_P60_70, title("P60-P70 Income Share — Levels") ///
    yline(0) name(plot_lev_P60_70, replace)

* 1B. Unit root tests on LEVELS — full battery with lag sensitivity
dfgls lev_IS_P60_70, maxlag(12)
dfuller lev_IS_P60_70, trend lags(10) reg
dfuller lev_IS_P60_70, trend lags(4) reg
dfuller lev_IS_P60_70, trend lags(1) reg
dfuller lev_IS_P60_70, lags(10) reg
dfuller lev_IS_P60_70, lags(4) reg
dfuller lev_IS_P60_70, lags(1) reg
zandrews lev_IS_P60_70, break(both) maxlags(12) lagmethod(TTest)

* ==============================================================
* PHASE 1B: STATIONARITY VIA DETRENDING (ZA break at 1941)
* ==============================================================
gen time = _n
gen D_break_P60_70 = (year >= 1941)
gen DT_break_P60_70 = (year - 1941) * D_break_P60_70

quietly regress lev_IS_P60_70 time D_break_P60_70 DT_break_P60_70
predict detrended_P60_70, residuals

* Confirm detrended series is stationary
dfuller detrended_P60_70, lags(4) reg
dfuller detrended_P60_70, lags(1) reg
dfgls detrended_P60_70, maxlag(12)

* Visual check
tsline detrended_P60_70, yline(0) ///
    title("P60-P70 — Detrended (Break-Adjusted)") ///
    name(plot_detrended_P60_70, replace)
corrgram detrended_P60_70, lags(12)

* ==============================================================
* PHASE 2: MEAN EQUATION SELECTION & FULL DIAGNOSTICS
* ==============================================================

* 2A. Model comparison on detrended series
quietly arima detrended_P60_70, arima(0,0,0)
estimates store wn
quietly arima detrended_P60_70, arima(1,0,0)
estimates store ar1
quietly arima detrended_P60_70, arima(2,0,0)
estimates store ar2
quietly arima detrended_P60_70, arima(1,0,1)
estimates store arma11
estimates table wn ar1 ar2 arma11, stats(N ll aic bic) b(%9.6f) star

* 2B. Lock AR(1) and extract residuals
quietly arima detrended_P60_70, arima(1,0,0)
cap drop res_P60_70
predict res_P60_70, residuals

* 2C. White noise checks
wntestq res_P60_70, lags(6)
wntestq res_P60_70, lags(12)
wntestq res_P60_70, lags(20)
corrgram res_P60_70, lags(20)
summarize res_P60_70, detail

* 2D. Split-sample correlogram (at variance break: 1946)
corrgram res_P60_70 if year <= 1947, lags(12)
corrgram res_P60_70 if year > 1947, lags(12)

* 2E. ARCH-LM test (manual Engle procedure)
gen res_P60_70_sq = res_P60_70^2
regress res_P60_70_sq L.res_P60_70_sq
scalar archlm1 = e(N) * e(r2)
display "ARCH-LM(1) = " archlm1 " | p-value = " chi2tail(1, archlm1)
regress res_P60_70_sq L(1/4).res_P60_70_sq
scalar archlm4 = e(N) * e(r2)
display "ARCH-LM(4) = " archlm4 " | p-value = " chi2tail(4, archlm4)

* ==============================================================
* PHASE 3: VARIANCE BREAK & VOLATILITY MODELS
* ==============================================================

* 3A. Sup-Wald break test on variance proxy
tsline res_P60_70_sq, title("Variance Proxy: P60-P70") ///
    name(plot_var_P60_70, replace)
quietly regress res_P60_70_sq
estat sbsingle

* 3B. Break dummy (variance break: 1946)
gen D_var_break_P60_70 = (year <= 1947)

* 3C. Pure models — Gaussian
arch detrended_P60_70, arima(1,0,0) arch(1)
arch detrended_P60_70, arima(1,0,0) arch(1) garch(1)

* 3D. Pure models — Student-t
arch detrended_P60_70, arima(1,0,0) arch(1) distribution(t)
arch detrended_P60_70, arima(1,0,0) arch(1) garch(1) distribution(t)

* 3E. Break-adjusted models — Gaussian
arch detrended_P60_70, arima(1,0,0) arch(1) het(D_var_break_P60_70)
arch detrended_P60_70, arima(1,0,0) arch(1) garch(1) het(D_var_break_P60_70)

* 3F. Break-adjusted — Student-t
arch detrended_P60_70, arima(1,0,0) arch(1) het(D_var_break_P60_70) distribution(t)
arch detrended_P60_70, arima(1,0,0) arch(1) garch(1) het(D_var_break_P60_70) distribution(t)

* 3G. Model comparison table
quietly arch detrended_P60_70, arima(1,0,0) arch(1)
estimates store arch1
quietly arch detrended_P60_70, arima(1,0,0) arch(1) garch(1)
estimates store garch11
quietly arch detrended_P60_70, arima(1,0,0) arch(1) distribution(t)
estimates store arch1_t
quietly arch detrended_P60_70, arima(1,0,0) arch(1) garch(1) distribution(t)
estimates store garch11_t
quietly arch detrended_P60_70, arima(1,0,0) arch(1) het(D_var_break_P60_70)
estimates store archX
quietly arch detrended_P60_70, arima(1,0,0) arch(1) garch(1) het(D_var_break_P60_70)
estimates store garchX
quietly arch detrended_P60_70, arima(1,0,0) arch(1) het(D_var_break_P60_70) distribution(t)
estimates store archX_t
quietly arch detrended_P60_70, arima(1,0,0) arch(1) garch(1) het(D_var_break_P60_70) distribution(t)
estimates store garchX_t
estimates table arch1 garch11 arch1_t garch11_t archX garchX archX_t garchX_t, ///
    stats(N ll aic bic) b(%9.6f) star
	
	
/////////////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////////////
**                    P70-P80 — REVISED
/////////////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////////////

* ==============================================================
* PHASE 1: INITIALIZATION, VISUAL INSPECTION & STATIONARITY
* ==============================================================
clear all
import excel "${datadir}/P70-P80.xlsx", firstrow clear
describe
rename sptinc_992_j_~l IS_P70_80
rename Year year
tsset year

* 1A. Summary stats & levels plot
gen lev_IS_P70_80 = IS_P70_80
summarize lev_IS_P70_80, detail
tsline lev_IS_P70_80, title("P70-P80 Income Share — Levels") ///
    yline(0) name(plot_lev_P70_80, replace)

* 1B. Unit root tests on LEVELS — full battery with lag sensitivity
dfgls lev_IS_P70_80, maxlag(12)
dfuller lev_IS_P70_80, trend lags(10) reg
dfuller lev_IS_P70_80, trend lags(4) reg
dfuller lev_IS_P70_80, trend lags(1) reg
dfuller lev_IS_P70_80, lags(10) reg
dfuller lev_IS_P70_80, lags(4) reg
dfuller lev_IS_P70_80, lags(1) reg
zandrews lev_IS_P70_80, break(both) maxlags(12) lagmethod(TTest)

* ==============================================================
* PHASE 1B: STATIONARITY VIA DETRENDING (ZA break at 1942)
* ==============================================================
gen time = _n
gen D_break_P70_80 = (year >= 1942)
gen DT_break_P70_80 = (year - 1942) * D_break_P70_80

quietly regress lev_IS_P70_80 time D_break_P70_80 DT_break_P70_80
predict detrended_P70_80, residuals

* Confirm detrended series is stationary
dfuller detrended_P70_80, lags(4) reg
dfuller detrended_P70_80, lags(1) reg
dfgls detrended_P70_80, maxlag(12)

* Visual check
tsline detrended_P70_80, yline(0) ///
    title("P70-P80 — Detrended (Break-Adjusted)") ///
    name(plot_detrended_P70_80, replace)
corrgram detrended_P70_80, lags(12)

* ==============================================================
* PHASE 2: MEAN EQUATION SELECTION & FULL DIAGNOSTICS
* ==============================================================

* 2A. Model comparison on detrended series
quietly arima detrended_P70_80, arima(0,0,0)
estimates store wn
quietly arima detrended_P70_80, arima(1,0,0)
estimates store ar1
quietly arima detrended_P70_80, arima(2,0,0)
estimates store ar2
quietly arima detrended_P70_80, arima(1,0,1)
estimates store arma11
estimates table wn ar1 ar2 arma11, stats(N ll aic bic) b(%9.6f) star

* 2B. Lock AR(1) and extract residuals
quietly arima detrended_P70_80, arima(1,0,0)
cap drop res_P70_80
predict res_P70_80, residuals

* 2C. White noise checks
wntestq res_P70_80, lags(6)
wntestq res_P70_80, lags(12)
wntestq res_P70_80, lags(20)
corrgram res_P70_80, lags(20)
summarize res_P70_80, detail

* 2D. Split-sample correlogram (at variance break: 1951)
corrgram res_P70_80 if year <= 1951, lags(12)
corrgram res_P70_80 if year > 1951, lags(12)

* 2E. ARCH-LM test (manual Engle procedure)
gen res_P70_80_sq = res_P70_80^2
regress res_P70_80_sq L.res_P70_80_sq
scalar archlm1 = e(N) * e(r2)
display "ARCH-LM(1) = " archlm1 " | p-value = " chi2tail(1, archlm1)
regress res_P70_80_sq L(1/4).res_P70_80_sq
scalar archlm4 = e(N) * e(r2)
display "ARCH-LM(4) = " archlm4 " | p-value = " chi2tail(4, archlm4)

* ==============================================================
* PHASE 3: VARIANCE BREAK & VOLATILITY MODELS
* ==============================================================

* 3A. Sup-Wald break test on variance proxy
tsline res_P70_80_sq, title("Variance Proxy: P70-P80") ///
    name(plot_var_P70_80, replace)
quietly regress res_P70_80_sq
estat sbsingle

* 3B. Break dummy (variance break: 1951)
gen D_var_break_P70_80 = (year <= 1951)

* 3C. Pure models — Gaussian
arch detrended_P70_80, arima(1,0,0) arch(1)
arch detrended_P70_80, arima(1,0,0) arch(1) garch(1)

* 3D. Pure models — Student-t
arch detrended_P70_80, arima(1,0,0) arch(1) distribution(t)
arch detrended_P70_80, arima(1,0,0) arch(1) garch(1) distribution(t)

* 3E. Break-adjusted models — Gaussian
arch detrended_P70_80, arima(1,0,0) arch(1) het(D_var_break_P70_80)
arch detrended_P70_80, arima(1,0,0) arch(1) garch(1) het(D_var_break_P70_80)

* 3F. Break-adjusted — Student-t
arch detrended_P70_80, arima(1,0,0) arch(1) het(D_var_break_P70_80) distribution(t)
arch detrended_P70_80, arima(1,0,0) arch(1) garch(1) het(D_var_break_P70_80) distribution(t)

* 3G. Model comparison table
quietly arch detrended_P70_80, arima(1,0,0) arch(1)
estimates store arch1
quietly arch detrended_P70_80, arima(1,0,0) arch(1) garch(1)
estimates store garch11
quietly arch detrended_P70_80, arima(1,0,0) arch(1) distribution(t)
estimates store arch1_t
quietly arch detrended_P70_80, arima(1,0,0) arch(1) garch(1) distribution(t)
estimates store garch11_t
quietly arch detrended_P70_80, arima(1,0,0) arch(1) het(D_var_break_P70_80)
estimates store archX
quietly arch detrended_P70_80, arima(1,0,0) arch(1) garch(1) het(D_var_break_P70_80)
estimates store garchX
quietly arch detrended_P70_80, arima(1,0,0) arch(1) het(D_var_break_P70_80) distribution(t)
estimates store archX_t
quietly arch detrended_P70_80, arima(1,0,0) arch(1) garch(1) het(D_var_break_P70_80) distribution(t)
estimates store garchX_t
estimates table arch1 garch11 arch1_t garch11_t archX garchX archX_t garchX_t, ///
    stats(N ll aic bic) b(%9.6f) star
	
	
/////////////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////////////
**                    P80-P90 — REVISED
/////////////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////////////

* ==============================================================
* PHASE 1: INITIALIZATION, VISUAL INSPECTION & STATIONARITY
* ==============================================================
clear all
import excel "${datadir}/P80-P90.xlsx", firstrow clear
describe
rename sptinc_992_j_~l IS_P80_90
rename Year year
tsset year

* 1A. Summary stats & levels plot
gen lev_IS_P80_90 = IS_P80_90
summarize lev_IS_P80_90, detail
tsline lev_IS_P80_90, title("P80-P90 Income Share — Levels") ///
    yline(0) name(plot_lev_P80_90, replace)

* 1B. Unit root tests on LEVELS — full battery with lag sensitivity
dfgls lev_IS_P80_90, maxlag(12)
dfuller lev_IS_P80_90, trend lags(10) reg
dfuller lev_IS_P80_90, trend lags(4) reg
dfuller lev_IS_P80_90, trend lags(1) reg
dfuller lev_IS_P80_90, lags(10) reg
dfuller lev_IS_P80_90, lags(4) reg
dfuller lev_IS_P80_90, lags(1) reg
zandrews lev_IS_P80_90, break(both) maxlags(12) lagmethod(TTest)

* ==============================================================
* PHASE 1B: STATIONARITY VIA DETRENDING (ZA break at 1974)
* ==============================================================
gen time = _n
gen D_break_P80_90 = (year >= 1974)
gen DT_break_P80_90 = (year - 1974) * D_break_P80_90

quietly regress lev_IS_P80_90 time D_break_P80_90 DT_break_P80_90
predict detrended_P80_90, residuals

* Confirm detrended series is stationary
dfuller detrended_P80_90, lags(4) reg
dfuller detrended_P80_90, lags(1) reg
dfgls detrended_P80_90, maxlag(12)

* Visual check
tsline detrended_P80_90, yline(0) ///
    title("P80-P90 — Detrended (Break-Adjusted)") ///
    name(plot_detrended_P80_90, replace)
corrgram detrended_P80_90, lags(12)

* ==============================================================
* PHASE 2: MEAN EQUATION SELECTION & FULL DIAGNOSTICS
* ==============================================================

* 2A. Model comparison on detrended series
quietly arima detrended_P80_90, arima(0,0,0)
estimates store wn
quietly arima detrended_P80_90, arima(1,0,0)
estimates store ar1
quietly arima detrended_P80_90, arima(2,0,0)
estimates store ar2
quietly arima detrended_P80_90, arima(3,0,0)
estimates store ar3
quietly arima detrended_P80_90, arima(1,0,1)
estimates store arma11
estimates table wn ar1 ar2 ar3 arma11, stats(N ll aic bic) b(%9.6f) star

* 2B. Lock AR(3) and extract residuals
quietly arima detrended_P80_90, arima(3,0,0)
cap drop res_P80_90
predict res_P80_90, residuals

* 2C. White noise checks
wntestq res_P80_90, lags(6)
wntestq res_P80_90, lags(12)
wntestq res_P80_90, lags(20)
corrgram res_P80_90, lags(20)
summarize res_P80_90, detail

* 2D. Split-sample correlogram (at variance break: 1952)
corrgram res_P80_90 if year <= 1952, lags(12)
corrgram res_P80_90 if year > 1952, lags(12)

* 2E. ARCH-LM test (manual Engle procedure)
gen res_P80_90_sq = res_P80_90^2
regress res_P80_90_sq L.res_P80_90_sq
scalar archlm1 = e(N) * e(r2)
display "ARCH-LM(1) = " archlm1 " | p-value = " chi2tail(1, archlm1)
regress res_P80_90_sq L(1/4).res_P80_90_sq
scalar archlm4 = e(N) * e(r2)
display "ARCH-LM(4) = " archlm4 " | p-value = " chi2tail(4, archlm4)

* ==============================================================
* PHASE 3: VARIANCE BREAK & VOLATILITY MODELS
* ==============================================================

* 3A. Sup-Wald break test on variance proxy
tsline res_P80_90_sq, title("Variance Proxy: P80-P90") ///
    name(plot_var_P80_90, replace)
quietly regress res_P80_90_sq
estat sbsingle

* 3B. Break dummy (variance break: 1952)
gen D_var_break_P80_90 = (year <= 1952)

* 3C. Pure models — Gaussian
arch detrended_P80_90, arima(3,0,0) arch(1)
arch detrended_P80_90, arima(3,0,0) arch(1) garch(1)

* 3D. Pure models — Student-t
arch detrended_P80_90, arima(3,0,0) arch(1) distribution(t)
arch detrended_P80_90, arima(3,0,0) arch(1) garch(1) distribution(t)

* 3E. Break-adjusted models — Gaussian
arch detrended_P80_90, arima(3,0,0) arch(1) het(D_var_break_P80_90)
arch detrended_P80_90, arima(3,0,0) arch(1) garch(1) het(D_var_break_P80_90)

* 3F. Break-adjusted — Student-t
arch detrended_P80_90, arima(3,0,0) arch(1) het(D_var_break_P80_90) distribution(t)
arch detrended_P80_90, arima(3,0,0) arch(1) garch(1) het(D_var_break_P80_90) distribution(t)

* 3G. Model comparison table
quietly arch detrended_P80_90, arima(3,0,0) arch(1)
estimates store arch1
quietly arch detrended_P80_90, arima(3,0,0) arch(1) garch(1)
estimates store garch11
quietly arch detrended_P80_90, arima(3,0,0) arch(1) distribution(t)
estimates store arch1_t
quietly arch detrended_P80_90, arima(3,0,0) arch(1) garch(1) distribution(t)
estimates store garch11_t
quietly arch detrended_P80_90, arima(3,0,0) arch(1) het(D_var_break_P80_90)
estimates store archX
quietly arch detrended_P80_90, arima(3,0,0) arch(1) garch(1) het(D_var_break_P80_90)
estimates store garchX
quietly arch detrended_P80_90, arima(3,0,0) arch(1) het(D_var_break_P80_90) distribution(t)
estimates store archX_t
quietly arch detrended_P80_90, arima(3,0,0) arch(1) garch(1) het(D_var_break_P80_90) distribution(t)
estimates store garchX_t
estimates table arch1 garch11 arch1_t garch11_t archX garchX archX_t garchX_t, ///
    stats(N ll aic bic) b(%9.6f) star
	
	
	
/////////////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////////////
**                    TOP 10% — REVISED
/////////////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////////////

* ==============================================================
* PHASE 1: INITIALIZATION, VISUAL INSPECTION & STATIONARITY
* ==============================================================
clear all
import excel "${datadir}/Top 10%.xlsx", firstrow clear
describe
rename sptinc_992_j_~l IS_T10
rename Year year
tsset year

* 1A. Summary stats & levels plot
gen lev_IS_T10 = IS_T10
summarize lev_IS_T10, detail
tsline lev_IS_T10, title("Top 10% Income Share — Levels") ///
    yline(0) name(plot_lev_T10, replace)

* 1B. First differences plot
gen D_lev_IS_T10 = d.lev_IS_T10
tsline D_lev_IS_T10, title("Top 10% — First Differences") ///
    yline(0) name(plot_diff_T10, replace)

* 1C. Unit root tests on LEVELS — full battery with lag sensitivity
dfgls lev_IS_T10, maxlag(12)
dfuller lev_IS_T10, trend lags(10) reg
dfuller lev_IS_T10, trend lags(4) reg
dfuller lev_IS_T10, trend lags(1) reg
dfuller lev_IS_T10, lags(10) reg
dfuller lev_IS_T10, lags(4) reg
dfuller lev_IS_T10, lags(1) reg
zandrews lev_IS_T10, break(both) maxlags(12) lagmethod(TTest)

* 1D. Unit root tests on FIRST DIFFERENCES
dfuller D_lev_IS_T10, lags(4) reg
dfuller D_lev_IS_T10, lags(1) reg
dfgls D_lev_IS_T10, maxlag(12)

* 1E. Correlograms — levels and differences
corrgram lev_IS_T10, lags(12)
corrgram D_lev_IS_T10, lags(12)

* ==============================================================
* PHASE 2: MEAN EQUATION SELECTION & FULL DIAGNOSTICS
* ==============================================================

* 2A. Model comparison (same sample — on first differences)
quietly arima D_lev_IS_T10, arima(0,0,0)
estimates store wn
quietly arima D_lev_IS_T10, arima(0,0,1)
estimates store ma1
quietly arima D_lev_IS_T10, arima(1,0,0)
estimates store ar1
quietly arima D_lev_IS_T10, arima(1,0,1)
estimates store arma11
estimates table wn ma1 ar1 arma11, stats(N ll aic bic) b(%9.6f) star

* 2B. Lock White Noise and extract residuals
quietly arima D_lev_IS_T10, arima(0,0,0)
cap drop res_T10
predict res_T10, residuals

* 2C. White noise checks
wntestq res_T10, lags(6)
wntestq res_T10, lags(12)
wntestq res_T10, lags(20)
corrgram res_T10, lags(20)
summarize res_T10, detail

* 2D. Split-sample correlogram (at variance break: 1945)
corrgram res_T10 if year <= 1945, lags(12)
corrgram res_T10 if year > 1945, lags(12)

* 2E. ARCH-LM test (manual Engle procedure)
gen res_T10_sq = res_T10^2
regress res_T10_sq L.res_T10_sq
scalar archlm1 = e(N) * e(r2)
display "ARCH-LM(1) = " archlm1 " | p-value = " chi2tail(1, archlm1)
regress res_T10_sq L(1/4).res_T10_sq
scalar archlm4 = e(N) * e(r2)
display "ARCH-LM(4) = " archlm4 " | p-value = " chi2tail(4, archlm4)

* ==============================================================
* PHASE 3: VARIANCE BREAK & VOLATILITY MODELS
* ==============================================================

* 3A. Sup-Wald break test on variance proxy
tsline res_T10_sq, title("Variance Proxy: Top 10%") ///
    name(plot_var_T10, replace)
quietly regress res_T10_sq
estat sbsingle

* 3B. Break dummy (variance break: 1945)
gen D_break_T10 = (year <= 1945)

* 3C. Pure models — Gaussian
arch D_lev_IS_T10, arch(1)
arch D_lev_IS_T10, arch(1) garch(1)

* 3D. Pure models — Student-t
arch D_lev_IS_T10, arch(1) distribution(t)
arch D_lev_IS_T10, arch(1) garch(1) distribution(t)

* 3E. Break-adjusted models — Gaussian
arch D_lev_IS_T10, arch(1) het(D_break_T10)
arch D_lev_IS_T10, arch(1) garch(1) het(D_break_T10)

* 3F. Break-adjusted — Student-t
arch D_lev_IS_T10, arch(1) het(D_break_T10) distribution(t)
arch D_lev_IS_T10, arch(1) garch(1) het(D_break_T10) distribution(t)

* 3G. Model comparison table
quietly arch D_lev_IS_T10, arch(1)
estimates store arch1
quietly arch D_lev_IS_T10, arch(1) garch(1)
estimates store garch11
quietly arch D_lev_IS_T10, arch(1) distribution(t)
estimates store arch1_t
quietly arch D_lev_IS_T10, arch(1) garch(1) distribution(t)
estimates store garch11_t
quietly arch D_lev_IS_T10, arch(1) het(D_break_T10)
estimates store archX
quietly arch D_lev_IS_T10, arch(1) garch(1) het(D_break_T10)
estimates store garchX
quietly arch D_lev_IS_T10, arch(1) het(D_break_T10) distribution(t)
estimates store archX_t
quietly arch D_lev_IS_T10, arch(1) garch(1) het(D_break_T10) distribution(t)
estimates store garchX_t
estimates table arch1 garch11 arch1_t garch11_t archX garchX archX_t garchX_t, ///
    stats(N ll aic bic) b(%9.6f) star

	
	
/////////////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////////////
**                    TOP 1% — REVISED
/////////////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////////////

* ==============================================================
* PHASE 1: INITIALIZATION, VISUAL INSPECTION & STATIONARITY
* ==============================================================
clear all
import excel "${datadir}/Top 1%.xlsx", firstrow clear
describe
rename sptinc_992_j_~l IS_T1
rename Year year
tsset year

* 1A. Summary stats & levels plot
gen lev_IS_T1 = IS_T1
summarize lev_IS_T1, detail
tsline lev_IS_T1, title("Top 1% Income Share — Levels") ///
    yline(0) name(plot_lev_T1, replace)

* 1B. First differences plot
gen D_lev_IS_T1 = d.lev_IS_T1
tsline D_lev_IS_T1, title("Top 1% — First Differences") ///
    yline(0) name(plot_diff_T1, replace)

* 1C. Unit root tests on LEVELS — full battery with lag sensitivity
dfgls lev_IS_T1, maxlag(12)
dfuller lev_IS_T1, trend lags(10) reg
dfuller lev_IS_T1, trend lags(4) reg
dfuller lev_IS_T1, trend lags(1) reg
dfuller lev_IS_T1, lags(10) reg
dfuller lev_IS_T1, lags(4) reg
dfuller lev_IS_T1, lags(1) reg
zandrews lev_IS_T1, break(both) maxlags(12) lagmethod(TTest)

* 1D. Unit root tests on FIRST DIFFERENCES
dfuller D_lev_IS_T1, lags(4) reg
dfuller D_lev_IS_T1, lags(1) reg
dfgls D_lev_IS_T1, maxlag(12)

* 1E. Correlograms — levels and differences
corrgram lev_IS_T1, lags(12)
corrgram D_lev_IS_T1, lags(12)

* ==============================================================
* PHASE 2: MEAN EQUATION SELECTION & FULL DIAGNOSTICS
* ==============================================================

* 2A. Model comparison (on first differences)
quietly arima D_lev_IS_T1, arima(0,0,0)
estimates store wn
quietly arima D_lev_IS_T1, arima(0,0,1)
estimates store ma1
quietly arima D_lev_IS_T1, arima(1,0,0)
estimates store ar1
quietly arima D_lev_IS_T1, arima(1,0,1)
estimates store arma11
estimates table wn ma1 ar1 arma11, stats(N ll aic bic) b(%9.6f) star

* 2B. Lock White Noise and extract residuals
quietly arima D_lev_IS_T1, arima(0,0,0)
cap drop res_T1
predict res_T1, residuals

* 2C. White noise checks
wntestq res_T1, lags(6)
wntestq res_T1, lags(12)
wntestq res_T1, lags(20)
corrgram res_T1, lags(20)
summarize res_T1, detail

* 2D. Split-sample correlogram (at variance break: 1945)
corrgram res_T1 if year <= 1945, lags(12)
corrgram res_T1 if year > 1945, lags(12)

* 2E. ARCH-LM test (manual Engle procedure)
gen res_T1_sq = res_T1^2
regress res_T1_sq L.res_T1_sq
scalar archlm1 = e(N) * e(r2)
display "ARCH-LM(1) = " archlm1 " | p-value = " chi2tail(1, archlm1)
regress res_T1_sq L(1/4).res_T1_sq
scalar archlm4 = e(N) * e(r2)
display "ARCH-LM(4) = " archlm4 " | p-value = " chi2tail(4, archlm4)

* ==============================================================
* PHASE 3: VARIANCE BREAK & VOLATILITY MODELS
* ==============================================================

* 3A. Sup-Wald break test on variance proxy
tsline res_T1_sq, title("Variance Proxy: Top 1%") ///
    name(plot_var_T1, replace)
quietly regress res_T1_sq
estat sbsingle

* 3B. Break dummy (variance break: 1945)
gen D_break_T1 = (year <= 1945)

* 3C. Pure models — Gaussian
arch D_lev_IS_T1, arch(1)
arch D_lev_IS_T1, arch(1) garch(1)

* 3D. Pure models — Student-t
arch D_lev_IS_T1, arch(1) distribution(t)
arch D_lev_IS_T1, arch(1) garch(1) distribution(t)

* 3E. Break-adjusted models — Gaussian
arch D_lev_IS_T1, arch(1) het(D_break_T1)
arch D_lev_IS_T1, arch(1) garch(1) het(D_break_T1)

* 3F. Break-adjusted — Student-t
arch D_lev_IS_T1, arch(1) het(D_break_T1) distribution(t)
arch D_lev_IS_T1, arch(1) garch(1) het(D_break_T1) distribution(t)

* 3G. Model comparison table
quietly arch D_lev_IS_T1, arch(1)
estimates store arch1
quietly arch D_lev_IS_T1, arch(1) garch(1)
estimates store garch11
quietly arch D_lev_IS_T1, arch(1) distribution(t)
estimates store arch1_t
quietly arch D_lev_IS_T1, arch(1) garch(1) distribution(t)
estimates store garch11_t
quietly arch D_lev_IS_T1, arch(1) het(D_break_T1)
estimates store archX
quietly arch D_lev_IS_T1, arch(1) garch(1) het(D_break_T1)
estimates store garchX
quietly arch D_lev_IS_T1, arch(1) het(D_break_T1) distribution(t)
estimates store archX_t
quietly arch D_lev_IS_T1, arch(1) garch(1) het(D_break_T1) distribution(t)
estimates store garchX_t
estimates table arch1 garch11 arch1_t garch11_t archX garchX archX_t garchX_t, ///
    stats(N ll aic bic) b(%9.6f) star	



	
	
/////////////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////////////
**                    TOP 0.1% — REVISED
/////////////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////////////

* ==============================================================
* PHASE 1: INITIALIZATION, VISUAL INSPECTION & STATIONARITY
* ==============================================================
clear all
import excel "${datadir}/Top 0.1%.xlsx", firstrow clear
describe
rename sptinc_992_j_~l IS_T01
rename Year year
tsset year

* 1A. Summary stats & levels plot
gen lev_IS_T01 = IS_T01
summarize lev_IS_T01, detail
tsline lev_IS_T01, title("Top 0.1% Income Share — Levels") ///
    yline(0) name(plot_lev_T01, replace)

* 1B. Unit root tests on LEVELS — full battery with lag sensitivity
dfgls lev_IS_T01, maxlag(12)
dfuller lev_IS_T01, trend lags(10) reg
dfuller lev_IS_T01, trend lags(4) reg
dfuller lev_IS_T01, trend lags(1) reg
dfuller lev_IS_T01, lags(10) reg
dfuller lev_IS_T01, lags(4) reg
dfuller lev_IS_T01, lags(1) reg
zandrews lev_IS_T01, break(both) maxlags(12) lagmethod(TTest)

* ==============================================================
* PHASE 1B: STATIONARITY VIA DETRENDING (ZA break at 1973)
* ==============================================================
gen time = _n
gen D_break_T01 = (year >= 1973)
gen DT_break_T01 = (year - 1973) * D_break_T01

quietly regress lev_IS_T01 time D_break_T01 DT_break_T01
predict detrended_T01, residuals

* Confirm detrended series is stationary
dfuller detrended_T01, lags(4) reg
dfuller detrended_T01, lags(1) reg
dfgls detrended_T01, maxlag(12)

* Visual check
tsline detrended_T01, yline(0) ///
    title("Top 0.1% — Detrended (Break-Adjusted)") ///
    name(plot_detrended_T01, replace)
corrgram detrended_T01, lags(12)

* ==============================================================
* PHASE 2: MEAN EQUATION SELECTION & FULL DIAGNOSTICS
* ==============================================================

* 2A. Model comparison on detrended series
quietly arima detrended_T01, arima(0,0,0)
estimates store wn
quietly arima detrended_T01, arima(1,0,0)
estimates store ar1
quietly arima detrended_T01, arima(2,0,0)
estimates store ar2
quietly arima detrended_T01, arima(1,0,1)
estimates store arma11
estimates table wn ar1 ar2 arma11, stats(N ll aic bic) b(%9.6f) star

* 2B. Lock AR(1) and extract residuals
quietly arima detrended_T01, arima(1,0,0)
cap drop res_T01
predict res_T01, residuals

* 2C. White noise checks
wntestq res_T01, lags(6)
wntestq res_T01, lags(12)
wntestq res_T01, lags(20)
corrgram res_T01, lags(20)
summarize res_T01, detail

* 2D. Split-sample correlogram (at variance break: 1933)
corrgram res_T01 if year <= 1933, lags(12)
corrgram res_T01 if year > 1933, lags(12)

* 2E. ARCH-LM test (manual Engle procedure)
gen res_T01_sq = res_T01^2
regress res_T01_sq L.res_T01_sq
scalar archlm1 = e(N) * e(r2)
display "ARCH-LM(1) = " archlm1 " | p-value = " chi2tail(1, archlm1)
regress res_T01_sq L(1/4).res_T01_sq
scalar archlm4 = e(N) * e(r2)
display "ARCH-LM(4) = " archlm4 " | p-value = " chi2tail(4, archlm4)

* ==============================================================
* PHASE 3: VARIANCE BREAK & VOLATILITY MODELS
* ==============================================================

* 3A. Sup-Wald break test on variance proxy
tsline res_T01_sq, title("Variance Proxy: Top 0.1%") ///
    name(plot_var_T01, replace)
quietly regress res_T01_sq
estat sbsingle

* 3B. Break dummy (variance break: 1933)
gen D_var_break_T01 = (year <= 1933)

* 3C. Pure models — Gaussian
arch detrended_T01, arima(1,0,0) arch(1)
arch detrended_T01, arima(1,0,0) arch(1) garch(1)

* 3D. Pure models — Student-t
arch detrended_T01, arima(1,0,0) arch(1) distribution(t)
arch detrended_T01, arima(1,0,0) arch(1) garch(1) distribution(t)

* 3E. Break-adjusted models — Gaussian
arch detrended_T01, arima(1,0,0) arch(1) het(D_var_break_T01)
arch detrended_T01, arima(1,0,0) arch(1) garch(1) het(D_var_break_T01)

* 3F. Break-adjusted — Student-t
arch detrended_T01, arima(1,0,0) arch(1) het(D_var_break_T01) distribution(t)
* GARCH(1,1)-X Student-t — may not converge
arch detrended_T01, arima(1,0,0) arch(1) garch(1) het(D_var_break_T01) distribution(t)

* 3G. Model comparison table
quietly arch detrended_T01, arima(1,0,0) arch(1)
estimates store arch1
quietly arch detrended_T01, arima(1,0,0) arch(1) garch(1)
estimates store garch11
quietly arch detrended_T01, arima(1,0,0) arch(1) distribution(t)
estimates store arch1_t
quietly arch detrended_T01, arima(1,0,0) arch(1) garch(1) distribution(t)
estimates store garch11_t
quietly arch detrended_T01, arima(1,0,0) arch(1) het(D_var_break_T01)
estimates store archX
quietly arch detrended_T01, arima(1,0,0) arch(1) garch(1) het(D_var_break_T01)
estimates store garchX
quietly arch detrended_T01, arima(1,0,0) arch(1) het(D_var_break_T01) distribution(t)
estimates store archX_t
quietly arch detrended_T01, arima(1,0,0) arch(1) garch(1) het(D_var_break_T01) distribution(t)
estimates store garchX_t
estimates table arch1 garch11 arch1_t garch11_t archX garchX archX_t garchX_t, ///
    stats(N ll aic bic) b(%9.6f) star
	
	
	
/////////////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////////////
**                    TOP 0.01% — REVISED
/////////////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////////////

* ==============================================================
* PHASE 1: INITIALIZATION, VISUAL INSPECTION & STATIONARITY
* ==============================================================
clear all
import excel "${datadir}/Top 0.01%.xlsx", firstrow clear
describe
rename sptinc_992_j_~l IS_T001
rename Year year
tsset year

* 1A. Summary stats & levels plot
gen lev_IS_T001 = IS_T001
summarize lev_IS_T001, detail
tsline lev_IS_T001, title("Top 0.01% Income Share — Levels") ///
    yline(0) name(plot_lev_T001, replace)

* 1B. Unit root tests on LEVELS — full battery with lag sensitivity
dfgls lev_IS_T001, maxlag(12)
dfuller lev_IS_T001, trend lags(10) reg
dfuller lev_IS_T001, trend lags(4) reg
dfuller lev_IS_T001, trend lags(1) reg
dfuller lev_IS_T001, lags(10) reg
dfuller lev_IS_T001, lags(4) reg
dfuller lev_IS_T001, lags(1) reg
zandrews lev_IS_T001, break(both) maxlags(12) lagmethod(TTest)

* ==============================================================
* PHASE 1B: STATIONARITY VIA DETRENDING (ZA break at 1973)
* ==============================================================
gen time = _n
gen D_break_T001 = (year >= 1973)
gen DT_break_T001 = (year - 1973) * D_break_T001

quietly regress lev_IS_T001 time D_break_T001 DT_break_T001
predict detrended_T001, residuals

* Confirm detrended series is stationary
dfuller detrended_T001, lags(4) reg
dfuller detrended_T001, lags(1) reg
dfgls detrended_T001, maxlag(12)

* Visual check
tsline detrended_T001, yline(0) ///
    title("Top 0.01% — Detrended (Break-Adjusted)") ///
    name(plot_detrended_T001, replace)
corrgram detrended_T001, lags(12)

* ==============================================================
* PHASE 2: MEAN EQUATION SELECTION & FULL DIAGNOSTICS
* ==============================================================

* 2A. Model comparison on detrended series
quietly arima detrended_T001, arima(0,0,0)
estimates store wn
quietly arima detrended_T001, arima(1,0,0)
estimates store ar1
quietly arima detrended_T001, arima(2,0,0)
estimates store ar2
quietly arima detrended_T001, arima(1,0,1)
estimates store arma11
estimates table wn ar1 ar2 arma11, stats(N ll aic bic) b(%9.6f) star

* 2B. Lock AR(1) and extract residuals
quietly arima detrended_T001, arima(1,0,0)
cap drop res_T001
predict res_T001, residuals

* 2C. White noise checks
wntestq res_T001, lags(6)
wntestq res_T001, lags(12)
wntestq res_T001, lags(20)
corrgram res_T001, lags(20)
summarize res_T001, detail

* 2D. Split-sample correlogram (at variance break: 1933)
corrgram res_T001 if year <= 1933, lags(12)
corrgram res_T001 if year > 1933, lags(12)

* 2E. ARCH-LM test (manual Engle procedure)
gen res_T001_sq = res_T001^2
regress res_T001_sq L.res_T001_sq
scalar archlm1 = e(N) * e(r2)
display "ARCH-LM(1) = " archlm1 " | p-value = " chi2tail(1, archlm1)
regress res_T001_sq L(1/4).res_T001_sq
scalar archlm4 = e(N) * e(r2)
display "ARCH-LM(4) = " archlm4 " | p-value = " chi2tail(4, archlm4)

* ==============================================================
* PHASE 3: VARIANCE BREAK & VOLATILITY MODELS
* ==============================================================

* 3A. Sup-Wald break test on variance proxy
tsline res_T001_sq, title("Variance Proxy: Top 0.01%") ///
    name(plot_var_T001, replace)
quietly regress res_T001_sq
estat sbsingle

* 3B. Break dummy (variance break: 1933)
gen D_var_break_T001 = (year <= 1933)

* 3C. Pure models — Gaussian
arch detrended_T001, arima(1,0,0) arch(1)
arch detrended_T001, arima(1,0,0) arch(1) garch(1)

* 3D. Pure models — Student-t
arch detrended_T001, arima(1,0,0) arch(1) distribution(t)
arch detrended_T001, arima(1,0,0) arch(1) garch(1) distribution(t)

* 3E. Break-adjusted models — Gaussian
arch detrended_T001, arima(1,0,0) arch(1) het(D_var_break_T001)
arch detrended_T001, arima(1,0,0) arch(1) garch(1) het(D_var_break_T001)

* 3F. Break-adjusted — Student-t
arch detrended_T001, arima(1,0,0) arch(1) het(D_var_break_T001) distribution(t)
* GARCH(1,1)-X Student-t — may not converge
arch detrended_T001, arima(1,0,0) arch(1) garch(1) het(D_var_break_T001) distribution(t)

* 3G. Model comparison table
quietly arch detrended_T001, arima(1,0,0) arch(1)
estimates store arch1
quietly arch detrended_T001, arima(1,0,0) arch(1) garch(1)
estimates store garch11
quietly arch detrended_T001, arima(1,0,0) arch(1) distribution(t)
estimates store arch1_t
quietly arch detrended_T001, arima(1,0,0) arch(1) garch(1) distribution(t)
estimates store garch11_t
quietly arch detrended_T001, arima(1,0,0) arch(1) het(D_var_break_T001)
estimates store archX
quietly arch detrended_T001, arima(1,0,0) arch(1) garch(1) het(D_var_break_T001)
estimates store garchX
quietly arch detrended_T001, arima(1,0,0) arch(1) het(D_var_break_T001) distribution(t)
estimates store archX_t
quietly arch detrended_T001, arima(1,0,0) arch(1) garch(1) het(D_var_break_T001) distribution(t)
estimates store garchX_t
estimates table arch1 garch11 arch1_t garch11_t archX garchX archX_t garchX_t, ///
    stats(N ll aic bic) b(%9.6f) star

	
/////////////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////////////
**                    TOP 0.001% — REVISED
/////////////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////////////

* ==============================================================
* PHASE 1: INITIALIZATION, VISUAL INSPECTION & STATIONARITY
* ==============================================================
clear all
import excel "${datadir}/Top 0.001%.xlsx", firstrow clear
describe
rename sptinc_992_j_~l IS_T0001
rename Year year
tsset year

* 1A. Summary stats & levels plot
gen lev_IS_T0001 = IS_T0001
summarize lev_IS_T0001, detail
tsline lev_IS_T0001, title("Top 0.001% Income Share — Levels") ///
    yline(0) name(plot_lev_T0001, replace)

* 1B. Unit root tests on LEVELS — full battery with lag sensitivity
dfgls lev_IS_T0001, maxlag(12)
dfuller lev_IS_T0001, trend lags(10) reg
dfuller lev_IS_T0001, trend lags(4) reg
dfuller lev_IS_T0001, trend lags(1) reg
dfuller lev_IS_T0001, lags(10) reg
dfuller lev_IS_T0001, lags(4) reg
dfuller lev_IS_T0001, lags(1) reg
zandrews lev_IS_T0001, break(both) maxlags(12) lagmethod(TTest)

* ==============================================================
* PHASE 1B: STATIONARITY VIA DETRENDING (ZA break at 1982)
* ==============================================================
gen time = _n
gen D_break_T0001 = (year >= 1982)
gen DT_break_T0001 = (year - 1982) * D_break_T0001

quietly regress lev_IS_T0001 time D_break_T0001 DT_break_T0001
predict detrended_T0001, residuals

* Confirm detrended series is stationary
dfuller detrended_T0001, lags(4) reg
dfuller detrended_T0001, lags(1) reg
dfgls detrended_T0001, maxlag(12)

* Visual check
tsline detrended_T0001, yline(0) ///
    title("Top 0.001% — Detrended (Break-Adjusted)") ///
    name(plot_detrended_T0001, replace)
corrgram detrended_T0001, lags(12)

* ==============================================================
* PHASE 2: MEAN EQUATION SELECTION & FULL DIAGNOSTICS
* ==============================================================

* 2A. Model comparison on detrended series
quietly arima detrended_T0001, arima(0,0,0)
estimates store wn
quietly arima detrended_T0001, arima(1,0,0)
estimates store ar1
quietly arima detrended_T0001, arima(2,0,0)
estimates store ar2
quietly arima detrended_T0001, arima(1,0,1)
estimates store arma11
estimates table wn ar1 ar2 arma11, stats(N ll aic bic) b(%9.6f) star

* 2B. Lock AR(1) and extract residuals
quietly arima detrended_T0001, arima(1,0,0)
cap drop res_T0001
predict res_T0001, residuals

* 2C. White noise checks
wntestq res_T0001, lags(6)
wntestq res_T0001, lags(12)
wntestq res_T0001, lags(20)
corrgram res_T0001, lags(20)
summarize res_T0001, detail

* 2D. Split-sample correlogram (at variance break: 1933)
corrgram res_T0001 if year <= 1933, lags(12)
corrgram res_T0001 if year > 1933, lags(12)

* 2E. ARCH-LM test (manual Engle procedure)
gen res_T0001_sq = res_T0001^2
regress res_T0001_sq L.res_T0001_sq
scalar archlm1 = e(N) * e(r2)
display "ARCH-LM(1) = " archlm1 " | p-value = " chi2tail(1, archlm1)
regress res_T0001_sq L(1/4).res_T0001_sq
scalar archlm4 = e(N) * e(r2)
display "ARCH-LM(4) = " archlm4 " | p-value = " chi2tail(4, archlm4)

* ==============================================================
* PHASE 3: VARIANCE BREAK & VOLATILITY MODELS
* ==============================================================

* 3A. Sup-Wald break test on variance proxy
tsline res_T0001_sq, title("Variance Proxy: Top 0.001%") ///
    name(plot_var_T0001, replace)
quietly regress res_T0001_sq
estat sbsingle

* 3B. Break dummy (variance break: 1933)
gen D_var_break_T0001 = (year <= 1933)

* 3C. Pure models — Gaussian
arch detrended_T0001, arima(1,0,0) arch(1)
arch detrended_T0001, arima(1,0,0) arch(1) garch(1)

* 3D. Pure models — Student-t
arch detrended_T0001, arima(1,0,0) arch(1) distribution(t)
arch detrended_T0001, arima(1,0,0) arch(1) garch(1) distribution(t)

* 3E. Break-adjusted models — Gaussian
arch detrended_T0001, arima(1,0,0) arch(1) het(D_var_break_T0001)
arch detrended_T0001, arima(1,0,0) arch(1) garch(1) het(D_var_break_T0001)

* 3F. Break-adjusted — Student-t
arch detrended_T0001, arima(1,0,0) arch(1) het(D_var_break_T0001) distribution(t)
* GARCH(1,1)-X Student-t — may not converge
arch detrended_T0001, arima(1,0,0) arch(1) garch(1) het(D_var_break_T0001) distribution(t)

* 3G. Model comparison table
quietly arch detrended_T0001, arima(1,0,0) arch(1)
estimates store arch1
quietly arch detrended_T0001, arima(1,0,0) arch(1) garch(1)
estimates store garch11
quietly arch detrended_T0001, arima(1,0,0) arch(1) distribution(t)
estimates store arch1_t
quietly arch detrended_T0001, arima(1,0,0) arch(1) garch(1) distribution(t)
estimates store garch11_t
quietly arch detrended_T0001, arima(1,0,0) arch(1) het(D_var_break_T0001)
estimates store archX
quietly arch detrended_T0001, arima(1,0,0) arch(1) garch(1) het(D_var_break_T0001)
estimates store garchX
quietly arch detrended_T0001, arima(1,0,0) arch(1) het(D_var_break_T0001) distribution(t)
estimates store archX_t
quietly arch detrended_T0001, arima(1,0,0) arch(1) garch(1) het(D_var_break_T0001) distribution(t)
estimates store garchX_t
estimates table arch1 garch11 arch1_t garch11_t archX garchX archX_t garchX_t, ///
    stats(N ll aic bic) b(%9.6f) star
