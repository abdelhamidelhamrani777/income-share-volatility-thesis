# Exploring the Second Dimension of Inequality

**A GARCH Analysis of U.S. Income Shares, 1913–2024**

Master's thesis by **Abdelhamid El Hamrani**, M2 Economic Analysis and Public Policy, Faculty of Governance, Economics and Social Sciences (FGSES), Mohammed VI Polytechnic University (UM6P). Supervisor: **Prof. Ramses Abul Naga**. Academic year 2025–2026.

**[Read the thesis (PDF)](https://abdelhamidelhamrani777.github.io/income-share-volatility-thesis/thesis.pdf)** · [Download](https://github.com/abdelhamidelhamrani777/income-share-volatility-thesis/raw/main/thesis.pdf)

## About

The literature on U.S. income inequality has measured the levels of income shares with great precision. The variance of each share, taken as a time series with its own data-generating process, has not been modeled. This thesis asks whether the year-to-year variability of a quantile group's share of national income is stable, autocorrelated or subject to regime change, and whether the answer differs across the distribution.

It models the conditional variance of the income shares of fifteen quantile groups, from the bottom 5% to the top 0.001%, over 1913–2024. For each group, the analysis proceeds in the same order:

1. stationarity testing (DF-GLS, ADF, Zivot–Andrews) and transformation;
2. specification of the conditional mean;
3. tests for constant variance;
4. ARCH(1) and GARCH(1,1) models of the variance;
5. variance models augmented with a structural break (ARCH(1)-X and GARCH(1,1)-X).

## Contents

| File | Content |
| --- | --- |
| [`thesis.pdf`](https://abdelhamidelhamrani777.github.io/income-share-volatility-thesis/thesis.pdf) | The full thesis (89 pages) |
| [`code/Thesis_Code.do`](code/Thesis_Code.do) | Stata code for all fifteen quantile groups |

## Running the code

The code runs in Stata. It uses the built-in time-series commands and the user-written command `zandrews`, which can be installed with:

```stata
ssc install zandrews
```

The data are not included in this repository. They are the pre-tax national income share series (`sptinc`, adults, equal-split) for the United States from the [World Inequality Database](https://wid.world), saved as one Excel file per quantile group with a `Year` column and the share column:

```
Bottom 5%.xlsx   P0-P10.xlsx    P10-P20.xlsx   P20-P30.xlsx   P30-P40.xlsx
P40-P50.xlsx     P50-P60.xlsx   P60-P70.xlsx   P70-P80.xlsx   P80-P90.xlsx
Top 10%.xlsx     Top 1%.xlsx    Top 0.1%.xlsx  Top 0.01%.xlsx Top 0.001%.xlsx
```

Place these files in a folder and set its path in the `global datadir` line at the top of the do-file (by default, a `data` folder next to where Stata is run).

## How to cite

> El Hamrani, A. (2026). *Exploring the Second Dimension of Inequality: A GARCH Analysis of U.S. Income Shares, 1913–2024* [Master's thesis, Mohammed VI Polytechnic University].

## Related

- [Inequality Persistence Simulator](https://github.com/abdelhamidelhamrani777/Inequality-Persistence-Simulator), an interactive simulator of the persistence of income shares.
