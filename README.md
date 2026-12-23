# Statistics Toolbox: Sequential $p$-value

**Authors:** Jiangtao Gou  
**Affiliations:** Department of Mathematics and Statistics, Villanova University    
**Date:** December 22, 2026

## Overview
In this tutorial, we introduce the sequential $p$-value proposed by Liu and Anderson (2008). 
In a standard group sequential trial, an alpha-spending function or another boundary-setting method determines a critical value for each analysis. 
At each look, investigators compare the observed $Z$-statistic or $p$-value with the corresponding boundary. 
These boundaries account for the multiple opportunities to reject the same hypothesis and control the overall type I error rate across analyses.

The sequential $p$-value incorporates this adjustment into the $p$-value itself. 
At any given look, it is the smallest overall significance level at which the observed data would have crossed an efficacy boundary by that look. 
Once computed, it can be compared directly with the same prespecified overall level $\alpha$ at every analysis. 
This common scale is especially useful in trials with multiple endpoints, where sequential $p$-values can serve as inputs to a multiple testing procedure that accounts for multiplicity across endpoints.


## Methods
In a group sequential design, an overall $p$-value depends on how outcomes from different stages are ordered by extremeness. Under the strong repeated sampling principle, the sequential $p$-value at stage $k$, denoted by $\varsigma_k$, is the smallest overall significance level $\mu$ at which the observed data would have crossed a rejection boundary at or before stage $k$. Using either the test statistics or the raw $p$-values, we can write

$$
\begin{aligned}
\varsigma_k
&= \inf\left\\{\mu :
    \max_{1\leq \ell\leq k}
    \bigl[Z_\ell-c_\ell(\mu)\bigr] \geq 0\right\\} \\
&= \inf\left\\{\mu :
    \min_{1\leq \ell\leq k}
    \bigl[p_\ell-\eta_\ell(\mu)\bigr] \leq 0\right\\}.
\end{aligned}
$$

Equivalently, $\varsigma_k$ is the supremum of the levels at which all observed test statistics are at or below their corresponding boundaries.

$$
\begin{aligned}
\varsigma_k
&= \sup\left\\{\mu :
    \max_{1\leq \ell\leq k}
    \bigl[Z_\ell-c_\ell(\mu)\bigr] \leq 0\right\\} \\
&= \sup\left\\{\mu :
    \min_{1\leq \ell\leq k}
    \bigl[p_\ell-\eta_\ell(\mu)\bigr] \geq 0\right\\}.
\end{aligned}
$$

A boundary crossing at a given level remains part of the observed history at all later stages. Consequently, the sequential $p$-values are nonincreasing, $\varsigma_1 \geq \varsigma_2 \geq \cdots \geq \varsigma_K$. If observations are available only through stage $k$, we carry forward the last observed value by setting $\varsigma_\ell=\varsigma_k$ for $\ell=k+1,\ldots,K$.

The following figures illustrate how to compute the sequetial $p$-values.

![Alt text for accessibility](figures/seqPviz01.png)
*Figure 1: Sequential $p$-value at the first stage*

![Alt text for accessibility](figures/seqPviz02.png)
*Figure 2: Sequential $p$-value at the second stage*

![Alt text for accessibility](figures/seqPviz03.png)
*Figure 3: Sequential $p$-value at the third stage*

![Alt text for accessibility](figures/seqPviz04.png)
*Figure 4: Sequential $p$-value at the fourth stage*


## Implementation in R
```r
source("R/Rfun_seqP.R")
```

Consider a one-sided group sequential trial with four planned analyses at information fractions $(0.25, 0.50, 0.75, 1.00)$. Use an overall significance level of $\alpha=0.025$ and Hwang-Shih-DeCani alpha spending with $\phi=-4$. The first three analyses yield raw one-sided $p$-values of $0.003$, $0.020$, and $0.006$.

```r
alpha <- 0.025
information <- c(0.25, 0.50, 0.75, 1.00)
raw_p <- c(0.003, 0.020, 0.006)
result <- seqP(tvec = information, pvec = raw_p, phi = -4)
```

| Look | Information fraction | Raw $p$-value | Per-look inverted level | Sequential $p$-value |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 0.25 | 0.003 | 0.0936 | 0.0936 |
| 2 | 0.50 | 0.020 | 0.1960 | 0.0936 |
| 3 | 0.75 | 0.006 | 0.0205 | 0.0205 |
| 4 | 1.00 | NA | NA | 0.0205  |

The function finds the per-look inverted level by solving $\eta_\ell(\mu_\ell)=p_\ell$, where $\eta_\ell(\mu)$ is the raw $p$-value cutoff at look $\ell$ for a design with overall level $\mu$. Those levels are returned in `result$seqPvlraw`. The sequential $p$-value is their running minimum, returned in `result$seqPvl`.

At look 2, the sequential $p$-value stays at $0.0936$ because the second look would require a larger overall level to cross its boundary. At look 3, the sequential $p$-value drops to $0.0205$. This is the first value at or below $0.025$, so the trial rejects the null hypothesis at look 3. Equivalently, the raw $p$-value of $0.006$ is below the look-3 cutoff of approximately $0.00736$ at overall level $0.025$.

The trial stops for efficacy at look 3. Pass all four planned information fractions in `tvec` and only the three observed raw $p$-values in `pvec`. The entry for look 4 carries forward the look-3 value without a new test.





## Summary
Sequential $p$-values account for repeated testing across stages and provide a basis for adjusting for multiplicity across hypotheses. 
Applications include the graphical approach group sequential design by Zhao et al. (2025) and the weighted Simes group sequential design by Gou and Xi (2026).

## References
Liu, Q., & Anderson, K. M. (2008). On adaptive extensions of group sequential trials for clinical investigations. Journal of the American Statistical Association, 103 (484), 1621-1630.

Zhao, Y., Liu, Q., Sun, L. Z., & Anderson, K. M. (2025). Adjusted inference for multiple testing procedure in group-sequential designs. Biometrical Journal, 67 (1), e70020.

Gou, J., & Xi, D. (2026). Sequential $p$-value-based closed testing procedures using the weighted Simes test as the local test for multiple endpoints in group sequential designs and extensions. Technical Report.

## Citation
Jiangtao Gou (2026). "Statistis Toolbox: Sequential $p$-value." ASA Biopharmaceutical Section Scientific Working Group COMPASS Subteam 2 Phase 3 Clinical Development.  (https://github.com/ASA-BIOP-COMPASS/ST2_2_sequential_pvalue)

## License
GNU General Public License v3.0
