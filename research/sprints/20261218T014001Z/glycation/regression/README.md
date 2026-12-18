# B07b · What if the published regression used natural logs?

**18 December 2026 · 06:18–06:30 UTC · AI-assisted, preliminary.** [Primary report and raw-moment analysis](../README.md) · [Jerg, Ulm 2013, printed pp. 15–19 and 24](https://oparu.uni-ulm.de/bitstreams/d9f3bf5e-8924-4212-9b8c-37d8563ab2e7/download)

**The fitted scale is the most useful missing detail.** Under one plausible specification, excluding all reported diabetes still leaves mean serum CML at least 11.25 ng/mL higher in the population controls. Without that specification the raw table leaves room for a near tie. Neither result settles biological relevance. Blood collection time, age, control selection and calendar year differ.

| Conditional calculation | Minimum EMIL minus SBMA mean after exclusions |
|---|---:|
| Table 2 alone, SD divisor 52 | 0.248 ng/mL to shown precision |
| Table 2 alone, allow divisor 53 | −0.202 ng/mL to shown precision |
| Add only the interpretation of the univariate slope as a difference in mean natural logs | >1.79 ng/mL |
| Add the specific OLS and test assumptions below | >11.25 ng/mL and a geometric mean ratio >1.019 |

**Why this question arose.** The raw difference is 47.4 ng/mL. Table 3 reports a coefficient of −0.08459 with p=.0277 for SBMA versus EMIL. A natural-log approximation from the means and variances is close. The earlier analysis also found that the adjusted and simple coefficients approximately reconcile. Before checking Tables 3–4 again we expected a simple diabetes coefficient. The source gives only an adjusted one. That failed route led to these conditional bounds. All model-dependent results here came after seeing the summaries.

Methods §2.3 identifies SAS 9.2. The [PROC MEANS reference](https://support.sas.com/documentation/cdl/en/proc/61895/HTML/default/a000146729.htm), VARDEF option, gives the default as DF, divisor n−1. The procedure and options actually used for Table 2 are unknown. There is no clear statement of a log transformation. A different outcome, coding, set of observations, reporting error or model could invalidate the added constraints.

## First calculation, without p-values, the box plot or the adjusted model

Let S and E denote the SBMA and EMIL groups, 53 each. Let a and b be their arithmetic means after excluding 7 and 1 respectively. Assume positive concentrations. Treat printed means and SDs as rounded within 0.05 and coefficients within 0.000005. To allow either SD convention use the larger total sum of squared deviations.

1. From [the two-group variance inequality](../README.md), a ≤ A = 475.25 + 81.05√(7/46) and b ≥ B = 522.55 − 114.55/√52.
2. Suppose b−a ≤ q = 1.79. Then a ≥ B−q and b ≤ A+q. The full S mean of log concentrations is at most
   $$[46\log l + 7\log((53\cdot475.25-46l)/7)]/53,\qquad l=B-q.$$
   This applies Jensen's inequality separately to retained and excluded observations. The expression decreases in l above the full mean.
3. The E retained sum of squares about b is at most $U=53(114.55)^2-53\cdot52(522.55-A-q)^2$. All retained values are at least $L=B-\sqrt{51U/52}>0$. Put $C=(L/B-1-\log(L/B))/(L-B)^2$. For each retained x,
   $$\log x\ge \log b+(x-b)/b-C(x-b)^2.$$
   The magnitude of the second-order integral remainder divided by the squared deviation is largest at b=B and x=L. The linear terms sum to zero.
4. The excluded E total is fixed given b and the full arithmetic mean. The full E log mean is therefore at least $[52\log B+\log(53\cdot522.55-52B)-CU]/53$. The first two terms increase with b below the full mean. The lower bound on the difference of mean logs is **0.084748**. It exceeds 0.084595, the largest allowed slope magnitude. Thus the supposition fails.

This argument requires only a common-sample difference in mean natural logs, plus the reported raw moments and counts. The assumption matters more than the exact numerical boundary.

## Adding information from the adjusted diabetes coefficient

Assume unweighted ordinary least squares with an intercept on log concentration, binary indicators, complete observations, ordinary two-sided t tests and the four additional variables printed in Table 4. These are age, BMI, diabetes and smoking. The Methods also mention height and weight. If they entered this fit, do not use this calculation. Allow p-values to vary by 0.00005 in either direction.

**Step 1.** Let δ be the unadjusted mean log difference E−S. Let V be the total sum of squares of log concentration about its two group means. In the simple regression, $V=104(53/2)(\delta/t)^2$. Using the printed p, **3.9523 < V < 3.9585**. For the adjusted diabetes slope −0.09265 and p=.2107, the SE is at most 0.073560 using 100 residual degrees of freedom.

**Step 2.** Center each variable within its group. Let d be centered diabetes and y centered log concentration. Write $y=\beta_d d+z+e$ where z is the contribution of the other three centered covariates and e the residual. The squared norm $D=d'd=374/53$. By the triangle inequality,

$$
\|z\|\le K=0.001105\sqrt{53(10.75^2+14.95^2)}+
0.008965(4.55)\sqrt{106}+0.009485\sqrt{760/53}.
$$

The final term uses the smoking counts of 5 and 13. The residual sum of squares of d after projection on the other covariates is at least r, initially zero. Then $|d'z|\le K\sqrt{D-r}$. Put $c=0.092655$. An upper bound on the fitted within-group sum of squares is $F=c^2D+K^2+2cK\sqrt{D-r}$. The usual variance formula for the diabetes coefficient now improves the lower bound,

$$
r\leftarrow\max\left(r,\frac{V_{\min}-F}{100\,SE_{\max}^2}\right).
$$

Eight iterations give r ≥ 6.3432. Since the residual is orthogonal to d, the centered sum of the excluded log values $d'y$ is at least $J=-cD-K\sqrt{D-r}$, about −1.164. No independence between diabetes and the covariates is assumed.

**Step 3.** Bound the S mean log concentration from below by h. Its E counterpart exceeds it by δ. For centered log deviations u, $\exp(u)\le1+u+C_i u^2$ if $u\le t_i$ and $C_i=(\exp(t_i)-1-t_i)/t_i^2$. This follows from the exponential's increasing second derivative. Initially both groups can use $t_i=\sqrt{52V_{\max}/53}$. Sum the two inequalities after dividing each by its own curvature constant. A valid lower bound is

$$
h=\log\frac{475.15/C_S+522.55\exp(-0.084595)/C_E}
{1/C_S+1/C_E+V_{\max}/53}.
$$

The largest possible concentrations under the raw moments are bounded by $X_S=475.25+81.05\sqrt{52}$ and $X_E=522.65+114.55\sqrt{52}$. Update $t_S=\log X_S-h$ and $t_E=\log X_E-h-0.084585$, and repeat six times, retaining the better bound. This gives h ≥ 6.14326.

**Step 4.** The excluded log total is at least $J+8h+0.084585$. Use $X_E$ to bound the excluded E contribution, and the arithmetic–geometric mean inequality for the excluded S sum. This yields the final arithmetic difference bound

$$
\frac{53\cdot522.55-X_E}{52}
-\frac{53\cdot475.25-7\exp((J+8h+0.084585-\log X_E)/7)}{46}.
$$

The retained mean log difference is at least $0.084585+J/46-(1/46+1/52)(\log X_E-h-0.084585)$. These are conservative inequalities on two groups. There is no reconstruction of individual measurements or subgroup p-value.

## Could the regression summaries even fit?

A numerical check found positive definite within-group covariate cross-product matrices compatible with the five printed slope tests to relative tolerance 0.000001 under both SD conventions, allowing rounding. It tries all possible counts of the joint binary indicators as needed. For a within-group covariate cross-product matrix W, slope vector β and group differences v, it uses residual variance $(V-\beta'W\beta)/100$. The four additional slope variances multiply that variance by the corresponding diagonal of $W^{-1}$. The adjusted group variance uses $2/53+v'W^{-1}v$. The simple slope must equal the adjusted group slope plus $v'\beta$.

This is a **necessary consistency check**. Matching aggregate equations does not establish existence of a dataset meeting every condition, validate the natural-log assumption, prove the reported tests used this method or identify any participant. The main inequalities hold for any data meeting their stated assumptions.

Run Python with NumPy and SciPy in this directory. [bounds.py](bounds.py) writes [the numerical checks](bounds.csv), including a reduced-precision cross-check. [consistency.py](consistency.py) runs the covariance check with a fixed seed. Changing software versions may affect numerical search.

~~~sh
python3 -B bounds.py
python3 -B consistency.py
~~~

**Current impact 4/10** for a specific historical comparison. High confidence in the algebra conditional on specification, low in biological attribution. The analyst's next check is the outcome transformation, coding, analysis n and exact model formula, followed by the aggregate contrast among those without reported diabetes. A contemporaneous assay comparison would be more informative biologically than further refinement of the conditional bounds.
