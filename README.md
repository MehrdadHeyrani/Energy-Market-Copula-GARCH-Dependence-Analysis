# Copula-GARCH Joint Dependence Analysis

## Power Hubs × Henry Hub (Natural Gas)

### Mehrdad Heyrani (https://www.linkedin.com/in/mehrdad-heyrani/)

This notebook models the **dependence structure** between each regional power hub and the Henry Hub natural gas benchmark, using a Copula-GARCH approach.

**Workflow**
1. **Marginals** — AR(1)-GARCH(1,1) with Student-t innovations per series; standardized residuals → PIT to U(0,1).
2. **Bivariate copulas** — for each *(Power Hub × Henry Hub)* pair, fit 9 families (Gaussian, Student-t, Gumbel, Frank, Clayton, Joe, Survival Gumbel, Survival Clayton, SJC) by MLE and select by **AIC/BIC**; report parameters, Kendall τ, and tail-dependence coefficients (λ_L, λ_U).
3. **Visual diagnostics** — empirical KDE, fitted copula density, and contour-over-scatter for each best-fit pair.
4. **Vine copulas** — C-vine, D-vine, R-vine on the full portfolio, compared by LogLik/AIC/BIC.

## Data Source
EIA Weekly Underground Storage data.
## Results Preview
```
════════════════════════════════════════════════════════════════════════
  DEPENDENCE ANALYSIS — SUMMARY
════════════════════════════════════════════════════════════════════════

  MARGINALS   AR(1)-GARCH(1,1)-t on 9 series; heavy tails
              throughout (Henry Hub ν≈3.1).
  PAIRWISE    Best copula per hub selected from 9 families by AIC:
    NYISO A      → Frank            τ=+0.57 λ_L=0.00 λ_U=0.00
    NYISO C      → Frank            τ=+0.56 λ_L=0.00 λ_U=0.00
    NYISO G      → Frank            τ=+0.53 λ_L=0.00 λ_U=0.00
    NYISO J      → Student-t        τ=+0.50 λ_L=0.44 λ_U=0.44
    Nepool MH    → Student-t        τ=+0.49 λ_L=0.42 λ_U=0.42
    PJM WH       → Frank            τ=+0.55 λ_L=0.00 λ_U=0.00
    ERCOT North  → Student-t        τ=+0.22 λ_L=0.30 λ_U=0.30
    SP15         → Student-t        τ=+0.32 λ_L=0.37 λ_U=0.37
  STRONGEST link to gas: NYISO A, NYISO C, NYISO G, NYISO J, Nepool MH, PJM WH, SP15 (τ>0.3).
  BEST VINE: R-vine (AIC -9330).
```
 <img src="ERCOT_HH.png" alt="" width="1500" align="center"/>

  <img src="MH_HH.png" alt="" width="1500" align="center"/>

  <img src="depence_structure.png" alt="" width="1500" align="center"/>

  <img src="Rvine_tree.png" alt="" width="1500" align="center"/>

  

```
 ══ R-vine — per-edge estimates ══
  tree edge                                     cop        par    par2    tau    utd    ltd
  ────────────────────────────────────────────────────────────────────────────────────────────
  1    NYG,HH                                   t         0.72    4.14   0.51  0.403  0.403
       NYA,SP                                   t         0.88    2.45   0.68  0.661  0.661
       NYJ,HH                                   t         0.71    3.25   0.50  0.438  0.438
       PJM,HH                                   t         0.73    3.63   0.52  0.438  0.438
       NYC,HH                                   t         0.74    3.98   0.53  0.432  0.432
       MSH,HH                                   t         0.69    3.42   0.49  0.418  0.418
       NYA,HH                                   t         0.75    3.66   0.54  0.458  0.458
       ERN,HH                                   t         0.32    2.00   0.21  0.303  0.303
  2    NYA,NYG | HH                             F         6.39    0.00   0.53    0.0    0.0
       SP,HH | NYA                              J180      1.08    0.00   0.04    0.0  0.101
       NYA,NYJ | HH                             G180      2.10    0.00   0.52    0.0  0.609
       NYA,PJM | HH                             F         7.92    0.00   0.60    0.0    0.0
       NYA,NYC | HH                             F         8.08    0.00   0.61    0.0    0.0
       NYA,MSH | HH                             G180      2.01    0.00   0.50    0.0  0.588
       NYA,ERN | HH                             G180      1.35    0.00   0.26    0.0  0.329
  3    NYG,PJM | NYA,HH                         G180      1.33    0.00   0.25    0.0  0.318
       NYC,SP | NYA,HH                          F         2.27    0.00   0.24    0.0    0.0
       NYJ,PJM | NYA,HH                         F         2.41    0.00   0.25    0.0    0.0
       NYC,PJM | NYA,HH                         G180      1.40    0.00   0.29    0.0   0.36
       NYC,MSH | NYA,HH                         F         2.46    0.00   0.26    0.0    0.0
       MSH,ERN | NYA,HH                         F         1.36    0.00   0.15    0.0    0.0
  4    NYC,NYG | NYA,PJM,HH                     F         1.69    0.00   0.18    0.0    0.0
       PJM,SP | NYA,NYC,HH                      F         1.28    0.00   0.14    0.0    0.0
       NYC,NYJ | NYA,PJM,HH                     F         1.61    0.00   0.17    0.0    0.0
       MSH,PJM | NYA,NYC,HH                     F         1.34    0.00   0.15    0.0    0.0
       NYC,ERN | NYA,MSH,HH                     G180      1.10    0.00   0.10    0.0  0.127
  5    NYG,NYJ | NYA,NYC,PJM,HH                 F         0.67    0.00   0.07    0.0    0.0
       NYJ,SP | NYA,NYC,PJM,HH                  F         0.92    0.00   0.10    0.0    0.0
       NYJ,MSH | NYA,NYC,PJM,HH                 F         1.03    0.00   0.11    0.0    0.0
       PJM,ERN | NYA,NYC,MSH,HH                 F         0.59    0.00   0.07    0.0    0.0
  6    NYG,SP | NYA,NYC,NYJ,PJM,HH              F         0.52    0.00   0.06    0.0    0.0
       MSH,SP | NYA,NYC,NYJ,PJM,HH              N         0.13    0.00   0.08    0.0    0.0
       NYJ,ERN | NYA,NYC,MSH,PJM,HH             F         0.64    0.00   0.07    0.0    0.0
  7    NYG,MSH | NYA,NYC,NYJ,PJM,SP,HH          F         0.40    0.00   0.04    0.0    0.0
       ERN,SP | NYA,NYC,NYJ,MSH,PJM,HH          G         1.01    0.00   0.01  0.014    0.0
  8    NYG,ERN | NYA,NYC,NYJ,MSH,PJM,SP,HH      F         0.40    0.00   0.04    0.0    0.0
  ─────────────────────────────────────────────────────────────────────
  R-vine     logLik=4708.80   AIC=-9329.59   BIC=-9098.91

```



