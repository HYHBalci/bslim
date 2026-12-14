"""Build the report source after summarize.py and the numerical audit finish."""
import csv
import json
from collections import Counter
from pathlib import Path
import numpy as np
from summarize import HERE,OUT,SCENARIOS,LABELS,METHODS,NAMES


def load(name):
    with (OUT/name).open(newline="",encoding="utf-8") as f: return list(csv.DictReader(f))


def main():
    rows=load("comparison.csv");fits=load("fitted_priors_and_diagnostics.csv");audit=load("quadrature_audit.csv")
    data={(r["scenario"],r["method"]):r for r in rows}
    n=lambda s,m,k: float(data[s,m][k])
    pp=lambda x:f"{100*x:.1f}"
    num=lambda x:f"{x:.3f}"
    head=r"""\documentclass[11pt,a4paper]{article}
\usepackage[T1]{fontenc}
\usepackage{lmodern,microtype,booktabs,tabularx,array,amsmath,xcolor,fancyhdr}
\usepackage[top=22mm,bottom=21mm,left=22mm,right=22mm,headheight=14pt]{geometry}
\usepackage[hidelinks]{hyperref}
\definecolor{ink}{HTML}{16465A}
\pagestyle{fancy}\fancyhf{}\lhead{\small Native B-SLIM development pilot}\rhead{\small Intervals after selection}\cfoot{\small\thepage}
\setlength{\parskip}{5pt}\setlength{\parindent}{0pt}
\newcommand{\head}[1]{{\Large\bfseries\color{ink}#1}\par}
\newcommand{\sub}[1]{\par\addvspace{4pt}{\large\bfseries\color{ink}#1}\par}
\begin{document}
\head{How reliable are the intervals we would report?}
\textbf{Native pilot results.} We simulated 50 randomized trials in each of six primary settings (300 trials), plus 50 exact-zero controls. Each trial had 400 participants. Original B-SLIM nominated the 20 highest posterior-mean profiles once. Every method reported intervals for exactly those profiles. The false coverage-statement rate (FCR) estimates the fraction of reported intervals missing the true profile CATE. Width is in synthetic outcome units. Both quantities are averaged across trials.

\textbf{Scope correction.} This pilot tests restricted mixture fits with direct evidence optimization. Mark's email proposes an iterative posterior-update, sampling and maximum-likelihood procedure estimating mixture locations, spreads and proportions. That full procedure remains to be evaluated.
"""
    def main_table(label,key,format_fn):
        lines=[r"\sub{"+label+r"}",r"\begin{center}\small\begin{tabular}{@{}lrrrrrrr@{}}\toprule",
               r"Truth & B-SLIM & Band & Fixed & Weight & Both & Signed & Capped\\\midrule"]
        for sc in SCENARIOS:
            lines.append(LABELS[sc]+" & "+" & ".join(format_fn(n(sc,m,key)) for m in METHODS)+r"\\")
        lines.append(r"\bottomrule\end{tabular}\end{center}")
        return "\n".join(lines)
    text=head+main_table("Selected FCR (percent; nominal credible intervals 95\\%)","fcr",pp)
    text+=main_table("Mean width on the same selected profiles","width",num)
    text+=r"""
\textbf{Column guide.} B-SLIM uses its original equal-tailed intervals. Band is the historical two-sided 95\%-assurance, 90\%-content band computed on the entire finite panel. Fixed uses $p=.5$ and broad SD $s=1$. Weight estimates only $p$. Both estimates $p$ and $s$. Signed estimates three proportions. Capped estimates $p$ at fixed $s=1$ subject to $p\le .8$. The band has its own whole-panel posterior interpretation. Its selected-profile FCR and width are measured here under the same reporting rule as every other method.

\textbf{How to read the rows.} In the two smooth settings, treatment effect is $b+.45x_1+.35x_2$ with $b=.6$ or $1.0$. Weak and exact-zero truths are constant. The rare marker occurs in 5\% of patients. Rare benefit has effect $1.8C$; rare harm has $1+.45x_1+.35x_2-2C$. We estimate count FCR among 20 distinct nominated profiles. The accompanying CSV also reports population-weighted results.

\textbf{Interpretation.} Every tested replacement prior raised the miss rate for rare beneficiaries. The existing tolerance band had fewer misses and wider intervals in every setting. These findings describe the coded variants. Ordinary B-SLIM itself exceeded 5\% selected FCR in several settings.

\newpage\head{What changes when the prior is learned?}
\sub{Paired change in FCR versus ordinary B-SLIM}
Values below are percentage points, with pointwise 95\% Monte Carlo intervals from 10,000 paired whole-trial bootstrap resamples. Negative changes mean fewer missed effects. These intervals quantify simulation uncertainty in the difference. Fifty trials per truth are development evidence.
\begin{center}\small\begin{tabular}{@{}lrrr@{}}\toprule
Truth & Band & Learn both & Signed\\\midrule
"""
    for sc in SCENARIOS:
        line=[]
        for m in ("tolerance","free","signed"):
            line.append(f"{n(sc,m,'delta_fcr')*100:+.1f} [{n(sc,m,'delta_fcr_lo')*100:+.1f}, {n(sc,m,'delta_fcr_hi')*100:+.1f}]")
        text+=LABELS[sc]+" & "+" & ".join(line)+r"\\"+"\n"
    text+=r"""\bottomrule\end{tabular}\end{center}
\sub{Rare beneficiaries and harmful profiles}
For the rare-benefit setting, the denominator below counts all nominated reports with true effect above 1.2. In the reversal, a newly missed harmful effect is one whose original B-SLIM interval covered and whose revised interval missed. Each trial counts once for the event of at least one such miss.
\begin{center}\small\begin{tabular}{@{}lrrr@{}}\toprule
Method & Misses / benefit reports & Miss rate (\%) & Trials with a new harm miss\\\midrule
"""
    for m in METHODS:
        r=data["rarebenefit",m]; h=data["rareharm",m]
        risk=pp(float(r["high_miss_rate"])) if r["high_miss_rate"] else "---"
        text+=f"{NAMES[m]} & {r['miss_selected_high']} / {r['selected_high']} & {risk} & {h['any_new_harm']} / {h['trials']}"+r"\\"+"\n"
    anyharm=data["rareharm","ordinary"]["selected_harm"]
    text+=r"\bottomrule\end{tabular}\end{center}"+f"\nAcross reversal trials, {anyharm} nominated reports had true CATE below zero. A zero denominator leaves conditional harmful-profile coverage unassessed. Zero events in 50 trials still give a one-sided 95\\% exact upper limit of 5.82\\% for a trial-level event.\n"
    text+=r"""\sub{What the learned weights mean}
In each simulated trial we fit one shared fraction $p$ on the narrow $N(0,.1^2)$ component. The broad $N(0,s^2)$ component receives $1-p$. For each profile $i$, integrate the same profile likelihood under each component to obtain its evidence, $a_i$ (narrow) and $b_i$ (broad). Choose the mixture that gives the largest
\[
  \sum_i w_i\log\{p\,a_i+(1-p)b_i\}.
\]
Here $w_i$ is the profile's prespecified population share. It tells us how much that profile counts when fitting the shared prior. The $w_i$ are fixed. The fitted $p$ determines the starting odds for every profile. Dependence through the same trial makes this a composite criterion. The signed version estimates three fractions for component means $(-1,0,1)$ and SDs $(.75,.1,.75)$.

\newpage\head{Implementation, checks and limits}
\sub{One fitted treatment surface per trial}
The pinned native package 0.1.1.9005 (commit \texttt{5ea43ee}) fitted the randomized continuous outcome. Treatment was $A-.5$; ten trees modeled prognosis. All arms used the same main-effects design, outcomes and original posterior. Four separately seeded chains used 500 warm-up iterations and initially 1,000 retained draws each. Chain lengths doubled up to 8,000 if needed. We required split rank-normalized and folded $\widehat R<1.01$ and bulk and tail ESS above 400 for each coefficient and every target contrast. We used 100 equal grid profiles, crossed with both marker states for the rare settings. Empirical Bayes used the .95/.05 population shares in those settings; the primary count-based FCR gave each of the 20 reports one vote.

"""
    ex=json.loads((OUT/"weight_example.json").read_text())
    ex_text=(f"In the first rare-benefit trial, the learned narrow-component prior weight was "
             f"{100*ex['population_narrow_prior']:.1f}\\%. For its top-ranked profile, the evidence favored "
             f"the broad component {ex['broad_to_narrow_relative_evidence']:.0f} to 1. Its posterior narrow-component "
             f"probability was {100*ex['profile_narrow_posterior']:.1f}\\%. Its true CATE was 1.8. "
             "These probabilities refer to a near-zero component with nonzero spread.\n")
    trial_metrics=load("paired_trial_metrics.csv")
    all_narrow={r["id"] for r in fits if r["scenario"]=="rarebenefit" and float(r["p_free"])==1}
    boundary_rows=[r for r in trial_metrics if r["id"] in all_narrow and r["method"]=="free"]
    misses=sum(int(r["miss_selected_high"]) for r in boundary_rows)
    reported=sum(int(r["selected_high"]) for r in boundary_rows)
    ex_text+=(f"In {len(all_narrow)} of the 50 rare-benefit trials the fitted $p$ reached 1. "
              f"The broad component then received zero weight, and {misses} of the {reported} "
              "selected intervals in those trials missed the true effect.\n")
    text=text.replace(r"\newpage\head{Implementation",ex_text+"\n"+r"\newpage\head{Implementation")
    passed=sum(f["valid"]=="True" for f in fits)
    counts=Counter(int(f["keep"]) for f in fits)
    stats=", ".join(f"{k:,} draws in {v} trials" for k,v in sorted(counts.items()))
    text+=f"Across primary and control trials, {passed}/350 passed the shared fit diagnostics. Retained draws per chain: {stats}. Primary summaries use valid shared fits; the CSV supplies worst-case FCR bounds for any shared diagnostic failures.\n"
    text+=r"""
\sub{How the marginal prior was replaced}
We evaluated each original CATE's marginal prior from its induced Gaussian scale mixture (unregularized $N(0,10^2)$ intercept, residual-scale-adjusted half-Cauchy main slopes). Conditional on the native forest, local scales and residual variance, the treatment coefficients are jointly Gaussian. Averaging that conditional contrast density preserves the original marginal and integrates substantially more of the tails than simply counting rare draws. We multiply the original marginal posterior by the revised-to-original prior density ratio and integrate the updated CDF to obtain its 2.5th and 97.5th percentiles. Fixed shapes or common mixture hyperparameters are fitted once per panel; the original beta draws alone determine nomination. The free slab SD was optimized over $[.25,4]$ with a log grid and local refinement. The exact point mass at zero belongs to the later sensitivity study.
"""
    text+="\nThe first quadrature audit found discrepancies of .062 and .013 units for two endpoints in the rare-benefit setting. We recomputed that entire setting with a finer evidence grid and unbinned conditional densities on every selected profile. The same subjects, draws, reporting sets, prior families and objective were used.\n"
    err=np.array([float(r["numerical_endpoint_error"]) for r in audit])
    half=np.array([float(r["fixed_prior_halfchain_endpoint_gap"]) for r in audit])
    text+=f"\nA separate presimulation checked low-, medium- and high-uncertainty profiles. In a second audit we checked {len(audit)} method/profile intervals, using nomination ranks 1, 10 and 20 in replicates 1, 25 and 50 of every setting. The finer, direct conditional-density integration used an independent prior bank. Median and maximum absolute endpoint discrepancies were {np.median(err):.4f} and {max(err):.4f} units ({sum(err>.01)} above .01). With the fitted prior fixed, comparing two independent pairs of chains gave a median maximum-endpoint gap of {np.median(half):.3f} units and a 95th percentile of {np.quantile(half,.95):.3f}. Numerical integration accuracy and finite-chain precision are separate quantities.\n"
    text+=r"""
\sub{Scope of the inference}
Results describe a finite grid of conditional \emph{average} treatment effects in these synthetic trials. The prior is learned in each trial and the true effects are used only for scoring. The same prior component can help near-zero profiles and hurt rare genuine beneficiaries. Assess the rare-stratum denominator, rescues and new misses before treating a shorter interval as an improvement. The development study does not establish uniform FCR control or clinical-trial performance. The source bundle includes the per-trial comparisons and the intervals on every nominated profile.
\end{document}
"""
    (OUT/"native-pilot-results.tex").write_text(text,encoding="utf-8")


if __name__=="__main__": main()
