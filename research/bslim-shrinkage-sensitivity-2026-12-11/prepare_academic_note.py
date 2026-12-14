"""Generate a methods/results note from the completed B-SLIM refit experiment."""

import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
import numpy as np


HERE = Path(__file__).resolve().parent
RESULTS = HERE / "full-refit-results"
ROOT = HERE.parents[1]
SCALES = (.5, 1, 2, 4, 8)
SCENARIOS = (
    ("aligned06", "Smooth 0.60", r"0.60+0.45x_1+0.35x_2", .60,
     "Linear heterogeneity crossing zero"),
    ("aligned10", "Smooth 1.00", r"1.00+0.45x_1+0.35x_2", 1.,
     "Positive linear heterogeneity"),
    ("weak005", "Weak 0.05", r"0.05", .05, "Constant small positive effect"),
    ("weak022", "Weak 0.22", r"0.22", .22, "Constant positive effect"),
    ("rarebenefit", "Rare benefit", r"1.80C", .09, "Zero common-group effect and rare benefit"),
    ("rareharm", "Rare harm", r"1.00+0.45x_1+0.35x_2-2.00C", .90,
     "Positive common-group effects and rare harm"),
    ("zero", "Exact zero", r"0", 0., "Global null"),
)


def load_csv(name):
    with (RESULTS / name).open(newline="", encoding="utf-8") as stream:
        return [{key: value if key == "scenario" else None if value == "" else float(value)
                 for key, value in row.items()} for row in csv.DictReader(stream)]


def truth(scenario, x1, x2, indicator=0):
    if scenario == "aligned06":
        return .60 + .45*x1 + .35*x2
    if scenario == "aligned10":
        return 1. + .45*x1 + .35*x2
    if scenario == "weak005":
        return np.full_like(x1, .05)
    if scenario == "weak022":
        return np.full_like(x1, .22)
    if scenario == "rarebenefit":
        return np.full_like(x1, 1.8*indicator)
    if scenario == "rareharm":
        return 1. + .45*x1 + .35*x2 - 2*indicator
    if scenario == "zero":
        return np.zeros_like(x1)
    raise ValueError(scenario)


def check_scenarios():
    for offset, (scenario, _, _, ate, _) in enumerate(SCENARIOS):
        original = json.loads((ROOT / "tmp" / "mark-eb-issue-5" / f"fit-{7001+offset}.json").read_text())
        h = np.asarray(original["H"])
        indicator = h[:, 3] if h.shape[1] == 4 else 0
        calculated = truth(scenario, h[:, 1], h[:, 2], indicator)
        assert np.max(np.abs(calculated - original["truth"])) < 1e-12
        assert abs(np.asarray(original["w"]) @ calculated - ate) < 1e-12


def scenario_figure():
    plt.rcParams.update({"font.family": "serif", "font.serif": ["DejaVu Serif"],
                         "font.size": 9, "axes.spines.top": False, "axes.spines.right": False,
                         "pdf.fonttype": 42})
    coordinates = np.linspace(-1, 1, 151)
    x1, x2 = np.meshgrid(coordinates, coordinates)
    panels = (("aligned06", 0, "Smooth 0.60"), ("aligned10", 0, "Smooth 1.00"),
              ("weak005", 0, "Weak 0.05"), ("weak022", 0, "Weak 0.22"),
              ("rarebenefit", 0, "Rare benefit, C=0 (95%)"),
              ("rarebenefit", 1, "Rare benefit, C=1 (5%)"),
              ("rareharm", 0, "Rare harm, C=0 (95%)"),
              ("rareharm", 1, "Rare harm, C=1 (5%)"), ("zero", 0, "Exact zero"))
    fig, axes = plt.subplots(3, 3, figsize=(7.1, 6.05), layout="constrained")
    norm = TwoSlopeNorm(vmin=-1.8, vcenter=0, vmax=1.8)
    for index, (ax, (scenario, indicator, title)) in enumerate(zip(axes.flat, panels)):
        z = truth(scenario, x1, x2, indicator)
        surface = ax.imshow(z, origin="lower", extent=(-1, 1, -1, 1), cmap="RdBu", norm=norm,
                            interpolation="nearest", aspect="equal")
        if z.min() < 0 < z.max():
            ax.contour(x1, x2, z, levels=[0], colors="#333333", linewidths=.6)
        ax.set_title(title, fontsize=9)
        ax.set_xticks([-1, 0, 1])
        ax.set_yticks([-1, 0, 1])
        if index % 3 == 0:
            ax.set_ylabel(r"$x_2$")
        if index >= 6:
            ax.set_xlabel(r"$x_1$")
    colorbar = fig.colorbar(surface, ax=axes, fraction=.026, pad=.025, ticks=[-1.8, -.9, 0, .9, 1.8])
    colorbar.set_label("True CATE")
    fig.savefig(RESULTS / "scenario-surfaces.pdf", bbox_inches="tight")
    fig.savefig(RESULTS / "scenario-surfaces.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def table_tex(caption, headers, rows, small=False):
    size = r"\footnotesize" if small else r"\small"
    lines = [r"\begin{center}", r"\begin{minipage}{\textwidth}",
             r"\refstepcounter{table}\textbf{Table \thetable. " + caption + "}",
             r"\par\vspace{4pt}", size, r"\setlength{\tabcolsep}{4pt}",
             r"\begin{tabular*}{\textwidth}{@{\extracolsep{\fill}}l" + "r"*(len(headers)-1) + "@{}}",
             r"\toprule", " & ".join(headers) + r" \\", r"\midrule"]
    lines.extend(" & ".join(row) + r" \\" for row in rows)
    lines += [r"\bottomrule", r"\end{tabular*}", r"\end{minipage}", r"\end{center}"]
    return "\n".join(lines)


def main():
    check_scenarios()
    scenario_figure()
    trials = load_csv("trial-metrics.csv")
    summary = load_csv("scenario-results.csv")
    differences = load_csv("paired-differences.csv")
    assert len(trials) == 1750 and len(summary) == 35
    means = {(row["scenario"], row["scale"]): row for row in summary}
    paired = {(row["scenario"], row["scale"]): row for row in differences}
    cells = []
    tables = {}
    for metric, caption in (("top_fcr", r"Coverage of 95\% credible intervals on the fixed top 20, percent (MCSE)."),
                            ("fdr", "Directional FDR on the full reporting grid, percent (MCSE)."),
                            ("rare_fcr", "Coverage within the rare group, percent (MCSE).")):
        tex_rows, md_rows = [], []
        for scenario, label, *_ in SCENARIOS:
            if metric == "rare_fcr" and scenario not in ("rarebenefit", "rareharm"):
                continue
            row, md_row = [label], [label]
            for scale in SCALES:
                values = np.asarray([trial[metric] for trial in trials
                                     if trial["scenario"] == scenario and trial["scale"] == scale])
                assert len(values) == 50 and np.isfinite(values).all()
                assert abs(values.mean() - means[scenario, scale][metric]) < 1e-12
                if metric in ("top_fcr", "rare_fcr"):
                    values = 1 - values
                mean = 100 * values.mean()
                mcse = 100 * values.std(ddof=1) / np.sqrt(len(values))
                row.append(f"{mean:.1f} ({mcse:.1f})")
                md_row.append(f"{mean:.1f} ({mcse:.1f})")
                metric_name = {"top_fcr": "top20_coverage", "fdr": "directional_fdr",
                               "rare_fcr": "rare_group_coverage"}[metric]
                cells.append({"scenario": scenario, "scale": scale, "metric": metric_name,
                              "trials": 50, "estimate_percent": mean, "mcse_percentage_points": mcse})
            tex_rows.append(row)
            md_rows.append(md_row)
        headers = ["Scenario"] + [rf"$a={scale:g}$" for scale in SCALES]
        tables[metric] = table_tex(caption, headers, tex_rows)
        md = ["| Scenario | 0.5 | 1 | 2 | 4 | 8 |", "| --- | ---: | ---: | ---: | ---: | ---: |"]
        md.extend("| " + " | ".join(row) + " |" for row in md_rows)
        tables[f"{metric}_md"] = "\n".join(md)
    for metric, caption in (("top_fcr", r"Paired coverage change from scale 1, percentage points [95\% interval]."),
                            ("fdr", r"Paired FDR change from scale 1, percentage points [95\% interval].")):
        rows = []
        for scenario, label, *_ in SCENARIOS:
            row = [label]
            for scale in (.5, 2, 4, 8):
                result = paired[scenario, scale]
                value, lo, hi = (result[key] for key in (metric, f"{metric}_lo", f"{metric}_hi"))
                if metric == "top_fcr":
                    value, lo, hi = -value, -hi, -lo
                formatted = [0. if abs(number) < .0005 else number*100 for number in (value, lo, hi)]
                row.append(rf"${formatted[0]:+.1f}\,[{formatted[1]:.1f},{formatted[2]:.1f}]$")
            rows.append(row)
        tables[f"paired_{metric}"] = table_tex(caption, ["Scenario"] +
                                               [rf"$a={scale:g}$" for scale in (.5, 2, 4, 8)], rows, small=True)
    scenario_rows = []
    for _, label, formula, ate, _ in SCENARIOS:
        scenario_rows.append([label, f"${formula}$", f"{ate:.2f}"])
    tables["scenarios"] = table_tex("Prespecified CATE functions and population average treatment effects.",
                                   ["Scenario", r"True CATE $\tau(x)$", "ATE"], scenario_rows)
    template = r"""\documentclass[10pt,a4paper]{article}
\usepackage[T1]{fontenc}
\usepackage{lmodern}
\usepackage[margin=1.8cm]{geometry}
\usepackage{amsmath,amssymb,booktabs,graphicx,array,xcolor,hyperref,microtype}
\hypersetup{colorlinks=true,urlcolor=blue,pdftitle={B-SLIM scale sensitivity simulation}}
\setlength{\parindent}{0pt}
\setlength{\parskip}{5pt}
\setlength{\abovedisplayskip}{5pt}
\setlength{\belowdisplayskip}{5pt}
\newcommand{\E}{\mathbb{E}}
\newcommand{\Prb}{\mathbb{P}}
\begin{document}
\begin{center}
{\Large\bfseries Sensitivity of B-SLIM inference to the local half-Cauchy scale}\par
\vspace{4pt}
{\normalsize Simulation methods and complete-refit results}\par
{\small 11 December 2026}
\end{center}

\section*{Simulation design}
The experiment assessed whether changing the local half-Cauchy scale materially changes CATE posteriors, credible-interval coverage and directional false discovery rates in a low-dimensional treatment model. Seven scenarios contributed 50 independent datasets each. Each dataset contained $n=400$ patients, giving 350 datasets. All five scales $a\in\{0.5,1,2,4,8\}$ were fitted on each dataset, giving 1,750 complete B-SLIM fits. Identical datasets were used across scales.

For patient $i$, outcomes were generated by
\begin{equation}
Y_i=0.4X_{1i}-0.3X_{2i}+(A_i-0.5)\tau(X_i)+\varepsilon_i,
\qquad A_i\sim\operatorname{Bernoulli}(0.5),\quad \varepsilon_i\sim N(0,1).
\end{equation}
Treatment assignment and noise were independent of the covariates and each other. Thus $\tau(x)=\E[Y\mid A=1,X=x]-\E[Y\mid A=0,X=x]$. Positive treatment effects are labeled benefit and negative effects harm in this simulation.

The continuous covariates were generated using independent $X_{1i},U_i\sim U[-1,1]$, $B_i\sim\operatorname{Bernoulli}(0.8)$ and $Z_i\sim N(0,1)$, with
\begin{equation}
X_{2i}=\begin{cases}
\operatorname{clip}_{[-1,1]}(X_{1i}+0.1Z_i),& B_i=1,\\
U_i,&B_i=0.
\end{cases}
\end{equation}
This construction places 80\% of observations near the diagonal $X_2=X_1$, creating correlated predictors. In the two rare-group scenarios, an independent indicator $C_i\sim\operatorname{Bernoulli}(0.05)$ was added. The rare group therefore contained 20 patients in expectation, approximately 10 per randomized arm.

@@SCENARIOS@@

The population ATE is $\E[\tau(X)]$. Both continuous covariates have mean zero, and $\E[C]=0.05$. In Smooth 0.60, effects range from $-0.20$ to $1.40$ over the covariate support. Smooth 1.00 has effects from $0.20$ to $1.80$. Rare benefit has effects zero when $C=0$ and $1.80$ when $C=1$. Rare harm has effects from $0.20$ to $1.80$ when $C=0$, and from $-1.80$ to $-0.20$ when $C=1$. The weak and exact-zero scenarios assess calibration under constant treatment effects while the fitted model estimates treatment-modifier slopes.

\newpage
\section*{True treatment-effect surfaces and fitting procedure}
\begin{center}
\includegraphics[width=.94\textwidth]{scenario-surfaces.pdf}
\end{center}
{\small\textbf{Figure 1. True CATE surfaces.} All panels use a common color scale. The two rare-group scenarios are shown separately for $C=0$ and $C=1$, with their population probabilities in the panel titles. The black contour in Smooth 0.60 marks zero treatment effect.}

B-SLIM represented the treatment effect as $\tau_\beta(x)=\beta_0+x^\top\beta$ and used a ten-tree prognostic forest. There were two fitted treatment-modifier slopes in the ordinary scenarios and three in the rare-group scenarios, together with the treatment intercept. Priors were
\begin{equation}
\beta_0\sim N(0,10^2),\quad
\beta_j\mid\sigma,\lambda_j\sim N(0,\sigma^2\lambda_j^2),\quad
\lambda_j\sim C^+(0,a),\quad
\sigma^2\sim\operatorname{IG}(1,0.001).
\end{equation}
Here $C^+(0,a)$ denotes a half-Cauchy distribution with scale $a$. The inverse-gamma density for $\sigma^2$ is proportional to $(\sigma^2)^{-2}\exp(-0.001/\sigma^2)$. Covariates were used in their native coding, the known propensity was 0.5, and the treatment model contained main effects. Outcomes were centered within each dataset before fitting.

An explicit C++ argument set the local half-Cauchy scale in every treatment update. Each fit used fresh MCMC chains updating the forest, treatment coefficients, local scales and residual variance. Four chains used 500 burn-in iterations each. Retained lengths were 1,000 per chain in 1,618 fits, 2,000 in 128 fits and 4,000 in four fits. All coefficient and reporting-profile CATE checks satisfied split rank-normalized/folded $\widehat R<1.01$ and bulk/tail ESS greater than 400. The slower local-scale diagnostics are reported separately in the accompanying data. Scale-1 chain prefixes agreed with the original archive to within $10^{-12}$ across all 350 datasets.

\newpage
\section*{Evaluation and primary results}
The reporting grid comprised ten equally spaced values of each continuous covariate over $[-1,1]$, giving 100 profiles. In rare-group scenarios the grid was evaluated at both $C=0$ and $C=1$, giving 200 profiles. Coverage was assessed on the 20 profiles with the highest original scale-1 posterior means. Their identities were frozen across scales. If $S_r$ is this set and $I_{r,a,j}$ is a 95\% equal-tailed credible interval, estimated coverage was
\begin{equation}
\widehat{\mathrm{Coverage}}_a=\frac{1}{50}\sum_{r=1}^{50}
\frac{1}{20}\sum_{j\in S_r}\mathbf{1}\{\tau(x_j)\in I_{r,a,j}\}.
\end{equation}
The corresponding FCR is one minus coverage.

Directional discoveries were evaluated on the complete reporting grid. For each profile, the declared direction was its more probable posterior sign, with error probability $q_j=\min\{\Prb(\tau_j>0\mid Y),\Prb(\tau_j<0\mid Y)\}$. Profiles were ordered by $q_j$, and the largest prefix with mean error probability at most 0.05 was declared. For dataset $r$, let $R_{r,a}$ count declarations and $V_{r,a}$ count declarations with a wrong sign or a true effect of zero. Estimated frequentist directional FDR was
\begin{equation}
\widehat{\mathrm{FDR}}_a=\frac{1}{50}\sum_{r=1}^{50}
\frac{V_{r,a}}{\max(R_{r,a},1)}.
\end{equation}
Every reporting profile received equal weight. In the rare-group scenarios, the family contains 100 profiles at each level of $C$, while the simulated patient population has 5\% rare-group prevalence. The nominal 5\% rule concerns posterior expected FDP under the fitted model. The reported FDR evaluates that rule across datasets with fixed true CATE functions.

@@COVERAGE@@
@@FDR@@

{\small Parentheses give Monte Carlo standard errors in percentage points, calculated as the sample SD of the 50 dataset-level metrics divided by $\sqrt{50}$. This calculation preserves dependence among profiles within a dataset. The largest observed primary FDR values occur in the rare-benefit and exact-zero scenarios across all scales.}

\newpage
\section*{Paired uncertainty and rare-group coverage}
All scale comparisons use the same datasets. The intervals below come from 10,000 paired, whole-dataset bootstrap resamples within each scenario. They describe Monte Carlo uncertainty in the observed scale differences.

@@PAIRED_COVERAGE@@
@@PAIRED_FDR@@

The stored top-20 lists in the rare-harm scenario contain zero rare-harm profiles. The following table assesses every reporting profile with $C=1$ in the two rare-group scenarios, giving a direct assessment of rare-group coverage.

@@RARE_COVERAGE@@

The fitted treatment component is correctly specified in all seven scenarios. Conclusions concern scale sensitivity at $n=400$ with two or three treatment-modifier slopes, correlated covariates and the stated reporting grids. Fifty datasets per scenario limit precision, especially for FDR under the global null, where a dataset contributes either zero or one depending on whether any declaration is made. Local scales have maximum recorded $\widehat R=1.040$, and 895 fits have a nuisance $\widehat R$ above 1.01. These diagnostics are retained alongside the coefficient/CATE checks. Completed longer chains from the local-scale checks were included.

\subsection*{Computational provenance}
The native B-SLIM version was \texttt{0.1.1.9005}, pinned to commit \texttt{5ea43eeffcbd8efc387eb485b71f88f854be5e59}. Scenario generation follows \texttt{native-pilot/fit\_trials.R}. Dataset $r$ uses R seed $20612000+r$ for IDs 7001--7350, and chain $c$ uses seed $31100000+10r+c$. The full-refit drivers are \texttt{build\_native\_scale.R}, \texttt{fit\_full\_sweep.R} and \texttt{run\_full\_refits.py}. Empirical summaries and paired intervals are generated by \texttt{score\_full\_refits.py}. Tables in this note are generated from the saved dataset-level metrics by \texttt{prepare\_academic\_note.py}.
\end{document}
"""
    for key, value in (("SCENARIOS", tables["scenarios"]), ("COVERAGE", tables["top_fcr"]),
                       ("FDR", tables["fdr"]), ("PAIRED_COVERAGE", tables["paired_top_fcr"]),
                       ("PAIRED_FDR", tables["paired_fdr"]), ("RARE_COVERAGE", tables["rare_fcr"])):
        template = template.replace(f"@@{key}@@", value)
    assert "@@" not in template
    (RESULTS / "academic-note.tex").write_text(template, encoding="utf-8")
    with (RESULTS / "academic-tables.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(cells[0]))
        writer.writeheader()
        writer.writerows(cells)
    markdown = ["# Simulation scenarios and complete-refit results", "",
                "Each scenario has 50 independent trials with 400 patients. Every dataset was fitted at "
                "half-Cauchy scales 0.5, 1, 2, 4 and 8, giving 1,750 complete B-SLIM fits.", "",
                "The common outcome model is $Y=0.4X_1-0.3X_2+(A-0.5)\\tau(X)+\\varepsilon$, "
                "with independent $A\\sim\\operatorname{Bernoulli}(0.5)$ and $\\varepsilon\\sim N(0,1)$.", "",
                "| Scenario | True CATE | Population ATE | Purpose |", "| --- | --- | ---: | --- |"]
    markdown += [f"| {label} | ${formula}$ | {ate:.2f} | {purpose} |"
                 for _, label, formula, ate, purpose in SCENARIOS]
    markdown += ["", "The covariates have mean zero. In 80% of patients, X2 is X1 plus Gaussian noise "
                 "with SD 0.1, clipped to [-1,1]. Otherwise X2 is independently uniform on [-1,1]. "
                 "X1 is uniform on [-1,1]. The rare-group indicator is independent Bernoulli(0.05).", "",
                 "## Coverage of 95% credible intervals", "",
                 "The same original top-20 nominations are assessed at every scale. Cells give percent "
                 "coverage with trial-level Monte Carlo SE in parentheses.", "", tables["top_fcr_md"], "",
                 "## Directional FDR", "",
                 "The decision rule declares the largest prefix with mean posterior sign-error probability "
                 "at most 5% on the full reporting grid. The empirical FDR averages trial FDPs, with zero "
                 "contribution from trials without declarations. Cells give percent FDR with trial-level MCSE.", "",
                 tables["fdr_md"], "", "## Rare-group coverage", "",
                 "These results use all C=1 reporting profiles. The original top-20 rare-harm lists contain "
                 "zero C=1 profiles.", "", tables["rare_fcr_md"], "",
                 "Reporting grids have 100 profiles, or 200 when evaluated at both levels of C. Primary "
                 "FDR gives each reporting profile equal weight. The continuous reporting grid is rectangular "
                 "and includes profiles away from the high-density diagonal of the covariate distribution.", "",
                 "The LaTeX report contains the complete data-generating process, model priors, MCMC "
                 "configuration, decision rules and paired bootstrap intervals. The figure shows the true "
                 "CATE surfaces on a shared color scale.", ""]
    (RESULTS / "academic-note.md").write_text("\n".join(markdown), encoding="utf-8")
    print(f"Generated scenario figure and academic note with {len(cells)} estimate/MCSE cells", flush=True)


if __name__ == "__main__":
    main()
