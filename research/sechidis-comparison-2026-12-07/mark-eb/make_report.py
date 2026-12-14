"""Render the issue #5 comparison and its figures from the recorded results."""

import csv
import json
from pathlib import Path
from xml.sax.saxutils import escape

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
import numpy as np
from reportlab.lib import colors
from reportlab.lib.enums import TA_LEFT
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.platypus import Image, PageBreak, Paragraph, SimpleDocTemplate, Spacer, Table, TableStyle

from run_study import HERE, ROOT
from summarize import FAMILIES, METHODS, SCENARIOS, prior_from


DATA = HERE / "results"
OUTPUT = ROOT / "output" / "pdf" / "sechidis-comparison-2026-12-07" / "mark-eb-cate-comparison.pdf"
SCENARIO = dict(zip(SCENARIOS, ("Smooth 0.60", "Smooth 1.00", "Weak 0.05", "Weak 0.22", "Rare benefit", "Rare harm", "Exact-zero control")))
LABEL = dict(zip(METHODS, ("Ordinary B-SLIM", "Continuous EB", "Exact-zero EB", "Tolerance band")))
COLOR = dict(zip(METHODS, ("#333333", "#0072B2", "#D55E00", "#009E73")))
MARKER = dict(zip(METHODS, ("o", "s", "^", "D")))
INK, MUTED, ACCENT, LINE, FILL = "#172A3B", "#526579", "#0C676A", "#CCD8DE", "#F1F6F7"
MARGIN = 46
PAGE_WIDTH = A4[0] - 2 * MARGIN
FONT_DIR = Path(matplotlib.get_data_path()) / "fonts" / "ttf"
for font_name, filename in (("ReportSans", "DejaVuSans.ttf"), ("ReportSans-Bold", "DejaVuSans-Bold.ttf"),
                            ("ReportMono", "DejaVuSansMono.ttf")):
    pdfmetrics.registerFont(TTFont(font_name, str(FONT_DIR / filename)))
pdfmetrics.registerFontFamily("ReportSans", normal="ReportSans", bold="ReportSans-Bold")


def rows(filename):
    with (DATA / filename).open(newline="", encoding="utf-8") as file:
        return list(csv.DictReader(file))


def pct(value, digits=1):
    return f"{100 * float(value):.{digits}f}%" if value != "" else "-"


def num(value, digits=3):
    return f"{float(value):.{digits}f}" if value != "" else "-"


def delta(row, column, scale=1, digits=3):
    fields = [row[f"{column}_{suffix}"] for suffix in ("mean", "low", "high")]
    if not all(fields):
        return "-"
    point, low, high = (scale * float(field) for field in fields)
    return f"{point:+.{digits}f} [{low:+.{digits}f}, {high:+.{digits}f}]"


def export(fig, name):
    fig.savefig(DATA / f"{name}.pdf", facecolor="white")
    fig.savefig(DATA / f"{name}.png", dpi=220, facecolor="white")
    plt.close(fig)


def comparison_figure(comparison):
    fig, axes = plt.subplots(1, 2, figsize=(7.1, 3.93), width_ratios=(1.03, 1), sharey=True)
    fig.subplots_adjust(left=.22, right=.985, bottom=.14, top=.86, wspace=.14)
    index = np.arange(len(SCENARIOS))
    for ax, metric in zip(axes, ("fcr", "width")):
        for i, method in enumerate(METHODS):
            vals = [comparison[scenario, method] for scenario in SCENARIOS]
            point = np.array([float(v[f"{metric}_mean"]) for v in vals])
            low = np.array([float(v[f"{metric}_low"]) for v in vals])
            high = np.array([float(v[f"{metric}_high"]) for v in vals])
            bars = np.maximum(0, [point - low, high - point])
            ax.errorbar(point, index + (i - 1.5) * .16, xerr=bars, color=COLOR[method],
                        marker=MARKER[method], markersize=3.9, elinewidth=1., capsize=1.5,
                        linestyle="None", label=LABEL[method], clip_on=False)
        ax.set_yticks(index, labels=[SCENARIO[key] for key in SCENARIOS])
        ax.set_ylim(len(SCENARIOS) - .55, -.5)
        ax.grid(axis="x", color=LINE, linewidth=.55)
        ax.set_axisbelow(True)
        ax.tick_params(axis="y", length=0, pad=5)
        ax.spines[["top", "right", "left"]].set_visible(False)
        ax.spines["bottom"].set_color(LINE)
        ax.set_xlim(left=0.)
    axes[0].xaxis.set_major_formatter(PercentFormatter(1, decimals=0))
    axes[0].axvline(.05, color=MUTED, linestyle="--", linewidth=.8, zorder=0)
    axes[0].set_xlabel("False coverage-statement rate")
    axes[1].set_xlabel("Mean interval width (outcome units)")
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, frameon=False, loc="upper center", ncols=4, columnspacing=.9, handletextpad=.45)
    export(fig, "fcr-and-width")


def prior_figure(sensitivity):
    fig, axes = plt.subplots(2, 2, figsize=(7.1, 4.12), layout="constrained")
    for i, scenario in enumerate(("rarebenefit", "zero")):
        density_ax, trace_ax = axes[i]
        priors = {method: prior_from(sensitivity[scenario, method]["primary_prior"]) for method in FAMILIES}
        low, high = -.18, .18
        for prior in priors.values():
            for k in prior.components:
                if prior.weights[k] >= .005:
                    low = min(low, prior.means[k] - 4 * prior.sds[k])
                    high = max(high, prior.means[k] + 4 * prior.sds[k])
        view = np.linspace(low, high, 1701)
        peak = 0.
        for method in FAMILIES:
            row = sensitivity[scenario, method]
            prior = priors[method]
            trace = row["refined_fit"]["starts"][row["refined_fit"]["winner"]]["trace"]
            linestyle = "--" if prior.atom else "-"
            density = prior.density(view)
            peak = max(peak, float(density.max()))
            density_ax.plot(view, density, color=COLOR[method], linewidth=1.4,
                            linestyle=linestyle, label=LABEL[method])
            trace_ax.plot([record["weights"][1] for record in trace], color=COLOR[method],
                          linewidth=1.4, linestyle=linestyle)
            if prior.atom:
                density_ax.text(.98, .93, f"Exact-zero mass {prior.weights[1]:.1%}", color=COLOR[method],
                                transform=density_ax.transAxes, ha="right", va="top", fontsize=8)
        density_ax.set_ylim(0, 1.29 * peak)
        density_ax.set_title(f"{SCENARIO[scenario]} | continuous density", loc="left", fontsize=9.4, fontweight="bold")
        trace_ax.set_title(f"{SCENARIO[scenario]} | central weight", loc="left", fontsize=9.4, fontweight="bold")
        density_ax.set_ylabel("Density")
        trace_ax.set_ylabel("Weight")
        trace_ax.set_ylim(-.03, 1.03)
        for ax in (density_ax, trace_ax):
            ax.spines[["top", "right"]].set_visible(False)
            ax.spines[["left", "bottom"]].set_color(LINE)
            ax.grid(axis="y", color=LINE, linewidth=.55)
            ax.set_axisbelow(True)
    axes[1, 0].set_xlabel("CATE (outcome units)")
    axes[1, 1].set_xlabel("Refit iteration")
    export(fig, "fitted-priors")


def style(name, size, leading, color=INK, bold=False, after=0):
    return ParagraphStyle(name, fontName="ReportSans-Bold" if bold else "ReportSans", fontSize=size,
                          leading=leading, textColor=colors.HexColor(color), alignment=TA_LEFT, spaceAfter=after)


BODY = style("body", 10.1, 14.3, after=9)
TITLE = style("title", 28, 31, bold=True, after=9)
SUBTITLE = style("subtitle", 12, 16, MUTED, after=14)
SECTION = style("section", 21, 24, bold=True, after=12)
HEAD = style("head", 12, 16, ACCENT, bold=True, after=6)
CAPTION = style("caption", 8.6, 12, MUTED, after=10)
CELL = style("cell", 8.5, 11.6)
COL = style("col", 8.25, 11, "#FFFFFF", bold=True)


def table(headers, data, widths):
    contents = [[Paragraph(value, COL) for value in headers]]
    contents += [[Paragraph(str(value), CELL) for value in row] for row in data]
    obj = Table(contents, colWidths=[w * PAGE_WIDTH for w in widths], repeatRows=1, hAlign="LEFT")
    obj.setStyle(TableStyle([
        ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor(INK)),
        ("ROWBACKGROUNDS", (0, 1), (-1, -1), [colors.white, colors.HexColor(FILL)]),
        ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
        ("TOPPADDING", (0, 0), (-1, -1), 4.75), ("BOTTOMPADDING", (0, 0), (-1, -1), 4.75),
        ("LEFTPADDING", (0, 0), (-1, -1), 7), ("RIGHTPADDING", (0, 0), (-1, -1), 7),
        ("LINEBELOW", (0, -1), (-1, -1), .5, colors.HexColor(LINE)),
    ]))
    return obj


def picture(name, aspect):
    obj = Image(str(DATA / f"{name}.png"), width=PAGE_WIDTH, height=PAGE_WIDTH * aspect)
    obj.hAlign = "LEFT"
    return obj


def page_chrome(canvas, doc):
    canvas.setTitle("CATE intervals after selection - Issue 5")
    canvas.setAuthor("B-SLIM research comparison")
    canvas.setStrokeColor(colors.HexColor(LINE))
    canvas.line(MARGIN, 43, A4[0] - MARGIN, 43)
    canvas.setFillColor(colors.HexColor(MUTED))
    canvas.setFont("ReportSans", 8.2)
    canvas.drawString(MARGIN, 28, "B-SLIM  /  Selected CATE intervals")
    canvas.drawRightString(A4[0] - MARGIN, 28, str(doc.page))


def report():
    primary = {(r["scenario"], r["method"]): r for r in rows("comparison.csv") if r["analysis"] == "primary"}
    pairs = {(r["scenario"], r["method"], r["baseline"]): r for r in rows("paired_differences.csv") if r["analysis"] == "primary"}
    stratum = {(r["scenario"], r["stratum"], r["method"]): r for r in rows("stratum_coverage.csv")}
    diag = {(r["scenario"], r["method"]): r for r in rows("numerical_diagnostics.csv")}
    checks = json.loads((DATA / "numerical_verification.json").read_bytes())
    sensitivities = json.loads((DATA / "fresh_sensitivity.json").read_bytes())
    sensitivity = {(r["scenario"], r["method"]): r for r in sensitivities if "error" not in r}
    protocol = json.loads((DATA / "protocol.json").read_bytes())
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8.7, "text.color": INK,
                         "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK, "pdf.fonttype": 42})
    comparison_figure(primary)
    prior_figure(sensitivity)

    story = []

    def paragraph(text, level=BODY):
        story.append(Paragraph(text, level))

    def new_page(text):
        story.append(PageBreak())
        paragraph(text, SECTION)

    def add_table(headers, data, widths):
        story.extend((table(headers, data, widths), Spacer(1, 10)))

    planned = sum(int(primary[s, "ordinary"]["configured_trials"]) for s in SCENARIOS)
    included = sum(int(primary[s, "ordinary"]["trials"]) for s in SCENARIOS)
    paragraph("CATE intervals after selection", TITLE)
    paragraph("Mark van de Wiel's empirical-Bayes update in native B-SLIM", SUBTITLE)
    paragraph(f"{planned} fresh trials &nbsp;|&nbsp; 400 participants and 20 shared reports per trial", HEAD)
    rare = {m: primary["rarebenefit", m] for m in METHODS}
    paragraph(f"In rare-benefit trials, ordinary B-SLIM had {pct(rare['ordinary']['fcr_mean'])} FCR and mean width "
              f"{num(rare['ordinary']['width_mean'])}. The continuous and exact-zero updates had "
              f"{pct(rare['continuous']['fcr_mean'])} and {pct(rare['exact_zero']['fcr_mean'])} FCR, with widths "
              f"{num(rare['continuous']['width_mean'])} and {num(rare['exact_zero']['width_mean'])}. "
              f"The tolerance band had {pct(rare['tolerance']['fcr_mean'])} observed FCR and width {num(rare['tolerance']['width_mean'])}.")
    paragraph(f"For the constant 0.05 effect, the updated intervals had FCRs of "
              f"{pct(primary['weak005', 'continuous']['fcr_mean'])} and {pct(primary['weak005', 'exact_zero']['fcr_mean'])}. "
              f"For the constant 0.22 effect, the corresponding FCRs were {pct(primary['weak022', 'continuous']['fcr_mean'])} "
              f"and {pct(primary['weak022', 'exact_zero']['fcr_mean'])}.")
    story.append(picture("fcr-and-width", 3.93 / 7.1))
    paragraph("Dots are scenario means. Bars are 95% trial-bootstrap Monte Carlo intervals. "
              "The dashed line marks 5% FCR. Width uses the simulated outcome scale.", CAPTION)
    paragraph(f"The four methods were paired in {included} of {planned} trials. FCR is the mean fraction of the 20 "
              "reported intervals that missed the true CATE. Each EB interval conditions on the fitted prior.", CAPTION)

    new_page("Paired coverage and width")
    paragraph("Each cell gives FCR and mean interval width, in that order. The denominator for all methods within "
              "a scenario is the same set of trials. Intervals include their endpoints.")
    add_table(["Scenario", "Trials", *[LABEL[m] for m in METHODS]],
              [[SCENARIO[s], primary[s, "ordinary"]["trials"], *[
                  f"{pct(primary[s, m]['fcr_mean'])}<br/>{num(primary[s, m]['width_mean'])}" for m in METHODS
              ]] for s in SCENARIOS], [.235, .085, .17, .17, .17, .17])
    paragraph("Change from ordinary B-SLIM", HEAD)
    paragraph("Each cell gives the paired FCR difference (percentage points) and the paired width difference "
              "(outcome units), with 95% trial-bootstrap intervals in brackets.", CAPTION)
    add_table(["Scenario", "Continuous EB", "Exact-zero EB"],
              [[SCENARIO[s], *[
                  f"{delta(pairs[s, m, 'ordinary'], 'fcr_delta', 100, 1)}<br/>"
                  f"{delta(pairs[s, m, 'ordinary'], 'width_delta')}" for m in FAMILIES
              ]] for s in SCENARIOS], [.27, .365, .365])
    paragraph("The data bundle includes paired contrasts with the tolerance band, trial-level Monte Carlo standard errors, "
              "convergence-restricted estimates, and failure bounds. Where zero misses were observed, the CSV "
              "gives a one-sided 95% upper bound based on the trial-level event of any misses.", CAPTION)

    new_page("Who gained or lost coverage")
    paragraph("Coverage for the selected rare and weak effects uses the number of nominated reports in that stratum. "
              "Weak nonzero effects have absolute CATE at most 0.25. Rare profiles have the binary rare indicator equal to one.")
    groups = [("rarebenefit", "rare"), ("rareharm", "rare"), ("weak005", "weak_nonzero"),
              ("weak022", "weak_nonzero"), ("zero", "exact_zero")]
    group_rows = []
    for scenario, group in groups:
        entry = stratum.get((scenario, group, "ordinary"), {})
        group_rows.append([SCENARIO[scenario], entry.get("selected", "0"), entry.get("trials_with_selected_stratum", "0"),
                           *[pct(stratum.get((scenario, group, m), {}).get("coverage", "")) for m in METHODS]])
    add_table(["Selected stratum", "Reports", "Trials", *[LABEL[m] for m in METHODS]], group_rows,
              [.195, .11, .08, .155, .155, .155, .15])
    harm = stratum.get(("rareharm", "rare", "ordinary"))
    if harm is None:
        paragraph("The nomination rule selected zero rare-harm profiles, leaving coverage undefined for that stratum.", CAPTION)
    else:
        paragraph(f"The rare-harm coverage estimate uses {harm['selected']} selected rare profiles from "
                  f"{harm['trials_with_selected_stratum']} trials.", CAPTION)
    paragraph("Coverage changes relative to ordinary B-SLIM", HEAD)
    paragraph("A rescue covers a CATE missed by the ordinary interval. A new miss fails to cover a CATE covered by the ordinary interval. "
              "Cells show rescues / new misses across the paired trials.")
    alternatives = (*FAMILIES, "tolerance")
    add_table(["Scenario", *[LABEL[m] for m in alternatives]],
              [[SCENARIO[s], *[f"{pairs[s, m, 'ordinary']['rescues']} / {pairs[s, m, 'ordinary']['new_misses']}"
                               for m in alternatives]] for s in SCENARIOS], [.28, .24, .24, .24])
    paragraph("Rescues and new misses refer to effects on the same nominated profiles. They are counts of reports. "
              "Uncertainty estimates resample trials, which preserves dependence between reports.", CAPTION)

    new_page("Numerical behavior")
    analytic, native = checks["analytic"], checks["native"]
    paragraph(f"In the conjugate Gaussian reference, the largest quantile error was "
              f"{max(item['quantile_max_error'] for item in analytic):.2g} outcome units. In the native trial, the "
              f"relative zero-atom evidence check differed by {native['atom_evidence_log_ratio_error']:.2g} on the log scale. "
              f"For a fixed mixed prior, the independent native calculation differed by {native['fixed_atom_endpoint_error']:.2g} "
              f"outcome units at the endpoints and {native['fixed_atom_probability_error']:.2g} in posterior atom probability.")
    native_failed = sum(int(primary[s, "ordinary"]["native_mcmc_failures"]) for s in SCENARIOS)
    failures = sum(int(r["numerical_failures"]) for r in diag.values())
    paragraph(f"There were {native_failed} shared native fits failing the rank/ESS checks and {failures} EB numerical failures. "
              "The table counts winning runs. A scale floor is counted when a Gaussian with at least 0.5% weight reaches SD 0.025. "
              "A start difference means the two final prior CDFs differ by more than 0.05 somewhere.")
    add_table(["Scenario", "Family", "Converged / scored", "Active scale floor", "Start difference", "Point intervals"],
              [[SCENARIO[s], LABEL[m].replace(" EB", ""), f"{row['converged']} / {row['scored']}", row["active_scale_floor"],
                row["large_start_difference"], row["point_intervals"]]
               for s in SCENARIOS for m in FAMILIES for row in [diag[s, m]]], [.22, .18, .16, .15, .15, .14])
    paragraph("The main estimates use finite final iterates from runs that reach the 240-update cap. The convergence-restricted "
              "analysis pairs only trials where both winning runs met the stopping rule. Exact point intervals in the atom family arise "
              "when both equal-tail quantiles lie in its posterior CDF jump.", CAPTION)
    at_cap = [sum(int(diag[s, m]["maximum_iterations"]) for s in SCENARIOS) for m in FAMILIES]
    small_atom = sum(int(diag[s, "exact_zero"]["zero_weight_below_005"]) for s in SCENARIOS)
    paragraph(f"The cap was reached in {at_cap[0]} continuous and {at_cap[1]} exact-zero winning runs. "
              f"The exact atom had fitted mass below 0.5% in {small_atom} trials.", CAPTION)

    new_page("Fitted priors and sensitivity")
    story.append(picture("fitted-priors", 4.12 / 7.1))
    paragraph("Left panels show the continuous densities from the primary fit. The exact-zero mass is annotated as a probability. "
              "Right panels show the winning higher-draw trajectories. Solid blue shows continuous EB and dashed orange shows exact-zero EB.", CAPTION)
    worst_fixed = max(r["fixed_prior_max_endpoint_shift"] for r in sensitivity.values())
    worst_refit = max(r["refitted_max_endpoint_shift"] for r in sensitivity.values())
    total_changes = sum(r["coverage_status_changes"] for r in sensitivity.values())
    paragraph(f"The first trial per scenario was refit using 256 draws per participant and a 0.004-wide grid, compared with 64 draws "
              f"and a 0.008-wide grid. Across {len(sensitivity)} family fits, the largest endpoint change from refining the grid at a fixed prior "
              f"was {worst_fixed:.4f}. Refitting the prior moved an endpoint by up to {worst_refit:.4f}. "
              f"Coverage status changed for {total_changes} of {20 * len(sensitivity)} method-profile reports.")
    add_table(["Scenario", "Continuous EB<br/>Max endpoint change", "Exact-zero EB<br/>Max endpoint change"],
              [[SCENARIO[s], *[num(sensitivity.get((s, m), {}).get("refitted_max_endpoint_shift", ""), 4) for m in FAMILIES]]
               for s in SCENARIOS], [.36, .32, .32])
    paragraph("The full parameter trajectories retain both starts and the component weights, locations, and SDs. "
              "A scale floor or a near-empty component describes the fitted family and helps identify sensitivity to its constraints.", CAPTION)

    new_page("Methods and reproducibility")
    paragraph("One native fit per trial", HEAD)
    paragraph("The same original joint B-SLIM posterior supplies the rankings, 95% marginal equal-tailed intervals, "
              "and historical two-sided tolerance band. The band uses 95% posterior assurance and 90% content on the entire reporting grid. "
              "The two EB priors are learned using the 400 participant profiles with equal contribution.")
    paragraph("Treatments are randomized at probability 0.5. The two smooth scenarios use effects with centers 0.60 or 1.00 "
              "and slopes 0.45 and 0.35. The weak scenarios use constant effects 0.05 and 0.22. A 5% subgroup has effect 1.80 "
              "in rare benefit, with zero elsewhere. In rare harm, the same subgroup indicator subtracts 2 from the smooth 1.00 surface. "
              "The exact-zero control sets every effect to zero. The reporting grid has 100 profiles, doubled when it includes the rare indicator.")
    paragraph("Prior replacement", HEAD)
    paragraph("The induced CATE prior includes the treatment intercept and unlinked horseshoe slopes with their shared outcome variance. "
              "The update weights the likelihood ratio r<sub>i</sub>(t) = f<sub>old,i</sub>(t)/g<sub>old,i</sub>(t) "
              "by the fitted continuous density and normalizes it by quadrature. "
              "An exact atom adds p<sub>0</sub> r<sub>i</sub>(0) to the normalizing integral. The conditional nuisance prior is retained.")
    paragraph("The signed Gaussian components have separate estimated means and SDs. Mean magnitudes range from 0.01 to 4, "
              "and SDs range from 0.025 to 4. The central Gaussian mean is fixed at zero with its SD estimated. "
              "The competing family replaces it with a point mass. The update, sampling and maximum-likelihood fit follow Mark's email. "
              "The family constraints, equal-tail rule and two starts are implementation choices.")
    paragraph("How to read the intervals", HEAD)
    paragraph("Each EB interval conditions on the fitted hyperparameters. Optimization iterations estimate those parameters. "
              "The trial's CATEs reuse the same outcomes and share treatment coefficients, so the participant-averaged evidence "
              "is a composite fitting score across dependent margins. FCR and width here are properties of the simulated "
              "trials and the fixed nomination rule.")
    paragraph("Recorded run", HEAD)
    paragraph(f"Fresh IDs {protocol['fresh_ids'][0]} to {protocol['fresh_ids'][1]}, 50 trials per scenario, four chains per trial, "
              f"and 20,000 trial bootstrap resamples. The archive includes the exact configuration, code, diagnostics, and selected intervals. "
              f"The native sampler was checked against B-SLIM {escape(protocol['bslim_version'])}, commit "
              f"<font name='ReportMono'>{escape(protocol['bslim_pin'][:12])}</font>.")
    paragraph("Sources", HEAD)
    paragraph("<link href='https://github.com/HYHBalci/bcf-linear/issues/5' color='#0C676A'>Issue #5 and the corrected plan</link> summarize Mark's email. "
              "<link href='https://pure.eur.nl/ws/portalfiles/portal/117080041/kxs031.pdf' color='#0C676A'>Van de Wiel et al. (2013), Section 3.2</link> describes the "
              "iterative marginal method. <link href='https://link.springer.com/article/10.1186/1471-2105-15-116' color='#0C676A'>Van de Wiel et al. (2014)</link> "
              "describes Spike-Gauss-Gauss with mirrored means and a shared variance.", CAPTION)

    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    doc = SimpleDocTemplate(str(OUTPUT), pagesize=A4, leftMargin=MARGIN, rightMargin=MARGIN,
                            topMargin=46, bottomMargin=58, allowSplitting=1)
    doc.build(story, onFirstPage=page_chrome, onLaterPages=page_chrome)
    print(OUTPUT)


if __name__ == "__main__":
    report()
