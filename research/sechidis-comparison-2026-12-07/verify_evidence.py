"""Reference calculations for a normal-means spike-and-slab model.

Run with Python 3.9+ and the standard library. These fixtures check algebra,
integration, and an exact fixed-truth bound in a rank-one stress case.
"""
from math import fsum, isclose, log, prod, sqrt
from statistics import NormalDist


def gaussian_posterior(y, error_sd, prior_sd):
    variance = 1 / (1 / error_sd**2 + 1 / prior_sd**2)
    return NormalDist(variance * y / error_sd**2, sqrt(variance))


def relative_evidence(y, error_sd, component_sd, reference_sd):
    component = NormalDist(0, sqrt(error_sd**2 + component_sd**2))
    reference = NormalDist(0, sqrt(error_sd**2 + reference_sd**2))
    return component.pdf(y) / reference.pdf(y)


def check_evidence():
    reference = NormalDist(0, 2)
    # Integrate in the effect's original units, covering >10 posterior SDs.
    step = 0.001
    grid = [step * (j + 0.5) for j in range(-12000, 12000)]
    discrepancies = []
    for y, error_sd in ((0, 1), (1.5, 0.7), (3, 1.3)):
        likelihood = NormalDist(y, error_sd)
        old_post = gaussian_posterior(y, error_sd, reference.stdev)
        evidence_ref = NormalDist(0, sqrt(error_sd**2 + reference.variance)).pdf(y)
        exact = relative_evidence(y, error_sd, 0, reference.stdev)
        discrepancies.extend((abs(exact - old_post.pdf(0) / reference.pdf(0)),
                              abs(exact - likelihood.pdf(0) / evidence_ref)))
        for component_sd in (0.08, 0.7, 2.5):
            component = NormalDist(0, component_sd)
            via_likelihood = step * fsum(likelihood.pdf(t) * component.pdf(t)
                                         for t in grid) / evidence_ref
            via_old_draw_law = step * fsum(old_post.pdf(t) * component.pdf(t) /
                                           reference.pdf(t) for t in grid)
            exact = relative_evidence(y, error_sd, component_sd, reference.stdev)
            discrepancies.extend((abs(exact - via_likelihood),
                                  abs(exact - via_old_draw_law)))
    assert max(discrepancies) < 1e-10
    print(f"Maximum absolute relative-evidence discrepancy: {max(discrepancies):.3g}")


def atom_quantile(probability, spike_mass, slab):
    """Left-continuous generalized inverse for a point at zero plus a normal."""
    left_limit = (1 - spike_mass) * slab.cdf(0)
    if left_limit <= probability <= left_limit + spike_mass:
        return 0.0
    continuous_probability = probability
    if probability > left_limit:
        continuous_probability -= spike_mass
    return slab.inv_cdf(continuous_probability / (1 - spike_mass))


def check_quantiles():
    # With y=0 the slab posterior is symmetric. A large atom can produce
    # [0,0] with greater than nominal posterior mass. Include both endpoints.
    slab = gaussian_posterior(0, 1, 2)
    for p0 in (0.2, 0.99):
        spike = p0 * relative_evidence(0, 1, 0, 2)
        r = spike / (spike + 1 - p0)  # slab equals the reference in this fixture
        lower, upper = [atom_quantile(q, r, slab) for q in (0.025, 0.975)]
        mass = (1 - r) * (slab.cdf(upper) - slab.cdf(lower))
        mass += r * (lower <= 0 <= upper)
        assert mass >= 0.95 - 1e-12
        if p0 == 0.99:
            assert lower == upper == 0 and isclose(r, mass)
        else:
            assert lower < 0 < upper and isclose(mass, 0.95)
        print(f"Prior spike {p0:g}: posterior spike {r:.6f}, "
              f"95% interval [{lower:.6f}, {upper:.6f}], enclosed mass {mass:.6f}")


def panel_objective(p0, terms):
    return fsum(w * log(p0 * spike + (1 - p0) * slab) for w, spike, slab in terms)


def check_objectives():
    # Three independent coordinates give an exactly factorizing reference
    # likelihood, allowing both candidate objectives to be calculated by hand.
    # A SINGLE joint switch generates all-zero or all-slab together.
    y_values = (0.0, 0.15, 3.4)
    terms = [(1 / 3, relative_evidence(y, 1, 0, 2), 1.0) for y in y_values]
    global_spike = prod(spike for _, spike, _ in terms)
    global_slab = prod(slab for _, _, slab in terms)
    grid = [j / 1000 for j in range(1001)]
    panel_fit = max(grid, key=lambda p: panel_objective(p, terms))
    global_fit = max(grid, key=lambda p: p * global_spike + (1 - p) * global_slab)
    assert 0 < panel_fit < 1
    assert global_fit == 0 and global_spike < global_slab

    w, spike, slab = terms[0]
    split = [(w / 2, spike, slab)] * 2 + terms[1:]
    assert all(isclose(panel_objective(p, terms), panel_objective(p, split),
                       abs_tol=1e-14) for p in grid)
    print(f"Mixture-weight grid maxima: profile composite {panel_fit:.3f}, "
          f"one shared switch {global_fit:.3f}; normalized profile duplication invariant")


def check_shared_effect():
    """One weak observation informs every reported profile in this stress case."""
    # With unit noise, the two prior predictive variances are 1+a^2 and 2.
    # Equal evidence defines a boundary. Inside it, the composite MLE of p
    # equals one regardless of the number of times this same contrast appears.
    for narrow_sd, truth, expected_bound in ((0.0, 0.1, 0.75862267),
                                              (0.1, 0.25, 0.74772816)):
        v0, v1 = 1 + narrow_sd**2, 2.0
        boundary = sqrt(log(v1 / v0) / (1 / v0 - 1 / v1))
        assert isclose(NormalDist(0, sqrt(v0)).pdf(boundary),
                       NormalDist(0, sqrt(v1)).pdf(boundary))
        upper = (gaussian_posterior(boundary, 1, narrow_sd).inv_cdf(.975)
                 if narrow_sd else 0.0)
        assert upper < truth
        sampling_law = NormalDist(truth, 1)
        lower_bound = sampling_law.cdf(boundary) - sampling_law.cdf(-boundary)
        assert isclose(lower_bound, expected_bound, abs_tol=1e-8)
        print(f"Shared effect, spike SD {narrow_sd:g}, truth {truth:g}: "
              f"on |Y| < {boundary:.6f}, upper endpoint <= {upper:.6f}; "
              f"fixed-truth FCR >= {lower_bound:.6f}")


if __name__ == "__main__":
    check_evidence()
    check_quantiles()
    check_objectives()
    check_shared_effect()
