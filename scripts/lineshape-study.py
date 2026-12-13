# /// script
# requires-python = ">=3.12"
# dependencies = ["numpy==2.5.5", "scipy==1.18.1"]
# ///
"""Conditional line-shape comparison for the bundled ethyl acetoacetate FID.

Run with uv run scripts/lineshape-study.py. Only the diagnostic uses SciPy.
The production quantum transitions and input processing come from ReNMR.
"""
import json
from pathlib import Path
import subprocess

import numpy as np
from scipy.optimize import least_squares
from scipy.special import voigt_profile

ROOT = Path(__file__).resolve().parents[1]
# Name, number of Lorentz widths, number of Gaussian widths, response model.
ETHYL = ("Group widths + second ethyl", 4, 0, "ethyl")
MODELS = [
    ("Shared Lorentzian", 1, 0, "shared"),
    ("Shared Voigt", 1, 1, "shared"),
    ("Group widths", 4, 0, "shared"),
    ("Group widths + shared Gaussian", 4, 1, "shared"),
    ("Group Voigts", 4, 4, "shared"),
    ("Group widths + free areas", 4, 0, "free"),
    ("Group Voigts + free areas", 4, 4, "free"),
    ETHYL,
    ("Group Voigts + second ethyl", 4, 4, "ethyl"),
]


def error(prediction, measured):
    return 100 * np.linalg.norm(prediction - measured) / np.linalg.norm(measured)


def study(data):
    # The fixture assigns C1 to the triplet and C3 to the quartet.
    groups = data["groups"]
    assert [round(g["ppm"], 2) for g in groups] == [1.29, 2.28, 4.21, 3.46]
    x, y, original = np.vstack([g["samples"] for g in groups]).T
    group = np.repeat(np.arange(4), [len(g["samples"]) for g in groups])
    within = abs(x) <= 20
    sticks = [np.array(g["sticks"]).T for g in groups]
    offsets = [x[group == i, None] - c for i, (c, _) in enumerate(sticks)]
    j = data["j"]
    # Withhold one complete spectral band per fit, including its wings.
    # The quantum line list was already estimated on the full trace.
    folds = []
    for i, n in [(0, 3), (2, 4)]:
        band = np.digitize(x, (np.arange(1, n) - n / 2) * j)
        folds.extend(within & (group == i) & (band == k) for k in range(n))

    def render(parameters, nl, ng, response):
        curves = []
        for i, ((_, weight), dx) in enumerate(zip(sticks, offsets)):
            half_width = parameters[i % nl] / 2
            sigma = parameters[nl + i % ng] / np.sqrt(8 * np.log(2)) if ng else 0
            scale = parameters[nl + ng + (i if response == "free" else 0)]
            shape = scale * voigt_profile(dx, sigma, half_width)
            # An exploratory translated copy, with fixed internal pattern and
            # one extra nonnegative intensity shared by the CH3 and CH2 groups.
            if response == "ethyl" and i in (0, 2):
                shift = parameters[-2] if i == 0 else parameters[-1]
                shape += parameters[-3] * voigt_profile(dx - shift, sigma, half_width)
            curves.append(shape @ weight)
        return np.concatenate(curves)

    np.testing.assert_allclose(render([data["width"], 1], 1, 0, "shared"), original, atol=1e-8)

    def solve(model, measured, train):
        _, nl, ng, response = model
        start = [1.] * nl + [0.4] * ng + [1.]
        low = [0.2] * nl + [0.] * ng + [0.]
        high = [4.] * nl + [3.] * ng + [3.]
        if response == "free":
            start += [1.] * 3
            low += [0.] * 3
            high += [3.] * 3
        if response == "ethyl":
            # Exploratory bounds suggested by the residual, not a blind search.
            start += [0.1, -1., -10.]
            low += [0., -3., -13.]
            high += [0.5, 3., -8.]

        def residual(v):
            return (render(v, nl, ng, response) - measured)[train]

        opt = least_squares(residual, start, bounds=(low, high))
        if not opt.success:
            raise RuntimeError(opt.message)
        return render(opt.x, nl, ng, response), opt.x

    results = []
    for model in MODELS:
        z, params = solve(model, y, within)
        held = np.full_like(y, np.nan)
        for test in folds:
            prediction, _ = solve(model, y, within & ~test)
            held[test] = prediction[test]
        ethyl = within & np.isin(group, [0, 2])
        scores = {
            "four_windows": error(z[within], y[within]),
            "ethyl_train": error(z[ethyl], y[ethyl]),
            "ethyl_held": error(held[ethyl], y[ethyl]),
        }
        for i in (0, 2):
            mask = within & (group == i)
            scores[f"C{i+1}_held"] = error(held[mask], y[mask])
        results.append(dict(name=model[0], parameters=params.tolist(), scores=scores,
                            fitted=z.tolist(), predicted=[float(v) if np.isfinite(v) else None for v in held]))
        print(model[0], {k: round(float(v), 2) for k, v in scores.items()}, params.round(4))

    # Same noise in each case. The biased negative control deliberately
    # violates the assumed per-proton response without adding any species.
    noise = np.random.default_rng(944).normal(size=(10, len(y))) / 500
    controls = []
    for amplitude, response in [(0., 1.), (0.1, 1.), (0., 0.90)]:
        truth = [0.9, 1.2, 1.05, 1.15, 1., amplitude, -1.2, -10.2]
        signal = render(truth, 4, 0, "ethyl")
        signal[np.isin(group, [1, 3])] *= response
        recovered = []
        for trace in signal + noise * signal.max():
            _, params = solve(ETHYL, trace, within)
            recovered.append(float(params[-3]))
        print(f"Extra {amplitude:.2f}, singlets {response:.2f}, recovered",
              np.percentile(recovered, [0, 50, 100]).round(4))
        if response == 1.:
            np.testing.assert_allclose(recovered, amplitude, atol=0.01)
        controls.append(dict(amplitude=amplitude, response=response, recovered=recovered))
    return results, controls


if __name__ == "__main__":
    command = ["cargo", "run", "--locked", "--release", "-p", "renmr",
               "--example", "lineshape_data"]
    source = json.loads(subprocess.check_output(command, cwd=ROOT))
    results, controls = study(source)
    report = dict(source=source, results=results, controls=controls)
    path = ROOT / "target" / "lineshape-study.json"
    path.parent.mkdir(exist_ok=True)
    path.write_text(json.dumps(report, allow_nan=False) + "\n")
    print(path)
    template = ROOT / "docs" / "lineshape-study.template.html"
    html = path.with_suffix(".html")
    html.write_text(template.read_text().replace("__STUDY__", path.read_text()))
    print(html)
