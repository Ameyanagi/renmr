"""Build a self-contained spectrum explorer from a complete ReNMR challenge run."""
import argparse
from array import array
from base64 import b64encode
from collections import Counter, defaultdict
import json
import math
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]


def rows(folder, name):
    records = {}
    with (folder / f"{name}.jsonl").open(encoding="utf-8") as stream:
        for line in stream:
            row = json.loads(line)
            key = row.pop("file")
            if key in records:
                raise ValueError(f"Duplicate {key} in {name}")
            records[key] = row
    return records


def report_data(folder):
    library = json.loads((folder / "library.json").read_text(encoding="utf-8"))
    truth, results, scores = (rows(folder, name) for name in ("truth", "results", "scores"))
    if truth.keys() != scores.keys() or truth.keys() != results.keys() or len(truth) != library["n"]:
        raise ValueError("Truth, results, scores and declared count must agree")
    examples = {p.stem + ".dx": p for p in (folder / "examples").glob("*.json")}
    n = library["n"]
    scenarios = list(dict.fromkeys(item["truth"]["scenario"] for item in truth.values()))
    fields = sorted({item["truth"]["field"] for item in truth.values()})
    if len(scenarios) != 18 or fields != [60, 200, 400, 600] or n % 72 or len(examples) != 72:
        raise ValueError("Expected 18 scenarios × 4 fields, complete repeats and 72 examples")
    groups = defaultdict(list)
    for key, value in truth.items():
        t = value["truth"]
        score = scores[key]
        if score["pass"] != (not score["errors"]) or len(results[key]["components"]) != len(library["library"]):
            raise ValueError(f"Inconsistent result for {key}")
        groups[t["scenario"], t["field"]].append(key)

    cells = []
    silent = sum(not score["pass"] and not results[key]["warnings"] for key, score in scores.items())
    for scenario in scenarios:
        for field in fields:
            files = groups[scenario, field]
            if len(files) != n // 72 or set(files).intersection(examples) != {files[0]}:
                raise ValueError(f"Missing repeats or first example for {scenario} at {field} MHz")
            key = files[0]
            traces = json.loads(examples[key].read_text(encoding="utf-8"))
            # Keep the residual itself so small differences survive display rounding.
            values = array("f")
            for name in ("y", "fit", "residual"):
                if len(traces[name]) != 8192 or not all(map(math.isfinite, traces[name])):
                    raise ValueError(f"Invalid {name} trace for {key}")
                values.extend(traces[name])
            parts = []
            for component in traces["parts"]:
                if component is None:
                    parts.append(None)
                    continue
                if len(component) != 8192 or not all(map(math.isfinite, component)):
                    raise ValueError(f"Invalid component for {key}")
                present = [i for i, v in enumerate(component) if v]
                start = min(present)
                part = array("f", component[start:max(present)+1])
                if sys.byteorder == "big":
                    part.byteswap()
                parts.append([start, b64encode(part).decode("ascii")])
            if sys.byteorder == "big":
                values.byteswap()
            t = truth[key]["truth"]
            t["seed"] = str(t["seed"])  # Preserve the 64-bit seed in JavaScript.
            errors = Counter(reason for f in files for reason in scores[f]["errors"])
            cells.append(dict(file=key, truth=t, parts=parts, result=results[key], errors=scores[key]["errors"],
                              reasons=errors.most_common(), passed=sum(scores[f]["pass"] for f in files),
                              trials=[[f, results[f]["residual"], scores[f]["errors"], results[f]["warnings"]]
                                      for f in files],
                              traces=b64encode(values).decode("ascii")))
    return dict(**library, fields=fields, scenarios=scenarios, cells=cells, silent=silent)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", nargs="?", type=Path, default=ROOT / "target/validation-2304")
    parser.add_argument("-o", "--output", type=Path, default=ROOT / "target/release/ReNMR-validation.html")
    args = parser.parse_args()
    data = report_data(args.directory)
    template = (ROOT / "docs/validation.template.html").read_text(encoding="utf-8")
    payload = json.dumps(data, ensure_ascii=False, separators=(",", ":"), allow_nan=False)
    html = template.replace("__REPORT_DATA__", payload.replace("<", r"\u003c"))
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(html, encoding="utf-8")
    print(f"{args.output} · {sum(c['passed'] for c in data['cells'])}/{data['n']} passed · "
          f"{len(data['cells'])} spectra · {args.output.stat().st_size:,} bytes")


if __name__ == "__main__":
    main()
