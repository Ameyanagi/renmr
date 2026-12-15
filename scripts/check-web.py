"""Smoke-test the actual spectrum drawn by the offline WebAssembly build."""
import argparse
from io import BytesIO
import os
from pathlib import Path
from time import monotonic

from PIL import Image
from playwright.sync_api import sync_playwright

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("html", type=Path, nargs="?", default=Path("web/pkg/ReNMR.html"))
parser.add_argument("--browser", choices=["chromium", "webkit"], default="chromium")
parser.add_argument("--executable", type=Path, help="Use an existing browser installation")
parser.add_argument("--screenshot", type=Path, help="Keep the image for inspection")
args = parser.parse_args()

# Text and canvas geometry use different pipelines. A blank plot can still
# contain the two solvent labels. Check each area independently, with room
# for font smoothing and differences in rasterization across platforms.
areas = [
    ("spectrum", (30, 145, 950, 500), 900),
    ("ppm tick labels", (80, 522, 865, 545), 120),
    ("signal centers", (454, 620, 530, 749), 70),
    ("multiplet detail", (1020, 515, 1305, 599), 220),
]
with sync_playwright() as playwright:
    # Exercise software WebGL on Chromium even on a host with a GPU.
    flags = ["--disable-webgpu", "--enable-unsafe-swiftshader", "--use-angle=swiftshader"]
    browser = getattr(playwright, args.browser).launch(
        headless=True, executable_path=args.executable, args=flags if args.browser == "chromium" else [])
    page = browser.new_page(viewport={"width": 1340, "height": 820}, offline=True)
    errors = []
    workers = []
    page.on("pageerror", lambda error: errors.append(str(error)))
    page.on("worker", lambda worker: workers.append(worker.url))
    page.goto(args.html.resolve().as_uri())
    page.locator("canvas").first.wait_for()
    if revision := os.environ.get("RENMR_DEV_REVISION"):
        if page.title() != f"ReNMR Dev · {revision[:12]}":
            raise SystemExit(f"Wrong development build title {page.title()}")
    # The workspace loads its example asynchronously after the first frame.
    deadline = monotonic() + 12
    while True:
        png = page.screenshot()
        image = Image.open(BytesIO(png)).convert("L")
        missing = [name for name, box, minimum in areas
                   if sum(image.crop(box).histogram()[:165]) < minimum]
        if not missing or errors or monotonic() >= deadline:
            break
    if args.screenshot:
        args.screenshot.write_bytes(png)
    # Trigger Fit & assign and confirm it executes inside a Web Worker without errors.
    if not missing and not errors:
        page.mouse.click(1075, 310, delay=30)
        fit_deadline = monotonic() + 15
        while not workers and not errors and monotonic() < fit_deadline:
            page.wait_for_timeout(50)
        if not workers:
            errors.append("Fit & assign did not spawn a Web Worker")
        else:
            # Wait for the red residual trace to appear below the main spectrum.
            while not errors and monotonic() < fit_deadline:
                raw = Image.open(BytesIO(page.screenshot())).convert("RGB").crop((30, 390, 950, 505)).tobytes()
                red_pixels = sum(1 for i in range(0, len(raw), 3) if raw[i] > 150 and raw[i + 1] < 90 and raw[i + 2] < 90)
                if red_pixels > 40:
                    break
                page.wait_for_timeout(80)
            else:
                errors.append("Web Worker fit did not render a fitted residual")
    browser.close()
if errors:
    raise SystemExit("\n".join(errors))
if missing:
    raise SystemExit("Offline workspace is missing " + ", ".join(missing))
print(f"{args.browser} rendered the offline spectrum, numeric readouts and Web Worker fit ({len(workers)} worker)")
