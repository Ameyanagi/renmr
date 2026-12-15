"""Produce a standalone local page from the wasm-bindgen web build."""
import base64
import html
import json
from pathlib import Path
import re

web = Path(__file__).resolve().parents[1] / "web"
pkg = web / "pkg"
glue = (pkg / "renmr.js").read_text()
# Use data URLs for local JS bridge modules, retaining the generated WASM
# import keys. A file:// page cannot fetch a sibling ES module in many browsers.
for js_name in ("files.js", "worker.js"):
    src = pkg / "web" / js_name
    if src.exists():
        module = base64.b64encode(src.read_bytes()).decode()
        glue = re.sub(
            rf"""(?m)^(import .* from ['"])[^'"]+/{re.escape(js_name)}(['"])""",
            lambda m, mod=module: m[1] + "data:text/javascript;base64," + mod + m[2],
            glue,
        )
if re.search(r"(?m)^import .* from ['\"]\.", glue):
    raise RuntimeError("Unexpected external module in wasm-bindgen output")

wasm = base64.b64encode((pkg / "renmr_bg.wasm").read_bytes()).decode()
worker_glue = (pkg / "worker/renmr_worker.js").read_text()
worker_wasm = base64.b64encode((pkg / "worker/renmr_worker_bg.wasm").read_bytes()).decode()
worker_glue_json = json.dumps(worker_glue).replace("</", r"<\/")
worker_wasm_json = json.dumps(worker_wasm)
worker_bootstrap = (
    "<script>\n"
    f"window.__RENMR_WORKER_GLUE__ = {worker_glue_json};\n"
    f"window.__RENMR_WORKER_WASM__ = {worker_wasm_json};\n"
    "</script>\n"
)

page = (web / "index.html").read_text()
page = page.replace('<script type="module">', worker_bootstrap + '<script type="module">\n' + glue)
page = page.replace(
    'const { default: init } = await import("./pkg/renmr.js");',
    'const bytes = Uint8Array.from(atob("' + wasm + '"), c => c.charCodeAt(0));',
)
page = page.replace("await init();", "await __wbg_init({module_or_path: bytes});")
notices = html.escape((pkg / "NOTICES.txt").read_text())
page = page.replace("</body>", '<template id="notices">' + notices + "</template>\n</body>")
(pkg / "ReNMR.html").write_text(page)
print(pkg / "ReNMR.html")
