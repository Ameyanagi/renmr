"""Produce a standalone local page from the wasm-bindgen web build."""
import base64
import html
from pathlib import Path
import re

web = Path(__file__).resolve().parents[1] / "web"
pkg = web / "pkg"
glue = (pkg / "renmr.js").read_text()
# Use a data URL for the local picker module, retaining the generated WASM
# import keys. A file:// page cannot fetch a sibling ES module in many browsers.
module = base64.b64encode((pkg / "web/files.js").read_bytes()).decode()
glue = re.sub(r"""(?m)^(import .* from ['"])[^'"]+/files\.js(['"])""",
              lambda m: m[1] + 'data:text/javascript;base64,' + module + m[2], glue)
if re.search(r"(?m)^import .* from ['\"]\.", glue):
    raise RuntimeError("Unexpected external module in wasm-bindgen output")
wasm = base64.b64encode((pkg / "renmr_bg.wasm").read_bytes()).decode()
page = (web / "index.html").read_text()
page = page.replace('<script type="module">', '<script type="module">\n' + glue)
page = page.replace('const { default: init } = await import("./pkg/renmr.js");',
                    'const bytes = Uint8Array.from(atob("' + wasm + '"), c => c.charCodeAt(0));')
page = page.replace('await init();', 'await __wbg_init({module_or_path: bytes});')
notices = html.escape((pkg / "NOTICES.txt").read_text())
page = page.replace("</body>", '<template id="notices">' + notices + '</template>\n</body>')
(pkg / "ReNMR.html").write_text(page)
print(pkg / "ReNMR.html")
