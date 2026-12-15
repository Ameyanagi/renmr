// Keep the relative path alongside each File. Different experiments often
// contain identically named files such as fid and acqus.
export async function pickFiles(folder) {
  const input = document.createElement("input");
  input.type = "file";
  input.multiple = true;
  if (folder) {
    if (!("webkitdirectory" in input)) {
      throw new Error("This browser cannot open folders. Select files or a ZIP archive.");
    }
    input.webkitdirectory = true;
  }
  await new Promise(resolve => {
    input.onchange = input.oncancel = resolve;
    input.click();
  });
  return Array.from(input.files, file => [folder ? file.webkitRelativePath : file.name, file]);
}

async function collect(entries) {
  const files = [];
  for (const entry of entries) {
    if (entry.isDirectory) {
      const reader = entry.createReader();
      // Directory readers return chunks, even for a single folder.
      for (;;) {
        const batch = await new Promise((resolve, reject) => reader.readEntries(resolve, reject));
        if (!batch.length) break;
        entries.push(...batch);
      }
    } else if (entry.isFile) {
      const file = await new Promise((resolve, reject) => entry.file(resolve, reject));
      files.push([entry.fullPath.slice(1), file]);
    } else {
      files.push([entry.name, entry]);
    }
  }
  return files;
}

export function listen(send) {
  function drag(event) {
    if (event.dataTransfer.types.includes("Files")) event.preventDefault();
  }
  function drop(event) {
    if (!event.dataTransfer.types.includes("Files")) return;
    event.preventDefault();
    // Acquire every handle before the browser clears the drag data store.
    const entries = Array.from(event.dataTransfer.items)
      .filter(item => item.kind === "file")
      .map(item => item.webkitGetAsEntry?.() ?? item.getAsFile())
      .filter(Boolean);
    send(collect(entries));
  }
  document.addEventListener("dragover", drag);
  document.addEventListener("drop", drop);
  return () => {
    document.removeEventListener("dragover", drag);
    document.removeEventListener("drop", drop);
  };
}

export async function readClipboard() {
  return navigator.clipboard.readText();
}

export async function writeClipboard(text) {
  if (navigator.clipboard && navigator.clipboard.writeText) {
    try {
      await navigator.clipboard.writeText(text);
      return;
    } catch (_) {}
  }
  const prev = document.activeElement;
  const ta = document.createElement("textarea");
  ta.value = text;
  ta.style.position = "fixed";
  ta.style.opacity = "0";
  document.body.appendChild(ta);
  ta.select();
  const ok = document.execCommand("copy");
  document.body.removeChild(ta);
  prev?.focus?.();
  if (!ok) throw new Error("Clipboard write blocked");
}

export function listenPaste(send) {
  function workspace(event) {
    return event.target === document.body || event.target.tagName === "CANVAS";
  }
  function keydown(event) {
    if (workspace(event) && (event.ctrlKey || event.metaKey) &&
        !event.altKey && event.key.toLowerCase() === "v") {
      // winit cancels keydown on its canvas, suppressing the browser's paste.
      // Leave the default action intact so the paste event supplies the text.
      event.stopPropagation();
    }
  }
  function paste(event) {
    if (!workspace(event)) return;
    event.preventDefault();
    send(Promise.resolve(event.clipboardData?.getData("text/plain") ?? ""));
  }
  document.addEventListener("keydown", keydown, {capture: true});
  document.addEventListener("paste", paste);
  return () => {
    document.removeEventListener("keydown", keydown, {capture: true});
    document.removeEventListener("paste", paste);
  };
}
