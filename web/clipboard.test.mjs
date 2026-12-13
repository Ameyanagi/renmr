import assert from "node:assert/strict";
import test from "node:test";
import {listenPaste, readClipboard} from "./files.js";

test("canvas shortcuts leave the browser paste action intact and deliver text once", async () => {
  globalThis.document = new EventTarget();
  document.tagName = "CANVAS";
  const received = [];
  const unbind = listenPaste(text => received.push(text));
  function dispatch(type, properties) {
    const event = Object.assign(new Event(type, {cancelable: true}), properties);
    document.dispatchEvent(event);
    return event;
  }
  for (const key of [{key: "v", ctrlKey: true}, {key: "V", metaKey: true}]) {
    const event = dispatch("keydown", key);
    assert.equal(event.cancelBubble, true);
    assert.equal(event.defaultPrevented, false);
  }
  assert.equal(dispatch("keydown", {key: "v"}).cancelBubble, false);
  assert.equal(received.length, 0);
  const examples = ["CCO", "\nReShiki\n\n  1  0  0  0  0  0            999 V2000\nM  END\n",
                    'RESHIKI_DRAWING_V1\n{"atoms":[{"id":42,"element":"C"}],"bonds":[]}'];
  for (const text of examples) {
    const event = dispatch("paste", {clipboardData: {
      getData: type => type === "text/plain" ? text : "",
    }});
    assert.equal(event.defaultPrevented, true);
  }
  document.tagName = "INPUT";
  assert.equal(dispatch("paste", {}).defaultPrevented, false);
  unbind();
  document.tagName = "CANVAS";
  assert.equal(dispatch("keydown", {key: "v", ctrlKey: true}).cancelBubble, false);
  assert.equal(dispatch("paste", {}).defaultPrevented, false);
  assert.deepEqual(await Promise.all(received), examples);
});

test("the button reads plain text and passes permission errors to the workspace", async () => {
  const clipboard = {readText: async () => "CCO"};
  Object.defineProperty(globalThis, "navigator", {value: {clipboard}, configurable: true});
  assert.equal(await readClipboard(), "CCO");
  clipboard.readText = async () => { throw new Error("Permission denied"); };
  await assert.rejects(readClipboard(), /Permission denied/);
});
