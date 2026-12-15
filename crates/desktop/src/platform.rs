//! Desktop imports keep their paths so the reader can discover sibling files.
//! Web imports carry their contents, keyed by the browser's relative paths.

#[cfg(not(target_arch = "wasm32"))]
pub async fn pick(folder: bool) -> Result<Vec<(String, Vec<u8>)>, String> {
    let dialog = rfd::AsyncFileDialog::new();
    let files = if folder {
        dialog.pick_folder().await.into_iter().collect()
    } else {
        dialog.pick_files().await.unwrap_or_default()
    };
    files
        .into_iter()
        .map(|file| {
            let path = file.path().to_str().ok_or("Cannot open a non-UTF-8 path")?;
            Ok((path.to_owned(), Vec::new()))
        })
        .collect()
}

#[cfg(not(target_arch = "wasm32"))]
pub async fn save(name: String, bytes: Vec<u8>) -> Result<String, String> {
    let file = rfd::AsyncFileDialog::new()
        .set_file_name(name)
        .save_file()
        .await
        .ok_or("Save cancelled")?;
    let path = file.path().display().to_string();
    file.write(&bytes)
        .await
        .map_err(|err| format!("{path}: {err}"))?;
    Ok(path)
}

#[cfg(not(target_arch = "wasm32"))]
pub async fn run_worker(
    _job_id: u64,
    job: renmr::worker::Job,
    stop: std::sync::Arc<std::sync::atomic::AtomicBool>,
) -> renmr::Result<renmr::worker::JobResult> {
    use std::sync::atomic::Ordering;
    let (tx, rx) = iced::futures::channel::oneshot::channel();
    std::thread::spawn(move || {
        let result = renmr::worker::run(job, || stop.load(Ordering::Relaxed));
        let _ = tx.send(result);
    });
    rx.await
        .unwrap_or_else(|_| Err("Background worker stopped unexpectedly.".into()))
}

#[cfg(not(target_arch = "wasm32"))]
pub async fn copy_text(text: String) -> Result<(), String> {
    crate::clipboard::copy(text).await
}

#[cfg(not(target_arch = "wasm32"))]
pub async fn paste_plain_text() -> Result<String, String> {
    crate::clipboard::paste_text().await
}

#[cfg(not(target_arch = "wasm32"))]
pub fn cancel_worker(_job_id: u64) {}

#[cfg(target_arch = "wasm32")]
pub use browser::{
    cancel_worker, copy_text, drops, paste, paste_plain_text, pastes, pick, run_worker, save,
};

#[cfg(target_arch = "wasm32")]
mod browser {
    use iced::{Subscription, futures::SinkExt, futures::StreamExt, futures::channel::mpsc};
    use js_sys::{Array, Function, Promise, Uint8Array};
    use wasm_bindgen::{JsCast, prelude::*};
    use wasm_bindgen_futures::JsFuture;
    use web_sys::{Blob, File, HtmlAnchorElement, Url};

    type EventCallback = Closure<dyn Fn(Promise)>;

    #[wasm_bindgen(module = "/../../web/files.js")]
    extern "C" {
        #[wasm_bindgen(js_name = pickFiles)]
        fn pick_files(folder: bool) -> Promise;
        fn listen(send: &EventCallback) -> Function;
        #[wasm_bindgen(js_name = listenPaste)]
        fn listen_paste(send: &EventCallback) -> Function;
        #[wasm_bindgen(js_name = readClipboard)]
        fn read_clipboard() -> Promise;
        #[wasm_bindgen(js_name = writeClipboard)]
        fn write_clipboard(text: &str) -> Promise;
    }

    #[wasm_bindgen(module = "/../../web/worker.js")]
    extern "C" {
        #[wasm_bindgen(js_name = runWorker)]
        fn run_worker_js(job_id: f64, payload: &[u8]) -> Promise;
        #[wasm_bindgen(js_name = cancelWorker)]
        fn cancel_worker_js(job_id: f64);
    }

    pub fn cancel_worker(job_id: u64) {
        cancel_worker_js(job_id as f64);
    }

    pub async fn run_worker(
        job_id: u64,
        job: renmr::worker::Job,
        _stop: std::sync::Arc<std::sync::atomic::AtomicBool>,
    ) -> renmr::Result<renmr::worker::JobResult> {
        let payload = renmr::worker::encode_job(&job)?;
        let value = JsFuture::from(run_worker_js(job_id as f64, &payload))
            .await
            .map_err(|err| {
                js_sys::Error::from(err)
                    .message()
                    .as_string()
                    .unwrap_or_else(|| "Background worker failed.".into())
            })?;
        let bytes = Uint8Array::new(&value).to_vec();
        renmr::worker::decode_result(&bytes)
    }

    pub async fn pick(folder: bool) -> Result<renmr::Files, String> {
        read(pick_files(folder)).await
    }

    pub fn drops() -> Subscription<Result<renmr::Files, String>> {
        Subscription::run(|| events(listen).then(read))
    }

    pub fn pastes() -> Subscription<renmr::Result<String>> {
        Subscription::run(|| events(listen_paste).then(clipboard_text))
    }

    pub fn paste() -> impl Future<Output = renmr::Result<String>> {
        // Start the browser permission request during the button action.
        clipboard_text(read_clipboard())
    }

    pub fn paste_plain_text() -> impl Future<Output = renmr::Result<String>> {
        // Start the browser clipboard request synchronously inside the button gesture.
        let promise = read_clipboard();
        async move {
            JsFuture::from(promise)
                .await
                .map_err(|_| "Browser blocked clipboard access. Paste directly into the text box.")?
                .as_string()
                .filter(|text| !text.trim().is_empty())
                .ok_or_else(|| "Clipboard is empty. Copy SI NMR text first.".into())
        }
    }

    pub fn copy_text(text: String) -> impl Future<Output = renmr::Result<()>> {
        // Start the browser clipboard write synchronously inside the button gesture.
        let promise = write_clipboard(&text);
        async move {
            JsFuture::from(promise)
                .await
                .map_err(|_| "Browser blocked clipboard write. Use Save instead.")?;
            Ok(())
        }
    }

    async fn clipboard_text(promise: Promise) -> renmr::Result<String> {
        JsFuture::from(promise)
            .await
            .map_err(|_| "Browser blocked clipboard access. Use Ctrl+V or Cmd+V to paste.")?
            .as_string()
            .filter(|text| !text.trim().is_empty())
            .ok_or_else(|| "Copy text first. In ReShiki, use Copy as… → SMILES or MOL.".into())
    }

    fn events(
        register: fn(&EventCallback) -> Function,
    ) -> impl iced::futures::Stream<Item = Promise> {
        iced::stream::channel(1, async move |mut output| {
            let (sender, mut receiver) = mpsc::unbounded();
            let callback = EventCallback::new(move |event| {
                let _ = sender.unbounded_send(event);
            });
            let _listener = Listener(register(&callback));
            while let Some(event) = receiver.next().await {
                if output.send(event).await.is_err() {
                    break;
                }
            }
        })
    }

    struct Listener(Function);
    impl Drop for Listener {
        fn drop(&mut self) {
            let _ = self.0.call0(&JsValue::UNDEFINED);
        }
    }

    async fn read(selection: Promise) -> Result<renmr::Files, String> {
        let entries = JsFuture::from(selection)
            .await
            .map_err(|err| {
                js_sys::Error::from(err)
                    .message()
                    .as_string()
                    .unwrap_or_else(|| "Cannot open selection".into())
            })?
            .unchecked_into::<Array>();
        if entries.length() == 0 {
            return Ok(Vec::new());
        }
        let mut result = Vec::new();
        let mut remaining = renmr::LIMIT;
        for entry in entries {
            let pair = entry.unchecked_into::<Array>();
            let path = pair
                .get(0)
                .as_string()
                .filter(|s| !s.is_empty())
                .ok_or("Missing relative file path")?;
            let file = pair.get(1).unchecked_into::<File>();
            if path.contains('/')
                && (path.split('/').any(|part| part.starts_with('.'))
                    || !renmr::possible(&file.name().to_ascii_lowercase()))
            {
                continue;
            }
            remaining = remaining
                .checked_sub(file.size() as u64)
                .ok_or("Selection exceeds 512 MiB. Open a smaller experiment folder.")?;
            let buffer = JsFuture::from(file.array_buffer())
                .await
                .map_err(|_| format!("Cannot read {path}"))?;
            result.push((path, Uint8Array::new(&buffer).to_vec()));
        }
        if result.is_empty() {
            return Err("No supported NMR files found".into());
        }
        result.sort_by(|a, b| a.0.cmp(&b.0));
        Ok(result)
    }

    pub async fn save(name: String, bytes: Vec<u8>) -> Result<String, String> {
        let window = web_sys::window().ok_or("No browser window")?;
        let document = window.document().ok_or("No document")?;
        let link: HtmlAnchorElement = document
            .create_element("a")
            .map_err(|_| "Cannot create a download link")?
            .unchecked_into();
        let parts = Array::of1(&Uint8Array::from(bytes.as_slice()));
        let blob =
            Blob::new_with_u8_array_sequence(&parts).map_err(|_| "Cannot prepare download")?;
        let url =
            Url::create_object_url_with_blob(&blob).map_err(|_| "Cannot create download URL")?;
        link.set_href(&url);
        link.set_download(&name);
        link.click();

        // Keep the URL alive while the browser starts the download.
        let cleanup = Closure::once_into_js(move || {
            let _ = Url::revoke_object_url(&url);
        });
        let _ = window
            .set_timeout_with_callback_and_timeout_and_arguments_0(cleanup.unchecked_ref(), 30_000);
        Ok(name)
    }
}
