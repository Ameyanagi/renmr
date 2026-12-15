//! Lightweight Web Worker compute module for ReNMR WebAssembly builds.
//!
//! Keeps spin fitting, structure screening and mixture fitting off the browser
//! main thread without requiring `SharedArrayBuffer` or COOP/COEP headers.

#[cfg(target_arch = "wasm32")]
use wasm_bindgen::prelude::wasm_bindgen;

#[cfg(target_arch = "wasm32")]
#[wasm_bindgen]
pub fn run_job(request: &[u8]) -> Vec<u8> {
    renmr::worker::execute_frame(request)
}

#[cfg(not(target_arch = "wasm32"))]
pub fn run_job(request: &[u8]) -> Vec<u8> {
    renmr::worker::execute_frame(request)
}
