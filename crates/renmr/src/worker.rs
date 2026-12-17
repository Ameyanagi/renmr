//! Serializable compute-job protocol shared between native background threads
//! and the browser Web Worker (`renmr-worker`).
//!
//! Frames use a zero-dependency hybrid wire format:
//! `[u32_le json_len][UTF-8 JSON header][IEEE-754 f64le binary slab]`.
//! Large floating-point arrays (`ppm`, `y`, spectrum samples, fitted traces)
//! live in the binary slab so 1D/2D datasets transfer at raw 8 bytes/sample
//! without JSON float formatting overhead or `NaN`/`Inf` rejection.
use crate::{Axis, C, Dataset, Result, case, spin, structure};
use serde::{Deserialize, Serialize};

/// Snapshot of a processed `Dataset` for worker jobs.
#[derive(Clone, Debug)]
pub struct DatasetWire {
    pub vendor: String,
    pub experiment: String,
    pub solvent: String,
    pub axes: Vec<Axis>,
    pub processed: bool,
    pub assumed_tms_ppm: Option<f64>,
    pub mixed_sign: Option<bool>,
    pub proton_irradiation: Option<crate::ProtonIrradiation>,
    pub warnings: Vec<String>,
    pub re: Vec<f64>,
    pub im: Vec<f64>,
}

impl DatasetWire {
    pub fn from_dataset(ds: &Dataset) -> Self {
        let has_im = ds.data.iter().any(|z| z.im != 0.0);
        Self {
            vendor: ds.vendor.clone(),
            experiment: ds.experiment.clone(),
            solvent: ds.solvent.clone(),
            axes: ds.axes.clone(),
            processed: ds.processed,
            assumed_tms_ppm: ds.assumed_tms_ppm,
            mixed_sign: ds.mixed_sign,
            proton_irradiation: ds.proton_irradiation,
            warnings: ds.warnings.clone(),
            re: ds.data.iter().map(|z| z.re).collect(),
            im: if has_im {
                ds.data.iter().map(|z| z.im).collect()
            } else {
                Vec::new()
            },
        }
    }

    pub fn into_dataset(self) -> Dataset {
        let data = if self.im.len() == self.re.len() {
            self.re
                .into_iter()
                .zip(self.im)
                .map(|(re, im)| C::new(re, im))
                .collect()
        } else {
            self.re.into_iter().map(|re| C::new(re, 0.0)).collect()
        };
        Dataset {
            vendor: self.vendor,
            experiment: self.experiment,
            solvent: self.solvent,
            scans: None,
            receiver_gain: None,
            relaxation_delay_s: None,
            array_step: None,
            axes: self.axes,
            data,
            processed: self.processed,
            assumed_tms_ppm: self.assumed_tms_ppm,
            mixed_sign: self.mixed_sign,
            proton_irradiation: self.proton_irradiation,
            warnings: self.warnings,
        }
    }
}

/// Optional post-fit whole-structure check executed inside the worker so 2D
/// peak picking stays off the UI thread.
#[derive(Clone, Debug)]
pub struct FitCheckRequest {
    pub source: String,
    pub prediction: structure::Prediction,
    pub spectra: Vec<DatasetWire>,
}

/// CPU-intensive library jobs that execute off the UI thread.
#[derive(Clone, Debug)]
pub enum Job {
    InferProtons {
        spectrum: DatasetWire,
    },
    AssignProtons {
        source: String,
        ppm: Vec<f64>,
        y: Vec<f64>,
        freq_mhz: f64,
        spectra: Vec<DatasetWire>,
    },
    FindFragment {
        source: String,
        ppm: Vec<f64>,
        y: Vec<f64>,
        freq_mhz: f64,
    },
    FitNear {
        initial: spin::System,
        ppm: Vec<f64>,
        y: Vec<f64>,
        freq_mhz: f64,
        satellites: Vec<spin::SatellitePair>,
    },
    Refine1H {
        prior: spin::System,
        initial: spin::System,
        ppm: Vec<f64>,
        y: Vec<f64>,
        freq_mhz: f64,
        check: Option<FitCheckRequest>,
    },
    FitFrom {
        prior: spin::System,
        initial: spin::System,
        ppm: Vec<f64>,
        y: Vec<f64>,
        freq_mhz: f64,
        check: Option<FitCheckRequest>,
    },
    RefitCommonWidth {
        previous: Box<spin::Fit>,
        prior: spin::System,
        ppm: Vec<f64>,
        y: Vec<f64>,
        freq_mhz: f64,
        check: Option<FitCheckRequest>,
    },
    SearchFormula {
        formula: String,
        spectra: Vec<DatasetWire>,
    },
    CompareStructures {
        choices: Vec<String>,
        active_index: usize,
        spectra: Vec<DatasetWire>,
    },
    FitMixture {
        library: Vec<u8>,
        spectrum: DatasetWire,
    },
}

/// Result returned from executing a [`Job`].
#[derive(Clone, Debug)]
pub enum JobResult {
    InferProtons(Box<spin::ProvisionalFit>),
    AssignProtons {
        assignment: Box<spin::ProtonAssignment>,
        checks: Option<Result<case::Candidate>>,
    },
    FindFragment(Box<spin::FragmentFit>),
    Fit {
        fit: Box<spin::Fit>,
        checks: Option<Result<case::Candidate>>,
    },
    SearchFormula(case::Search),
    CompareStructures {
        evidence: case::Search,
        comparison: Option<spin::Comparison>,
    },
    FitMixture(Box<spin::LibraryFit>),
}

fn run_check(req: FitCheckRequest, fit: &spin::Fit) -> Result<case::Candidate> {
    let owned: Vec<Dataset> = req
        .spectra
        .into_iter()
        .map(DatasetWire::into_dataset)
        .collect();
    let refs: Vec<&Dataset> = owned.iter().collect();
    case::check_after_fit(&req.source, &refs, &req.prediction, fit)
}

/// Execute a compute job directly using the supplied cancellation predicate.
pub fn run(job: Job, cancelled: impl Fn() -> bool) -> Result<JobResult> {
    match job {
        Job::InferProtons { spectrum } => {
            let fit = spin::infer_protons(&spectrum.into_dataset(), cancelled)?;
            Ok(JobResult::InferProtons(Box::new(fit)))
        }
        Job::AssignProtons {
            source,
            ppm,
            y,
            freq_mhz,
            spectra,
        } => {
            let molecule = structure::parse(&source)?;
            let assignment = spin::assign_protons(&molecule, &ppm, &y, freq_mhz, cancelled)?;
            let checks = match &assignment {
                spin::ProtonAssignment::Local(_) => None,
                spin::ProtonAssignment::Whole { prediction, fit } => {
                    let owned: Vec<Dataset> =
                        spectra.into_iter().map(DatasetWire::into_dataset).collect();
                    let refs: Vec<&Dataset> = owned.iter().collect();
                    Some(case::check_after_fit(&source, &refs, prediction, fit))
                }
            };
            Ok(JobResult::AssignProtons {
                assignment: Box::new(assignment),
                checks,
            })
        }
        Job::FindFragment {
            source,
            ppm,
            y,
            freq_mhz,
        } => {
            let molecule = structure::parse(&source)?;
            let found = spin::find_fragment(&molecule, &ppm, &y, freq_mhz, cancelled)?;
            Ok(JobResult::FindFragment(Box::new(found)))
        }
        Job::FitNear {
            initial,
            ppm,
            y,
            freq_mhz,
            satellites,
        } => {
            let fit = spin::fit_near_with_satellites(
                &initial,
                &ppm,
                &y,
                freq_mhz,
                &satellites,
                cancelled,
            )?;
            Ok(JobResult::Fit {
                fit: Box::new(fit),
                checks: None,
            })
        }
        Job::Refine1H {
            prior,
            initial,
            ppm,
            y,
            freq_mhz,
            check,
        } => {
            let ties = check
                .as_ref()
                .and_then(|req| {
                    (req.prediction.system.spins.len() == prior.spins.len()
                        && req.prediction.system.couplings.len() == prior.couplings.len())
                    .then(|| structure::parse(&req.source).ok())
                    .flatten()
                    .map(|mol| mol.internal_symmetry(&req.prediction))
                })
                .unwrap_or_default();
            let fit = spin::refine_assignment_with_ties(
                &prior,
                spin::AssignmentStart::Supplied(&initial),
                &ties,
                &ppm,
                &y,
                freq_mhz,
                cancelled,
            )?;
            let checks = check.map(|req| run_check(req, &fit));
            Ok(JobResult::Fit {
                fit: Box::new(fit),
                checks,
            })
        }
        Job::FitFrom {
            prior,
            initial,
            ppm,
            y,
            freq_mhz,
            check,
        } => {
            let fit = spin::fit_from_with_cancel(&prior, &initial, &ppm, &y, freq_mhz, cancelled)?;
            let checks = check.map(|req| run_check(req, &fit));
            Ok(JobResult::Fit {
                fit: Box::new(fit),
                checks,
            })
        }
        Job::RefitCommonWidth {
            previous,
            prior,
            ppm,
            y,
            freq_mhz,
            check,
        } => {
            let fit = previous.refit_common_width(&prior, &ppm, &y, freq_mhz, cancelled)?;
            let checks = check.map(|req| run_check(req, &fit));
            Ok(JobResult::Fit {
                fit: Box::new(fit),
                checks,
            })
        }
        Job::SearchFormula { formula, spectra } => {
            let owned: Vec<Dataset> = spectra.into_iter().map(DatasetWire::into_dataset).collect();
            let refs: Vec<&Dataset> = owned.iter().collect();
            let search = case::search(formula.trim(), &refs)?;
            Ok(JobResult::SearchFormula(search))
        }
        Job::CompareStructures {
            choices,
            active_index,
            spectra,
        } => {
            let choice_refs: Vec<&str> = choices.iter().map(String::as_str).collect();
            let owned: Vec<Dataset> = spectra.into_iter().map(DatasetWire::into_dataset).collect();
            let refs: Vec<&Dataset> = owned.iter().collect();
            let evidence = case::rank(&choice_refs, &refs)?;
            let active_ds = owned
                .get(active_index)
                .ok_or("Active spectrum index out of range.")?;
            let comparison = if let [axis] = active_ds.axes.as_slice()
                && axis.nucleus.trim_start_matches('^') == "1H"
            {
                Some(spin::compare_with_cancel(
                    &choice_refs,
                    active_ds,
                    cancelled,
                )?)
            } else {
                None
            };
            Ok(JobResult::CompareStructures {
                evidence,
                comparison,
            })
        }
        Job::FitMixture { library, spectrum } => {
            let ds = spectrum.into_dataset();
            let fit = spin::fit_library(library.as_slice(), &ds)?;
            Ok(JobResult::FitMixture(Box::new(fit)))
        }
    }
}

// --- Binary + JSON hybrid framing ---

#[derive(Clone, Copy, Serialize, Deserialize)]
struct SlabRef {
    offset: usize,
    len: usize,
}

#[derive(Default)]
struct SlabWriter {
    bytes: Vec<u8>,
}

impl SlabWriter {
    fn push(&mut self, values: &[f64]) -> SlabRef {
        let offset = self.bytes.len();
        self.bytes.reserve(values.len() * 8);
        for &v in values {
            self.bytes.extend_from_slice(&v.to_le_bytes());
        }
        SlabRef {
            offset,
            len: values.len(),
        }
    }
}

struct SlabReader<'a> {
    bytes: &'a [u8],
}

impl<'a> SlabReader<'a> {
    fn read(&self, r: SlabRef) -> Result<Vec<f64>> {
        let byte_len = r.len.checked_mul(8).ok_or("Worker slab size overflow.")?;
        let end = r
            .offset
            .checked_add(byte_len)
            .ok_or("Worker slab range overflow.")?;
        let slice = self
            .bytes
            .get(r.offset..end)
            .ok_or("Truncated worker binary slab.")?;
        let mut out = Vec::with_capacity(r.len);
        for chunk in slice.as_chunks::<8>().0 {
            out.push(f64::from_le_bytes(*chunk));
        }
        Ok(out)
    }
}

fn pack_frame<T: Serialize>(header: &T, slab: Vec<u8>) -> Result<Vec<u8>> {
    let json =
        serde_json::to_vec(header).map_err(|e| format!("Failed to encode worker header: {e}"))?;
    let json_len = u32::try_from(json.len()).map_err(|_| "Worker header exceeds size limit.")?;
    let mut frame = Vec::with_capacity(4 + json.len() + slab.len());
    frame.extend_from_slice(&json_len.to_le_bytes());
    frame.extend_from_slice(&json);
    frame.extend_from_slice(&slab);
    Ok(frame)
}

fn unpack_frame<'a, T: for<'de> Deserialize<'de>>(frame: &'a [u8]) -> Result<(T, SlabReader<'a>)> {
    if frame.len() < 4 {
        return Err("Truncated worker frame.".into());
    }
    let json_len = u32::from_le_bytes(frame[0..4].try_into().unwrap()) as usize;
    let body_start = 4_usize
        .checked_add(json_len)
        .filter(|&end| end <= frame.len())
        .ok_or("Invalid worker frame header length.")?;
    let header: T = serde_json::from_slice(&frame[4..body_start])
        .map_err(|e| format!("Invalid worker request: {e}"))?;
    Ok((
        header,
        SlabReader {
            bytes: &frame[body_start..],
        },
    ))
}

#[derive(Serialize, Deserialize)]
struct DatasetHeader {
    vendor: String,
    experiment: String,
    solvent: String,
    axes: Vec<Axis>,
    processed: bool,
    assumed_tms_ppm: Option<f64>,
    mixed_sign: Option<bool>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    proton_irradiation: Option<crate::ProtonIrradiation>,
    warnings: Vec<String>,
    re: SlabRef,
    im: SlabRef,
}

impl DatasetHeader {
    fn pack(ds: &DatasetWire, slab: &mut SlabWriter) -> Self {
        Self {
            vendor: ds.vendor.clone(),
            experiment: ds.experiment.clone(),
            solvent: ds.solvent.clone(),
            axes: ds.axes.clone(),
            processed: ds.processed,
            assumed_tms_ppm: ds.assumed_tms_ppm,
            mixed_sign: ds.mixed_sign,
            proton_irradiation: ds.proton_irradiation,
            warnings: ds.warnings.clone(),
            re: slab.push(&ds.re),
            im: slab.push(&ds.im),
        }
    }

    fn unpack(self, slab: &SlabReader<'_>) -> Result<DatasetWire> {
        Ok(DatasetWire {
            vendor: self.vendor,
            experiment: self.experiment,
            solvent: self.solvent,
            axes: self.axes,
            processed: self.processed,
            assumed_tms_ppm: self.assumed_tms_ppm,
            mixed_sign: self.mixed_sign,
            proton_irradiation: self.proton_irradiation,
            warnings: self.warnings,
            re: slab.read(self.re)?,
            im: slab.read(self.im)?,
        })
    }
}

#[derive(Serialize, Deserialize)]
struct FitTraces {
    simulated: SlabRef,
    satellite_signal: SlabRef,
    residual: SlabRef,
}

fn strip_fit_traces(fit: &mut spin::Fit, slab: &mut SlabWriter) -> FitTraces {
    let traces = FitTraces {
        simulated: slab.push(&fit.simulated),
        satellite_signal: slab.push(&fit.satellite_signal),
        residual: slab.push(&fit.residual),
    };
    fit.simulated.clear();
    fit.satellite_signal.clear();
    fit.residual.clear();
    traces
}

fn restore_fit_traces(fit: &mut spin::Fit, traces: FitTraces, slab: &SlabReader<'_>) -> Result<()> {
    fit.simulated = slab.read(traces.simulated)?;
    fit.satellite_signal = slab.read(traces.satellite_signal)?;
    fit.residual = slab.read(traces.residual)?;
    Ok(())
}

#[derive(Serialize, Deserialize)]
struct MixtureTraces {
    simulated: SlabRef,
    baseline: SlabRef,
    residual: SlabRef,
    components: Vec<Option<SlabRef>>,
}

fn strip_mixture_traces(lib: &mut spin::LibraryFit, slab: &mut SlabWriter) -> MixtureTraces {
    let components = lib
        .fit
        .components
        .iter_mut()
        .map(|c| {
            c.trace.as_mut().map(|t| {
                let r = slab.push(t);
                t.clear();
                r
            })
        })
        .collect();
    let traces = MixtureTraces {
        simulated: slab.push(&lib.fit.simulated),
        baseline: slab.push(&lib.fit.baseline),
        residual: slab.push(&lib.fit.residual),
        components,
    };
    lib.fit.simulated.clear();
    lib.fit.baseline.clear();
    lib.fit.residual.clear();
    traces
}

fn restore_mixture_traces(
    lib: &mut spin::LibraryFit,
    traces: MixtureTraces,
    slab: &SlabReader<'_>,
) -> Result<()> {
    lib.fit.simulated = slab.read(traces.simulated)?;
    lib.fit.baseline = slab.read(traces.baseline)?;
    lib.fit.residual = slab.read(traces.residual)?;
    for (comp, slot) in lib.fit.components.iter_mut().zip(traces.components) {
        if let Some(r) = slot {
            comp.trace = Some(slab.read(r)?);
        }
    }
    Ok(())
}

#[derive(Serialize, Deserialize)]
struct FitCheckHeader {
    source: String,
    prediction: structure::Prediction,
    spectra: Vec<DatasetHeader>,
}

impl FitCheckHeader {
    fn pack(req: &FitCheckRequest, slab: &mut SlabWriter) -> Self {
        Self {
            source: req.source.clone(),
            prediction: req.prediction.clone(),
            spectra: req
                .spectra
                .iter()
                .map(|d| DatasetHeader::pack(d, slab))
                .collect(),
        }
    }

    fn unpack(self, slab: &SlabReader<'_>) -> Result<FitCheckRequest> {
        Ok(FitCheckRequest {
            source: self.source,
            prediction: self.prediction,
            spectra: self
                .spectra
                .into_iter()
                .map(|d| d.unpack(slab))
                .collect::<Result<Vec<_>>>()?,
        })
    }
}

#[derive(Serialize, Deserialize)]
enum JobHeader {
    InferProtons {
        spectrum: DatasetHeader,
    },
    AssignProtons {
        source: String,
        ppm: SlabRef,
        y: SlabRef,
        freq_mhz: f64,
        spectra: Vec<DatasetHeader>,
    },
    FindFragment {
        source: String,
        ppm: SlabRef,
        y: SlabRef,
        freq_mhz: f64,
    },
    FitNear {
        initial: spin::System,
        ppm: SlabRef,
        y: SlabRef,
        freq_mhz: f64,
        satellites: Vec<spin::SatellitePair>,
    },
    Refine1H {
        prior: spin::System,
        initial: spin::System,
        ppm: SlabRef,
        y: SlabRef,
        freq_mhz: f64,
        check: Option<FitCheckHeader>,
    },
    FitFrom {
        prior: spin::System,
        initial: spin::System,
        ppm: SlabRef,
        y: SlabRef,
        freq_mhz: f64,
        check: Option<FitCheckHeader>,
    },
    RefitCommonWidth {
        previous: Box<spin::Fit>,
        previous_traces: FitTraces,
        prior: spin::System,
        ppm: SlabRef,
        y: SlabRef,
        freq_mhz: f64,
        check: Option<FitCheckHeader>,
    },
    SearchFormula {
        formula: String,
        spectra: Vec<DatasetHeader>,
    },
    CompareStructures {
        choices: Vec<String>,
        active_index: usize,
        spectra: Vec<DatasetHeader>,
    },
    FitMixture {
        library: Vec<u8>,
        spectrum: DatasetHeader,
    },
}

#[derive(Serialize, Deserialize)]
enum ResultHeader {
    InferProtons {
        fit: Box<spin::ProvisionalFit>,
        simulated: SlabRef,
        residual: SlabRef,
    },
    AssignProtons {
        assignment: Box<spin::ProtonAssignment>,
        traces: FitTraces,
        checks: Option<Result<case::Candidate>>,
    },
    FindFragment {
        found: Box<spin::FragmentFit>,
        traces: FitTraces,
    },
    Fit {
        fit: Box<spin::Fit>,
        traces: FitTraces,
        checks: Option<Result<case::Candidate>>,
    },
    SearchFormula(case::Search),
    CompareStructures {
        evidence: case::Search,
        comparison: Option<spin::Comparison>,
        traces: Vec<FitTraces>,
    },
    FitMixture {
        fit: Box<spin::LibraryFit>,
        traces: MixtureTraces,
    },
}

/// Encode a [`Job`] into a compact binary+JSON worker frame.
pub fn encode_job(job: &Job) -> Result<Vec<u8>> {
    let mut slab = SlabWriter::default();
    let header = match job {
        Job::InferProtons { spectrum } => JobHeader::InferProtons {
            spectrum: DatasetHeader::pack(spectrum, &mut slab),
        },
        Job::AssignProtons {
            source,
            ppm,
            y,
            freq_mhz,
            spectra,
        } => JobHeader::AssignProtons {
            source: source.clone(),
            ppm: slab.push(ppm),
            y: slab.push(y),
            freq_mhz: *freq_mhz,
            spectra: spectra
                .iter()
                .map(|d| DatasetHeader::pack(d, &mut slab))
                .collect(),
        },
        Job::FindFragment {
            source,
            ppm,
            y,
            freq_mhz,
        } => JobHeader::FindFragment {
            source: source.clone(),
            ppm: slab.push(ppm),
            y: slab.push(y),
            freq_mhz: *freq_mhz,
        },
        Job::FitNear {
            initial,
            ppm,
            y,
            freq_mhz,
            satellites,
        } => JobHeader::FitNear {
            initial: initial.clone(),
            ppm: slab.push(ppm),
            y: slab.push(y),
            freq_mhz: *freq_mhz,
            satellites: satellites.clone(),
        },
        Job::Refine1H {
            prior,
            initial,
            ppm,
            y,
            freq_mhz,
            check,
        } => JobHeader::Refine1H {
            prior: prior.clone(),
            initial: initial.clone(),
            ppm: slab.push(ppm),
            y: slab.push(y),
            freq_mhz: *freq_mhz,
            check: check.as_ref().map(|c| FitCheckHeader::pack(c, &mut slab)),
        },
        Job::FitFrom {
            prior,
            initial,
            ppm,
            y,
            freq_mhz,
            check,
        } => JobHeader::FitFrom {
            prior: prior.clone(),
            initial: initial.clone(),
            ppm: slab.push(ppm),
            y: slab.push(y),
            freq_mhz: *freq_mhz,
            check: check.as_ref().map(|c| FitCheckHeader::pack(c, &mut slab)),
        },
        Job::RefitCommonWidth {
            previous,
            prior,
            ppm,
            y,
            freq_mhz,
            check,
        } => {
            let mut stripped = previous.clone();
            let previous_traces = strip_fit_traces(&mut stripped, &mut slab);
            JobHeader::RefitCommonWidth {
                previous: stripped,
                previous_traces,
                prior: prior.clone(),
                ppm: slab.push(ppm),
                y: slab.push(y),
                freq_mhz: *freq_mhz,
                check: check.as_ref().map(|c| FitCheckHeader::pack(c, &mut slab)),
            }
        }
        Job::SearchFormula { formula, spectra } => JobHeader::SearchFormula {
            formula: formula.clone(),
            spectra: spectra
                .iter()
                .map(|d| DatasetHeader::pack(d, &mut slab))
                .collect(),
        },
        Job::CompareStructures {
            choices,
            active_index,
            spectra,
        } => JobHeader::CompareStructures {
            choices: choices.clone(),
            active_index: *active_index,
            spectra: spectra
                .iter()
                .map(|d| DatasetHeader::pack(d, &mut slab))
                .collect(),
        },
        Job::FitMixture { library, spectrum } => JobHeader::FitMixture {
            library: library.clone(),
            spectrum: DatasetHeader::pack(spectrum, &mut slab),
        },
    };
    pack_frame(&header, slab.bytes)
}

/// Decode a [`Job`] from a binary+JSON worker frame.
pub fn decode_job(frame: &[u8]) -> Result<Job> {
    let (header, slab) = unpack_frame::<JobHeader>(frame)?;
    Ok(match header {
        JobHeader::InferProtons { spectrum } => Job::InferProtons {
            spectrum: spectrum.unpack(&slab)?,
        },
        JobHeader::AssignProtons {
            source,
            ppm,
            y,
            freq_mhz,
            spectra,
        } => Job::AssignProtons {
            source,
            ppm: slab.read(ppm)?,
            y: slab.read(y)?,
            freq_mhz,
            spectra: spectra
                .into_iter()
                .map(|d| d.unpack(&slab))
                .collect::<Result<Vec<_>>>()?,
        },
        JobHeader::FindFragment {
            source,
            ppm,
            y,
            freq_mhz,
        } => Job::FindFragment {
            source,
            ppm: slab.read(ppm)?,
            y: slab.read(y)?,
            freq_mhz,
        },
        JobHeader::FitNear {
            initial,
            ppm,
            y,
            freq_mhz,
            satellites,
        } => Job::FitNear {
            initial,
            ppm: slab.read(ppm)?,
            y: slab.read(y)?,
            freq_mhz,
            satellites,
        },
        JobHeader::Refine1H {
            prior,
            initial,
            ppm,
            y,
            freq_mhz,
            check,
        } => Job::Refine1H {
            prior,
            initial,
            ppm: slab.read(ppm)?,
            y: slab.read(y)?,
            freq_mhz,
            check: check.map(|c| c.unpack(&slab)).transpose()?,
        },
        JobHeader::FitFrom {
            prior,
            initial,
            ppm,
            y,
            freq_mhz,
            check,
        } => Job::FitFrom {
            prior,
            initial,
            ppm: slab.read(ppm)?,
            y: slab.read(y)?,
            freq_mhz,
            check: check.map(|c| c.unpack(&slab)).transpose()?,
        },
        JobHeader::RefitCommonWidth {
            mut previous,
            previous_traces,
            prior,
            ppm,
            y,
            freq_mhz,
            check,
        } => {
            restore_fit_traces(&mut previous, previous_traces, &slab)?;
            Job::RefitCommonWidth {
                previous,
                prior,
                ppm: slab.read(ppm)?,
                y: slab.read(y)?,
                freq_mhz,
                check: check.map(|c| c.unpack(&slab)).transpose()?,
            }
        }
        JobHeader::SearchFormula { formula, spectra } => Job::SearchFormula {
            formula,
            spectra: spectra
                .into_iter()
                .map(|d| d.unpack(&slab))
                .collect::<Result<Vec<_>>>()?,
        },
        JobHeader::CompareStructures {
            choices,
            active_index,
            spectra,
        } => Job::CompareStructures {
            choices,
            active_index,
            spectra: spectra
                .into_iter()
                .map(|d| d.unpack(&slab))
                .collect::<Result<Vec<_>>>()?,
        },
        JobHeader::FitMixture { library, spectrum } => Job::FitMixture {
            library,
            spectrum: spectrum.unpack(&slab)?,
        },
    })
}

/// Encode a `Result<JobResult>` into a compact binary+JSON worker frame.
pub fn encode_result(outcome: Result<JobResult>) -> Result<Vec<u8>> {
    let mut slab = SlabWriter::default();
    let header: Result<ResultHeader> = outcome.map(|res| match res {
        JobResult::InferProtons(mut fit) => {
            let simulated = slab.push(&fit.simulated);
            let residual = slab.push(&fit.residual);
            fit.simulated.clear();
            fit.residual.clear();
            ResultHeader::InferProtons {
                fit,
                simulated,
                residual,
            }
        }
        JobResult::AssignProtons {
            mut assignment,
            checks,
        } => {
            let traces = match assignment.as_mut() {
                spin::ProtonAssignment::Local(f) => strip_fit_traces(&mut f.fit, &mut slab),
                spin::ProtonAssignment::Whole { fit, .. } => strip_fit_traces(fit, &mut slab),
            };
            ResultHeader::AssignProtons {
                assignment,
                traces,
                checks,
            }
        }
        JobResult::FindFragment(mut found) => {
            let traces = strip_fit_traces(&mut found.fit, &mut slab);
            ResultHeader::FindFragment { found, traces }
        }
        JobResult::Fit { mut fit, checks } => {
            let traces = strip_fit_traces(&mut fit, &mut slab);
            ResultHeader::Fit {
                fit,
                traces,
                checks,
            }
        }
        JobResult::SearchFormula(s) => ResultHeader::SearchFormula(s),
        JobResult::CompareStructures {
            evidence,
            mut comparison,
        } => {
            let traces = comparison
                .as_mut()
                .map(|cmp| {
                    cmp.candidates
                        .iter_mut()
                        .map(|c| strip_fit_traces(&mut c.fit, &mut slab))
                        .collect()
                })
                .unwrap_or_default();
            ResultHeader::CompareStructures {
                evidence,
                comparison,
                traces,
            }
        }
        JobResult::FitMixture(mut fit) => {
            let traces = strip_mixture_traces(&mut fit, &mut slab);
            ResultHeader::FitMixture { fit, traces }
        }
    });
    pack_frame(&header, slab.bytes)
}

/// Decode a `Result<JobResult>` from a binary+JSON worker frame.
pub fn decode_result(frame: &[u8]) -> Result<JobResult> {
    let (header, slab) = unpack_frame::<Result<ResultHeader>>(frame)?;
    match header? {
        ResultHeader::InferProtons {
            mut fit,
            simulated,
            residual,
        } => {
            fit.simulated = slab.read(simulated)?;
            fit.residual = slab.read(residual)?;
            Ok(JobResult::InferProtons(fit))
        }
        ResultHeader::AssignProtons {
            mut assignment,
            traces,
            checks,
        } => {
            match assignment.as_mut() {
                spin::ProtonAssignment::Local(f) => restore_fit_traces(&mut f.fit, traces, &slab)?,
                spin::ProtonAssignment::Whole { fit, .. } => {
                    restore_fit_traces(fit, traces, &slab)?
                }
            }
            Ok(JobResult::AssignProtons { assignment, checks })
        }
        ResultHeader::FindFragment { mut found, traces } => {
            restore_fit_traces(&mut found.fit, traces, &slab)?;
            Ok(JobResult::FindFragment(found))
        }
        ResultHeader::Fit {
            mut fit,
            traces,
            checks,
        } => {
            restore_fit_traces(&mut fit, traces, &slab)?;
            Ok(JobResult::Fit { fit, checks })
        }
        ResultHeader::SearchFormula(s) => Ok(JobResult::SearchFormula(s)),
        ResultHeader::CompareStructures {
            evidence,
            mut comparison,
            traces,
        } => {
            if let Some(cmp) = comparison.as_mut() {
                for (cand, tr) in cmp.candidates.iter_mut().zip(traces) {
                    restore_fit_traces(&mut cand.fit, tr, &slab)?;
                }
            }
            Ok(JobResult::CompareStructures {
                evidence,
                comparison,
            })
        }
        ResultHeader::FitMixture { mut fit, traces } => {
            restore_mixture_traces(&mut fit, traces, &slab)?;
            Ok(JobResult::FitMixture(fit))
        }
    }
}

/// Binary+JSON frame entrypoint invoked by the WASM Web Worker (`renmr-worker`).
pub fn execute_frame(request: &[u8]) -> Vec<u8> {
    let outcome = decode_job(request).and_then(|job| run(job, || false));
    encode_result(outcome).unwrap_or_else(|e| {
        pack_frame(&Err::<ResultHeader, String>(e), Vec::new()).unwrap_or_default()
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Mode;

    fn synthetic_singlet_dataset(n: usize) -> Dataset {
        let ppm_center = 3.30;
        let width_hz = 2000.0;
        let freq = 400.0;
        let axis = Axis {
            nucleus: "1H".into(),
            points: n,
            width_hz,
            frequency_mhz: freq,
            center_ppm: 2.5,
            delay: 0.0,
            mode: Mode::Direct,
            conjugate: false,
        };
        let half_ppm = 1.0 / freq;
        let data = (0..n)
            .map(|i| {
                let d = (axis.ppm(i) - ppm_center) / half_ppm;
                C::new(1.0 / (1.0 + d * d), 0.0)
            })
            .collect();
        Dataset {
            vendor: "Synthetic".into(),
            experiment: "1H".into(),
            solvent: "CDCl3".into(),
            axes: vec![axis],
            data,
            processed: true,
            ..Default::default()
        }
    }

    #[test]
    fn provisional_proton_frame_keeps_both_traces_in_the_binary_slab() {
        let mut ds = synthetic_singlet_dataset(8192);
        ds.proton_irradiation = Some(crate::ProtonIrradiation::OffsetHz(-287.));
        let job = Job::InferProtons {
            spectrum: DatasetWire::from_dataset(&ds),
        };
        let request = encode_job(&job).unwrap();
        let Job::InferProtons { spectrum } = decode_job(&request).unwrap() else {
            panic!("expected provisional proton request");
        };
        assert_eq!(
            spectrum.into_dataset().proton_irradiation,
            Some(crate::ProtonIrradiation::OffsetHz(-287.))
        );
        let response = execute_frame(&request);
        let (header, slab) = unpack_frame::<Result<ResultHeader>>(&response).unwrap();
        let ResultHeader::InferProtons { fit, .. } = header.unwrap() else {
            panic!("expected provisional proton fit");
        };
        assert!(fit.simulated.is_empty() && fit.residual.is_empty());
        assert_eq!(slab.bytes.len(), 2 * ds.data.len() * size_of::<f64>());
        let JobResult::InferProtons(fit) = decode_result(&response).unwrap() else {
            panic!("expected provisional proton fit");
        };
        let direct = spin::infer_protons(&ds, || false).unwrap();
        assert_eq!(fit.groups.len(), 1);
        assert!((fit.groups[0].system.spins[0].ppm - 3.30).abs() < 0.01);
        assert_eq!(fit.unassigned_ppm, direct.unassigned_ppm);
        assert_eq!(fit.relative_error, direct.relative_error);
        assert_eq!(fit.simulated, direct.simulated);
        assert_eq!(fit.residual, direct.residual);
        assert_eq!(fit.warnings, direct.warnings);
        assert!(decode_result(&response[..response.len() - 1]).is_err());
    }

    #[test]
    fn provisional_proton_job_honors_cancellation() {
        let job = Job::InferProtons {
            spectrum: DatasetWire::from_dataset(&synthetic_singlet_dataset(8192)),
        };
        let error = run(job, || true).unwrap_err();
        assert!(error.to_lowercase().contains("cancel"), "{error}");
    }

    #[test]
    fn worker_frame_round_trips_fit_assign_compare_mixture_and_non_finite() {
        let ds = synthetic_singlet_dataset(1024);
        let a = &ds.axes[0];
        let ppm: Vec<f64> = (0..a.points).map(|i| a.ppm(i)).collect();
        let y: Vec<f64> = ds.data.iter().map(|z| z.re).collect();

        // 1. FitFrom
        let sys = spin::System {
            spins: vec![spin::Spin {
                ppm: 3.32,
                sigma_ppm: 0.25,
                count: 6,
                pinned: false,
                copies: 1,
            }],
            couplings: vec![],
            linewidth_hz: 1.5,
        };
        let req = encode_job(&Job::FitFrom {
            prior: sys.clone(),
            initial: sys,
            ppm: ppm.clone(),
            y: y.clone(),
            freq_mhz: a.frequency_mhz,
            check: None,
        })
        .unwrap();
        match decode_result(&execute_frame(&req)).expect("fit succeeds") {
            JobResult::Fit { fit, checks } => {
                assert!((fit.system.spins[0].ppm - 3.30).abs() < 0.01);
                assert_eq!(fit.simulated.len(), a.points);
                assert!(checks.is_none());
            }
            other => panic!("unexpected result: {other:?}"),
        }

        // 2. AssignProtons (includes post-fit checks inside worker)
        let wire = DatasetWire::from_dataset(&ds);
        let req = encode_job(&Job::AssignProtons {
            source: "COC".into(),
            ppm: ppm.clone(),
            y: y.clone(),
            freq_mhz: a.frequency_mhz,
            spectra: vec![wire.clone()],
        })
        .unwrap();
        match decode_result(&execute_frame(&req)).expect("assign succeeds") {
            JobResult::AssignProtons { assignment, checks } => {
                assert!(matches!(*assignment, spin::ProtonAssignment::Whole { .. }));
                assert!(checks.is_some());
            }
            other => panic!("unexpected result: {other:?}"),
        }

        // 3. CompareStructures (deduplicated active_index)
        let req = encode_job(&Job::CompareStructures {
            choices: vec!["COC".into(), "CC(=O)C".into()],
            active_index: 0,
            spectra: vec![wire.clone()],
        })
        .unwrap();
        match decode_result(&execute_frame(&req)).expect("compare succeeds") {
            JobResult::CompareStructures {
                evidence,
                comparison,
            } => {
                assert_eq!(evidence.candidates.len(), 2);
                let cmp = comparison.expect("1H comparison present");
                assert_eq!(cmp.candidates.len(), 2);
                assert_eq!(cmp.candidates[0].fit.simulated.len(), a.points);
            }
            other => panic!("unexpected result: {other:?}"),
        }

        // 4. FitMixture
        let lib = br#"{"library":[{"name":"DME","sites":[[3.30,6]],"J":[],"width":1.5}],"max_shift_ppm":0.05}"#;
        let req = encode_job(&Job::FitMixture {
            library: lib.to_vec(),
            spectrum: wire,
        })
        .unwrap();
        match decode_result(&execute_frame(&req)).expect("mixture succeeds") {
            JobResult::FitMixture(fit) => {
                assert_eq!(fit.names, vec!["DME"]);
                assert_eq!(fit.fit.simulated.len(), a.points);
            }
            other => panic!("unexpected result: {other:?}"),
        }

        // 5. Non-finite sample survives framing and yields library error, not JSON null error.
        let mut bad_y = y;
        bad_y[10] = f64::NAN;
        let bad_req = encode_job(&Job::AssignProtons {
            source: "COC".into(),
            ppm,
            y: bad_y,
            freq_mhz: a.frequency_mhz,
            spectra: vec![],
        })
        .unwrap();
        let err = decode_result(&execute_frame(&bad_req)).unwrap_err();
        assert!(!err.contains("invalid type: null"), "{err}");

        // 6. Malformed frame fails cleanly.
        assert!(decode_result(&execute_frame(b"bad")).is_err());
    }
}
