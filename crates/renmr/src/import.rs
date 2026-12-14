use crate::{Dataset, Result, bruker, extra, jcamp, jeol, varian};
#[cfg(not(target_arch = "wasm32"))]
use std::path::Path;
use std::{
    collections::BTreeMap,
    io::{Cursor, Read},
};

pub type Files = Vec<(String, Vec<u8>)>;
pub type Experiment = (String, Result<Dataset>);
pub const LIMIT: u64 = 512 * 1024 * 1024;

fn folder_file(name: &str) -> bool {
    matches!(
        name,
        "fid"
            | "ser"
            | "acqus"
            | "acqu2s"
            | "acqu3s"
            | "1r"
            | "2rr"
            | "procs"
            | "proc2s"
            | "proc3s"
            | "procpar"
            | "acqu.par"
    ) || extra::recognizes(name, &[])
}

pub fn possible(name: &str) -> bool {
    folder_file(name)
        || matches!(
            name.rsplit('.').next(),
            Some(
                "dx" | "jdx"
                    | "jcamp"
                    | "jdf"
                    | "ft"
                    | "ft1"
                    | "ft2"
                    | "pipe"
                    | "ucsf"
                    | "fid"
                    | "zip"
                    | "1d"
                    | "2d"
            )
        )
}

/// Import a single acquisition from a set of basename/byte pairs.
pub fn read(files: &[(&str, &[u8])]) -> Result<Dataset> {
    let mut records = read_records(files)?;
    if records.len() != 1 {
        return Err("Multiple VNMR FIDs in this series. Use import or open_all.".into());
    }
    Ok(records.pop().unwrap())
}

fn read_records(files: &[(&str, &[u8])]) -> Result<Vec<Dataset>> {
    let get = |key: &str| {
        files
            .iter()
            .find(|(n, _)| n.eq_ignore_ascii_case(key))
            .map(|x| x.1)
    };
    let records = if let Some(par) = get("procpar") {
        varian::read_all(
            get("fid").ok_or("Varian folder is missing fid")?,
            &String::from_utf8_lossy(par),
        )?
    } else if get("acqus").is_some() || get("procs").is_some() {
        vec![bruker::read(files)?]
    } else if let [(_, data)] = files
        && data.starts_with(b"JEOL.NMR")
    {
        vec![jeol::read(data)?]
    } else if let [(name, data)] = files
        && (data.starts_with(b"##")
            || matches!(
                name.to_ascii_lowercase().rsplit('.').next(),
                Some("dx" | "jdx" | "jcamp")
            ))
    {
        vec![jcamp::read(&String::from_utf8_lossy(data))?]
    } else if files.iter().any(|(n, b)| extra::recognizes(n, b)) {
        vec![extra::read(files)?]
    } else {
        return Err("Unrecognized experiment. For Bruker or Varian include the acquisition parameter files.".into());
    };
    for dataset in &records {
        if dataset.axes.iter().any(|a| {
            a.points < 2
                || !(a.width_hz > 0. && a.frequency_mhz > 0.)
                || !a.frequency_mhz.is_finite()
                || !a.step_ppm().is_finite()
                || a.step_ppm() <= 0.
                || !a.center_ppm.is_finite()
                || !a.delay.is_finite()
        }) || dataset.data.iter().any(|x| !x.is_finite())
        {
            return Err("Non-finite samples or invalid calibration".into());
        }
    }
    Ok(records)
}

/// Import all experiments without mixing identically named files across directories.
/// Successful experiments and per-experiment errors are returned together.
pub fn import(files: &[(String, Vec<u8>)]) -> Vec<Experiment> {
    let mut dirs: BTreeMap<&str, Vec<(&str, &[u8])>> = BTreeMap::new();
    let mut out = Vec::new();
    for (path, bytes) in files {
        let (dir, name) = path.rsplit_once('/').unwrap_or(("", path));
        if bytes.starts_with(b"PK\x03\x04") {
            match unzip(bytes) {
                Ok(entries) => {
                    let batch = import(&entries);
                    if batch.is_empty() {
                        out.push((
                            path.clone(),
                            Err("No supported experiments inside ZIP".into()),
                        ))
                    }
                    for (relative, data) in batch {
                        out.push((format!("{path}/{relative}"), data));
                    }
                }
                Err(e) => out.push((name.into(), Err(e))),
            }
        } else if folder_file(&name.to_lowercase())
            && !bytes.starts_with(b"JEOL.NMR")
            && !extra::recognizes("", bytes)
        {
            dirs.entry(dir).or_default().push((name, bytes))
        } else if possible(&name.to_lowercase())
            || files.len() == 1
            || extra::recognizes(name, bytes)
            || bytes.starts_with(b"JEOL.NMR")
            || bytes.starts_with(b"##TITLE=")
        {
            out.push((path.clone(), read(&[(name, bytes)])))
        }
    }
    for (dir, group) in dirs {
        if let Some(&params) = group
            .iter()
            .find(|(n, _)| n.eq_ignore_ascii_case("acqu.par"))
        {
            for &file in group.iter().filter(|(n, _)| extra::recognizes(n, &[])) {
                out.push((format!("{dir}/{}", file.0), read(&[params, file])));
            }
        } else {
            match read_records(&group) {
                Ok(records) => {
                    for dataset in records {
                        let label = match &dataset.array_step {
                            Some(step) if dir.is_empty() => format!("VNMR/{step}"),
                            Some(step) => format!("{dir}/{step}"),
                            None => dir.to_owned(),
                        };
                        out.push((label, Ok(dataset)));
                    }
                }
                Err(e) => out.push((dir.to_owned(), Err(e))),
            }
        }
    }
    out
}

fn unzip(bytes: &[u8]) -> Result<Files> {
    let mut zip = zip::ZipArchive::new(Cursor::new(bytes)).map_err(|e| e.to_string())?;
    let mut budget = LIMIT;
    let mut entries = Vec::new();
    for i in 0..zip.len() {
        let entry = zip.by_index(i).map_err(|e| e.to_string())?;
        if entry.is_dir() || entry.name().starts_with("__MACOSX/") {
            continue;
        }
        let name = entry
            .enclosed_name()
            .ok_or("Invalid ZIP entry path")?
            .to_string_lossy()
            .replace('\\', "/");
        if !possible(&name.rsplit('/').next().unwrap_or("").to_ascii_lowercase()) {
            continue;
        }
        let mut b = Vec::new();
        entry
            .take(budget + 1)
            .read_to_end(&mut b)
            .map_err(|e| e.to_string())?;
        budget = budget
            .checked_sub(b.len() as u64)
            .ok_or("Archive exceeds 512 MiB unpacked")?;
        if !b.starts_with(b"PK\x03\x04") {
            entries.push((name, b));
        }
    }
    Ok(entries)
}

#[cfg(not(target_arch = "wasm32"))]
pub fn open_all(path: &Path) -> Result<Vec<Experiment>> {
    let mut files = Files::new();
    let mut budget = LIMIT;
    let base = path
        .file_name()
        .unwrap_or_default()
        .to_string_lossy()
        .to_ascii_lowercase();
    let one = path.is_file() && folder_file(&base);
    let path = if one {
        path.parent()
            .filter(|p| !p.as_os_str().is_empty())
            .unwrap_or(Path::new("."))
    } else {
        path
    };
    let mut stack = vec![path.to_owned()];
    while let Some(p) = stack.pop() {
        if p.is_dir() {
            for item in std::fs::read_dir(&p).map_err(|e| format!("{}: {e}", p.display()))? {
                let item = item.map_err(|e| e.to_string())?;
                let name = item.file_name().to_string_lossy().to_ascii_lowercase();
                let ty = item.file_type().map_err(|e| e.to_string())?;
                if name.starts_with('.') || ty.is_symlink() {
                    continue;
                }
                if one {
                    let companion = match base.as_str() {
                        "1r" | "2rr" | "procs" | "proc2s" | "proc3s" => {
                            matches!(name.as_str(), "1r" | "2rr" | "procs" | "proc2s" | "proc3s")
                        }
                        "acqu.par" => extra::recognizes(&name, &[]) || name == "acqu.par",
                        _ if extra::recognizes(&base, &[]) => name == base || name == "acqu.par",
                        _ => matches!(
                            name.as_str(),
                            "fid" | "acqus" | "acqu2s" | "acqu3s" | "ser" | "procpar"
                        ),
                    };
                    if !companion || !ty.is_file() {
                        continue;
                    }
                }
                if ty.is_dir() || (ty.is_file() && possible(&name)) {
                    stack.push(item.path())
                }
            }
        } else {
            let size = std::fs::metadata(&p).map_err(|e| e.to_string())?.len();
            budget = budget
                .checked_sub(size)
                .ok_or("Selection exceeds 512 MiB. Open a smaller experiment folder.")?;
            let b = std::fs::read(&p).map_err(|e| format!("{}: {e}", p.display()))?;
            let name = p
                .strip_prefix(path.parent().unwrap_or(path))
                .unwrap_or(&p)
                .to_string_lossy()
                .replace('\\', "/");
            files.push((name, b));
        }
    }
    files.sort_by(|a, b| a.0.cmp(&b.0));
    let experiments = import(&files);
    if experiments.is_empty() {
        return Err("No supported NMR files found".into());
    }
    Ok(experiments)
}

#[cfg(not(target_arch = "wasm32"))]
pub fn open(path: &Path) -> Result<Dataset> {
    let first = open_all(path)?
        .into_iter()
        .next()
        .ok_or("No acquisition found")?
        .1?;
    if first.array_step.as_ref().is_some_and(|step| step.total > 1) {
        return Err("Multiple VNMR FIDs in this series. Use open_all.".into());
    }
    Ok(first)
}
