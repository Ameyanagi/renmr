# Search local nmrshiftdb2 reference spectra

Download [`nmrshiftdb2withsignals.sd`](https://sourceforge.net/projects/nmrshiftdb2/files/data/nmrshiftdb2withsignals.sd/download) from the [official list of formats](https://nmrshiftdb.nmr.uni-koeln.de/nmrshiftdbhtml/t1.html). Choose **sdf with spectra**. Keep the download outside the repository. ReNMR reads this file locally, one molecule at a time. No reference data or third-party search code is bundled. The search sends no shifts or structures to a server.

## Try a peak list

From the repository root, set `db` to the downloaded file. The example takes a path, nucleus, tolerance in ppm, solvent and one or more observed chemical shifts in ppm. These commands use the six carbon shifts and four proton multiplet centers from [BMRB bmse000944](../fixtures/bmse000944/bmse000944.str).

```sh
db="$HOME/Downloads/nmrshiftdb2withsignals.sd"
cargo run -p renmr --example shiftdb -- "$db" 13C 0.5 - 14.097 30.183 50.159 61.419 167.154 200.753
cargo run -p renmr --example shiftdb -- "$db" 1H 0.04 CDCl3 1.290 2.280 3.457 4.209
```

Use `-` to include all solvents, including unknown and unreported ones. A filter matches the full label or a parenthesized abbreviation, ignoring ASCII case. For example, `CDCl3` matches `Chloroform-D1 (CDCl3)`. The filter does no general chemical name normalization. Use the whole label for a solvent mixture.

The CLI lists up to ten spectra. Each row identifies the molecule by its nmrshiftdb2 ID and InChIKey. The spectrum number is local to that molecule in the downloaded file. The table reports matched positions, total distinct reference positions, mean absolute error (MAE) over matched pairs and the indexed solvent label when available.

## How to interpret the results

- Use calibrated resonance centers. Picking each component of a split proton multiplet separately can distort the ranking. Account for solvent, reference and impurity peaks in your query.
- Each `Spectrum 1H n` or `Spectrum 13C n` field is compared independently. Empty lists and spectra with a matching `Program` or `NMRProgram` index are skipped. Missing calculation metadata alone cannot establish experimental provenance.
- Exact duplicate ppm values count once on each side. Each observed position and each reference position can be matched at most once within the tolerance. Among assignments with the most matches, the search minimizes total absolute error.
- Results with at least one match are ranked by twice the number of matches divided by the sum of the observed and reference counts. Lower MAE breaks ties. There is no automatic shift alignment. This comparison ignores intensities, multiplicities, coupling constants and atom assignments. Even a perfect score cannot establish identity or purity.

The official download tested here had SHA-256 `0e86688360e23c88ccf0eb82a1251315fa57ec6f5b376dc8886f3311793a0afe`. Both commands read 58,187 molecule records. The carbon query compared 35,012 spectra and the solvent-filtered proton query compared 1,166. Both returned molecule 10016867 first with all listed shifts matching at the reported precision. The databases may share these measurements. This checks file reading and matching, and provides no independent evidence of chemical accuracy. Results may change with a new download.

Using the bundled Bruker FIDs with ReNMR’s default processing, the same molecule also ranked first for both nuclei with no solvent filter or manual removal of extra peaks. Four of eight observed proton groups matched all four reference centers. Six of thirteen carbon picks matched all six reference shifts in the best spectrum. The extra positions still need review. The filtered CLI commands above use deposited positions and do not test automatic picking.

## Library and license

`renmr::shiftdb::search(reader, nucleus, observed_ppm, tolerance_ppm, solvent, limit)` takes a buffered reader, a nucleus string, a slice of shifts, a positive tolerance, an optional solvent string and a positive result limit. It returns counts and ranked spectra. See [the example](../crates/renmr/examples/shiftdb.rs) for a complete caller. The tests use synthetic records and require no download.

Contains information from [nmrshiftdb2](https://nmrshiftdb.nmr.uni-koeln.de/), made available under the [nmrshiftdb2 Database License](https://nmrshiftdb.nmr.uni-koeln.de/nmrshiftdbhtml/nmrshiftdb2datalicense.txt). The CLI prints `renmr::shiftdb::NOTICE`. Keep a source and license notice with publicly used outputs under section 4.3. Consult sections 4.2–4.7 before distributing the database or derivatives or building software that relies on the database. They address attribution, share-alike, software licensing and access to derivatives. ReNMR's own source remains MIT OR Apache-2.0.
