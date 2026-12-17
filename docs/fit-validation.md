# Check fit quality and spin recovery

An overlay tests whether a simulation explains the intensities. Independent reference shifts test the atom labels. A spectrum can pass one check and fail the other. Always inspect the full trace and at least one weak coupled region.

## Which residual to read

* **Full residual** is 100 times the L2 norm of measured minus simulated intensity, divided by the L2 norm of the measurement. It includes water, standards and unexplained signals. A tall singlet can dominate both norms.
* **Fitted-site residual** uses the union of ±20 Hz windows around sites with support of at least 0.4. These windows move with the fit. Missing or displaced sites can lower this number.
* **Independent reference windows** can be centered on known target positions after fitting. Score earlier and updated fits over the same bins when the reference scale changes. Report any change in the ppm scale separately.
* **Parent accuracy** requires the correct parent carbon, support of at least 0.4 and a shift within 0.05 ppm. Count each uncontested primary target once. Matching positions across arbitrary parents tests spectral coverage only. Neither comparison establishes stereospecific assignments.

## Recorded proton spectra

Run the [assignment evaluator](../crates/renmr/examples/natural_products.rs) from the repository root. Use a fresh output directory. The six bundled recordings have acquisition data, molecular structures and deposited answers. More entries can use the same layout or the split input and answer layout described in the example.

```sh
mkdir -p target
cargo run --release --locked -p renmr --example natural_products -- \
  --sites target/primary-sites.tsv --fits target/proton-fits fixtures/bmse* \
  > target/recordings.tsv
python3 scripts/summarize-structure-fits.py \
  target/recordings.tsv target/primary-sites.tsv target/proton-fits
```

The [summary check](../scripts/summarize-structure-fits.py) matches reported carbon IDs, positions and support to the exported model, including equivalent copies. It repeats the one-to-one matching within each carbon and recomputes each whole-trace residual from the exported arrays. The JSON summary separates the subset with at most five fitted sites. It also counts how many reference positions have a distinct supported match when carbon identity is ignored. The difference from the correct-parent score shows how much a good match in position alone can conceal. The script lists unsupported inputs and failed fits separately. Local fits contribute no full-spectrum residual.

The evaluator processes each raw acquisition and fits the drawing before reading any STAR answer file in the run. The JSON export includes the measured samples, axis, provisional reference, starting and fitted parameters, simulation, residual and review warnings. Existing JSON files are protected against replacement. A successful fit with unusable reference data still has an overlay. Its denominator is zero. Keep failed fits in the denominator when reference targets exist.

If the preparation independently documents an internal zero standard, run a second evaluation on the same acquisitions. For example, for a directory containing only samples with documented DSS, use

```sh
cargo run --release --locked -p renmr --example natural_products -- \
  --standard DSS --sites target/dss-sites.tsv --fits target/dss-fits "$DSS_PANEL" \
  > target/dss-recordings.tsv
```

Use `--standard TMS` for a separate TMS batch. The option applies to every entry in the batch. The [standard check](references.md) can decline a correction. Keep the automatic result, each proposed offset and the second fit. Report how many improved, regressed or stayed unchanged. Never select a correction using agreement with the answer table.

Freeze recording IDs when comparing small systems across runs. A successful CH₂ split can increase the number of fitted sites enough to change group membership. For two complete exports covering the same panel, use

```sh
python3 scripts/summarize-structure-fits.py new/runs.tsv new/sites.tsv new/fits \
  --baseline old/runs.tsv old/sites.tsv old/fits
```

The paired comparison checks the entry list, primary targets and drawing revisions on successful fits. It keeps every recording with at most five sites in the baseline whole fit, including later failures and larger models. The per-run summary still uses that run’s site count. The `changed_measured_samples` list flags different processed intensities on paired whole fits. An axis correction alone leaves it empty. Keep input checksums separately to establish that the raw acquisitions match.

For whole fits with identical measured samples, `paired.fixed_model` separates a change in referencing from the effect of refitting. It translates the baseline shifts by the reported change in zero correction, preserves their carbon identities and support, and scores them again. Compare `baseline_correct`, `axis_only_correct` and `current_correct` on this same subset. For a local waveform comparison, take the union of sample indices within ±20 Hz of the listed reference positions on either axis. Evaluate both residuals on that union. Computing a separate window on each axis can change every sample being scored.

Include a recording in this benchmark only when its acquisition is linked to a specific structure. Count distinct acquisitions once, even if several folders contain the same FID. Report repeat acquisitions of one drawing separately from the number of distinct drawings. Keep uncertain structure links out of the reference set. Check the sample, solvent and experiment linkage before treating an assignment table as an independent reference.

For a drawing with no independent assignments, report the full residual and identify the atom labels as provisional. Exclude the recording from atom-level accuracy. Comparing assigned shifts by nearest position alone cannot establish which atoms produced them. The [provisional search](../crates/renmr/src/spin/provisional.rs) remains available for exploring unknowns outside this benchmark.

## Small systems with known connectivity

The following generated controls test numerical recovery in isolation. Keep their results separate from the benchmark of measured recordings with linked molecular drawings.

The [spin challenge](../crates/renmr/examples/spin_challenge.rs) starts with the correct graph, perturbed shifts and couplings, noise and different linewidths. It uses the same quantum simulator to generate and recover the data. The [time-domain tests](../crates/renmr/tests/strong_coupling.rs) check the forward calculation independently.

```sh
cargo run --release --locked -p renmr --example spin_challenge -- standard > target/spins-standard.tsv
cargo run --release --locked -p renmr --example spin_challenge -- signs > target/spins-signs.tsv
cargo run --release --locked -p renmr --example spin_challenge -- five > target/spins-five.tsv
cargo run --release --locked -p renmr --example spin_challenge -- signs 12 24 > target/spins-extra.tsv
```

Each target is tested alone, beside a modeled 9H or 15H singlet and beside a 9H singlet withheld from the model. The two 9H cases share exactly the same measured trace. Some runs repeat the target and noise with a different starting sign. The 648 trials contain 138 distinct target and noise draws and 414 distinct measured traces. These are development controls. They do not estimate performance on new compounds.

A pass requires every coupled shift and every |J| within 0.5 Hz of the target under one permutation that preserves proton counts and graph edges. Each ±22 Hz window around a true center and their union must agree with the noiseless coupled signal to within 10% relative L2 error. The sign test additionally checks relative signs, allowing simultaneous reversal. The direct label test also requires the shift and magnitude bounds without permuting the sites.

| Starting conditions | Trials | Earlier passes | Updated passes | With relative signs | With original labels |
| --- | ---: | ---: | ---: | ---: | ---: |
| Standard, eight topologies | 192 | 188 | 192 | 192 | 186 |
| One reversed coupling, three or four sites | 288 | 107 | 288 | 288 | 288 |
| One reversed coupling, five sites | 24 | 7 | 24 | 24 | 24 |
| Additional seeds 24–35 | 144 | 45 | 144 | 144 | 143 |
| Total | 648 | 347 | 648 | 648 | 641 |

Across these runs the largest recovered shift error was 0.0076 Hz and the largest |J| error was 0.0238 Hz after permissible exchanges. Seven trials needed a change of labels. The 162 trials with an omitted singlet all retained a poor-fit warning. A correct local model can leave most of the full trace unexplained.

## Reference mixtures

Use the [mixture generator and scorer](validation.md#reproduce-the-run) with seeds 930178401 and 241875913, 2,304 spectra per seed and a separate directory for each. The updated detector checks how much independent signal supports a weak component. Removing a false component can increase residual intensity.

| Seed | Earlier passes | Updated passes | Extra components | Missed components |
| --- | ---: | ---: | ---: | ---: |
| 930178401 | 2,034 | 2,058 | 135 | 53 |
| 241875913 | 2,021 | 2,044 | 142 | 71 |

All 47 newly passing spectra involved internal shift and coupling drift. No earlier pass was lost. Both seeds still failed all 128 distorted profiles each. A single rigid shift and width per reference cannot describe independent internal shifts, coupling changes and phase distortion. Check the raw acquisition before interpreting extra components.

### Optional phase and drift test

Run the same draws again in fresh directories with the optional fit enabled.

```sh
cargo run --release --locked -p renmr --example challenge -- --refine-profiles target/flex-a 2304 930178401
cargo run --release --locked -p renmr --example challenge -- --refine-profiles target/flex-b 2304 241875913
```

| Seed | Passed | Distorted profiles passed | Extra components | Missed components |
| --- | ---: | ---: | ---: | ---: |
| 930178401 | 2,090 | 32 / 128 | 32 | 53 |
| 241875913 | 2,075 | 31 / 128 | 31 | 70 |

The optional fit preserved all 4,102 fixed-profile passes. All 63 new passes involved distorted profiles. The same thresholds and generated targets apply in both runs. A common offset can be indistinguishable from a change to every site. The test scores the mean displacement against the generated common shift even in these cases.

## Processing

Run the [phase and baseline challenges](processing-research.md) separately. Phase tests with known perturbations check recovery of the added rotation. A small error there does not certify the original phase. For broad signals, compare the integrated area before and after baseline subtraction. Review assumed [proton references](references.md) independently of either test.
