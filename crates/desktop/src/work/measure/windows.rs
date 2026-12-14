//! Retain compatible signal bounds only across edits on the same trace.
use renmr::spin::Multiplet;

// Document.peaks follows ascending sample index, i.e. descending ppm.
pub(super) fn members(peaks: &[f64], [lo, hi]: [f64; 2]) -> &[f64] {
    &peaks[peaks.partition_point(|&p| p > hi)..peaks.partition_point(|&p| p >= lo)]
}

/// Full regrouping chooses common padding across the spectrum. A local edit
/// can flip that choice everywhere. Reuse old ranges (including applied
/// ones) only for groups containing exactly the same lines. A change in
/// the same box can leave its center unchanged.
pub(super) fn preserve(
    previous: &[Multiplet],
    before: &[f64],
    groups: &mut [Multiplet],
    after: &[f64],
) -> bool {
    let mut keep: Vec<_> = groups
        .iter()
        .map(|g| {
            let old = previous.iter().find(|o| o.ppm == g.ppm)?;
            let lines = members(before, old.interval_ppm);
            (!lines.is_empty()
                && lines == members(after, g.interval_ppm)
                && lines == members(after, old.interval_ppm)
                && lines == members(before, g.interval_ppm))
            .then_some(old)
        })
        .collect();

    // Old ranges are disjoint, as are fresh ones. A conflict can only be
    // between one of each. Fresh ranges win. Sweep both ways since dropping
    // a retained range can expose a conflict on the opposite side.
    for i in (1..groups.len()).chain((1..groups.len()).rev()) {
        let high = keep[i - 1].unwrap_or(&groups[i - 1]);
        let low = keep[i].unwrap_or(&groups[i]);
        if high.interval_ppm[0] < low.interval_ppm[1] {
            keep[i - 1] = None;
            keep[i] = None;
        }
    }
    let mut retained = false;
    for (g, old) in groups.iter_mut().zip(keep) {
        if let Some(old) = old
            && old.interval_ppm != g.interval_ppm
        {
            g.interval_ppm = old.interval_ppm;
            g.area = old.area;
            retained = true;
        }
    }
    retained
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_changed_window_can_displace_more_than_one_neighbor() {
        let group = |ppm, lo, hi| Multiplet {
            ppm,
            interval_ppm: [lo, hi],
            area: hi - lo,
            label: "s".into(),
            j_hz: None,
            additional_lines: 0,
        };
        let old = [group(9., 8., 10.), group(7., 6., 8.), group(5., 4., 6.)];
        let before = [9., 7., 5.];
        let mut fresh = [
            group(9., 8.25, 10.),
            group(7., 6.25, 8.25),
            group(5., 4., 6.25),
        ];
        let mut same = fresh.clone();
        assert!(preserve(&old, &before, &mut same, &before));
        assert_eq!(same[0].interval_ppm, old[0].interval_ppm);
        // A new line changes only the final group, with its center unchanged.
        assert!(!preserve(&old, &before, &mut fresh, &[9., 7., 5., 4.9]));
        assert_eq!(fresh[0].interval_ppm, [8.25, 10.]);
        assert_eq!(fresh[1].interval_ppm, [6.25, 8.25]);
        assert_eq!(fresh[2].interval_ppm, [4., 6.25]);
    }
}
