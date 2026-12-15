//! Staggered numeric captions for the two sides of a one-dimensional trace.
use iced::{Point, Rectangle, Size};

#[derive(Clone, Copy)]
pub(crate) struct Caption {
    pub anchor: Point,
    pub half: f32,
    pub height: f32,
}

pub(crate) struct Placement {
    pub index: usize,
    pub rect: Rectangle,
    pub leader: [Point; 4],
}

// Distance between anchor and caption, in logical pixels.
const REACH: f32 = 1.6 * 46.;

// In two rows the far leader must clear the near label. Every second
// caption needs the full width again. Keep two-line assignments together.
fn pitch(a: Caption, b: Caption, stagger: bool) -> f32 {
    if stagger && a.height <= 18. && b.height <= 18. {
        a.half.max(b.half) + 3.
    } else {
        a.half + b.half + 3.
    }
}

// Earliest feasible centers decide admission in priority order before
// optimizing the horizontal positions in spectral order.
fn fits(items: &[Caption], order: &[usize], width: f32, stagger: bool) -> bool {
    let mut left = 0.;
    for (k, &i) in order.iter().enumerate() {
        let c = items[i];
        if k > 0 {
            left += pitch(items[order[k - 1]], c, stagger);
        }
        left = left.max(c.half).max(c.anchor.x - REACH);
        if left > (width - c.half).min(c.anchor.x + REACH) {
            return false;
        }
    }
    true
}

struct Block {
    start: usize,
    count: usize,
    sum: f32,
    lo: f32,
    hi: f32,
}

impl Block {
    fn center(&self) -> f32 {
        (self.sum / self.count as f32).max(self.lo).min(self.hi)
    }
}

// Subtract cumulative pitches, then pool adjacent violations. Clamp whole
// blocks, never individual outliers, so edge and reach limits preserve order.
fn centers(items: &[Caption], order: &[usize], width: f32, stagger: bool) -> Vec<f32> {
    let mut xs = vec![0.; order.len()];
    let mut blocks: Vec<Block> = Vec::new();
    for (k, &i) in order.iter().enumerate() {
        let c = items[i];
        if k > 0 {
            xs[k] = xs[k - 1] + pitch(items[order[k - 1]], c, stagger);
        }
        let mut block = Block {
            start: k,
            count: 1,
            sum: c.anchor.x - xs[k],
            lo: c.half.max(c.anchor.x - REACH) - xs[k],
            hi: (width - c.half).min(c.anchor.x + REACH) - xs[k],
        };
        while blocks
            .last()
            .is_some_and(|prev| prev.center() > block.center())
        {
            let prev = blocks.pop().unwrap();
            block.start = prev.start;
            block.count += prev.count;
            block.sum += prev.sum;
            block.lo = block.lo.max(prev.lo);
            block.hi = block.hi.min(prev.hi);
        }
        blocks.push(block);
    }
    for block in blocks {
        for x in &mut xs[block.start..block.start + block.count] {
            *x += block.center();
        }
    }
    xs
}

/// Input order sets priority only. Conflicting captions share one
/// diagonal band. With both endpoints in spectral
/// order the diagonals cannot cross, even for very different peak heights.
/// The segments outside the band are vertical.
pub(crate) fn layout(
    items: &[Caption],
    room: Size,
    below: bool,
    trace_top: impl Fn(f32, f32) -> f32,
) -> Vec<Placement> {
    let clearance = if below { 6. } else { 12. };
    layout_with_clearance(items, room, below, clearance, trace_top)
}

pub(crate) fn layout_with_clearance(
    items: &[Caption],
    room: Size,
    below: bool,
    clearance: f32,
    trace_top: impl Fn(f32, f32) -> f32,
) -> Vec<Placement> {
    let stagger = room.height >= if below { 38. } else { 49. };
    let mut order = Vec::<usize>::new();
    for (i, c) in items.iter().enumerate() {
        if c.height + clearance > room.height {
            continue;
        }
        let k = order.partition_point(|&j| items[j].anchor.x <= c.anchor.x);
        order.insert(k, i);
        if !fits(items, &order, room.width, stagger) {
            order.remove(k);
        }
    }
    let stagger = stagger && !fits(items, &order, room.width, false);
    let centers = centers(items, &order, room.width, stagger);
    let mut far = false;
    let mut offsets = Vec::new();
    let mut edge = Vec::new();
    for (k, &index) in order.iter().enumerate() {
        let c = items[index];
        let cx = centers[k];
        far = !far && k > 0 && cx - c.half < centers[k - 1] + items[order[k - 1]].half + 1.;
        offsets.push(if far {
            if below { 16. } else { -19. }
        } else {
            0.
        });
        edge.push(if below {
            c.anchor.y
        } else {
            c.anchor
                .y
                .min(trace_top((cx - c.half).min(c.anchor.x), (cx + c.half).max(c.anchor.x)) - 3.)
        });
    }
    // Lift only conflicting bands. A lower band must clear an upper band
    // and the vertical anchor segment extending beneath it. Each move
    // strictly decreases one edge to an existing level.
    if !below {
        loop {
            let mut changed = false;
            for (i, &index) in order.iter().enumerate() {
                let a = items[index];
                let left = (centers[i] - a.half).min(a.anchor.x);
                let right = (centers[i] + a.half).max(a.anchor.x);
                for (j, &other) in order.iter().enumerate() {
                    if edge[j] >= edge[i] {
                        continue;
                    }
                    let b = items[other];
                    if left >= (centers[j] + b.half).max(b.anchor.x)
                        || right <= (centers[j] - b.half).min(b.anchor.x)
                    {
                        continue;
                    }
                    let top = edge[i] - 9. + offsets[i] - a.height - 1.;
                    if top < edge[j]
                        || (left <= b.anchor.x && b.anchor.x <= right && top < b.anchor.y)
                    {
                        edge[i] = edge[j];
                        changed = true;
                    }
                }
            }
            if !changed {
                break;
            }
        }
    }
    let mut result = vec![];
    for (k, &index) in order.iter().enumerate() {
        let c = items[index];
        let cx = centers[k];
        let edge = edge[k];
        let near = edge + if below { 6. } else { -9. };
        let y = near + offsets[k];
        let rect = Rectangle::new(
            Point::new(cx - c.half, if below { y } else { y - c.height }),
            Size::new(2. * c.half, c.height),
        );
        result.push(Placement {
            index,
            rect,
            leader: [
                c.anchor,
                Point::new(c.anchor.x, edge),
                Point::new(cx, near),
                Point::new(cx, y),
            ],
        });
    }
    result
}

#[cfg(test)]
mod tests {
    use super::*;

    fn check(items: &[Caption], placed: &[Placement], bounds: Rectangle) {
        let cross = |a: Point, b: Point, c: Point| {
            let (u, v) = (b - a, c - a);
            u.x * v.y - u.y * v.x
        };
        for (k, p) in placed.iter().enumerate() {
            assert!(p.rect.is_within(&bounds.expand(0.001)));
            assert_eq!(p.leader[0], items[p.index].anchor);
            assert!((p.rect.center_x() - p.leader[0].x).abs() <= REACH + 0.001);
            for q in &placed[..k] {
                assert!(p.leader[0].x >= q.leader[0].x);
                assert!(p.rect.center_x() > q.rect.center_x());
                assert!(!p.rect.intersects(&q.rect));
                for a in p.leader.windows(2) {
                    for b in q.leader.windows(2) {
                        let side = |x: &[Point], y: &[Point]| {
                            cross(x[0], x[1], y[0]) * cross(x[0], x[1], y[1]) < -0.001
                        };
                        assert!(!(side(a, b) && side(b, a)));
                    }
                }
            }
        }
    }

    #[test]
    fn spread_preserves_stable_site_ids_and_exposes_coincident_centers() {
        let bounds = Rectangle::with_size(Size::new(980., 400.));
        let site = |x| Caption {
            anchor: Point::new(x, 100.),
            half: 21.5,
            height: 33.,
        };
        let items = [401., 402., 395., 830.].map(site);
        let p = layout(&items, bounds.size(), false, |_, _| 103.);
        assert_eq!(p.iter().map(|p| p.index).collect::<Vec<_>>(), [2, 0, 1, 3]);
        assert_eq!(p[3].rect.center_x(), 830.);
        for pair in p.windows(2) {
            assert!(pair[1].rect.center_x() - pair[0].rect.center_x() >= 45.99);
        }
        let crowded = [6., 6., 6., 9., 10., 11.].map(site);
        let p = layout(&crowded, bounds.size(), false, |_, _| 103.);
        assert_eq!(p.len(), 2);
        assert_eq!([p[0].index, p[1].index], [0, 1]);
        check(&crowded, &p, bounds);
    }

    #[test]
    fn close_assignments_and_integrals_keep_both_values_clear_of_their_neighbor() {
        let pair = [559., 559. + 951. * 0.1 / 8.];
        let bounds = Rectangle::with_size(Size::new(990., 100.));
        for (half, height, below) in [(20.5, 33., false), (16.8, 16., true)] {
            let items = pair.map(|x| Caption {
                anchor: Point::new(x, if below { 0. } else { 80. }),
                half,
                height,
            });
            let p = layout(&items, bounds.size(), below, |_, _| 83.);
            let (left, right) = (p[0].rect.center_x(), p[1].rect.center_x());
            assert!(left + half < right - half);
            assert!(left < pair[0] && right > pair[1]);
            assert!((left + right - pair[0] - pair[1]).abs() < 0.001);
            check(&items, &p, bounds);
        }
    }

    #[test]
    fn crowded_rows_stagger_inside_their_strip_and_preserve_prior_labels() {
        let bounds = Rectangle::with_size(Size::new(180., 40.));
        let items = (0..15)
            .map(|i| Caption {
                anchor: Point::new(90. + if i % 2 == 0 { i as f32 } else { -(i as f32) }, 0.),
                half: if i % 3 == 0 { 27.9 } else { 16.8 },
                height: 16.,
            })
            .collect::<Vec<_>>();
        let p = layout(&items, bounds.size(), true, |_, _| 0.);
        assert!(p.len() >= 5 && p.len() < items.len());
        assert!(p.iter().any(|p| p.index == 0));
        assert!(p.iter().any(|p| p.rect.y == 22.));
        check(&items, &p, bounds);
    }

    #[test]
    fn dissimilar_peak_heights_keep_overview_multiplets_in_order() {
        let bounds = Rectangle::with_size(Size::new(803., 369.));
        let items = [
            (253.5, 245.),
            (261.4, 214.),
            (271.8, 238.),
            (285., 288.),
            (275.6, 352.),
            (281., 352.),
            (244., 352.),
            (251., 351.),
            (294., 352.),
        ]
        .map(|(x, y)| Caption {
            anchor: Point::new(x, y),
            half: 20.5,
            height: 18.,
        });
        let p = layout(&items, bounds.size(), false, |_, _| 355.);
        assert_eq!(p.len(), items.len());
        check(&items, &p, bounds);
    }
}
