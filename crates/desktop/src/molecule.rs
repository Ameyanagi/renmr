//! Read-only skeletal drawing. Picking uses the same local coordinates as painting.
use iced::{
    Color, Font, Point, Rectangle, Renderer, Size, Theme, Vector, color, mouse,
    widget::canvas::{self, Event, Frame, Geometry, Path, Stroke, Text},
};
use renmr::structure::Molecule;
use std::cell::{Ref, RefCell};

use crate::{NUM_FONT, UI_FONT, depiction::MAX_BOND};

const ACTIVE_BG: Color = color!(0xdbe8ff);
const ACTIVE: Color = color!(0x143b96);
const ACCENT: Color = color!(0x245eea);
const PREDICTED: Color = color!(0x66758b);
pub const MANUAL: Color = color!(0x007c69);
const MANUAL_ACTIVE: Color = color!(0x005749);
const MANUAL_BG: Color = color!(0xd6f3ec);
pub const DIASTEREO: Color = color!(0x7c3aed);
const SYM_RING: Color = color!(0x0284c7);

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Action {
    Select(u64),
    Hover(Option<u64>),
}

pub struct Drawing<'a> {
    pub molecule: &'a Molecule,
    pub selected: Option<u64>,
    /// Restrict just this canvas to the component of a stable drawing ID.
    /// Keep independent of hover so that hit targets do not move.
    pub focus: Option<u64>,
    /// Prediction parent ID, site name and one or both fitted shifts in ppm.
    pub labels: Vec<(u64, String, Option<String>)>,
    /// Atom IDs carrying user-pinned manual assignments (rendered in teal).
    pub manual: Vec<u64>,
    /// Methylene (CH₂) atom IDs carrying a diastereotopic `a/b` shift pair (purple halo).
    pub diastereotopic: Vec<u64>,
    /// Constitutionally symmetry-equivalent partner atom IDs for the focused atom.
    pub symmetric: Vec<u64>,
    /// True while click-to-assign mode is active.
    pub assign_mode: bool,
}

// Selection and hover change frequently. Only recompute the chemical label
// bounds and annotation placement for a new structure, fit or canvas size.
#[derive(Default)]
pub struct State {
    hover: Option<u64>,
    layout: RefCell<Layout>,
}

struct Anchor {
    bounds: Rectangle,
    members: Vec<u64>,
    representative: u64,
}

#[derive(Default)]
struct Layout {
    revision: String,
    focus: Option<u64>,
    size: Size,
    labels: Vec<(u64, String, Option<String>)>,
    sites: Vec<Site>,
    anchors: Vec<Anchor>,
}

#[derive(Default)]
struct Site {
    point: Point,
    parent: Option<usize>,
    excluded: bool,
    abbreviated: bool,
    has_shift: bool,
    neighbors: Vector,
    carbon: bool,
    symbol: Rectangle,
    label: Option<Label>,
}

struct Label {
    name: String,
    fitted: bool,
    shift: Option<String>,
    bounds: Rectangle,
}

impl Site {
    fn in_doc(&self) -> bool {
        !self.excluded && self.parent.is_none()
    }

    fn visible(&self) -> bool {
        self.in_doc() && !self.abbreviated
    }

    fn leader(&self, r: Rectangle) -> Option<(Point, Point)> {
        if !self.carbon {
            return None;
        }
        let p = self.point;
        let mut to = r.center() - p;
        if r.height > 18. {
            to.y = to.y.abs() - 7.;
        }
        if to.x.hypot(to.y) <= 22. {
            return None;
        }
        let edge = Point::new(
            p.x.clamp(r.x + 3., r.x + r.width - 3.),
            p.y.clamp(r.y + 3., r.y + r.height - 3.),
        );
        let v = edge - p;
        let len = v.x.hypot(v.y);
        // Insets of 8 and 3 pixels can leave a dash that resembles a charge.
        (len >= 17.).then(|| (p + v * (8. / len), edge - v * (3. / len)))
    }
}

// After testing the horizontal and vertical axes, a rectangle and a line
// segment can only be separated along the normal to the line.
fn crosses(rect: Rectangle, a: Point, b: Point) -> bool {
    if a.x.max(b.x) < rect.x
        || a.x.min(b.x) > rect.x + rect.width
        || a.y.max(b.y) < rect.y
        || a.y.min(b.y) > rect.y + rect.height
    {
        return false;
    }
    let v = b - a;
    let c = rect.center() - a;
    (v.x * c.y - v.y * c.x).abs() * 2. <= v.y.abs() * rect.width + v.x.abs() * rect.height
}

// Ordinary C–H vertices are implicit in the drawing. Their original IDs
// remain available to the fit, and stereochemical bonds stay visible.
fn vertices(m: &Molecule) -> Vec<Site> {
    let interior = crate::depiction::abbreviated_interior(m);
    let mut sites: Vec<_> = m
        .atoms
        .iter()
        .zip(interior)
        .map(|(atom, abbreviated)| Site {
            point: Point::new(atom.xy[0] as f32, atom.xy[1] as f32),
            abbreviated,
            ..Site::default()
        })
        .collect();
    for b in &m.bonds {
        if sites[b.a].abbreviated || sites[b.b].abbreviated {
            continue;
        }
        for (i, j) in [(b.a, b.b), (b.b, b.a)] {
            let a = &m.atoms[i];
            if a.element == "H"
                && a.isotope == 0
                && m.atoms[j].element == "C"
                && b.display.is_empty()
                && b.stereo.is_empty()
            {
                sites[i].parent = Some(j);
            }
        }
    }
    sites
}

/// Scaled 2D atom coordinates suitable for `depiction::scene_primitives` at
/// standard ACS bond length, hiding implicit C–H vertices.
pub(crate) fn depiction_positions(m: &Molecule) -> Vec<Option<Point>> {
    let sites = vertices(m);
    let mut length = 0_f32;
    let mut count = 0_usize;
    for bond in &m.bonds {
        if !sites[bond.a].visible() || !sites[bond.b].visible() {
            continue;
        }
        let len = sites[bond.b].point.distance(sites[bond.a].point);
        if len > 0. {
            length += len;
            count += 1;
        }
    }
    for att in &m.attachments {
        let Some(ep) = att.endpoint else {
            continue;
        };
        if !sites[ep].visible()
            || att.members.is_empty()
            || att.members.iter().any(|&i| !sites[i].in_doc())
        {
            continue;
        }
        let n = att.members.len() as f32;
        let cx = att.members.iter().map(|&i| sites[i].point.x).sum::<f32>() / n;
        let cy = att.members.iter().map(|&i| sites[i].point.y).sum::<f32>() / n;
        let len = Point::new(cx, cy).distance(sites[ep].point);
        if len > 0. {
            length += len;
            count += 1;
        }
    }
    let nominal = if count > 0 { length / count as f32 } else { 1. };
    let scale = crate::depiction::MAX_BOND / nominal;
    sites
        .into_iter()
        .map(|s| {
            s.in_doc()
                .then(|| Point::new(s.point.x * scale, s.point.y * scale))
        })
        .collect()
}

/// Connected parts in drawing order. Include collapsed hydrogens and
/// multi-center haptic ligands so every original bond stays together.
pub(crate) fn parts(m: &Molecule) -> Vec<Vec<usize>> {
    let mut adjacent = vec![vec![]; m.atoms.len()];
    for b in &m.bonds {
        adjacent[b.a].push(b.b);
        adjacent[b.b].push(b.a);
    }
    for att in &m.attachments {
        if let Some((&first, rest)) = att.members.split_first() {
            for &other in rest {
                adjacent[first].push(other);
                adjacent[other].push(first);
            }
        }
        if let Some(ep) = att.endpoint {
            for &member in &att.members {
                adjacent[ep].push(member);
                adjacent[member].push(ep);
            }
        }
    }
    let mut seen = vec![false; m.atoms.len()];
    let mut groups = vec![];
    for i in 0..m.atoms.len() {
        if seen[i] {
            continue;
        }
        let mut group = vec![];
        let mut stack = vec![i];
        while let Some(j) = stack.pop() {
            if !seen[j] {
                seen[j] = true;
                group.push(j);
                stack.extend(&adjacent[j]);
            }
        }
        groups.push(group);
    }
    groups
}

/// Give autogenerated sketches and projected 3D inputs a ReShiki 2D
/// conformer once, at import. Preserve authored 2D coordinates and the
/// original 3D conformers used for NMR prediction.
pub(crate) fn prepare(m: &mut Molecule) {
    use reshiki_model::chemistry::{depict, document};
    let projected = m.conformers.first().is_some_and(|model| {
        m.atoms
            .iter()
            .all(|a| model.xyz.get(&a.id).is_some_and(|p| a.xy == [p[0], -p[1]]))
    });
    if (!m.auto_layout && !projected) || !m.attachments.is_empty() || !m.abbreviations.is_empty() {
        return;
    }
    let vertices = vertices(m);
    let world = document::WORLD_PER_DEPICT_UNIT as f32;
    let positions: Vec<_> = vertices
        .iter()
        .map(|s| {
            s.parent
                .is_none()
                .then_some(Point::new(s.point.x * world, s.point.y * world))
        })
        .collect();
    let drawing = crate::depiction::document(m, &positions);
    let layout = document::prepare(&drawing)
        .map_err(|e| e.to_string())
        .and_then(|structure| {
            let ranks = structure
                .state
                .properties
                .atoms
                .iter()
                .map(|a| a.cip_rank)
                .collect::<Vec<_>>();
            let layout = depict::compute(
                &structure.state,
                &ranks,
                None,
                depict::Options {
                    use_ring_templates: true,
                    ..Default::default()
                },
            )
            .map_err(|e| e.to_string())?;

            // The canonical principal axis can tilt an otherwise regular
            // zigzag. Follow ReShiki's cleanup convention: turn the whole
            // diagram by at most 15° to put most bonds on the 30° grid.
            let step = std::f64::consts::FRAC_PI_6;
            let offsets = structure.state.graph.bonds.iter().map(|bond| {
                let a = layout.positions[bond.a];
                let b = layout.positions[bond.b];
                let angle = (b.y - a.y).atan2(b.x - a.x);
                (angle / step).round() * step - angle
            });
            let mut turns: Vec<_> = offsets.collect();
            turns.sort_by(f64::total_cmp);
            let turn = turns.get(turns.len() / 2).copied().unwrap_or(0.);
            let aligned = turns
                .iter()
                .filter(|&&t| {
                    let delta = (t - turn).abs();
                    delta.min(step - delta) <= 1.5_f64.to_radians()
                })
                .count();
            let rotation = if 2 * aligned > turns.len() { turn } else { 0. };
            Ok((layout, rotation.sin_cos()))
        });
    match layout {
        Ok((layout, (sin, cos))) => {
            for (atom, point) in m
                .atoms
                .iter_mut()
                .zip(&positions)
                .filter_map(|(a, p)| p.is_some().then_some(a))
                .zip(layout.positions)
            {
                // Rotate before converting the y-up conformer to screen axes.
                atom.xy = [
                    cos * point.x - sin * point.y,
                    -(sin * point.x + cos * point.y),
                ];
            }
        }
        Err(error) => m.warnings.push(format!(
            "Could not arrange the structure in 2D. Original coordinates retained. {error}"
        )),
    }
}

impl Drawing<'_> {
    fn layout_full<'s>(&self, state: &'s State, size: Size) -> Ref<'s, Layout> {
        let mut layout = state.layout.borrow_mut();
        if layout.revision != self.molecule.revision
            || layout.focus != self.focus
            || layout.size != size
            || layout.labels != self.labels
        {
            let (sites, anchors) = self.compute_layout(size);
            *layout = Layout {
                revision: self.molecule.revision.clone(),
                focus: self.focus,
                size,
                labels: self.labels.clone(),
                sites,
                anchors,
            };
        }
        drop(layout);
        state.layout.borrow()
    }

    #[cfg(test)]
    fn layout<'s>(&self, state: &'s State, size: Size) -> Ref<'s, [Site]> {
        Ref::map(self.layout_full(state, size), |layout| {
            layout.sites.as_slice()
        })
    }

    #[cfg(test)]
    fn sites(&self, size: Size) -> Vec<Site> {
        self.compute_layout(size).0
    }

    fn attachment_point(&self, sites: &[Site], members: &[usize]) -> Option<Point> {
        if members.is_empty() || members.iter().any(|&i| !sites[i].in_doc()) {
            return None;
        }
        let n = members.len() as f32;
        let (x, y) = members.iter().fold((0., 0.), |(x, y), &i| {
            (x + sites[i].point.x, y + sites[i].point.y)
        });
        Some(Point::new(x / n, y / n))
    }

    fn viewport(&self) -> (Vec<Site>, Point, Vector, f32) {
        let m = self.molecule;
        let mut sites = vertices(m);
        if let Some(id) = self.focus
            && let Some(part) = parts(m)
                .into_iter()
                .find(|v| v.iter().any(|&i| m.atoms[i].id == id))
        {
            for site in &mut sites {
                site.excluded = true;
            }
            for i in part {
                sites[i].excluded = false;
            }
        }
        let mut min = Point::new(f32::INFINITY, f32::INFINITY);
        let mut max = Point::new(f32::NEG_INFINITY, f32::NEG_INFINITY);
        let mut include = |p: Point| {
            min.x = min.x.min(p.x);
            min.y = min.y.min(p.y);
            max.x = max.x.max(p.x);
            max.y = max.y.max(p.y);
        };
        for site in sites.iter().filter(|s| s.visible()) {
            include(site.point);
        }
        for att in &m.attachments {
            if att.endpoint.is_none_or(|ep| sites[ep].visible())
                && let Some(center) = self.attachment_point(&sites, &att.members)
            {
                include(center);
            }
        }
        let extent = max - min;
        let mut length = 0.;
        let mut count = 0;
        for bond in &m.bonds {
            let (a, b) = (bond.a, bond.b);
            if !sites[a].visible() || !sites[b].visible() {
                continue;
            }
            let v = sites[b].point - sites[a].point;
            let len = v.x.hypot(v.y);
            if len > 0. {
                sites[a].neighbors += v / len;
                sites[b].neighbors -= v / len;
                length += len;
                count += 1;
            }
        }
        for att in &m.attachments {
            let Some(ep) = att.endpoint else {
                continue;
            };
            if !sites[ep].visible() {
                continue;
            }
            if let Some(center) = self.attachment_point(&sites, &att.members) {
                let v = center - sites[ep].point;
                let len = v.x.hypot(v.y);
                if len > 0. {
                    sites[ep].neighbors += v / len;
                    length += len;
                    count += 1;
                }
            }
        }
        let nominal = if count > 0 { length / count as f32 } else { 1. };
        (sites, min, extent, nominal)
    }

    /// Canvas for full-length bonds and room for two lines of annotation.
    pub(crate) fn natural_size(&self) -> Size {
        let (_, _, extent, nominal) = self.viewport();
        let scale = MAX_BOND / nominal;
        Size::new(
            (extent.x * scale + 116.).ceil(),
            (extent.y * scale + 94.).ceil(),
        )
    }

    fn compute_layout(&self, size: Size) -> (Vec<Site>, Vec<Anchor>) {
        let m = self.molecule;
        let (mut sites, min, extent, nominal) = self.viewport();
        // Leave space for two lines of annotation. Short molecules should
        // retain ordinary bond lengths even on a wide canvas.
        let margin_x = if !m.abbreviations.is_empty()
            || m.atoms.iter().zip(&sites).any(|(a, s)| {
                s.visible()
                    && a.hydrogens > 0
                    && (a.element != "C" || a.isotope != 0 || a.charge != 0)
            }) {
            58_f32.min(size.width * 0.21)
        } else if self.labels.is_empty() {
            20.
        } else {
            33.
        };
        // In a focused canvas prioritize chemical ink over the second annotation line.
        let margin_y = if self.labels.is_empty() || self.focus.is_some() {
            19.
        } else {
            47_f32.min(size.height * 0.29)
        };
        let scale = ((size.width - 2. * margin_x).max(1.) / extent.x)
            .min((size.height - 2. * margin_y).max(1.) / extent.y)
            .min(MAX_BOND / nominal);
        let center = Point::new(size.width / 2., size.height / 2.);
        let positions = sites
            .iter_mut()
            .map(|site| {
                site.point = center + (site.point - min - extent * 0.5) * scale;
                site.in_doc().then_some(site.point)
            })
            .collect::<Vec<_>>();
        let (doc, zoom) = crate::depiction::to_world(m, &positions, self.focus.is_some());
        let drawn = doc.abbreviation_render_copy();
        for (site, atom) in sites.iter_mut().filter(|s| s.in_doc()).zip(&doc.atoms) {
            if !site.visible() {
                continue;
            }
            // ReShiki determines the side of attached H and the positions of
            // isotopes, subscripts and charge marks. Use its actual glyphs.
            if let Some((lo, hi)) =
                reshiki_model::scene::atom_label_ink_bounds(atom, drawn.as_ref())
            {
                site.symbol = Rectangle {
                    x: lo.x * zoom,
                    y: lo.y * zoom,
                    width: (hi.x - lo.x) * zoom,
                    height: (hi.y - lo.y) * zoom,
                }
                .expand(3.);
            } else {
                site.carbon = true;
                site.symbol = Rectangle::with_radius(8.) + Vector::new(site.point.x, site.point.y);
            }
        }
        let mut anchors: Vec<Anchor> = Vec::new();
        for att in &m.attachments {
            if anchors.iter().any(|a| a.members.contains(&att.anchor)) {
                continue;
            }
            if let Some(atom) = drawn.as_ref().atom(att.anchor)
                && let Some((lo, hi)) =
                    reshiki_model::scene::atom_label_ink_bounds(atom, drawn.as_ref())
            {
                let bounds = Rectangle {
                    x: lo.x * zoom,
                    y: lo.y * zoom,
                    width: (hi.x - lo.x) * zoom,
                    height: (hi.y - lo.y) * zoom,
                }
                .expand(3.);
                let members: Vec<u64> = m
                    .abbreviations
                    .iter()
                    .find(|g| g.anchor == att.anchor)
                    .map(|g| g.members.clone())
                    .unwrap_or_else(|| {
                        let mut v = vec![att.anchor];
                        v.extend(att.members.iter().map(|&i| m.atoms[i].id));
                        v
                    });
                // Search self.labels in order so predicted/fitted/manual sites
                // (e.g. pooled Cp* methyls) win over unlabelled ring carbons
                // appended for small molecules (<= 24 atoms).
                let representative = self
                    .labels
                    .iter()
                    .find_map(|(id, _, _)| members.contains(id).then_some(*id))
                    .or_else(|| {
                        members
                            .iter()
                            .copied()
                            .find(|&id| m.total_hydrogens(id) > 0)
                    })
                    .or_else(|| {
                        members
                            .iter()
                            .copied()
                            .find(|&id| m.atoms.iter().any(|a| a.id == id))
                    })
                    .unwrap_or(att.anchor);
                anchors.push(Anchor {
                    bounds,
                    members,
                    representative,
                });
            }
        }

        let canvas = Rectangle::with_size(size).shrink(2.);
        let bond_spacing = reshiki_model::style::DEFAULT.bond_spacing_ratio * nominal * scale;
        for (id, name, ppm) in &self.labels {
            let Some(mut i) = m.atoms.iter().position(|a| a.id == *id) else {
                continue;
            };
            if !sites[i].visible() {
                if sites[i].in_doc()
                    && sites[i].abbreviated
                    && let Some(abbrev) = m.abbreviations.iter().find(|g| g.members.contains(id))
                    && let Some(ai) = m.atoms.iter().position(|a| a.id == abbrev.anchor)
                    && sites[ai].visible()
                    && sites[ai].label.is_none()
                {
                    i = ai;
                } else {
                    if sites[i].in_doc() && sites[i].abbreviated {
                        sites[i].has_shift = ppm.is_some();
                    }
                    continue;
                }
            }
            sites[i].has_shift = ppm.is_some();
            let site = &sites[i];
            let symbol = site.symbol;
            let n = site.neighbors;
            let x = if n.x > 0. { -1. } else { 1. };
            let y = if n.y > 0. { -1. } else { 1. };
            let shift = ppm;
            // Try the free side of the vertex first. Keep labels legible by
            // dropping the second line before omitting a crowded label.
            let chars = name.chars().count();
            let short = if chars > 7 {
                name.chars()
                    .take(2)
                    .chain(['…'])
                    .chain(name.chars().skip(chars - 4))
                    .collect()
            } else {
                name.clone()
            };
            for value in [shift, &None] {
                let width = (short.chars().count() as f32 * 8.)
                    .max(value.as_ref().map_or(0., |s| s.chars().count() as f32 * 7.))
                    + 6.;
                let height = if value.is_some() { 32. } else { 18. };
                if width > canvas.width || height > canvas.height {
                    continue;
                }
                let placement = [
                    (0., y),
                    (x, 0.),
                    (0., -y),
                    (-x, 0.),
                    (x * 0.6, y),
                    (-x * 0.6, y),
                    (x * 0.6, -y),
                    (-x * 0.6, -y),
                    (x, y),
                    (-x, y),
                    (x, -y),
                    (-x, -y),
                    (x * 0.75, y * 1.28),
                    (-x * 0.75, y * 1.28),
                    (x * 0.75, -y * 1.28),
                    (-x * 0.75, -y * 1.28),
                ]
                .into_iter()
                // A second row or column needs a leader. Only implicit
                // carbon vertices can anchor one.
                .chain(
                    [
                        (0., -1.5),
                        (0., 1.5),
                        (0., -2.),
                        (0., 2.),
                        (0., -2.5),
                        (0., 2.5),
                        (1.5, 1.),
                        (1.5, -1.),
                        (-1.5, 1.),
                        (-1.5, -1.),
                    ]
                    .into_iter()
                    .filter(|_| site.carbon && value.is_some()),
                )
                .map(|(dx, dy)| {
                    let left =
                        symbol.center_x() + dx * (3. + (symbol.width + width) / 2.) - width / 2.;
                    let top =
                        symbol.center_y() + dy * (3. + (symbol.height + height) / 2.) - height / 2.;
                    Rectangle {
                        x: left.clamp(canvas.x, canvas.x + canvas.width - width),
                        y: top.clamp(canvas.y, canvas.y + canvas.height - height),
                        width,
                        height,
                    }
                })
                .find(|&r| self.clear(&sites, &anchors, r, Some(i), bond_spacing));
                if let Some(bounds) = placement {
                    sites[i].label = Some(Label {
                        name: short,
                        fitted: ppm.is_some() && !name.ends_with('?'),
                        shift: value.clone(),
                        bounds,
                    });
                    break;
                }
                if value.is_none() {
                    break;
                }
            }
        }
        // Center the entire annotated drawing, including asymmetrical groups.
        let ink = sites.iter().filter(|s| s.visible()).fold(
            Rectangle::new(center, Size::ZERO),
            |area, s| {
                let area = area.union(&s.symbol);
                s.label.as_ref().map_or(area, |l| area.union(&l.bounds))
            },
        );
        let ink = anchors.iter().fold(ink, |area, a| area.union(&a.bounds));
        let delta = center - ink.center();
        for site in &mut sites {
            site.point += delta;
            site.symbol = site.symbol + delta;
            if let Some(label) = &mut site.label {
                label.bounds = label.bounds + delta;
            }
        }
        for anchor in &mut anchors {
            anchor.bounds = anchor.bounds + delta;
        }
        (sites, anchors)
    }

    // A distant annotation needs a clear route back to the atom. Reserve its
    // leader as well as its text so a later annotation cannot obscure either.
    fn clear(
        &self,
        sites: &[Site],
        anchors: &[Anchor],
        r: Rectangle,
        anchor: Option<usize>,
        bond_spacing: f32,
    ) -> bool {
        let leader = anchor.and_then(|i| sites[i].leader(r));
        let route = leader.map(|(p, q)| {
            Rectangle::new(p, Size::ZERO)
                .union(&Rectangle::new(q, Size::ZERO))
                .expand(1.)
        });
        for a in anchors {
            let box_r = &a.bounds;
            if r.intersects(box_r) || leader.is_some_and(|(a, b)| crosses(*box_r, a, b)) {
                return false;
            }
        }
        for (j, s) in sites.iter().enumerate().filter(|(_, s)| s.visible()) {
            if r.intersects(&s.symbol)
                || (Some(j) != anchor && leader.is_some_and(|(a, b)| crosses(s.symbol, a, b)))
            {
                return false;
            }
            if let Some(label) = &s.label
                && (r.intersects(&label.bounds)
                    || leader.is_some_and(|(a, b)| crosses(label.bounds, a, b))
                    || s.leader(label.bounds).is_some_and(|(a, b)| {
                        crosses(r, a, b) || route.is_some_and(|l| crosses(l, a, b))
                    }))
            {
                return false;
            }
        }
        if self.molecule.attachments.iter().any(|att| {
            att.endpoint.is_some_and(|ep| {
                sites[ep].visible()
                    && self
                        .attachment_point(sites, &att.members)
                        .is_some_and(|center| {
                            let a = sites[ep].point;
                            crosses(r.expand(2.), a, center)
                                || route.is_some_and(|l| {
                                    let l = if anchor == Some(ep) { l } else { l.expand(1.) };
                                    crosses(l, a, center)
                                })
                        })
            })
        }) {
            return false;
        }
        !self.molecule.bonds.iter().any(|b| {
            let (a, z) = (&sites[b.a], &sites[b.b]);
            let clearance = if b.order > 1 { 2. + bond_spacing } else { 2. };
            a.visible()
                && z.visible()
                && (crosses(r.expand(clearance), a.point, z.point)
                    || route.is_some_and(|l| {
                        let shared = anchor == Some(b.a) || anchor == Some(b.b);
                        let l = if shared { l } else { l.expand(clearance - 1.) };
                        crosses(l, a.point, z.point)
                    }))
        })
    }

    // Focus follows hover. Never reflow the skeleton or its hit targets under
    // the pointer. Show a missing value as a separate, noninteractive readout.
    fn note_with_anchors(
        &self,
        size: Size,
        sites: &[Site],
        anchors: &[Anchor],
        selected: Option<usize>,
    ) -> Option<(String, Rectangle, bool)> {
        let hidden = sites
            .iter()
            .filter(|s| s.has_shift && s.label.as_ref().is_none_or(|l| l.shift.is_none()))
            .count();
        if hidden == 0 {
            return None;
        }
        let focus = selected.and_then(|i| {
            if !sites[i].has_shift || sites[i].label.as_ref().is_some_and(|l| l.shift.is_some()) {
                return None;
            }
            let (_, name, shift) = self
                .labels
                .iter()
                .find(|l| l.0 == self.molecule.atoms[i].id)?;
            Some(format!("{name} {}", shift.as_ref()?))
        });
        let active = focus.is_some();
        let text = focus.unwrap_or_else(|| format!("{hidden} hidden"));
        let width = 7. * text.chars().count() as f32 + 6.;
        let height = 18.;
        let canvas = Rectangle::with_size(size).shrink(2.);
        for y in [canvas.y, canvas.y + canvas.height - height] {
            for x in [canvas.x, canvas.x + canvas.width - width] {
                let r = Rectangle {
                    x,
                    y,
                    width,
                    height,
                };
                if r.is_within(&canvas)
                    && self.clear(
                        sites,
                        anchors,
                        r,
                        None,
                        MAX_BOND * reshiki_model::style::DEFAULT.bond_spacing_ratio,
                    )
                {
                    return Some((text, r, active));
                }
            }
        }
        None
    }

    #[cfg(test)]
    fn note(
        &self,
        size: Size,
        sites: &[Site],
        selected: Option<usize>,
    ) -> Option<(String, Rectangle, bool)> {
        self.note_with_anchors(size, sites, &[], selected)
    }

    fn hit(&self, state: &State, bounds: Rectangle, cursor: mouse::Cursor) -> Option<u64> {
        let point = cursor.position_in(bounds)?;
        let layout = self.layout_full(state, bounds.size());
        let sites = &layout.sites;
        for (site, atom) in sites.iter().zip(&self.molecule.atoms) {
            if site
                .label
                .as_ref()
                .is_some_and(|l| l.bounds.contains(point))
            {
                return Some(atom.id);
            }
        }
        if let Some(hit) = sites
            .iter()
            .zip(&self.molecule.atoms)
            .filter(|(site, _)| {
                site.visible() && (site.symbol.contains(point) || point.distance(site.point) <= 12.)
            })
            .map(|(site, atom)| (point.distance(site.point), atom.id))
            .min_by(|a, b| a.0.total_cmp(&b.0))
            .map(|(_, id)| id)
        {
            return Some(hit);
        }
        layout
            .anchors
            .iter()
            .find(|a| a.bounds.contains(point))
            .map(|a| a.representative)
    }
}

impl canvas::Program<Action> for Drawing<'_> {
    type State = State;

    fn update(
        &self,
        state: &mut Self::State,
        event: &Event,
        bounds: Rectangle,
        cursor: mouse::Cursor,
    ) -> Option<canvas::Action<Action>> {
        match event {
            Event::Mouse(mouse::Event::ButtonPressed(mouse::Button::Left)) => {
                let id = self.hit(state, bounds, cursor)?;
                Some(canvas::Action::publish(Action::Select(id)).and_capture())
            }
            Event::Mouse(mouse::Event::CursorMoved { .. } | mouse::Event::CursorLeft) => {
                let next = if matches!(event, Event::Mouse(mouse::Event::CursorLeft)) {
                    None
                } else {
                    self.hit(state, bounds, cursor)
                };
                if next == state.hover {
                    return None;
                }
                state.hover = next;
                Some(canvas::Action::publish(Action::Hover(next)))
            }
            _ => None,
        }
    }

    fn mouse_interaction(
        &self,
        state: &Self::State,
        bounds: Rectangle,
        cursor: mouse::Cursor,
    ) -> mouse::Interaction {
        if self.hit(state, bounds, cursor).is_some() {
            mouse::Interaction::Pointer
        } else if self.assign_mode {
            mouse::Interaction::Crosshair
        } else {
            mouse::Interaction::default()
        }
    }

    fn draw(
        &self,
        state: &Self::State,
        renderer: &Renderer,
        _: &Theme,
        bounds: Rectangle,
        _: mouse::Cursor,
    ) -> Vec<Geometry> {
        let m = self.molecule;
        let layout = self.layout_full(state, bounds.size());
        let sites = &layout.sites;
        let mut layers = crate::depiction::draw(
            renderer,
            bounds.size(),
            m,
            &sites
                .iter()
                .map(|s| s.in_doc().then_some(s.point))
                .collect::<Vec<_>>(),
            self.focus.is_some(),
        );
        let mut frame = Frame::new(renderer, bounds.size());
        if self.assign_mode {
            let inset = Rectangle::with_size(bounds.size()).shrink(1.);
            frame.stroke(
                &Path::rounded_rectangle(inset.position(), inset.size(), 6.into()),
                Stroke::default()
                    .with_width(1.5)
                    .with_color(MANUAL.scale_alpha(0.55)),
            );
        }
        let selected = m
            .atoms
            .iter()
            .position(|a| Some(a.id) == self.selected)
            .map(|i| sites[i].parent.unwrap_or(i));
        let strong = Font {
            weight: iced::font::Weight::Medium,
            ..UI_FONT
        };
        let text = |content: String, position: Point, size: f32, color, font| Text {
            content,
            position,
            size: size.into(),
            color,
            font,
            align_x: iced::Center.into(),
            align_y: iced::Center.into(),
            ..Text::default()
        };
        for (i, site) in sites.iter().enumerate() {
            if !site.visible() {
                continue;
            }
            let atom = &m.atoms[i];
            let p = site.point;
            let active = selected == Some(i);
            let hot = Some(atom.id) == state.hover;
            let is_manual = self.manual.contains(&atom.id);
            let is_diastereo = self.diastereotopic.contains(&atom.id);
            let is_sym = !active && self.symmetric.contains(&atom.id);
            let tint = if is_manual {
                if active { MANUAL_BG } else { color!(0xe6f7f3) }
            } else if active {
                ACTIVE_BG
            } else {
                color!(0xeff5ff)
            };
            if let Some(label) = &site.label {
                let r = label.bounds;
                if active || hot || is_manual {
                    frame.fill(
                        &Path::rounded_rectangle(r.position(), r.size(), 5.into()),
                        if active || hot {
                            tint
                        } else {
                            MANUAL_BG.scale_alpha(0.55)
                        },
                    );
                }
                let color = if is_manual {
                    if active { MANUAL_ACTIVE } else { MANUAL }
                } else if active {
                    ACTIVE
                } else if hot || label.fitted {
                    ACCENT
                } else {
                    PREDICTED
                };
                // Keep the identifier next to its vertex on both sides of
                // the skeleton. Chemical shifts occupy the outer line.
                let sign = if r.center_y() < p.y { -1. } else { 1. };
                let title = r.center()
                    - Vector::new(0., if label.shift.is_some() { sign * 7. } else { 0. });
                if let Some((a, b)) = site.leader(r) {
                    frame.stroke(
                        &Path::line(a, b),
                        Stroke::default()
                            .with_width(0.9)
                            .with_color(color.scale_alpha(0.55)),
                    );
                }
                frame.fill_text(text(label.name.clone(), title, 12., color, strong));
                if let Some(value) = &label.shift {
                    frame.fill_text(text(
                        value.clone(),
                        title + Vector::new(0., sign * 14.),
                        11.5,
                        color,
                        NUM_FONT,
                    ));
                }
            }
            if is_diastereo && !active && !hot {
                let halo = if site.carbon {
                    Path::circle(p, 8.5)
                } else {
                    Path::rounded_rectangle(site.symbol.position(), site.symbol.size(), 6.into())
                };
                frame.fill(&halo, DIASTEREO.scale_alpha(0.11));
                frame.stroke(
                    &halo,
                    Stroke::default()
                        .with_width(1.3)
                        .with_color(DIASTEREO.scale_alpha(0.85)),
                );
            } else if is_sym && !hot {
                let halo = if site.carbon {
                    Path::circle(p, 8.)
                } else {
                    Path::rounded_rectangle(site.symbol.position(), site.symbol.size(), 6.into())
                };
                frame.fill(&halo, SYM_RING.scale_alpha(0.10));
                frame.stroke(
                    &halo,
                    Stroke::default()
                        .with_width(1.1)
                        .with_color(SYM_RING.scale_alpha(0.65)),
                );
            } else if is_manual && !active && !hot {
                let halo = if site.carbon {
                    Path::circle(p, 6.5)
                } else {
                    Path::rounded_rectangle(site.symbol.position(), site.symbol.size(), 6.into())
                };
                frame.fill(&halo, MANUAL.scale_alpha(0.10));
                frame.stroke(
                    &halo,
                    Stroke::default()
                        .with_width(1.1)
                        .with_color(MANUAL.scale_alpha(0.65)),
                );
            }
            if active || hot {
                let halo = if site.carbon {
                    Path::circle(p, 8.5)
                } else {
                    Path::rounded_rectangle(site.symbol.position(), site.symbol.size(), 6.into())
                };
                let (fill_c, stroke_c) = if is_diastereo && active {
                    (DIASTEREO.scale_alpha(0.18), DIASTEREO)
                } else if is_manual || (self.assign_mode && hot) {
                    (
                        MANUAL.scale_alpha(if active { 0.18 } else { 0.12 }),
                        if active {
                            MANUAL_ACTIVE
                        } else {
                            MANUAL.scale_alpha(0.8)
                        },
                    )
                } else {
                    (
                        ACCENT.scale_alpha(if active { 0.15 } else { 0.08 }),
                        if active {
                            ACTIVE
                        } else {
                            ACCENT.scale_alpha(0.65)
                        },
                    )
                };
                frame.fill(&halo, fill_c);
                frame.stroke(
                    &halo,
                    Stroke::default()
                        .with_width(if active { 1.5 } else { 1.1 })
                        .with_color(stroke_c),
                );
            }
        }
        for anchor in &layout.anchors {
            let active = self.selected.is_some_and(|id| anchor.members.contains(&id));
            let hot = state.hover.is_some_and(|id| anchor.members.contains(&id));
            let is_manual = anchor.members.iter().any(|id| self.manual.contains(id));
            let is_sym = !active && anchor.members.iter().any(|id| self.symmetric.contains(id));
            if active || hot || is_manual || is_sym {
                let halo = Path::rounded_rectangle(
                    anchor.bounds.position(),
                    anchor.bounds.size(),
                    6.into(),
                );
                let (fill_c, stroke_c, width) = if active || hot {
                    if is_manual || (self.assign_mode && hot) {
                        (
                            MANUAL.scale_alpha(if active { 0.18 } else { 0.12 }),
                            if active {
                                MANUAL_ACTIVE
                            } else {
                                MANUAL.scale_alpha(0.8)
                            },
                            if active { 1.5 } else { 1.1 },
                        )
                    } else {
                        (
                            ACCENT.scale_alpha(if active { 0.15 } else { 0.08 }),
                            if active {
                                ACTIVE
                            } else {
                                ACCENT.scale_alpha(0.65)
                            },
                            if active { 1.4 } else { 1. },
                        )
                    }
                } else if is_sym {
                    (SYM_RING.scale_alpha(0.10), SYM_RING.scale_alpha(0.65), 1.1)
                } else {
                    (MANUAL.scale_alpha(0.10), MANUAL.scale_alpha(0.65), 1.1)
                };
                frame.fill(&halo, fill_c);
                frame.stroke(
                    &halo,
                    Stroke::default().with_width(width).with_color(stroke_c),
                );
            }
        }
        if let Some((content, r, active)) =
            self.note_with_anchors(bounds.size(), sites, &layout.anchors, selected)
        {
            let active_manual = active && self.selected.is_some_and(|id| self.manual.contains(&id));
            if active {
                frame.fill(
                    &Path::rounded_rectangle(r.position(), r.size(), 5.into()),
                    if active_manual { MANUAL_BG } else { ACTIVE_BG },
                );
            }
            frame.fill_text(text(
                content,
                r.center(),
                11.5,
                if active_manual {
                    MANUAL_ACTIVE
                } else if active {
                    ACTIVE
                } else {
                    PREDICTED
                },
                NUM_FONT,
            ));
        }
        layers.push(frame.into_geometry());
        layers
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use canvas::Program;

    #[test]
    fn preserve_authored_2d_coordinates() {
        let mut molecule = renmr::structure::parse("CCO").unwrap();
        let authored = [[-2., -0.5], [0., 0.], [1., 2.]];
        for (atom, xy) in molecule.atoms.iter_mut().zip(authored) {
            atom.xy = xy;
        }
        molecule.auto_layout = false;
        prepare(&mut molecule);
        for (atom, xy) in molecule.atoms.iter().zip(authored) {
            assert_eq!(atom.xy, xy);
        }
    }

    #[test]
    fn click_returns_drawing_id_at_both_canvas_sizes() {
        let mut molecule =
            renmr::structure::parse(include_str!("../../../fixtures/bmse000944/bmse000944.mol"))
                .unwrap();
        molecule.atoms[0].id = 9001;
        let xyz = &mut molecule.conformers[0].xyz;
        let position = xyz.remove(&1).unwrap();
        xyz.insert(9001, position);
        let original = xyz.clone();
        prepare(&mut molecule);
        assert_eq!(molecule.conformers[0].xyz, original);
        let drawing = Drawing {
            molecule: &molecule,
            focus: None,
            selected: None,
            labels: vec![],
            manual: vec![],
            diastereotopic: vec![],
            symmetric: vec![],
            assign_mode: false,
        };
        for size in [Size::new(272., 155.), Size::new(184., 112.)] {
            let bounds = Rectangle::new(Point::new(400., 100.), size);
            let sites = drawing.sites(size);
            assert!(sites.iter().all(|site| site.label.is_none()));
            assert_eq!(sites.iter().filter(|p| p.parent.is_none()).count(), 9);
            assert_eq!(sites[9].parent, Some(0));
            assert!((sites[0].point.y - sites[1].point.y).abs() < 0.01);
            for (oxygen, carbon) in [(6, 4), (7, 5)] {
                assert!((sites[oxygen].point.x - sites[carbon].point.x).abs() < 0.01);
                assert!(sites[oxygen].point.y < sites[carbon].point.y);
            }
            // Straightening retains all eight visible bond lengths.
            let length = sites[0].point.distance(sites[2].point);
            assert!(length > 15. && length <= MAX_BOND + 0.01);
            for bond in &molecule.bonds {
                let (a, b) = (&sites[bond.a], &sites[bond.b]);
                if a.parent.is_none() && b.parent.is_none() {
                    assert!((a.point.distance(b.point) - length).abs() < 0.01);
                }
            }
            for (site, atom) in sites.iter().zip(&molecule.atoms).take(9) {
                let cursor = mouse::Cursor::Available(site.point + Vector::new(bounds.x, bounds.y));
                let event = Event::Mouse(mouse::Event::ButtonPressed(mouse::Button::Left));
                let action = drawing
                    .update(&mut State::default(), &event, bounds, cursor)
                    .unwrap();
                assert_eq!(action.into_inner().0, Some(Action::Select(atom.id)));
            }
            assert_eq!(
                drawing.hit(
                    &State::default(),
                    bounds,
                    mouse::Cursor::Available(bounds.position())
                ),
                None
            );
        }
    }

    #[test]
    fn fitted_parent_labels_and_vertices_publish_the_same_actions() {
        let mut molecule =
            renmr::structure::parse(include_str!("../../../fixtures/bmse000944/bmse000944.mol"))
                .unwrap();
        prepare(&mut molecule);
        let labels = molecule
            .predict("1H")
            .unwrap()
            .atom_ids
            .into_iter()
            .map(|ids| (ids[0], format!("C{}", ids[0]), Some("δ 3.457".to_owned())))
            .collect();
        let drawing = Drawing {
            molecule: &molecule,
            focus: None,
            selected: Some(3),
            labels,
            manual: vec![],
            diastereotopic: vec![],
            symmetric: vec![],
            assign_mode: false,
        };
        let bounds = Rectangle::new(Point::new(400., 100.), Size::new(315., 180.));
        let sites = drawing.sites(bounds.size());
        assert_eq!(sites.iter().filter(|site| site.label.is_some()).count(), 4);
        for site in &sites[..4] {
            let label = site.label.as_ref().unwrap();
            assert_eq!(label.shift.as_deref(), Some("δ 3.457"));
        }
        let site = &sites[2];
        let label = site.label.as_ref().unwrap();
        for point in [
            site.point,
            label.bounds.center(),
            label.bounds.center() + Vector::new(0., 7.),
        ] {
            let position = point + Vector::new(bounds.x, bounds.y);
            let cursor = mouse::Cursor::Available(position);
            let mut state = State::default();
            let mut send = |event| {
                drawing
                    .update(&mut state, &Event::Mouse(event), bounds, cursor)
                    .and_then(|action| action.into_inner().0)
            };
            assert_eq!(
                send(mouse::Event::CursorMoved { position }),
                Some(Action::Hover(Some(3)))
            );
            assert_eq!(send(mouse::Event::CursorMoved { position }), None);
            assert_eq!(
                send(mouse::Event::ButtonPressed(mouse::Button::Left)),
                Some(Action::Select(3))
            );
            assert_eq!(send(mouse::Event::CursorLeft), Some(Action::Hover(None)));
        }
    }

    #[test]
    fn predicted_labels_clear_isotopes_hydrogens_and_charge() {
        let mut molecule = renmr::structure::parse("[13CH3][NH3+]").unwrap();
        prepare(&mut molecule);
        let drawing = Drawing {
            molecule: &molecule,
            focus: None,
            selected: None,
            labels: vec![(1, "C1".into(), None), (2, "N2".into(), None)],
            manual: vec![],
            diastereotopic: vec![],
            symmetric: vec![],
            assign_mode: false,
        };
        let bounds = Rectangle::with_size(Size::new(315., 180.));
        for site in drawing.sites(bounds.size()) {
            let label = site.label.unwrap();
            assert!(!label.fitted);
            assert!(label.shift.is_none());
            assert!(!label.bounds.intersects(&site.symbol));
            assert!(site.symbol.is_within(&bounds));
        }
    }

    #[test]
    fn long_and_crowded_annotations_stay_inside_without_covering_bonds() {
        let mut molecule = renmr::structure::parse("Cc1ccccc1CCO").unwrap();
        prepare(&mut molecule);
        let mut labels: Vec<_> = molecule
            .atoms
            .iter()
            .map(|a| {
                (
                    a.id,
                    format!("{}{}", a.element, a.id),
                    Some("δ 113.750".to_owned()),
                )
            })
            .collect();
        labels[0].1 = format!("C{}", u64::MAX);
        let drawing = Drawing {
            molecule: &molecule,
            focus: None,
            selected: None,
            labels,
            manual: vec![],
            diastereotopic: vec![],
            symmetric: vec![],
            assign_mode: false,
        };
        for size in [Size::new(315., 180.), Size::new(184., 112.)] {
            let sites = drawing.sites(size);
            let labels: Vec<_> = sites.iter().filter_map(|s| s.label.as_ref()).collect();
            assert!(!labels.is_empty());
            for (i, label) in labels.iter().enumerate() {
                let r = label.bounds;
                assert!(r.is_within(&Rectangle::with_size(size)));
                assert!(labels[..i].iter().all(|other| !r.intersects(&other.bounds)));
                assert!(sites.iter().all(|s| !r.intersects(&s.symbol)));
                assert!(molecule.bonds.iter().all(|b| !crosses(
                    r,
                    sites[b.a].point,
                    sites[b.b].point
                )));
            }
        }
    }

    #[test]
    fn crowded_backbone_keeps_five_shifts_clear_and_clickable() {
        let mut m = renmr::structure::parse("COCC(C)OC(C)=O").unwrap();
        prepare(&mut m);
        let mut labels: Vec<_> = [
            (1, "3.555"),
            (3, "3.552"),
            (4, "4.946"),
            (5, "1.263"),
            (8, "2.057"),
        ]
        .into_iter()
        .map(|(id, ppm)| (id, format!("C{id}"), Some(format!("δ {ppm}"))))
        .collect();
        labels.push((7, "C7".into(), None));
        let drawing = Drawing {
            molecule: &m,
            focus: None,
            selected: Some(5),
            labels,
            manual: vec![],
            diastereotopic: vec![],
            symmetric: vec![],
            assign_mode: false,
        };
        for size in [Size::new(310.4, 164.), Size::new(315., 180.)] {
            let bounds = Rectangle::with_size(size);
            let state = State::default();
            let sites = drawing.sites(size);
            for (id, _, shift) in &drawing.labels {
                let i = m.atoms.iter().position(|a| a.id == *id).unwrap();
                let label = sites[i].label.as_ref().unwrap();
                assert_eq!(&label.shift, shift);
                let r = label.bounds;
                if let Some((a, b)) = sites[i].leader(r) {
                    assert!(
                        a.distance(b) >= 5.99,
                        "Short annotation dash resembles a charge"
                    );
                }
                assert!(r.is_within(&bounds));
                assert_eq!(
                    drawing.hit(&state, bounds, mouse::Cursor::Available(r.center())),
                    Some(*id)
                );
                for (j, other) in sites.iter().enumerate() {
                    assert!(!r.intersects(&other.symbol));
                    if i != j {
                        assert!(
                            other
                                .label
                                .as_ref()
                                .is_none_or(|l| !r.intersects(&l.bounds))
                        );
                        if let Some((a, b)) = sites[i].leader(r) {
                            assert!(!crosses(other.symbol, a, b));
                            assert!(
                                other
                                    .label
                                    .as_ref()
                                    .is_none_or(|l| !crosses(l.bounds, a, b))
                            );
                        }
                    }
                }
                assert!(
                    m.bonds
                        .iter()
                        .all(|b| !crosses(r, sites[b.a].point, sites[b.b].point))
                );
            }
        }
    }

    #[test]
    fn split_shift_can_be_read_on_focus_without_moving_atoms() {
        let mut m = renmr::structure::parse("CC(COC)OC(=O)C").unwrap();
        prepare(&mut m);
        let mut drawing = Drawing {
            molecule: &m,
            focus: None,
            selected: None,
            labels: vec![
                (1, "C1".into(), Some("δ 1.225".into())),
                (2, "C2".into(), Some("δ 5.039".into())),
                (3, "C3 a/b".into(), Some("3.457/3.514".into())),
                (5, "C5".into(), Some("δ 3.460".into())),
                (9, "C9".into(), Some("δ 2.032".into())),
                (7, "C7".into(), None),
            ],
            manual: vec![],
            diastereotopic: vec![],
            symmetric: vec![],
            assign_mode: false,
        };
        let size = Size::new(310.4, 164.);
        let sites = drawing.sites(size);
        assert!(drawing.note(size, &sites, None).is_none());
        assert_eq!(
            sites[2].label.as_ref().unwrap().shift.as_deref(),
            Some("3.457/3.514")
        );
        let size = Size::new(250., 128.);
        let sites = drawing.sites(size);
        assert_eq!(drawing.note(size, &sites, None).unwrap().0, "1 hidden");
        drawing.selected = Some(3);
        let focused = drawing.sites(size);
        assert!(sites.iter().zip(&focused).all(|(a, b)| a.point == b.point));
        let (text, r, active) = drawing.note(size, &focused, Some(2)).unwrap();
        assert!(active);
        assert_eq!(text, "C3 a/b 3.457/3.514");
        assert!(r.is_within(&Rectangle::with_size(size)));
        assert!(sites.iter().all(|s| !r.intersects(&s.symbol)
            && s.label.as_ref().is_none_or(|l| !r.intersects(&l.bounds))));
        assert!(
            m.bonds
                .iter()
                .all(|b| !crosses(r, sites[b.a].point, sites[b.b].point))
        );
    }

    #[test]
    fn focus_is_a_view_of_whole_components_with_original_drawing_ids() {
        let mut molecule = renmr::structure::parse("[H][N+](C)(C)CC.O=C(O)C(F)(F)F.[Cl-]").unwrap();
        prepare(&mut molecule);
        for (i, a) in molecule.atoms.iter_mut().enumerate() {
            a.id = 901 + i as u64 * 3;
        }
        let original = molecule.atoms.iter().map(|a| a.xy).collect::<Vec<_>>();
        let mut drawing = Drawing {
            molecule: &molecule,
            focus: Some(901),
            selected: Some(901),
            labels: vec![
                (901, "H901".into(), Some("δ −12.0".into())),
                (919, "O919".into(), Some("δ −1.0".into())),
            ],
            manual: vec![],
            diastereotopic: vec![],
            symmetric: vec![],
            assign_mode: false,
        };
        let state = State::default();
        let size = drawing.natural_size();
        let bounds = Rectangle::new(Point::new(10., 20.), size);
        for (focus, expected) in [(Some(901), 0..6), (Some(919), 6..13), (None, 0..14)] {
            drawing.focus = focus;
            let sites = drawing.layout(&state, size);
            let positions = sites
                .iter()
                .map(|s| s.visible().then_some(s.point))
                .collect::<Vec<_>>();
            let (doc, zoom) = crate::depiction::to_world(&molecule, &positions, focus.is_some());
            assert_eq!(doc.atoms.len(), expected.len());
            for (i, a) in molecule.atoms.iter().enumerate() {
                if expected.contains(&i) {
                    let atom = doc.atom(a.id).unwrap();
                    assert_eq!(atom.charge, i32::from(a.charge));
                    let pos = Point::new(atom.position.x * zoom, atom.position.y * zoom);
                    assert!(pos.distance(sites[i].point) < 0.001);
                    let cursor = mouse::Cursor::Available(pos + Vector::new(bounds.x, bounds.y));
                    assert_eq!(drawing.hit(&State::default(), bounds, cursor), Some(a.id));
                } else {
                    assert!(doc.atom(a.id).is_none());
                    assert!(sites[i].label.is_none());
                }
            }
            if focus == Some(901) {
                assert_eq!(doc.bonds.len(), 5);
                assert!(sites[0].point.distance(sites[1].point) > 30.);
                assert!(!sites[0].symbol.intersects(&sites[1].symbol));
                assert!(drawing.note(size, &sites, Some(6)).is_none());
            }
        }
        assert!(molecule.atoms.iter().map(|a| a.xy).eq(original));
    }

    #[test]
    fn focus_on_collapsed_hydrogen_retains_the_carbon_and_its_charge_marks() {
        let mut molecule = renmr::structure::parse("[H][13C](=O)[O-].[Cl-]").unwrap();
        prepare(&mut molecule);
        let drawing = Drawing {
            molecule: &molecule,
            focus: Some(1),
            selected: Some(1),
            labels: vec![],
            manual: vec![],
            diastereotopic: vec![],
            symmetric: vec![],
            assign_mode: false,
        };
        let sites = drawing.sites(drawing.natural_size());
        let positions = sites
            .iter()
            .map(|s| s.visible().then_some(s.point))
            .collect::<Vec<_>>();
        let (doc, _) = crate::depiction::to_world(&molecule, &positions, true);
        assert_eq!(doc.atoms.len(), 3);
        assert_eq!(doc.bonds.len(), 2);
        assert_eq!(doc.atom(2).unwrap().explicit_h, 1);
        assert_eq!(doc.atom(2).unwrap().isotope, 13);
        assert_eq!(doc.atom(4).unwrap().charge, -1);
        assert_eq!(sites[0].parent, Some(1));
        assert!(sites[4].excluded);
    }

    #[test]
    fn haptic_cp_and_ethylene_stay_one_part_with_hidden_ring_atoms() {
        let mut src = reshiki_model::document::Document::default();
        let ru = src.add_atom("Ru", reshiki_model::document::Point::new(0., 0.));
        src.atom_mut(ru).unwrap().no_implicit = true;
        let cp_anchor = src.add_atom("C", reshiki_model::document::Point::new(-28., -20.));
        src.add_bond(ru, cp_anchor, 1, "hash");
        let mut src = reshiki_model::ligands::replace(&src, cp_anchor, "Cp*").unwrap();
        let c1 = src.add_atom("C", reshiki_model::document::Point::new(28., -10.));
        let c2 = src.add_atom("C", reshiki_model::document::Point::new(28., 12.));
        src.add_bond(c1, c2, 2, "plain");
        let mc = reshiki_model::attachments::add(
            &mut src,
            &[c1, c2],
            reshiki_model::attachments::Kind::MultiCenter,
        )
        .unwrap();
        src.add_bond(ru, mc, 1, "plain");
        let json = serde_json::to_string(&src).unwrap();

        let molecule = renmr::structure::parse(&json).unwrap();
        // Ru, Cp* ring+methyls (10 C), and η²-C2H4 (2 C) form one connected complex.
        assert_eq!(parts(&molecule).len(), 1);
        let drawing = Drawing {
            molecule: &molecule,
            focus: None,
            selected: None,
            labels: vec![],
            manual: vec![],
            diastereotopic: vec![],
            symmetric: vec![],
            assign_mode: false,
        };
        let (sites, anchors) = drawing.compute_layout(Size::new(320., 180.));
        // Only Ru and the two ethylene carbons are visible real atoms; the 10 Cp* carbons stay hidden inside the abbreviation.
        assert_eq!(sites.iter().filter(|s| s.visible()).count(), 3);
        assert_eq!(sites.iter().filter(|s| s.in_doc()).count(), 13);
        // The Cp* abbreviation anchor produces visible ink bounds inside the canvas and is clickable.
        assert_eq!(anchors.len(), 1);
        let canvas = Rectangle::with_size(Size::new(320., 180.));
        assert!(anchors[0].bounds.is_within(&canvas));
        let cursor = mouse::Cursor::Available(anchors[0].bounds.center());
        assert_eq!(
            drawing.hit(&State::default(), canvas, cursor),
            Some(anchors[0].representative)
        );
        // All 5 Cp* methyl carbons and all 5 Cp* ring carbons stay in 5-fold equivalence classes.
        let cp_methyls: Vec<u64> = molecule
            .atoms
            .iter()
            .filter(|a| molecule.total_hydrogens(a.id) == 3)
            .map(|a| a.id)
            .collect();
        assert_eq!(cp_methyls.len(), 5);
        assert_eq!(molecule.symmetric_partners(cp_methyls[0]).len(), 4);
        let cp_ring: Vec<u64> = molecule.attachments[0]
            .members
            .iter()
            .map(|&i| molecule.atoms[i].id)
            .collect();
        assert_eq!(cp_ring.len(), 5);
        assert_eq!(molecule.symmetric_partners(cp_ring[0]).len(), 4);
        // Representative on a <= 24 atom complex prefers a proton-bearing Cp* methyl.
        assert!(molecule.total_hydrogens(anchors[0].representative) > 0);
    }

    #[test]
    fn unbonded_contracted_cp_renders_with_finite_coordinates() {
        let mut src = reshiki_model::document::Document::default();
        let cp = src.add_atom("C", reshiki_model::document::Point::new(0., 0.));
        let src = reshiki_model::ligands::replace(&src, cp, "Cp*").unwrap();
        let json = serde_json::to_string(&src).unwrap();

        let molecule = renmr::structure::parse(&json).unwrap();
        assert_eq!(parts(&molecule).len(), 1);
        assert_eq!(molecule.attachments.len(), 1);
        assert!(molecule.attachments[0].endpoint.is_none());
        let drawing = Drawing {
            molecule: &molecule,
            focus: None,
            selected: None,
            labels: vec![],
            manual: vec![],
            diastereotopic: vec![],
            symmetric: vec![],
            assign_mode: false,
        };
        let (sites, anchors) = drawing.compute_layout(Size::new(260., 160.));
        assert!(
            sites
                .iter()
                .all(|s| s.point.x.is_finite() && s.point.y.is_finite())
        );
        assert_eq!(anchors.len(), 1);
        assert!(anchors[0].bounds.x.is_finite() && anchors[0].bounds.y.is_finite());
    }
}
