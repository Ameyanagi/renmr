//! The desktop, browser and ReShiki inspector all use the same ReShiki scene.
//! Atom positions come from the picking layout, including its annotation margins.
use iced::{
    Color, Point, Rectangle, Renderer, Size,
    widget::{
        canvas::{Frame, Geometry},
        svg::Handle,
    },
};
use renmr::structure::Molecule;
use reshiki_model::{
    abbreviations::Abbreviation as ReShikiAbbreviation,
    attachments::Kind as AttachmentKind,
    document::{Bond, Document, Point as World},
    graphics::GraphicStyle,
    palette,
    scene::{self, Primitive},
    style,
};
use std::cell::RefCell;

pub(crate) const MAX_BOND: f32 = 36.;

pub(crate) fn abbreviated_interior(m: &Molecule) -> Vec<bool> {
    let has_id = |id: u64| {
        m.atoms.iter().any(|a| a.id == id) || m.attachments.iter().any(|att| att.anchor == id)
    };
    let active: Vec<_> = m
        .abbreviations
        .iter()
        .filter(|g| {
            has_id(g.anchor) && g.exit.is_none_or(has_id) && g.members.iter().all(|&id| has_id(id))
        })
        .collect();
    m.atoms
        .iter()
        .map(|a| {
            active
                .iter()
                .any(|g| g.members.contains(&a.id) && a.id != g.anchor)
        })
        .collect()
}

pub(crate) fn attachment_centroid(members: &[usize], positions: &[Option<Point>]) -> Option<Point> {
    if members.is_empty() {
        return None;
    }
    let mut x = 0.;
    let mut y = 0.;
    for &i in members {
        let p = (*positions.get(i)?)?;
        x += p.x;
        y += p.y;
    }
    let n = members.len() as f32;
    Some(Point::new(x / n, y / n))
}

/// Positions are in drawing units and follow the molecule's atom order.
/// Hidden hydrogen vertices count towards their parent's hydrogen label.
pub(crate) fn document(m: &Molecule, positions: &[Option<Point>]) -> Document {
    let mut doc = Document::default();
    for (atom, point) in m.atoms.iter().zip(positions) {
        let Some(p) = point else { continue };
        doc.add_atom(&atom.element, World::new(p.x, p.y));
        let a = doc.atoms.last_mut().unwrap();
        a.id = atom.id;
        a.charge = atom.charge.into();
        a.isotope = atom.isotope;
        a.aromatic = atom.aromatic;
        a.explicit_h = atom.hydrogens as u32;
        a.no_implicit = true;
    }
    for bond in &m.bonds {
        let (a, b) = (&m.atoms[bond.a], &m.atoms[bond.b]);
        // In a focused canvas both ends of an excluded bond are absent.
        // Only a single missing end represents a collapsed hydrogen.
        if positions[bond.a].is_none() && positions[bond.b].is_none() {
            continue;
        }
        if positions[bond.a].is_none() || positions[bond.b].is_none() {
            let id = if positions[bond.a].is_none() {
                b.id
            } else {
                a.id
            };
            doc.atom_mut(id).unwrap().explicit_h += 1;
            continue;
        }
        let display = match (bond.display.as_str(), bond.order, bond.stereo.as_str()) {
            ("", 1, "1") => "wedge",
            ("", 1, "6") => "hash",
            ("", 1, "4") => "wavy",
            ("", _, _) => "plain",
            (display, _, _) => display,
        };
        let mut edge = Bond::plain(a.id, b.id, bond.order, display);
        edge.projection = bond.projection;
        doc.bonds.push(edge);
    }
    for att in &m.attachments {
        let Some(center) = attachment_centroid(&att.members, positions) else {
            continue;
        };
        if doc.atom(att.anchor).is_none() {
            doc.add_atom("*", World::new(center.x, center.y));
            let a = doc.atoms.last_mut().unwrap();
            a.id = att.anchor;
            a.centroid = att.members.iter().map(|&i| m.atoms[i].id).collect();
            a.attachment = Some(AttachmentKind::MultiCenter);
            a.no_implicit = true;
        }
        let Some(ep) = att.endpoint else {
            continue;
        };
        if positions[ep].is_none() {
            continue;
        }
        let display = if att.display.is_empty() {
            "plain"
        } else {
            att.display.as_str()
        };
        let (from, to) = if att.from_anchor {
            (att.anchor, m.atoms[ep].id)
        } else {
            (m.atoms[ep].id, att.anchor)
        };
        let mut edge = Bond::plain(from, to, att.order, display);
        edge.projection = att.projection;
        doc.bonds.push(edge);
    }
    for abbrev in &m.abbreviations {
        if doc.atom(abbrev.anchor).is_some()
            && abbrev.exit.is_none_or(|id| doc.atom(id).is_some())
            && abbrev.members.iter().all(|&id| doc.atom(id).is_some())
        {
            doc.abbreviations.push(ReShikiAbbreviation {
                label_style: None,
                label_color_override: false,
                highlight: None,
                highlight_style: None,
                label: abbrev.label.clone(),
                reverse_label: abbrev.reverse_label.clone(),
                anchor: abbrev.anchor,
                exit: abbrev.exit,
                members: abbrev.members.clone(),
                alignment: Default::default(),
            });
        }
    }
    doc
}

// Iced's SVG renderer only sees system fonts. Use ReShiki's glyph contours so
// labels and their knockouts also survive on the web without system fonts.
fn outline_labels(primitives: &mut [Primitive]) {
    for primitive in primitives {
        match primitive {
            Primitive::Text {
                position,
                text,
                size,
                color,
                style: font,
            } => {
                let baseline = position.offset(0., style::text_ascent(font) * *size / font.size());
                *primitive = Primitive::Path {
                    commands: style::outline_text(text, *size, baseline),
                    style: GraphicStyle {
                        fill: Some(palette::Color::Custom(*color)),
                        width_pt: 0.,
                        ..Default::default()
                    },
                    filled: true,
                };
            }
            Primitive::Halo { primitives, .. } => outline_labels(primitives),
            _ => {}
        }
    }
}

/// Invert the same scale for native scene geometry and annotation hit boxes.
pub(crate) fn to_world(
    molecule: &Molecule,
    positions: &[Option<Point>],
    focused: bool,
) -> (Document, f32) {
    let interior = abbreviated_interior(molecule);
    let mut total = 0.;
    let mut count = 0;
    for b in &molecule.bonds {
        if interior[b.a] || interior[b.b] {
            continue;
        }
        if let (Some(a), Some(z)) = (positions[b.a], positions[b.b]) {
            total += a.distance(z);
            count += 1;
        }
    }
    for att in &molecule.attachments {
        let Some(ep) = att.endpoint else {
            continue;
        };
        if interior[ep] {
            continue;
        }
        if let (Some(a), Some(z)) = (positions[ep], attachment_centroid(&att.members, positions)) {
            total += a.distance(z);
            count += 1;
        }
    }
    let nominal = if count > 0 {
        total / count as f32
    } else {
        MAX_BOND
    };
    let scale = (nominal / style::DEFAULT.bond_length_world).max(12. / style::DEFAULT.font_size());
    // In the enlarged view extra space belongs to bonds. Growing element
    // symbols proportionally can keep a short labelled bond hidden at any size.
    let scale = if focused {
        scale.min(14. / style::DEFAULT.font_size())
    } else {
        scale
    };
    let mut doc = document(molecule, positions);
    for atom in &mut doc.atoms {
        atom.position.x /= scale;
        atom.position.y /= scale;
    }
    (doc, scale)
}

/// Outlined ReShiki vector primitives and tight world bounds for embedding the
/// active molecule into exported publication figures.
pub(crate) fn scene_primitives(
    molecule: &Molecule,
    positions: &[Option<Point>],
) -> Option<(Vec<Primitive>, World, World)> {
    let (doc, _) = to_world(molecule, positions, false);
    let mut drawing = scene::primitives(&doc);
    if drawing.is_empty() {
        return None;
    }
    outline_labels(&mut drawing);
    let (lo, hi) = scene::bounds(&drawing);
    if !lo.x.is_finite()
        || !lo.y.is_finite()
        || !hi.x.is_finite()
        || !hi.y.is_finite()
        || hi.x <= lo.x
        || hi.y <= lo.y
    {
        return None;
    }
    Some((drawing, lo, hi))
}

fn svg(size: Size, molecule: &Molecule, positions: &[Option<Point>], focused: bool) -> String {
    let (doc, scale) = to_world(molecule, positions, focused);
    let mut drawing = scene::primitives(&doc);
    outline_labels(&mut drawing);
    // Keep the entire canvas as the viewBox. Tight cropping shifts hit targets.
    scene::svg_part(
        &drawing,
        World::default(),
        World::new(size.width / scale, size.height / scale),
    )
}

struct Preview {
    revision: String,
    size: Size,
    positions: Vec<Option<Point>>,
    handle: Handle,
    focused: bool,
}

fn svg_size(size: Size) -> Size {
    // Iced rounds the SVG texture up but snaps its two screen edges separately.
    // Nearest-neighbor sampling can then skip an entire one-pixel bond.
    Size::new(size.width.floor(), size.height.floor())
}

pub(crate) fn draw(
    renderer: &Renderer,
    size: Size,
    molecule: &Molecule,
    positions: &[Option<Point>],
    focused: bool,
) -> Vec<Geometry> {
    // Keep just the active inspector's scene across cursor moves and selections.
    thread_local! {
        static PREVIEW: RefCell<Option<Preview>> = const { RefCell::new(None) };
    }
    let mut frame = Frame::new(renderer, size);
    frame.fill_rectangle(Point::ORIGIN, size, Color::WHITE);
    let size = svg_size(size);
    let handle = PREVIEW.with_borrow_mut(|previous| {
        if let Some(old) = previous
            && old.revision == molecule.revision
            && old.focused == focused
            && old.size == size
            && old.positions == positions
        {
            return old.handle.clone();
        }
        let handle = Handle::from_memory(svg(size, molecule, positions, focused).into_bytes());
        *previous = Some(Preview {
            revision: molecule.revision.clone(),
            size,
            focused,
            positions: positions.to_vec(),
            handle: handle.clone(),
        });
        handle
    });
    frame.draw_svg(Rectangle::with_size(size), &handle);
    vec![frame.into_geometry()]
}

#[cfg(test)]
mod tests {
    use super::*;
    use renmr::structure::parse;

    #[test]
    fn fractional_inspector_preserves_the_center_bond_column() {
        // At 1340 × 820 the PGMEA C7–C9 bond occupies the middle column.
        let size = svg_size(Size::new(310.4, 164.));
        let pixels = Rectangle::new(Point::new(1009.6, 116.), size)
            .snap()
            .unwrap();
        let texture_width = size.width.ceil();
        assert!((0..pixels.width).any(|x| {
            let sample = (x as f32 + 0.5) * texture_width / pixels.width as f32;
            sample.floor() == (texture_width / 2.).floor()
        }));
    }

    #[test]
    fn hydrogen_collapse_keeps_ids_bond_orders_and_positions() {
        let m = parse("[H]C(=O)O").unwrap();
        let positions = [
            None,
            Some(Point::new(140., 90.)),
            Some(Point::new(140., 54.)),
            Some(Point::new(171., 108.)),
        ];
        let (doc, scale) = to_world(&m, &positions, false);
        assert_eq!(doc.atoms.len(), 3);
        assert_eq!(doc.bonds.len(), 2);
        assert_eq!(doc.bonds[0].order, 2);
        assert_eq!(doc.atoms[0].explicit_h, 1);
        assert_eq!(doc.atoms[2].explicit_h, 1);
        for (atom, site) in m.atoms.iter().zip(positions) {
            if let Some(p) = site {
                let drawn = doc.atom(atom.id).unwrap().position;
                assert!(p.distance(Point::new(drawn.x * scale, drawn.y * scale)) < 0.001);
            }
        }
    }

    #[test]
    fn outlined_heteroatom_and_bond_share_the_uncropped_canvas() {
        let m = parse("CO").unwrap();
        let positions = [Some(Point::new(100., 85.)), Some(Point::new(136., 85.))];
        let image = svg(Size::new(300., 150.), &m, &positions, false);
        assert!(image.contains(r#"viewBox="0 0 350 175""#));
        assert!(image.contains("<path d=\"M"));
        assert!(!image.contains("<text"));
    }

    #[test]
    fn multicenter_pi_bond_and_cp_abbreviation_round_trip_to_svg() {
        let mut src = Document::default();
        let ru = src.add_atom("Ru", World::new(0., 0.));
        src.atom_mut(ru).unwrap().no_implicit = true;
        let cp_anchor = src.add_atom("C", World::new(-24., -20.));
        src.add_bond(ru, cp_anchor, 1, "hash");
        let mut src = reshiki_model::ligands::replace(&src, cp_anchor, "Cp*").unwrap();
        let c1 = src.add_atom("C", World::new(26., -8.));
        let c2 = src.add_atom("C", World::new(26., 14.));
        src.add_bond(c1, c2, 2, "plain");
        let mc = reshiki_model::attachments::add(&mut src, &[c1, c2], AttachmentKind::MultiCenter)
            .unwrap();
        // Dashed π-coordination uses ReShiki's dative order (5), donor → metal.
        src.add_bond(mc, ru, 5, "dashed");
        let json = serde_json::to_string(&src).unwrap();

        let m = parse(&json).unwrap();
        assert_eq!(m.attachments.len(), 2);
        assert_eq!(m.abbreviations.len(), 1);
        let positions: Vec<_> = m
            .atoms
            .iter()
            .map(|a| Some(Point::new(160. + a.xy[0] as f32, 90. + a.xy[1] as f32)))
            .collect();
        let (doc, _) = to_world(&m, &positions, false);
        doc.validate().unwrap();
        assert_eq!(doc.abbreviations.len(), 1);
        assert_eq!(doc.abbreviations[0].label, "Cp*");
        assert!(
            doc.bonds
                .iter()
                .any(|b| b.order == 5 && b.display == "dashed" && b.a == mc && b.b == ru)
        );
        let image = svg(Size::new(320., 180.), &m, &positions, false);
        assert!(image.contains("<path d=\"M"));
    }
}
