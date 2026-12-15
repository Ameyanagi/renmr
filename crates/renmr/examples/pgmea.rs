//! Generate the synthetic 500 MHz practice spectrum used for the import check.
//! cargo run --locked --release -p renmr --example pgmea > PGMEA-proton.dx
use renmr::spin::{Coupling, Spin, System, simulate};
use std::fmt::Write;

fn main() -> renmr::Result<()> {
    // Explicit simulation inputs, separate from prediction and assignment.
    // Pooled CH2 is intentional here. These are illustrative parameters.
    let model = System {
        spins: [(1.23, 3), (5.03, 1), (3.46, 2), (3.36, 3), (2.05, 3)]
            .map(|(ppm, count)| Spin {
                ppm,
                count,
                sigma_ppm: 0.,
                pinned: false,
                copies: 1,
            })
            .to_vec(),
        couplings: [(0, 1, 6.4), (1, 2, 5.3)]
            .map(|(a, b, hz)| Coupling {
                a,
                b,
                hz,
                sigma_hz: 0.,
            })
            .to_vec(),
        linewidth_hz: 1.1,
    };
    let x: Vec<_> = (0..=32000).map(|i| 8. - i as f64 / 4000.).collect();
    let y = simulate(&model, &x, 500.)?;
    let mut dx = String::from(
        "##TITLE=Synthetic PGMEA (proton)
##JCAMP-DX=5.00
##DATA TYPE=NMR SPECTRUM
##.OBSERVE FREQUENCY=500
##.OBSERVE NUCLEUS=proton
##NPOINTS=32001
##FIRSTX=8
##LASTX=0
##XUNITS=PPM
##YUNITS=ARBITRARY UNITS
##XFACTOR=0.00025
##YFACTOR=0.0000001
##XYDATA=(X++(Y..Y))
",
    );
    for (i, row) in y.chunks(8).enumerate() {
        write!(dx, "{}", 32000 - 8 * i).unwrap();
        for v in row {
            write!(dx, " {:.0}", v * 1e7).unwrap();
        }
        dx.push('\n');
    }
    println!("{dx}##END=");
    Ok(())
}
