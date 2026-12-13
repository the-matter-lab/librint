//! Spherical-harmonic basis support for the gradients.
//!
//! A spherical integral block is the cartesian block transformed by a constant
//! matrix C_l per index, so an energy contracted with a spherical density P
//! equals the cartesian energy contracted with C P C^T. The cartesian drivers
//! therefore serve spherical bases unchanged once the density is mapped here;
//! no kernel is differentiated a second time.

/// Highest angular momentum with a transformation table.
pub const LMAX: usize = 4;

// Cartesian-to-spherical coefficients in libcint's convention (s and p
// normalized, real spherical harmonics in libcint order), row-major
// ncart x nsph. Generated from pyscf.gto.cart2sph(l, normalized="sp").
#[rustfmt::skip]
const C2S: [&[f64]; LMAX + 1] = [
    // l = 0: 1 cartesian x 1 spherical
    &[
        1.0,
    ],
    // l = 1: 3 cartesian x 3 spherical
    &[
        1.0, 0.0, 0.0,
        0.0, 1.0, 0.0,
        0.0, 0.0, 1.0,
    ],
    // l = 2: 6 cartesian x 5 spherical
    &[
        0.0, 0.0, -0.31539156525252, 0.0, 0.5462742152960396,
        1.0925484305920792, 0.0, 0.0, 0.0, 0.0,
        0.0, 0.0, 0.0, 1.0925484305920792, 0.0,
        0.0, 0.0, -0.31539156525252, 0.0, -0.5462742152960396,
        0.0, 1.0925484305920792, 0.0, 0.0, 0.0,
        0.0, 0.0, 0.63078313050504, 0.0, 0.0,
    ],
    // l = 3: 10 cartesian x 7 spherical
    &[
        0.0, 0.0, 0.0, 0.0, -0.4570457994644657, 0.0, 0.5900435899266435,
        1.7701307697799304, 0.0, -0.4570457994644657, 0.0, 0.0, 0.0, 0.0,
        0.0, 0.0, 0.0, -1.1195289977703462, 0.0, 1.4453057213202771, 0.0,
        0.0, 0.0, 0.0, 0.0, -0.4570457994644657, 0.0, -1.7701307697799304,
        0.0, 2.8906114426405543, 0.0, 0.0, 0.0, 0.0, 0.0,
        0.0, 0.0, 0.0, 0.0, 1.8281831978578629, 0.0, 0.0,
        -0.5900435899266435, 0.0, -0.4570457994644657, 0.0, 0.0, 0.0, 0.0,
        0.0, 0.0, 0.0, -1.1195289977703462, 0.0, -1.4453057213202771, 0.0,
        0.0, 0.0, 1.8281831978578629, 0.0, 0.0, 0.0, 0.0,
        0.0, 0.0, 0.0, 0.7463526651802308, 0.0, 0.0, 0.0,
    ],
    // l = 4: 15 cartesian x 9 spherical
    &[
        0.0, 0.0, 0.0, 0.0, 0.31735664074561293, 0.0, -0.47308734787878, 0.0, 0.6258357354491761,
        2.5033429417967046, 0.0, -0.94617469575756, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
        0.0, 0.0, 0.0, 0.0, 0.0, -2.0071396306718676, 0.0, 1.7701307697799304, 0.0,
        0.0, 0.0, 0.0, 0.0, 0.6347132814912259, 0.0, 0.0, 0.0, -3.755014412695057,
        0.0, 5.310392309339791, 0.0, -2.0071396306718676, 0.0, 0.0, 0.0, 0.0, 0.0,
        0.0, 0.0, 0.0, 0.0, -2.5388531259649034, 0.0, 2.8385240872726802, 0.0, 0.0,
        -2.5033429417967046, 0.0, -0.94617469575756, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
        0.0, 0.0, 0.0, 0.0, 0.0, -2.0071396306718676, 0.0, -5.310392309339791, 0.0,
        0.0, 0.0, 5.6770481745453605, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
        0.0, 0.0, 0.0, 0.0, 0.0, 2.676186174229157, 0.0, 0.0, 0.0,
        0.0, 0.0, 0.0, 0.0, 0.31735664074561293, 0.0, 0.47308734787878, 0.0, 0.6258357354491761,
        0.0, -1.7701307697799304, 0.0, -2.0071396306718676, 0.0, 0.0, 0.0, 0.0, 0.0,
        0.0, 0.0, 0.0, 0.0, -2.5388531259649034, 0.0, -2.8385240872726802, 0.0, 0.0,
        0.0, 0.0, 0.0, 2.676186174229157, 0.0, 0.0, 0.0, 0.0, 0.0,
        0.0, 0.0, 0.0, 0.0, 0.8462843753216345, 0.0, 0.0, 0.0, 0.0,
    ],
];

fn dims(bas: &[i32]) -> (usize, usize) {
    let (mut nc, mut ns) = (0, 0);
    for sh in bas.chunks_exact(8) {
        let (l, nctr) = (sh[1] as usize, sh[3] as usize);
        nc += (l + 1) * (l + 2) / 2 * nctr;
        ns += (2 * l + 1) * nctr;
    }
    (nc, ns)
}

/// The density the cartesian drivers expect. A cartesian density
/// (`nao_cart^2` entries) is returned as is; a spherical one (`nao_sph^2`)
/// becomes C P C^T.
pub fn density_to_cart(bas: &[i32], p: &[f64]) -> Vec<f64> {
    let (nc, ns) = dims(bas);
    if p.len() == nc * nc {
        return p.to_vec();
    }
    assert!(
        p.len() == ns * ns,
        "density has {} entries; expected {} (cartesian) or {} (spherical)",
        p.len(),
        nc * nc,
        ns * ns
    );

    // (cartesian offset, spherical offset, l) of every contracted block
    let mut blocks = Vec::new();
    let (mut oc, mut os) = (0, 0);
    for sh in bas.chunks_exact(8) {
        let (l, nctr) = (sh[1] as usize, sh[3] as usize);
        assert!(l <= LMAX, "spherical gradients cover l <= {}, got l = {}", LMAX, l);
        for _ in 0..nctr {
            blocks.push((oc, os, l));
            oc += (l + 1) * (l + 2) / 2;
            os += 2 * l + 1;
        }
    }

    // t = C P  (nc x ns)
    let mut t = vec![0.0; nc * ns];
    for &(oc, os, l) in &blocks {
        let (ncl, nsl) = ((l + 1) * (l + 2) / 2, 2 * l + 1);
        for c in 0..ncl {
            for s in 0..nsl {
                let k = C2S[l][c * nsl + s];
                if k != 0.0 {
                    for col in 0..ns {
                        t[(oc + c) * ns + col] += k * p[(os + s) * ns + col];
                    }
                }
            }
        }
    }
    // out = t C^T  (nc x nc)
    let mut out = vec![0.0; nc * nc];
    for &(oc, os, l) in &blocks {
        let (ncl, nsl) = ((l + 1) * (l + 2) / 2, 2 * l + 1);
        for c in 0..ncl {
            for s in 0..nsl {
                let k = C2S[l][c * nsl + s];
                if k != 0.0 {
                    for row in 0..nc {
                        out[row * nc + oc + c] += k * t[row * ns + os + s];
                    }
                }
            }
        }
    }
    out
}
