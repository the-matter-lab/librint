#![feature(autodiff)]

pub mod scf;
pub mod sph;

pub mod dscf;
pub mod p2c;

pub mod linalg;
pub mod utils;

pub mod cint;

pub mod cart2sph;
pub mod cint1e;
pub mod cint2e;
pub mod cint_bas;
pub mod eigh;
pub mod eri;
// Shape-specialized variant of `eri`; see the cargo feature `eri-shape-spec`.
#[cfg(feature = "eri-shape-spec")]
pub mod eri_spec;
pub mod fblas;
pub mod find_roots;
pub mod fmt;
pub mod g1e;
pub mod g2e;
pub mod intor1;
pub mod optimizer;
pub mod rys_roots;
pub mod rys_tab;
pub mod rys_wheeler;
