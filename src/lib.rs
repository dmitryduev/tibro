//! tibro: orbit determination on top of doppio.
//!
//! Conventions are doppio's: SI units, BCRS states in ICRF axes tagged in TDB, station clocks in TT.

// units are written in square brackets ([m], [s], [rad], [Hz]) as in doppio
#![allow(rustdoc::broken_intra_doc_links)]
// matrix code indexes rows and columns; iterator chains would hide which is which
#![allow(clippy::needless_range_loop)]

pub mod est;
pub mod fit;
pub mod force;
pub mod linalg;
pub mod mars;
pub mod mex;
pub mod obs;
pub mod prop;
pub mod qualify;
pub mod report;
pub mod screen;
pub mod sim;
pub mod svg;

pub use fit::{Job, fit};
/// What [`fit`] returns: the scenario, the estimate with the history of the filter, the verdict.
pub type Solution = report::Report;
