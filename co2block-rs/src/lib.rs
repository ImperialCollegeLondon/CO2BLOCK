#![cfg_attr(doc,doc = include_str!("../README.md"))]
#![allow(macro_use_extern_crate, reason = "uom macros don't work otherwise")]

// modules
#[cfg(feature = "api")]
pub mod api;
pub mod args;
pub mod calc;
pub mod eos;
#[cfg(feature = "mex")]
pub mod mex;
pub mod units;

// re-exports
#[macro_use]
pub extern crate uom;
#[cfg(feature = "api")]
pub extern crate anyhow;
#[cfg(feature = "clap")]
pub extern crate clap;
#[cfg(feature = "csv")]
pub extern crate csv;
#[cfg(feature = "rayon")]
pub extern crate rayon;
#[cfg(feature = "serde")]
pub extern crate serde;

/// parallel iterator when `rayon` feature is *on*
#[cfg(feature = "rayon")]
#[macro_export]
macro_rules! maybe_par_iter {
    ($iterable:expr) => {{
        $iterable.into_iter().par_bridge()
    }};
}
/// sequential iterator when `rayon` feature is *off*
#[cfg(not(feature = "rayon"))]
#[macro_export]
macro_rules! maybe_par_iter {
    ($iterable:expr) => {{
        $iterable.into_iter()
    }};
}

/// Global allocator provided by [`mimalloc`] crate.
#[cfg(feature = "mimalloc")]
#[global_allocator]
static GLOBAL: mimalloc::MiMalloc = mimalloc::MiMalloc;
