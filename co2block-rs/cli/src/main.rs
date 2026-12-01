//!Command-line interface for [`co2block`] library

#![allow(clippy::print_stdout, reason = "this is a cli tool")]
use co2block::{
    api::{api, Args, Output, OutputFormat::Serialized},
    clap::Parser as _,
};
use core::error::Error;

fn main() -> Result<(), Box<dyn Error>> {
    match api(Args::parse(), Serialized)? {
        Output::InputCsvTemplate(template_str) => println!("{template_str}"),
        Output::Serialized(result_str) => println!("{result_str}"),
        Output::Structured(_) => return Err("Unexpectedly returned structured output".into()),
    };
    Ok(())
}
