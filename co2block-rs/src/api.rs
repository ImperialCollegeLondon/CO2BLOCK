use crate::{
    args::{Correction, InjectionParams, InputReservoirParams, NormalNonNegative},
    calc::{BisectionDepth, Co2blockArgs, ExploredSteps},
    maybe_par_iter,
    uom::si::{
        f64::{Length, MassRate, Time},
        *,
    },
};
#[cfg(feature = "rayon")]
use rayon::prelude::*;
use std::path::PathBuf;

#[derive(Debug, Clone, Copy, Default, derive_more::FromStr)]
#[cfg_attr(feature = "clap", derive(clap::Parser, clap::ValueEnum))]
pub enum SerialFormat {
    Debug,
    Json,
    #[default]
    Yaml,
}

#[derive(Debug, Clone, Default)]
pub enum OutputFormat {
    #[default]
    Structured,
    Serialized,
}

#[cfg_attr(feature = "clap", derive(clap::Parser))]
#[cfg_attr(feature = "clap", command(version))]
#[derive(Debug, Clone)]
pub enum Args {
    Run {
        /// Path to input CSV file
        #[cfg_attr(feature = "clap", arg(value_name = "PATH"))]
        input_csv: PathBuf,

        /// Minimum distance between injection sites
        #[cfg_attr(feature = "clap", arg(long, value_name = "LENGTH"))]
        min_inter_well_dist: NormalNonNegative<Length>,

        /// Well radius
        #[cfg_attr(feature = "clap", arg(long, value_name = "LENGTH"))]
        well_radius: Length,

        /// Duration of injection
        #[cfg_attr(feature = "clap", arg(long, short = 't', value_name = "DURATION"))]
        injection_period: Time,

        /// ~log2 of how many inter-well distances are explored.
        #[cfg_attr(feature = "clap", arg(
            long,
            short = 'd',
            default_value_t = BisectionDepth::default(),
            value_name = "u8"
        ))]
        max_bisection_depth: BisectionDepth,

        /// Enables/disables superposition correction term
        #[cfg_attr(feature = "clap", arg(value_enum, long, default_value_t = Correction::default()))]
        correction: Correction,

        /// Output format for serialized data
        #[cfg_attr(feature = "clap", arg(long, short = 'f', value_enum, default_value_t = SerialFormat::default()))]
        output_format: SerialFormat,
    },
    /// Print input CSV template to stdout
    Template,
}

#[derive(Debug, Clone)]
pub enum Output {
    InputCsvTemplate(String),
    Structured(Vec<(String, ExploredSteps)>),
    Serialized(String),
}

pub fn api(args: Args, api_output_format: OutputFormat) -> anyhow::Result<Output> {
    match args {
        Args::Run {
            input_csv,
            min_inter_well_dist,
            well_radius,
            injection_period,
            max_bisection_depth,
            correction,
            output_format,
        } => api_impl(
            input_csv,
            min_inter_well_dist,
            well_radius,
            injection_period,
            max_bisection_depth,
            correction,
            output_format,
            api_output_format,
        ),
        Args::Template => Ok(Output::InputCsvTemplate(
            InputReservoirParams::csv_template()?,
        )),
    }
}

#[expect(
    clippy::too_many_arguments,
    reason = "this function is private and called once"
)]
fn api_impl(
    input_csv: PathBuf,
    min_inter_well_dist: NormalNonNegative<Length>,
    well_radius: Length,
    injection_period: Time,
    max_bisection_depth: BisectionDepth,
    correct_for_superposition: Correction,
    output_format: SerialFormat,
    api_output_format: OutputFormat,
) -> anyhow::Result<Output> {
    let args = Co2blockArgs::builder()
        .correction(correct_for_superposition)
        .max_bisection_depth(max_bisection_depth)
        .min_step_hint(min_inter_well_dist);

    let inj_args = InjectionParams::builder()
        .max_well_rate(MassRate {
            value: f64::INFINITY,
            ..Default::default()
        })
        .well_radius(well_radius)
        .duration(injection_period)
        .build();

    let mut csv_reader = csv::Reader::from_path(input_csv)?;

    let results = maybe_par_iter!(csv_reader.deserialize().enumerate())
        .map(|(idx, maybe_record)| -> Result<_, String> {
            let input: InputReservoirParams = match maybe_record {
                Ok(input) => input,
                Err(err) => {
                    return Err(err.to_string());
                }
            };
            let name = idx.to_string() + ": " + &input.name.to_owned().unwrap_or_default();
            let args = args.clone().reservoir(
                input
                    .try_into()
                    .map_err(|err: validator::ValidationErrors| err.to_string())?,
            );
            let explored_steps = args.clone().injection(inj_args.clone()).build().explore();
            Ok((name, explored_steps))
        })
        .filter_map(Result::<_, _>::ok)
        .collect::<Vec<_>>();

    Ok(match api_output_format {
        OutputFormat::Serialized => Output::Serialized(match output_format {
            SerialFormat::Debug => format!("{results:#?}"),
            SerialFormat::Json => serde_json::to_string_pretty(&results)?,
            SerialFormat::Yaml => yaml_serde::to_string(&results)?,
        }),
        OutputFormat::Structured => Output::Structured(results),
    })
}
