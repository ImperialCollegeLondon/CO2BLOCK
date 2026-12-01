use co2block::{
    api::*,
    mex::{map_error, MexRuns},
};
use rustmex::MatlabClass as _;

#[rustmex::entrypoint]
pub fn co2block_mex(
    mut lhs: rustmex::LhsAns<'_>,
    rhs: rustmex::Rhs<'_, '_>,
) -> rustmex::Result<()> {
    let config = rhs
        .first()
        .ok_or_else(|| map_error("expected a config struct"))?;
    let args = Args::try_from(*config)?;

    // Join every worker before returning control to MATLAB, which can unload this MEX.
    #[cfg(feature = "rayon")]
    let output = co2block::rayon::ThreadPoolBuilder::new()
        .build_scoped(
            |thread| thread.run(),
            |pool| {
                pool.install(|| api(args, OutputFormat::Structured).map_err(|err| err.to_string()))
            },
        )
        .map_err(map_error)?
        .map_err(map_error)?;

    #[cfg(not(feature = "rayon"))]
    let output = api(args, OutputFormat::Structured).map_err(map_error)?;

    let results = match output {
        Output::InputCsvTemplate(_) => {
            return Err(map_error("requested structured output, got input template"));
        }
        Output::Structured(results) => MexRuns::try_from(results)?.0,
        Output::Serialized(_) => {
            return Err(map_error("requested structured output, serialized"));
        }
    };

    match lhs.ans_mut().replace(results.into_inner()) {
        Some(_) => Err(map_error("failed to return the result")),
        None => Ok(()),
    }
}
