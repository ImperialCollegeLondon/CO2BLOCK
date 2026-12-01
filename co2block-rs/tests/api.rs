#[cfg(test)]
mod tests {

    use co2block::{
        anyhow::{anyhow, bail},
        api::*,
        calc::BisectionDepth,
        uom::si::{
            f64::{Length, Time},
            length::{centimeter, kilometer},
            time::year,
        },
    };
    use insta::{assert_debug_snapshot, assert_snapshot};

    #[test]
    fn test() -> anyhow::Result<()> {
        assert_snapshot!(include_str!("global-study.csv"));

        let template = match api(Args::Template, Default::default())? {
            Output::InputCsvTemplate(template) => template,
            Output::Structured(_) => bail!("unexpected structured output"),
            Output::Serialized(_) => bail!("unexpected serialized output"),
        };
        assert_snapshot!(template);

        let args = Args::Run {
            input_csv: "tests/global-study.csv".into(),
            min_inter_well_dist: Length::new::<kilometer>(2.)
                .try_into()
                .map_err(|err: &str| anyhow::anyhow!("{}", err))?,
            well_radius: Length::new::<centimeter>(20.),
            injection_period: Time::new::<year>(150.),
            max_bisection_depth: BisectionDepth::try_from(2).map_err(|err| anyhow!("{err}"))?,
            correction: Default::default(),
            output_format: Default::default(),
        };

        let structured = match api(args.clone(), OutputFormat::Structured)? {
            Output::InputCsvTemplate(_) => bail!("unexectedly returned input template"),
            Output::Structured(items) => items,
            Output::Serialized(_) => bail!("unexpectedly returned serialized output"),
        };

        let args = {
            let mut args = args;
            match &mut args {
                Args::Run { output_format, .. } => *output_format = SerialFormat::Debug,
                Args::Template => bail!("unexpected variant"),
            };
            args
        };
        let serial_debug = match api(args.clone(), OutputFormat::Serialized)? {
            Output::InputCsvTemplate(_) => {
                bail!("unexectedly returned input template")
            }
            Output::Structured(_) => {
                bail!("unexpected structured output")
            }
            Output::Serialized(string) => string,
        };

        let args = {
            let mut args = args;
            match &mut args {
                Args::Run { output_format, .. } => *output_format = SerialFormat::Json,
                Args::Template => bail!("unexpected variant"),
            };
            args
        };
        let serial_json = match api(args.clone(), OutputFormat::Serialized)? {
            Output::InputCsvTemplate(_) => {
                bail!("unexectedly returned input template")
            }
            Output::Structured(_) => {
                bail!("unexpected structured output")
            }
            Output::Serialized(string) => string,
        };

        let args = {
            let mut args = args;
            match &mut args {
                Args::Run { output_format, .. } => *output_format = SerialFormat::Yaml,
                Args::Template => bail!("unexpected variant"),
            };
            args
        };
        let serial_yaml = match api(args.clone(), OutputFormat::Serialized)? {
            Output::InputCsvTemplate(_) => {
                bail!("unexectedly returned input template")
            }
            Output::Structured(_) => {
                bail!("unexpected structured output")
            }
            Output::Serialized(string) => string,
        };

        {
            let mut settings = insta::Settings::clone_current();
            settings.add_filter(r"(\d\.\d{8})\d+", "$1");
            let _guard = settings.bind_to_scope();
            assert_debug_snapshot!(structured);
            assert_snapshot!(serial_debug);
            assert_snapshot!(serial_json);
            assert_snapshot!(serial_yaml);
        };

        Ok(())
    }
}
