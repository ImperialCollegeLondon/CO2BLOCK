#![allow(clippy::expect_used, reason = "this is a benchmark test")]
//! Main benchmark
use co2block::{
    args::{Correction, InjectionParams, InputReservoirParams, ReservoirParams},
    calc::{explore, BisectionDepth},
    csv::Reader,
    uom::si::{
        f64::{Length, MassRate, Time},
        length::{kilometer, meter},
        time::year,
    },
};
use core::{hint::black_box, time::Duration};
use criterion::{criterion_group, criterion_main, Criterion};

fn global_study_single_thread(crit: &mut Criterion) {
    let records: Vec<ReservoirParams> = Reader::from_path("tests/global-study.csv")
        .expect("success")
        .deserialize()
        .filter_map(Result::ok)
        .map(|record: InputReservoirParams| ReservoirParams::try_from(record))
        .filter_map(Result::ok)
        .collect();

    let inj_args = InjectionParams::builder()
        .max_well_rate(MassRate {
            value: f64::INFINITY,
            ..Default::default()
        }) // no upper limit
        .well_radius(Length::new::<meter>(0.2));

    let injection_periods =
        Vec::from_iter((10..=150).step_by(10).map(f64::from).map(Time::new::<year>));

    let bench_fn = || {
        for injection_period in injection_periods.clone() {
            for reservoir in &records {
                let explored = explore(
                    reservoir,
                    &inj_args.clone().duration(injection_period).build(),
                    Correction::On,
                    Length::new::<kilometer>(2.0).try_into().expect("valid"),
                    BisectionDepth::default(),
                );
                let _explored = black_box(explored);
            }
        }
    };

    let _unused = crit.bench_function("global_study_single_thread", |bencher| {
        bencher.iter(bench_fn)
    });
}

criterion_group!(
    name = benches;
    config = Criterion::default().measurement_time(Duration::from_secs(15));
    targets = global_study_single_thread
);
criterion_main!(benches);
