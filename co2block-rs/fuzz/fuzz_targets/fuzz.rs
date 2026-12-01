#![no_main]

use arbitrary::{Arbitrary, Unstructured};
use co2block::{
    args::{Correction, InjectionParams, InputReservoirParams, NormalNonNegative},
    calc::{BisectionDepth, Co2blockArgs},
    uom::si::f64::Length,
};
use core::fmt::Debug;
use libfuzzer_sys::fuzz_target;

#[derive(Debug)]
struct FuzzInput {
    min_step: NormalNonNegative<Length>,
    reservoir: InputReservoirParams,
    injection: InjectionParams,
    correction: Correction,
    bisection_depth: BisectionDepth,
}

impl<'arb> Arbitrary<'arb> for FuzzInput {
    fn arbitrary(u: &mut Unstructured<'arb>) -> arbitrary::Result<Self> {
        Ok(Self {
            min_step: NormalNonNegative::<Length>::arbitrary(u)?,
            reservoir: InputReservoirParams::arbitrary(u)?,
            injection: InjectionParams::arbitrary(u)?,
            correction: Correction::arbitrary(u)?,
            bisection_depth: match BisectionDepth::arbitrary(u) {
                Ok(bd) if u8::from(bd) <= 4 => bd,
                _ => return Err(arbitrary::Error::IncorrectFormat),
            },
        })
    }
}

fuzz_target!(|input: FuzzInput| {
    let Ok(reservoir) = input.reservoir.try_into() else {
        return;
    };
    let max_total_rate = Co2blockArgs {
        reservoir,
        injection: input.injection,
        correction: input.correction,
        min_step_hint: input.min_step,
        max_bisection_depth: input.bisection_depth,
    }
    .explore()
    .max_total_rate();
    let _unused = core::hint::black_box(max_total_rate);
});
