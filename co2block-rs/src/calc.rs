//! Computational core module
#[cfg(feature = "serde")]
use crate::units::megaton_per_year;
// FIXME: inline the functions that are only refernce once inside an impl (move impls here)
use crate::{
    args::{
        Correction, DomainParams, InjectionParams, NormalNonNegative, ReservoirParams, RockParams,
    },
    maybe_par_iter,
};
#[cfg(feature = "arbitrary")]
use arbitrary::Arbitrary;
use core::{
    f64::consts::{FRAC_PI_4, PI, TAU},
    fmt::Display,
    num::NonZeroUsize,
    ops::{Div as _, Mul as _, Sub as _},
    str::FromStr,
};
use derive_more::{AsRef, Into};
use num_traits::{ToPrimitive as _, Zero};
use ordered_float::OrderedFloat;
use std::collections::VecDeque;
use uom::si::{f64::*, ratio::ratio};

/// Caclulates an injection volume rate required for a plume to cover a distance `step` from the injection site
pub fn migration_threshold_rate(
    step: Length,
    poro: Ratio,
    res_thickness: Length,
    inj_time: Time,
) -> VolumeRate {
    step.powi(uom::typenum::P2::new()) * poro * res_thickness / inj_time * FRAC_PI_4
}

/// Boundary condition choice for a reservoir model
#[derive(Debug, Default, Clone, Copy)]
pub enum BoundaryConditions {
    /// Open boundary, more computationally expensive
    Open,
    /// Closed boundary
    #[default]
    Closed,
}

/// Structured inputs for [`explore`] function (which can be called as a method of this struct).
#[derive(Debug, Clone)]
#[cfg_attr(feature = "builder", derive(bon::Builder))]
#[cfg_attr(feature = "builder", builder(derive(Clone, Debug)))]
pub struct Co2blockArgs {
    /// Reservoir-specific parameters
    pub reservoir: ReservoirParams,
    /// Injection-specific parameters
    pub injection: InjectionParams,
    /// Computation option: whether to correct the superposition
    pub correction: Correction,
    /// Computation option: minimum inter-well distance allowed during exploration
    pub min_step_hint: NormalNonNegative<Length>,
    /// Computation option: how many times to bisect inter-well distance search interval
    pub max_bisection_depth: BisectionDepth,
}

/// Output of [`explore`] function: a wrapper around []
#[cfg_attr(feature = "serde", derive(serde::Serialize))]
#[derive(Debug, Default, Clone, Into, AsRef)]
pub struct ExploredSteps {
    data: Vec<LimitRates>,
}

impl From<Vec<LimitRates>> for ExploredSteps {
    fn from(mut data: Vec<LimitRates>) -> Self {
        data.sort_by_key(|limit_rates| OrderedFloat::from(limit_rates.placement_step.value));
        Self { data }
    }
}

impl ExploredSteps {
    pub fn max_total_rate(&self) -> Option<(Length, NonZeroUsize, MassRate)> {
        self.data
            .iter()
            .filter_map(|limit_rates| {
                limit_rates.max_total_rate().map(|(num_wells, total_rate)| {
                    (limit_rates.placement_step, num_wells, total_rate)
                })
            })
            .max_by_key(|&(_, _, total_rate)| OrderedFloat::<f64>::from(total_rate.value))
    }
}

impl Co2blockArgs {
    pub fn explore(&self) -> ExploredSteps {
        explore(
            &self.reservoir,
            &self.injection,
            self.correction,
            self.min_step_hint,
            self.max_bisection_depth,
        )
    }
}

#[cfg(feature = "rayon")]
use rayon::prelude::*;
#[derive(Debug, Clone, Copy, Into)]
pub struct BisectionDepth(#[into] u8);

impl BisectionDepth {
    pub const MAX: u8 = 11;

    pub const fn new_impl(value: u8) -> Option<Self> {
        match value <= BisectionDepth::MAX {
            true => Some(Self(value)),
            false => None,
        }
    }

    const fn default_impl() -> Self {
        const { Self::new_impl(3).expect("valid") }
    }
}

impl Default for BisectionDepth {
    fn default() -> Self {
        Self::default_impl()
    }
}

impl FromStr for BisectionDepth {
    type Err = String;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        match u8::from_str(s) {
            Ok(num) => num.try_into(),
            Err(err) => Err(err.to_string()),
        }
    }
}

impl Display for BisectionDepth {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        write!(f, "{}", self.0)
    }
}

#[cfg(feature = "arbitrary")]
impl<'arb> Arbitrary<'arb> for BisectionDepth {
    fn arbitrary(u: &mut arbitrary::Unstructured<'arb>) -> arbitrary::Result<Self> {
        match u8::arbitrary(u)?.try_into() {
            Ok(x) => Ok(x),
            Err(_) => Err(arbitrary::Error::IncorrectFormat),
        }
    }
}

impl TryFrom<u8> for BisectionDepth {
    type Error = String;

    fn try_from(value: u8) -> Result<Self, Self::Error> {
        match Self::new_impl(value) {
            Some(out) => Ok(out),
            None => Err(format!("out of range 0..={}", Self::MAX)),
        }
    }
}

pub fn explore(
    reservoir: &ReservoirParams,
    injection: &InjectionParams,
    correction: Correction,
    min_step_hint: NormalNonNegative<Length>,
    max_bisection_depth: BisectionDepth, // TODO: limit even harder
) -> ExploredSteps {
    let reservoir_radius = reservoir_radius(reservoir.domain.area);
    let max_step = reservoir_radius;

    let mut result = if let Ok(max_step) = max_step.try_into() {
        let limits_max_step = co2block_with_step(max_step, reservoir, injection, correction);
        vec![limits_max_step]
    } else {
        vec![]
    };

    if u8::from(max_bisection_depth) == 0 {
        return result.into();
    }

    let all_points = {
        let mut all_points = Vec::new();
        let mut queue = VecDeque::new();
        queue.push_back((1_u8, 0.5_f64));
        while let Some((depth, mult)) = queue.pop_front() {
            all_points.push(mult);
            let Some(next_elements) = gen_next_steps(depth, mult, max_bisection_depth) else {
                continue;
            };
            queue.extend(next_elements.iter());
        }
        all_points
    };

    let step_range_len: NormalNonNegative<Length> =
        match NormalNonNegative::<Length>::try_from(max_step.sub(min_step_hint.into_inner())) {
            Ok(x) if x.into_inner().is_zero() => return result.into(),
            Ok(x) => x,
            Err(_) => return result.into(),
        };

    let results_iter = maybe_par_iter!(all_points).filter_map(|step_scale| {
        let step = step_range_len
            .into_inner()
            .mul_add(Ratio::new::<ratio>(step_scale), min_step_hint.into_inner());
        let Ok(step) = step.try_into() else {
            return None;
        };
        let limits = co2block_with_step(step, reservoir, injection, correction);
        Some(limits)
    });

    result.extend(results_iter.collect::<Vec<_>>());

    fn gen_next_steps(
        depth_cur: u8,
        step_scale: f64,
        max_depth: BisectionDepth,
    ) -> Option<[(u8, f64); 2]> {
        if depth_cur >= max_depth.into() {
            return None;
        }

        let next_depth = depth_cur + 1;
        let increment = 0.5_f64.powi(next_depth.into());
        Some([
            (next_depth, step_scale + increment),
            (next_depth, step_scale - increment),
        ])
    }

    result.into()
}

#[cfg(feature = "serde")]
use uom::fmt::DisplayStyle;
#[cfg(feature = "serde")]
use uom::si::length::kilometer;

#[cfg(feature = "serde")]
pub fn display_km(len: Length) -> String {
    let fmt_args = Length::format_args(kilometer, DisplayStyle::Abbreviation);
    format!("{}", fmt_args.with(len))
}

#[cfg(feature = "serde")]
serde_with::serde_conv!(
    Km,
    Length,
    |value: &Length| { display_km(value.clone()) },
    |value: String| -> Result<Length, _> { Length::from_str(&value) }
);

#[cfg(feature = "serde")]
pub fn display_mt_per_year(rate: MassRate) -> String {
    let fmt_args = MassRate::format_args(megaton_per_year, DisplayStyle::Abbreviation);
    format!("{}", fmt_args.with(rate))
}

#[cfg(feature = "serde")]
serde_with::serde_conv!(
    MtPerYear,
    MassRate,
    |value: &MassRate| { display_mt_per_year(value.clone()) },
    |value: String| -> Result<MassRate, _> { MassRate::from_str(&value) }
);

#[cfg_attr(feature = "serde", derive(serde::Serialize))]
#[derive(Debug, Clone)]
pub struct LimitRates {
    #[cfg_attr(feature = "serde", serde(with = "Km"))]
    placement_step: Length,
    #[cfg_attr(
        feature = "serde",
        serde(with = "serde_with::As::<Vec<Option<MtPerYear>>>")
    )]
    rates: Vec<Option<MassRate>>,
}

impl From<LimitRates> for (Length, Vec<Option<MassRate>>) {
    fn from(val: LimitRates) -> Self {
        (val.placement_step, val.rates)
    }
}

impl LimitRates {
    fn new(placement_step: Length, rates: Vec<Option<MassRate>>) -> Self {
        Self {
            placement_step,
            rates,
        }
    }

    /// Returns a pair `(placement_step,rates_slice)`. `rates_slice[idx]` is the calculated limit rate for `idx+1` wells
    pub fn get(&self) -> (Length, &[Option<MassRate>]) {
        (self.placement_step, self.rates.as_slice())
    }

    pub fn max_total_rate(&self) -> Option<(NonZeroUsize, MassRate)> {
        self.rates
            .iter()
            .enumerate()
            .filter_map(|(idx, maybe_rate)| maybe_rate.map(|rate| (idx, rate)))
            .map(|(idx, well_rate)| -> (NonZeroUsize, MassRate) {
                #[expect(
                    clippy::expect_used,
                    reason = "no methods to construct one and add idx"
                )]
                let num_wells = NonZeroUsize::new(idx + 1).expect("adding one makes it valid");
                #[expect(
                    clippy::expect_used,
                    reason = "if `num_wells` is THAT bit, we better panic"
                )]
                let total_rate =
                    well_rate.mul(num_wells.get().to_f64().expect("representable in f64"));
                (num_wells, total_rate)
            })
            .max_by_key(|&(_, total_rate)| -> OrderedFloat<f64> {
                OrderedFloat::<f64>::from(total_rate.value)
            })
    }
}

struct DomainRock<'domainrock> {
    domain: &'domainrock DomainParams,
    rock: &'domainrock RockParams,
}

impl DomainRock<'_> {
    fn migration_rate_to_reach(&self, distance: Length, in_time: Time) -> VolumeRate {
        migration_threshold_rate(distance, self.rock.porosity, self.domain.thickness, in_time)
    }
}

// #[cached(
//     key = "(u64,u64,u64)",
//     convert = r#"{ calc_args_to_key(inter_well_dist, num_x, num_y) }"#
// )]
// TODO: parallelize
// TODO: split by the number of wells
pub fn co2block_with_step(
    step: NormalNonNegative<Length>,
    reservoir: &ReservoirParams,
    injection: &InjectionParams,
    correction: Correction, // TODO: bring it back
                            // TODO: implement max_num_steps and keep only the last result
) -> LimitRates {
    let step = step.into_inner(); // unwrap `Length`

    let gas_migration_threshold_rate = DomainRock {
        domain: &reservoir.domain,
        rock: &reservoir.rock,
    }
    .migration_rate_to_reach(step, injection.duration);

    let reservoir_radius = reservoir.domain.radius();
    let max_well_distance: Length = reservoir_radius; // TODO: optionally take a parameter from outside

    #[expect(
        clippy::expect_used,
        reason = "if something's wrong here, we better panic"
    )]
    let max_num_steps: u64 = max_well_distance
        .div(step)
        .floor::<ratio>()
        .get::<ratio>()
        .to_u64()
        .expect("round f64 that fits into u64");

    // TODO: this should be different for every placement (in an iterative setup)
    // NOTE: basically, everyithing above is `guess_rate`-agnostic, and vice versa
    let guess_rate: VolumeRate = gas_migration_threshold_rate;

    let nord = reservoir.nordotten_calculator(guess_rate, injection.duration);

    let mut coefs = vec![];

    // central well
    coefs.push(nord.calc(injection.well_radius));

    // other wells
    // TODO: flatten the loop by creating a flattened iterator
    // TODO: replace with a cachable placement iterator over unit step length
    // NOTE: to vectorise the loop, it might make sense to do some
    // wasted compute all the way up to distance (n_max,n_max)
    #[expect(clippy::min_ident_chars, reason = "there are directly from my notes")]
    for k in 1_u64..=max_num_steps {
        let m_max = k.div_ceil(2); // [0..ceil(k/2)]
        let n_min = (k - m_max).max(1);
        for n in n_min..=k {
            let m = k - n;
            let mult_squared = n * n + m * k;
            #[expect(
                clippy::expect_used,
                reason = "if the mult is THAT big, we better panic"
            )]
            let mult = (mult_squared.to_f64().expect("representable in f64")).sqrt();
            let distance: Length = step * mult;
            if distance >= max_well_distance {
                continue;
            }
            let coef = nord.calc(distance);
            let extra_symmetry_mult: u64 = if m == n || n == k { 1 } else { 2 };
            let max_additional_count = 6 * extra_symmetry_mult;
            coefs.reserve(
                #[expect(clippy::expect_used, reason = "u64 is usually the same as usize")]
                max_additional_count
                    .to_usize()
                    .expect("u64 that fits into usize"),
            );
            for _ in 0..max_additional_count {
                coefs.push(coef);
            }
        }
    }

    let limit_rates_iter = coefs
        .into_iter()
        .scan(Ratio::zero(), |acc, x| {
            *acc += x;
            Some(*acc)
        }) // cumulative sum
        .enumerate()
        .map(|(idx, coef)| {
            #[expect(clippy::expect_used, reason = "u64 is usually the same as usize")]
            let num_wells = (idx + 1).to_u64().expect("usize that fits into u64");
            reservoir.limit_rate(
                correction,
                injection.duration,
                guess_rate,
                step,
                num_wells,
                coef,
            )
        });
    LimitRates::new(step, limit_rates_iter.collect())
}

fn calc_theta(friction: Angle) -> Ratio {
    let fsin: Ratio = friction.sin();
    let one = Ratio::new::<ratio>(1.);
    (one - fsin) / (one + fsin)
}

fn calc_limit_pressure_shear(
    max_principal_stress: Pressure,
    top_pressure: Pressure,
    friction_angle: Angle,
    stress_ratio: Ratio,
    cohesion: Pressure,
) -> Pressure {
    let max_eff_princ_stress = max_principal_stress - top_pressure; //effective maximum principal stress [MPa]

    let theta = calc_theta(friction_angle);
    let one = Ratio::new::<ratio>(1.);
    let (fsin, fcos) = friction_angle.sin_cos();

    (stress_ratio - theta) / (one - theta) * max_eff_princ_stress + cohesion * fcos / fsin
}

pub(crate) fn calc_limit_pressure(
    max_principal_stress: Pressure,
    top_pressure: Pressure,
    friction_angle: Angle,
    stress_ratio: Ratio,
    cohesion: Pressure,
    tensile_strength: Pressure,
) -> Pressure {
    let shear_pres = calc_limit_pressure_shear(
        max_principal_stress,
        top_pressure,
        friction_angle,
        stress_ratio,
        cohesion,
    );

    let max_eff_princ_stress = max_principal_stress - top_pressure; //effective maximum principal stress [MPa]

    let s3 = stress_ratio * max_eff_princ_stress;

    let limit_pres_tensile = s3 + tensile_strength;

    shear_pres.min(limit_pres_tensile)
}

fn gamma(v_c: DynamicViscosity, v_w: DynamicViscosity) -> Ratio {
    v_c / v_w
}

fn delta(v_c: DynamicViscosity, v_w: DynamicViscosity) -> Ratio {
    Ratio::new::<ratio>(1.) - gamma(v_c, v_w)
}

pub(crate) fn calc_influence_radius(
    perm: Area,
    time: Time,
    visc_w: DynamicViscosity,
    compr_total: CompressibilityCoefficient,
) -> Length {
    (perm * time / (visc_w * compr_total) * 2.246).sqrt()
}

pub(crate) fn calc_correction(
    visc_w: DynamicViscosity,
    visc_g: DynamicViscosity,
    num_wells: u64,
    radius_influence: Length,
    avg_plume_ext: Length,
    grid_step: Length,
) -> Ratio {
    #[expect(
        clippy::expect_used,
        reason = "if `num_wells` is that big, we better panic"
    )]
    radius_influence
        .mul(avg_plume_ext)
        .div(grid_step.powi(uom::typenum::P2::new()))
        .ln()
        .mul(delta(visc_g, visc_w))
        .mul(num_wells.to_f64().expect("should be representable in f64"))
        .div(4.)
}

/*
let ans: Quantity<
    dyn Dimension<
        L = NInt<UInt<UInt<UInt<UTerm, B1>, B0>, B0>>,
        M = PInt<UInt<UTerm, B1>>,
        T = NInt<UInt<UTerm, B1>>,
        I = Z0,
        Th = Z0,
        N = Z0,
        J = Z0,
        Kind = dyn Kind + 'static
    >,
    dyn Units<
        f64,
        length = meter,
        mass = kilogram,
        time = second,
        electric_current = ampere,
        thermodynamic_temperature = kelvin,
        amount_of_substance = mole,
        luminous_intensity = candela
    >,
    f64
>
*/

pub(crate) fn reservoir_radius(area: Area) -> Length {
    (area / PI).sqrt()
}

#[derive(Debug, Clone)]
pub struct NordbottenCoeff {
    radius_plume: Length,
    radius_influence: Length,
    radius_reservoir: Length,
    gas_to_water_visc: Ratio,
    big_influence_term: Ratio,
}

impl NordbottenCoeff {
    pub(crate) fn new(
        radius_plume: Length,
        radius_influence: Length,
        radius_reservoir: Length,
        gas_to_water_visc: Ratio,
    ) -> Self {
        let big_influence_term: Ratio = if radius_influence > radius_reservoir {
            let coef = radius_influence / radius_reservoir;
            (coef * coef).mul(8. / 9.) - Ratio::new::<ratio>(3. / 4.)
        } else {
            Zero::zero()
        };
        Self {
            radius_plume,
            radius_influence,
            radius_reservoir,
            gas_to_water_visc,
            big_influence_term,
        }
    }

    fn calc(&self, distance: Length) -> Ratio {
        let inv_dist_normalized = self.radius_plume / distance.min(self.radius_plume);

        // NOTE: zero at distance >= radius_plume
        let plume_term = inv_dist_normalized.ln().mul(self.gas_to_water_visc);

        // NOTE: zero at distance >= limit_dist
        let influence_term =
            self.fd_nor(distance.max(self.radius_plume).min(self.radius_influence));

        // NOTE: overall, distant wells don't contribute to pressure buildup in this model
        // but they participate in the injection => smaller plumes
        plume_term + influence_term
    }

    fn fd_nor(&self, distance: Length) -> Ratio {
        if distance >= self.radius_reservoir {
            return Ratio::new::<ratio>(0.);
        }
        let limit_dist = self.radius_influence.min(self.radius_reservoir);

        let inv_dist_norm = limit_dist / distance;

        let dist_term = inv_dist_norm.ln();

        dist_term
            + self.big_influence_term * f64::from(self.radius_influence > self.radius_reservoir)
    }
}

#[expect(
    clippy::too_many_arguments,
    reason = "this function's body will move to a method"
)]
pub(crate) fn calc_limit_rate(
    limit_pressure: Pressure,
    over_pressure: Pressure,
    guess_rate: VolumeRate,
    visc_w: DynamicViscosity,
    visc_g: DynamicViscosity,
    permeability: Area,
    res_thickness: Length,
    num_wells: u64,
    dens_g: MassDensity,
) -> Option<MassRate> {
    let num_wells = num_wells.to_f64()?;
    let b_term =
        (visc_w - visc_g) / (permeability * res_thickness) * (num_wells / 4. + 1.) / (TAU * 2.);
    let exp_arg = -over_pressure / (guess_rate * b_term);
    let exp_mult = -limit_pressure / (guess_rate * b_term);
    let w: Ratio = exp_mult * exp_arg.exp();
    let lambert_sol = lambert_w::lambert_wm1(w.value);
    let limit_rate: VolumeRate = match lambert_sol {
        x if x.is_normal() => -limit_pressure / b_term / lambert_sol,
        x if x.is_infinite() && x.is_sign_negative() => VolumeRate {
            value: 0.0,
            ..Default::default()
        },
        x if x.is_nan() => return None,
        _ => return None,
    };
    Some(limit_rate * dens_g)
}

pub(crate) fn calc_plume_ext(
    well_inj_rate: VolumeRate,
    inj_time: Time,
    poro: Ratio,
    res_thickness: Length,
) -> Length {
    well_inj_rate
        .mul(inj_time)
        .div(poro * res_thickness * PI)
        .sqrt()
}

fn calc_omega(visc_w: DynamicViscosity, visc_g: DynamicViscosity) -> Ratio {
    (visc_g + visc_w) / (visc_g - visc_w) * (visc_g / visc_w).sqrt().ln() - Ratio::new::<ratio>(1.)
}

pub(crate) fn calc_equiv_plume_ext(
    plume_ext: Length,
    visc_w: DynamicViscosity,
    visc_g: DynamicViscosity,
) -> Length {
    calc_omega(visc_w, visc_g).exp() * plume_ext
}
