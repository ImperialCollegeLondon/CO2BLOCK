use crate::{
    calc::{
        calc_correction, calc_equiv_plume_ext, calc_influence_radius, calc_limit_pressure,
        calc_limit_rate, calc_plume_ext, reservoir_radius, NordbottenCoeff,
    },
    eos::{brine_viscosity, gas_density, gas_viscosity},
    units::Permeability,
};
// FIXME: split into smaller files
// TODO: reduce the public api surface to preserve invariants
#[cfg(feature = "serde")]
use crate::units::permeability::milli_darcy;
#[cfg(feature = "arbitrary")]
use arbitrary::{Arbitrary, Unstructured};
#[cfg(feature = "validator")]
use core::ops::Not as _;
use core::{num::NonZeroU64, ops::Deref, str::FromStr};
use derive_more::FromStr;
use num_traits::Zero;
#[cfg(feature = "serde")]
use serde::{Deserialize, Deserializer, Serialize, Serializer};
#[cfg(feature = "serde")]
use uom::fmt::DisplayStyle;
use uom::si::{
    angle::degree,
    compressibility_coefficient::per_megapascal,
    f64::*,
    length::kilometer,
    pressure::megapascal,
    ratio::{part_per_million, ratio},
    temperature_gradient::kelvin_per_kilometer,
    thermodynamic_temperature::degree_celsius,
    Quantity,
};
#[cfg(feature = "validator")]
use validator::ValidationErrors;
use validator::ValidationErrorsKind;

// TODO: add rule-of-thumb derives
/// Reservoir-specific properties
#[derive(Debug, Clone)]
#[cfg_attr(feature = "arbitrary", derive(Arbitrary))]
pub struct ReservoirParams {
    /// [`DomainParams`] validated on construction
    pub domain: ValidDomainParams,
    /// Rock properties
    pub rock: RockParams,
    /// Water/brine properties
    pub water: WaterParams,
    /// CO2 properties
    pub gas: ValidGasParams,
}

impl ReservoirParams {
    /// Equivalent plume radius of injected CO2 for given volume rate and injection time
    pub fn equiv_plume_radius(&self, rate: VolumeRate, time: Time) -> Length {
        let avg_plume_ext = calc_plume_ext(rate, time, self.rock.porosity, self.domain.thickness);
        calc_equiv_plume_ext(avg_plume_ext, self.water.visc, self.gas.visc)
    }

    pub fn nordotten_calculator(&self, rate: VolumeRate, time: Time) -> NordbottenCoeff {
        let pressure_influence_radius = RockWater {
            rock: &self.rock,
            water: &self.water,
        }
        .pressure_influence_after(time);

        let reservoir_radius = self.domain.radius();

        let plume_influence_radius: Length = self.equiv_plume_radius(rate, time);

        NordbottenCoeff::new(
            plume_influence_radius,
            pressure_influence_radius,
            reservoir_radius,
            self.gas.visc / self.water.visc,
        )
    }

    pub fn characteristic_pressure(&self, rate: VolumeRate) -> Pressure {
        // TODO: precompute fixed parts in such methods
        rate * self.water.visc
            / (self.domain.thickness * self.rock.permeability * core::f64::consts::TAU)
    }

    pub fn superposition_correction(
        &self,
        duration: Time,
        well_rate: VolumeRate,
        inter_well_distance: Length,
        num_wells: u64,
    ) -> Ratio {
        calc_correction(
            self.water.visc,
            self.gas.visc,
            num_wells,
            RockWater {
                rock: &self.rock,
                water: &self.water,
            }
            .pressure_influence_after(duration),
            calc_plume_ext(
                well_rate,
                duration,
                self.rock.porosity,
                self.domain.thickness,
            ),
            inter_well_distance,
        )
    }

    pub fn limit_rate(
        &self,
        correction: Correction,
        duration: Time,
        guess_rate: VolumeRate,
        inter_well_distance: Length,
        num_wells: u64,
        over_pressure_coef: Ratio,
    ) -> Option<MassRate> {
        let correction_term = match correction {
            Correction::Off => Zero::zero(),
            Correction::On => {
                self.superposition_correction(duration, guess_rate, inter_well_distance, num_wells)
            }
        };
        calc_limit_rate(
            self.rock.calc_limit_pressure(), // TODO: optimize for repeated computations (pre-compute)
            (over_pressure_coef - correction_term) * self.characteristic_pressure(guess_rate),
            guess_rate,
            self.water.visc,
            self.gas.visc,
            self.rock.permeability,
            self.domain.thickness,
            num_wells,
            self.gas.density,
        )
    }
}

struct RockWater<'rockwater> {
    rock: &'rockwater RockParams,
    water: &'rockwater WaterParams,
}

impl RockWater<'_> {
    pub(crate) fn total_compressibility(&self) -> CompressibilityCoefficient {
        self.rock.compress_rock + self.rock.porosity * self.water.compress
    }

    pub(crate) fn pressure_influence_after(&self, time: Time) -> Length {
        calc_influence_radius(
            self.rock.permeability,
            time,
            self.water.visc,
            self.total_compressibility(),
        )
    }
}

#[cfg_attr(feature = "arbitrary", derive(Arbitrary))]
#[derive(Debug, Clone)]
pub struct WaterParams {
    #[cfg_attr(feature = "arbitrary",arbitrary(with = arbitrary_uom))]
    pub compress: CompressibilityCoefficient,

    #[cfg_attr(feature = "arbitrary",arbitrary(with = arbitrary_uom))]
    pub visc: DynamicViscosity,
}

#[derive(Debug, Clone, derive_more::Into)]
pub struct ValidGasParams(#[into] GasParams);

impl Deref for ValidGasParams {
    type Target = GasParams;

    fn deref(&self) -> &Self::Target {
        &self.0
    }
}

impl TryFrom<GasParams> for ValidGasParams {
    type Error = ValidationErrors;

    fn try_from(value: GasParams) -> Result<Self, Self::Error> {
        value.validate()?;
        Ok(Self(value))
    }
}

#[cfg_attr(feature = "arbitrary", derive(Arbitrary))]
#[cfg_attr(feature = "validator", derive(Validate))]
#[derive(Debug, Clone)]
pub struct GasParams {
    #[cfg_attr(
        feature = "validator",
        validate(custom(function = "normal_positive_quantity"))
    )]
    #[cfg_attr(feature = "arbitrary",arbitrary(with = arbitrary_uom))]
    pub density: MassDensity,
    #[cfg_attr(
        feature = "validator",
        validate(custom(function = "normal_positive_quantity"))
    )]
    #[cfg_attr(feature = "arbitrary",arbitrary(with = arbitrary_uom))]
    pub visc: DynamicViscosity,
}

#[cfg(feature = "validator")]
pub fn normal_positive_quantity<D, U>(value: &Quantity<D, U, f64>) -> Result<(), ValidationError>
where
    D: uom::si::Dimension + ?Sized,
    U: uom::si::Units<f64> + ?Sized,
{
    if value.is_normal().not() {
        return Err(ValidationError::new("non-normal float"));
    }

    if value.is_sign_negative() {
        return Err(ValidationError::new("negative mass density"));
    }

    Ok(())
}

#[cfg_attr(feature = "arbitrary", derive(Arbitrary))]
#[derive(Debug, Clone)]
pub struct RockParams {
    #[cfg_attr(feature="arbitrary",arbitrary(with = arbitrary_uom) )]
    pub porosity: Ratio,

    #[cfg_attr(feature="arbitrary",arbitrary(with = arbitrary_uom) )]
    pub permeability: Area,
    #[cfg_attr(feature="arbitrary",arbitrary(with = arbitrary_uom) )]
    pub compress_rock: CompressibilityCoefficient,

    #[cfg_attr(feature="arbitrary",arbitrary(with = arbitrary_uom) )]
    pub cohesion: Pressure,

    #[cfg_attr(feature="arbitrary",arbitrary(with = arbitrary_uom) )]
    pub stress_ratio: Ratio,

    #[cfg_attr(feature="arbitrary",arbitrary(with = arbitrary_uom) )]
    pub friction_angle: Angle,

    #[cfg_attr(feature="arbitrary",arbitrary(with = arbitrary_uom) )]
    pub tensile_strength: Pressure,

    #[cfg_attr(feature="arbitrary",arbitrary(with = arbitrary_uom) )]
    pub max_principal_stress: Pressure,

    #[cfg_attr(feature="arbitrary",arbitrary(with = arbitrary_uom) )]
    pub top_pressure: Pressure,
}

impl RockParams {
    pub fn calc_limit_pressure(&self) -> Pressure {
        calc_limit_pressure(
            self.max_principal_stress,
            self.top_pressure,
            self.friction_angle,
            self.stress_ratio,
            self.cohesion,
            self.tensile_strength,
        )
    }
}

#[cfg(feature = "validator")]
use validator::{Validate, ValidationError};

#[cfg_attr(feature = "arbitrary", derive(Arbitrary))]
#[cfg_attr(feature = "validator", derive(Validate))]
#[derive(Debug, Clone)]
pub struct DomainParams {
    #[cfg_attr(
        feature = "validator",
        validate(custom(function = "normal_positive_len"))
    )]
    #[cfg_attr(feature = "arbitrary", arbitrary(with = arbitrary_uom))]
    pub thickness: Length,
    #[cfg_attr(feature = "validator", validate(custom(function = "validate_area")))]
    #[cfg_attr(feature = "arbitrary", arbitrary(with = arbitrary_uom))]
    pub area: Area,
}

impl DomainParams {
    pub fn radius(&self) -> Length {
        reservoir_radius(self.area)
    }
}

// FIXME: make inner type valid by construction, less code
#[derive(Debug, Clone, derive_more::Into)]
pub struct ValidDomainParams(#[into] DomainParams);

impl TryFrom<DomainParams> for ValidDomainParams {
    type Error = ValidationErrors;

    fn try_from(value: DomainParams) -> Result<Self, Self::Error> {
        value.validate()?;
        Ok(Self(value))
    }
}

impl Deref for ValidDomainParams {
    type Target = DomainParams;

    fn deref(&self) -> &Self::Target {
        &self.0
    }
}

#[cfg(feature = "validator")]
fn validate_normal_positive(value: f64) -> Result<(), ValidationError> {
    if value.is_normal().not() {
        return Err(ValidationError::new("non-normal float"));
    }
    if value.is_sign_negative() {
        return Err(ValidationError::new("negative value"));
    }
    Ok(())
}

fn is_normal_positive(value: f64) -> Result<(), &'static str> {
    if value.is_normal().not() {
        return Err("non-normal float");
    }
    if value.is_sign_negative() {
        return Err("negative value");
    }
    Ok(())
}

#[cfg(feature = "validator")]
fn normal_positive_len(length: &Length) -> Result<(), ValidationError> {
    validate_normal_positive(length.value)
}

#[cfg(feature = "validator")]
fn validate_area(area: &Area) -> Result<(), ValidationError> {
    validate_normal_positive(area.value)
}

#[cfg(feature = "arbitrary")]
impl<'a> Arbitrary<'a> for ValidDomainParams {
    fn arbitrary(u: &mut Unstructured<'a>) -> arbitrary::Result<Self> {
        DomainParams::arbitrary(u)?
            .try_into()
            .map_err(|_| arbitrary::Error::IncorrectFormat)
    }
}

#[cfg(feature = "arbitrary")]
impl<'a> Arbitrary<'a> for ValidGasParams {
    fn arbitrary(u: &mut Unstructured<'a>) -> arbitrary::Result<Self> {
        GasParams::arbitrary(u)?
            .try_into()
            .map_err(|_| arbitrary::Error::IncorrectFormat)
    }
}

#[cfg(feature = "arbitrary")]
pub fn arbitrary_uom<D, U>(u: &mut Unstructured<'_>) -> arbitrary::Result<Quantity<D, U, f64>>
where
    D: uom::si::Dimension + ?Sized,
    U: uom::si::Units<f64> + ?Sized,
{
    let value = f64::arbitrary(u)?;
    let q = Quantity::<D, U, f64> {
        value,
        ..Default::default()
    };
    Ok(q)
}

#[cfg(feature = "arbitrary")]
pub fn arbitrary_uom_opt<D, U>(
    u: &mut Unstructured<'_>,
) -> arbitrary::Result<Option<Quantity<D, U, f64>>>
where
    D: uom::si::Dimension + ?Sized,
    U: uom::si::Units<f64> + ?Sized,
{
    Ok(if u.arbitrary()? {
        Some(arbitrary_uom(u)?)
    } else {
        None
    })
}

#[cfg_attr(feature = "clap", derive(clap::ValueEnum))]
#[cfg_attr(feature = "arbitrary", derive(Arbitrary))]
#[derive(Debug, Clone, Copy, FromStr, Default)]
pub enum Correction {
    #[default]
    Off,
    On,
}

#[cfg_attr(feature = "arbitrary", derive(Arbitrary))]
#[cfg_attr(feature = "builder", derive(bon::Builder))]
#[cfg_attr(feature = "builder", builder(derive(Clone, Debug)))]
#[derive(Debug, Clone)]
pub struct InjectionParams {
    #[cfg_attr(feature = "arbitrary", arbitrary(with = arbitrary_uom))]
    pub well_radius: Length,

    #[cfg_attr(feature = "arbitrary", arbitrary(with = arbitrary_uom))]
    pub duration: Time,

    #[cfg_attr(feature = "arbitrary", arbitrary(with = arbitrary_uom))]
    pub max_well_rate: MassRate,
}

#[derive(Debug, Clone)]
pub struct WellPlaceParams {
    pub num_distance_samples: u64,
    pub inter_well_dist_min: Length,
    pub inter_well_dist_max: Option<Length>,
    pub num_wells_max: Option<NonZeroU64>,
}

pub mod default_props {
    use crate::units::PressureGradient;

    use super::*;
    pub fn litho_grad() -> PressureGradient {
        Pressure::new::<megapascal>(23.) / Length::new::<kilometer>(1.)
    }

    pub fn hydro_grad() -> PressureGradient {
        Pressure::new::<megapascal>(10.) / Length::new::<kilometer>(1.)
    }

    pub fn temperature_grad() -> TemperatureGradient {
        TemperatureGradient::new::<kelvin_per_kilometer>(33.)
    }

    pub fn stress_ratio() -> Ratio {
        Ratio::new::<ratio>(0.7)
    }

    pub fn rock_friction_angle() -> Angle {
        Angle::new::<degree>(30.)
    }

    pub fn rock_cohesion() -> Pressure {
        Zero::zero()
    }

    pub fn rock_compressibility() -> CompressibilityCoefficient {
        CompressibilityCoefficient::new::<per_megapascal>(5e-4)
    }

    pub fn water_compressibility() -> CompressibilityCoefficient {
        CompressibilityCoefficient::new::<per_megapascal>(3e-4)
    }

    pub fn salinity() -> Ratio {
        Ratio::new::<part_per_million>(18e4)
    }
}

#[cfg_attr(feature = "arbitrary", derive(Arbitrary))]
#[cfg_attr(feature = "serde", derive(Deserialize, Serialize))]
#[derive(Default, Debug)]
pub struct InputReservoirParams {
    #[cfg_attr(
        feature = "serde",
        serde(with = "Meters", rename = "Depth --- shallowest") // TODO: consider "alias" instead of "rename"
    )]
    #[cfg_attr(feature = "arbitrary", arbitrary(with = arbitrary_uom))]
    pub shallowest_depth: Length,

    #[cfg_attr(feature = "serde", serde(with = "Meters", rename = "Depth --- mean"))]
    #[cfg_attr(feature = "arbitrary", arbitrary(with = arbitrary_uom))]
    pub mean_depth: Length,

    #[cfg_attr(
        feature = "serde",
        serde(with = "Meters", rename = "Reservoir thickness")
    )]
    #[cfg_attr(feature = "arbitrary", arbitrary(with = arbitrary_uom))]
    pub thickness: Length,

    #[cfg_attr(
        feature = "serde",
        serde(with = "SqrKiloMeters", rename = "Reservoir area")
    )]
    #[cfg_attr(feature = "arbitrary", arbitrary(with = arbitrary_uom))]
    pub area: Area,

    #[cfg_attr(feature = "serde", serde(with = "MilliDarcy", rename = "Permeability"))]
    pub permeability: Permeability,

    #[cfg_attr(feature = "serde", serde(with = "Poro", rename = "Porosity"))]
    #[cfg_attr(feature = "arbitrary", arbitrary(with = arbitrary_uom))]
    pub porosity: Ratio,

    #[cfg_attr(
        feature = "serde",
        serde(with = "option_per_mpa", default, rename = "Rock compressibility")
    )]
    #[cfg_attr(feature = "arbitrary", arbitrary(with = arbitrary_uom_opt))]
    pub rock_compress: Option<CompressibilityCoefficient>,

    #[cfg_attr(
        feature = "serde",
        serde(with = "option_per_mpa", default, rename = "Water compressibility")
    )]
    #[cfg_attr(feature = "arbitrary", arbitrary(with = arbitrary_uom_opt))]
    pub water_compress: Option<CompressibilityCoefficient>,

    #[cfg_attr(
        feature = "serde",
        serde(with = "option_bar", default, rename = "Pressure --- shallowest")
    )]
    #[cfg_attr(feature = "arbitrary", arbitrary(with = arbitrary_uom_opt))]
    pub pressure_top: Option<Pressure>,

    #[cfg_attr(
        feature = "serde",
        serde(with = "option_bar", default, rename = "Pressure --- mean")
    )]
    #[cfg_attr(feature = "arbitrary", arbitrary(with = arbitrary_uom_opt))]
    pub pressure_center: Option<Pressure>,

    #[cfg_attr(
        feature = "serde",
        serde(with = "option_density", default, rename = "CO2 density")
    )]
    #[cfg_attr(feature = "arbitrary", arbitrary(with = arbitrary_uom_opt))]
    pub co2_density: Option<MassDensity>,

    #[cfg_attr(
        feature = "serde",
        serde(with = "option_pas", default, rename = "CO2 viscosity")
    )]
    #[cfg_attr(feature = "arbitrary", arbitrary(with = arbitrary_uom_opt))]
    pub co2_viscosity: Option<DynamicViscosity>,

    #[cfg_attr(
        feature = "serde",
        serde(with = "option_pas", default, rename = "Water viscosity")
    )]
    #[cfg_attr(feature = "arbitrary", arbitrary(with = arbitrary_uom_opt))]
    pub water_viscosity: Option<DynamicViscosity>,

    #[cfg_attr(
        feature = "serde",
        serde(with = "option_ppm", default, rename = "Water salinity")
    )]
    #[cfg_attr(feature = "arbitrary", arbitrary(with = arbitrary_uom_opt))]
    pub salinity: Option<Ratio>,

    #[cfg_attr(
        feature = "serde",
        serde(with = "option_celsius", default, rename = "Temperature --- mean")
    )]
    #[cfg_attr(feature = "arbitrary", arbitrary(with = arbitrary_uom_opt))]
    pub temperature_center: Option<ThermodynamicTemperature>,

    #[cfg_attr(
        feature = "serde",
        serde(
            with = "option_mpa",
            default,
            rename = "Lithostatic pressure (total maximum principal stress)"
        )
    )]
    #[cfg_attr(feature = "arbitrary", arbitrary(with = arbitrary_uom_opt))]
    pub total_max_princ_stress: Option<Pressure>,

    #[cfg_attr(
        feature = "serde",
        serde(with = "option_poro", default, rename = "Principal stress ratio")
    )]
    #[cfg_attr(feature = "arbitrary", arbitrary(with = arbitrary_uom_opt))]
    pub princ_stress_ratio: Option<Ratio>,

    #[cfg_attr(
        feature = "serde",
        serde(with = "option_degree", default, rename = "Rock friction angle")
    )]
    #[cfg_attr(feature = "arbitrary", arbitrary(with = arbitrary_uom_opt))]
    pub rock_friction_angle: Option<Angle>,

    #[cfg_attr(
        feature = "serde",
        serde(with = "option_mpa", default, rename = "Rock cohesion")
    )]
    #[cfg_attr(feature = "arbitrary", arbitrary(with = arbitrary_uom_opt))]
    pub rock_cohesion: Option<Pressure>,

    #[cfg_attr(
        feature = "serde",
        serde(with = "option_mpa", default, rename = "Rock tensile strength")
    )]
    #[cfg_attr(feature = "arbitrary", arbitrary(with = arbitrary_uom_opt))]
    pub rock_tensile_strength: Option<Pressure>,

    #[cfg_attr(feature = "serde", serde(default, rename = "Name"))]
    pub name: Option<String>,
}

#[cfg(feature = "serde")]
pub fn display_mpa(pres: Pressure) -> String {
    let fmt_args = Pressure::format_args(megapascal, DisplayStyle::Abbreviation);
    format!("{}", fmt_args.with(pres))
}

#[cfg(feature = "serde")]
serde_with::serde_conv!(
    MPa,
    Pressure,
    |value: &Pressure| { display_mpa(*value) },
    |value: String| -> Result<Pressure, _> { Pressure::from_str(&value) }
);

#[cfg(feature = "serde")]
pub fn display_deg(angle: Angle) -> String {
    let fmt_args = Angle::format_args(degree, DisplayStyle::Abbreviation);
    format!("{}", fmt_args.with(angle))
}

#[cfg(feature = "serde")]
serde_with::serde_conv!(
    Degree,
    Angle,
    |value: &Angle| { display_deg(*value) },
    |value: String| -> Result<Angle, _> { Angle::from_str(&value) }
);

#[cfg(feature = "serde")]
pub fn display_celsius(temp: ThermodynamicTemperature) -> String {
    let fmt_args =
        ThermodynamicTemperature::format_args(degree_celsius, DisplayStyle::Abbreviation);
    format!("{}", fmt_args.with(temp))
}

#[cfg(feature = "serde")]
serde_with::serde_conv!(
    Celsius,
    ThermodynamicTemperature,
    |value: &ThermodynamicTemperature| { display_celsius(*value) },
    |value: String| -> Result<ThermodynamicTemperature, _> {
        ThermodynamicTemperature::from_str(&value)
    }
);

#[cfg(feature = "serde")]
fn deserialize_option_with<'de, D, T, E>(
    deserializer: D,
    parse: fn(&str) -> Result<T, E>,
) -> Result<Option<T>, D::Error>
where
    D: Deserializer<'de>,
    E: core::fmt::Display,
{
    let value = Option::<String>::deserialize(deserializer)?;
    match value {
        None => Ok(None),
        Some(value) if value.trim().is_empty() => Ok(None),
        Some(value) => parse(value.trim())
            .map(Some)
            .map_err(serde::de::Error::custom),
    }
}

#[cfg(feature = "serde")]
fn serialize_option_with<S, T>(
    value: &Option<T>,
    serializer: S,
    format: fn(&T) -> String,
) -> Result<S::Ok, S::Error>
where
    S: Serializer,
{
    match value {
        Some(value) => serializer.serialize_some(&format(value)),
        None => serializer.serialize_none(),
    }
}

#[cfg(feature = "serde")]
pub(crate) mod option_per_mpa {
    use super::*;

    pub(crate) fn deserialize<'de, D>(
        deserializer: D,
    ) -> Result<Option<CompressibilityCoefficient>, D::Error>
    where
        D: Deserializer<'de>,
    {
        deserialize_option_with(deserializer, CompressibilityCoefficient::from_str)
    }

    pub(crate) fn serialize<S>(
        value: &Option<CompressibilityCoefficient>,
        serializer: S,
    ) -> Result<S::Ok, S::Error>
    where
        S: Serializer,
    {
        serialize_option_with(value, serializer, |value| display_per_mpa(*value))
    }
}

#[cfg(feature = "serde")]
pub mod option_bar {
    use super::*;

    pub(super) fn deserialize<'de, D>(deserializer: D) -> Result<Option<Pressure>, D::Error>
    where
        D: Deserializer<'de>,
    {
        deserialize_option_with(deserializer, Pressure::from_str)
    }

    pub(super) fn serialize<S>(value: &Option<Pressure>, serializer: S) -> Result<S::Ok, S::Error>
    where
        S: Serializer,
    {
        serialize_option_with(value, serializer, |value| display_bar(*value))
    }
}

#[cfg(feature = "serde")]
pub mod option_density {
    use super::*;

    pub(super) fn deserialize<'de, D>(deserializer: D) -> Result<Option<MassDensity>, D::Error>
    where
        D: Deserializer<'de>,
    {
        deserialize_option_with(deserializer, MassDensity::from_str)
    }

    pub(super) fn serialize<S>(
        value: &Option<MassDensity>,
        serializer: S,
    ) -> Result<S::Ok, S::Error>
    where
        S: Serializer,
    {
        serialize_option_with(value, serializer, |value| display_dens(*value))
    }
}

#[cfg(feature = "serde")]
pub mod option_pas {
    use super::*;

    pub(super) fn deserialize<'de, D>(deserializer: D) -> Result<Option<DynamicViscosity>, D::Error>
    where
        D: Deserializer<'de>,
    {
        deserialize_option_with(deserializer, DynamicViscosity::from_str)
    }

    pub(super) fn serialize<S>(
        value: &Option<DynamicViscosity>,
        serializer: S,
    ) -> Result<S::Ok, S::Error>
    where
        S: Serializer,
    {
        serialize_option_with(value, serializer, |value| display_pas(*value))
    }
}

#[cfg(feature = "serde")]
pub mod option_ppm {
    use super::*;

    pub(super) fn deserialize<'de, D>(deserializer: D) -> Result<Option<Ratio>, D::Error>
    where
        D: Deserializer<'de>,
    {
        deserialize_option_with(deserializer, Ratio::from_str)
    }

    pub(super) fn serialize<S>(value: &Option<Ratio>, serializer: S) -> Result<S::Ok, S::Error>
    where
        S: Serializer,
    {
        serialize_option_with(value, serializer, |value| display_ppm(*value))
    }
}

#[cfg(feature = "serde")]
pub mod option_celsius {
    use super::*;

    pub(super) fn deserialize<'de, D>(
        deserializer: D,
    ) -> Result<Option<ThermodynamicTemperature>, D::Error>
    where
        D: Deserializer<'de>,
    {
        deserialize_option_with(deserializer, ThermodynamicTemperature::from_str)
    }

    pub(super) fn serialize<S>(
        value: &Option<ThermodynamicTemperature>,
        serializer: S,
    ) -> Result<S::Ok, S::Error>
    where
        S: Serializer,
    {
        serialize_option_with(value, serializer, |value| display_celsius(*value))
    }
}

#[cfg(feature = "serde")]
pub mod option_mpa {
    use super::*;

    pub(super) fn deserialize<'de, D>(deserializer: D) -> Result<Option<Pressure>, D::Error>
    where
        D: Deserializer<'de>,
    {
        deserialize_option_with(deserializer, Pressure::from_str)
    }

    pub(super) fn serialize<S>(value: &Option<Pressure>, serializer: S) -> Result<S::Ok, S::Error>
    where
        S: Serializer,
    {
        serialize_option_with(value, serializer, |value| display_mpa(*value))
    }
}

#[cfg(feature = "serde")]
pub mod option_poro {
    use super::*;

    pub(super) fn deserialize<'de, D>(deserializer: D) -> Result<Option<Ratio>, D::Error>
    where
        D: Deserializer<'de>,
    {
        deserialize_option_with(deserializer, parse_poro)
    }

    pub(super) fn serialize<S>(value: &Option<Ratio>, serializer: S) -> Result<S::Ok, S::Error>
    where
        S: Serializer,
    {
        serialize_option_with(value, serializer, |value| display_poro(*value))
    }
}

#[cfg(feature = "serde")]
pub mod option_degree {
    use super::*;

    pub(super) fn deserialize<'de, D>(deserializer: D) -> Result<Option<Angle>, D::Error>
    where
        D: Deserializer<'de>,
    {
        deserialize_option_with(deserializer, Angle::from_str)
    }

    pub(super) fn serialize<S>(value: &Option<Angle>, serializer: S) -> Result<S::Ok, S::Error>
    where
        S: Serializer,
    {
        serialize_option_with(value, serializer, |value| display_deg(*value))
    }
}

impl TryFrom<InputReservoirParams> for ReservoirParams {
    type Error = ValidationErrors; // TODO: remove this dependency
    fn try_from(input: InputReservoirParams) -> Result<ReservoirParams, Self::Error> {
        let domain = DomainParams {
            thickness: input.thickness,
            area: input.area,
        }
        .try_into()?;
        let cohesion = input
            .rock_cohesion
            .unwrap_or(default_props::rock_cohesion());
        let rock = RockParams {
            porosity: input.porosity,
            permeability: input.permeability.into(),
            compress_rock: input
                .rock_compress
                .unwrap_or(default_props::rock_compressibility()),
            cohesion,
            stress_ratio: input
                .princ_stress_ratio
                .unwrap_or(default_props::stress_ratio()),
            friction_angle: input
                .rock_friction_angle
                .unwrap_or(default_props::rock_friction_angle()),
            tensile_strength: input.rock_tensile_strength.unwrap_or(cohesion / 2.),
            max_principal_stress: input
                .total_max_princ_stress
                .unwrap_or(default_props::litho_grad() * input.mean_depth),
            top_pressure: input
                .pressure_top
                .unwrap_or(default_props::hydro_grad() * input.mean_depth),
        };

        let temperature = input.temperature_center.unwrap_or(
            ThermodynamicTemperature::new::<degree_celsius>(15.)
                + default_props::temperature_grad() * input.mean_depth,
        );

        let salinity = input.salinity.unwrap_or(default_props::salinity());

        let water = WaterParams {
            compress: input
                .water_compress
                .unwrap_or(default_props::water_compressibility()),
            visc: input
                .water_viscosity
                .unwrap_or(brine_viscosity(temperature, salinity)),
        };

        let pressure = input
            .pressure_center
            .unwrap_or(default_props::hydro_grad() * input.mean_depth);

        let Some(gas_density) = gas_density(pressure, temperature) else {
            return Err(ValidationErrors(
                [(
                    "could not compute gas density".into(),
                    ValidationErrorsKind::Field(vec![]),
                )]
                .into(),
            ));
        };
        let gas = GasParams {
            density: gas_density,
            visc: gas_viscosity(temperature, gas_density),
        }
        .try_into()?;

        Ok(ReservoirParams {
            domain,
            rock,
            water,
            gas,
        })
    }
}

#[cfg(feature = "serde")]
pub fn display_ppm(ppm: Ratio) -> String {
    let fmt_args = Ratio::format_args(part_per_million, DisplayStyle::Abbreviation);
    format!("{}", fmt_args.with(ppm))
}

#[cfg(feature = "serde")]
serde_with::serde_conv!(
    PPM,
    Ratio,
    |value: &Ratio| { display_ppm(*value) },
    |value: String| -> Result<Ratio, _> { Ratio::from_str(&value) }
);

#[cfg(feature = "serde")]
serde_with::serde_conv!(
    Meters,
    Length,
    |value: &Length| { display_meters(*value) },
    |value: String| -> Result<Length, _> { Length::from_str(&value) }
);

#[cfg(feature = "serde")]
serde_with::serde_conv!(
    SqrKiloMeters,
    Area,
    |value: &Area| { display_sq_km(*value) },
    |value: String| -> Result<Area, _> { Area::from_str(&value) }
);

#[cfg(feature = "serde")]
serde_with::serde_conv!(
    MilliDarcy,
    Permeability,
    |perm: &Permeability| {
        let fmt_args = Area::format_args(milli_darcy, DisplayStyle::Abbreviation);
        format!("{}", fmt_args.with(Area::from(*perm)))
    },
    |value: String| -> Result<Permeability, _> { value.parse() }
);

#[cfg(feature = "serde")]
pub fn display_meters(len: Length) -> String {
    let fmt_args = Length::format_args(uom::si::length::meter, DisplayStyle::Abbreviation);
    format!("{}", fmt_args.with(len))
}

#[cfg(feature = "serde")]
pub fn display_sq_km(area: Area) -> String {
    let fmt_args = Area::format_args(uom::si::area::square_kilometer, DisplayStyle::Abbreviation);
    format!("{}", fmt_args.with(area))
}

#[cfg(feature = "serde")]
pub fn display_per_mpa(comp: CompressibilityCoefficient) -> String {
    let fmt_args =
        CompressibilityCoefficient::format_args(per_megapascal, DisplayStyle::Abbreviation);
    format!("{}", fmt_args.with(comp))
}

#[cfg(feature = "serde")]
serde_with::serde_conv!(
    PerMPa,
    CompressibilityCoefficient,
    |value: &CompressibilityCoefficient| { display_per_mpa(*value) },
    |value: String| -> Result<CompressibilityCoefficient, _> {
        CompressibilityCoefficient::from_str(&value)
    }
);

#[cfg(feature = "serde")]
pub fn display_poro(poro: Ratio) -> String {
    format!("{}", poro.get::<ratio>())
}

#[cfg(feature = "serde")]
fn parse_poro(value: &str) -> Result<Ratio, <Ratio as FromStr>::Err> {
    match value.parse::<f64>() {
        Ok(value) => Ok(Ratio::new::<ratio>(value)),
        Err(_) => Ratio::from_str(value),
    }
}

#[cfg(feature = "serde")]
serde_with::serde_conv!(
    Poro,
    Ratio,
    |value: &Ratio| { display_poro(*value) },
    |value: String| -> Result<Ratio, _> { parse_poro(&value) }
);

#[cfg(feature = "serde")]
pub fn display_bar(pres: Pressure) -> String {
    let fmt_args = Pressure::format_args(uom::si::pressure::bar, DisplayStyle::Abbreviation);
    format!("{}", fmt_args.with(pres))
}

#[cfg(feature = "serde")]
serde_with::serde_conv!(
    Bar,
    Pressure,
    |value: &Pressure| { display_bar(*value) },
    |value: String| -> Result<Pressure, _> { Pressure::from_str(&value) }
);

#[cfg(feature = "serde")]
pub fn display_dens(dens: MassDensity) -> String {
    let fmt_args = MassDensity::format_args(
        uom::si::mass_density::kilogram_per_cubic_meter,
        DisplayStyle::Abbreviation,
    );
    format!("{}", fmt_args.with(dens))
}

#[cfg(feature = "serde")]
serde_with::serde_conv!(
    Density,
    MassDensity,
    |value: &MassDensity| { display_dens(*value) },
    |value: String| -> Result<MassDensity, _> { MassDensity::from_str(&value) }
);

#[cfg(feature = "serde")]
pub fn display_pas(visc: DynamicViscosity) -> String {
    let fmt_args = DynamicViscosity::format_args(
        uom::si::dynamic_viscosity::pascal_second,
        DisplayStyle::Abbreviation,
    );
    format!("{}", fmt_args.with(visc))
}

#[cfg(feature = "serde")]
serde_with::serde_conv!(
    PaS,
    DynamicViscosity,
    |value: &DynamicViscosity| { display_pas(*value) },
    |value: String| -> Result<DynamicViscosity, _> { DynamicViscosity::from_str(&value) }
);

#[cfg(all(feature = "serde", feature = "csv"))]
impl InputReservoirParams {
    pub fn csv_template() -> csv::Result<String> {
        let serialized = {
            let mut out = csv::Writer::from_writer(vec![]);
            out.serialize(&Self {
                rock_compress: Some(
                    CompressibilityCoefficient::from_str("1 per megapascal").expect("valid"),
                ),
                water_compress: Some(
                    CompressibilityCoefficient::from_str("0 per megapascal").expect("valid"),
                ),
                pressure_top: Some(Pressure::from_str("1 bar").expect("valid")),
                co2_density: Some(
                    MassDensity::from_str("800.1 kilogram per cubic meter").expect("valid"),
                ),
                co2_viscosity: Some(DynamicViscosity::from_str("0.1 cP").expect("valid")),
                salinity: Some(Ratio::from_str("1000 ppm").expect("valid")),
                temperature_center: Some(
                    ThermodynamicTemperature::from_str("15 degrees Celsius").expect("valid"),
                ),
                rock_friction_angle: Some(Angle::from_str("35 degrees").expect("valid")),
                ..Default::default()
            })?;
            out
        };
        let bytes = serialized
            .into_inner()
            .map_err(|error| csv::Error::from(error.into_error()))?;
        let template = String::from_utf8_lossy_owned(bytes).trim().to_owned();
        Ok(template)
    }
}

#[derive(Debug, Clone)]
pub struct NormalNonNegative<V> {
    value: V,
}

impl<V> FromStr for NormalNonNegative<V>
where
    V: FromStr + TryInto<NormalNonNegative<V>>,
{
    type Err = &'static str;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        match V::from_str(s) {
            Ok(v) => match v.try_into() {
                Ok(wrapped) => Ok(wrapped),
                Err(_) => Err("invariant violation error"),
            },
            Err(_) => Err("underlying value parsing error"),
        }
    }
}

impl<V> Copy for NormalNonNegative<V> where V: Copy {}

impl<V> NormalNonNegative<V> {
    pub fn into_inner(self) -> V {
        self.value
    }
}

impl<D, U> TryFrom<Quantity<D, U, f64>> for NormalNonNegative<Quantity<D, U, f64>>
where
    D: uom::si::Dimension + ?Sized,
    U: uom::si::Units<f64> + ?Sized,
{
    type Error = &'static str;

    fn try_from(value: Quantity<D, U, f64>) -> Result<Self, Self::Error> {
        is_normal_positive(value.value).map(|_| Self { value })
    }
}

impl<D, U> From<NormalNonNegative<Quantity<D, U, f64>>> for Quantity<D, U, f64>
where
    D: uom::si::Dimension + ?Sized,
    U: uom::si::Units<f64> + ?Sized,
{
    fn from(value: NormalNonNegative<Self>) -> Self {
        value.into_inner()
    }
}

#[cfg(feature = "arbitrary")]
impl<'a, D, U> Arbitrary<'a> for NormalNonNegative<Quantity<D, U, f64>>
where
    D: uom::si::Dimension + ?Sized,
    U: uom::si::Units<f64> + ?Sized,
{
    fn arbitrary(u: &mut Unstructured<'a>) -> arbitrary::Result<Self> {
        match arbitrary_uom(u)?.try_into() {
            Ok(x) => Ok(x),
            Err(_) => Err(arbitrary::Error::IncorrectFormat),
        }
    }
}
