//! Domain-specific [`uom`] quantities and units

#[cfg(feature = "arbitrary")]
use crate::args::arbitrary_uom;
#[cfg(feature = "arbitrary")]
use arbitrary::Arbitrary;
use uom::{
    si::{
        amount_of_substance::mole, electric_current::ampere, f64::Area, length::meter,
        luminous_intensity::candela, mass::kilogram, thermodynamic_temperature::kelvin,
        time::second, Dimension, Quantity, Units,
    },
    typenum::*,
    Kind,
};

/// Pressure gradient [`Quantity`] alias
pub type PressureGradient = Quantity<
    dyn Dimension<
        L = N2,
        M = P1,
        T = N2,
        I = Z0,
        Th = Z0,
        N = Z0,
        J = Z0,
        Kind = dyn Kind + 'static,
    >,
    dyn Units<
        f64,
        length = meter,
        mass = kilogram,
        time = second,
        electric_current = ampere,
        thermodynamic_temperature = kelvin,
        amount_of_substance = mole,
        luminous_intensity = candela,
    >,
    f64,
>;

pub use mass_rate::megaton_per_year;
/// [`megaton_per_year`] mass rate unit definition
pub mod mass_rate {
    uom::unit! {
        system: uom::si;
        quantity: uom::si::mass_rate;
        @megaton_per_year: prefix!(mega) * 1.0_E3 / 3.1536_E7; "Mt/y", "megaton per year", "megatons per year";
    }
}

// TODO: tests
pub mod permeability {
    uom::unit! {
        system: uom::si;
        quantity: uom::si::area;
        @milli_darcy: prefix!(milli) * 9.86923_E-13; "mD", "millidarcy", "millidarcies";
    }
}

/// Newtype wrapper around [`Area`] for permeability, so custom units like
/// `milli_darcy` can participate in [`std::str::FromStr`] parsing.
#[cfg_attr(feature = "arbitrary", derive(Arbitrary))]
#[derive(
    Debug, Clone, Copy, PartialEq, Default, derive_more::Deref, derive_more::From, derive_more::Into,
)]
pub struct Permeability {
    #[cfg_attr(feature = "arbitrary", arbitrary(with = arbitrary_uom))]
    value: Area,
}

impl core::str::FromStr for Permeability {
    type Err = uom::str::ParseQuantityError;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        // Prefer the newtype's own (custom-unit) parsing, then fall back to
        // plain `Area` parsing for standard area units.
        if let Ok(p) = Self::parse_custom(s) {
            return Ok(p);
        }
        Area::from_str(s)
            .map(Permeability::from)
            .map_err(|_| uom::str::ParseQuantityError::UnknownUnit)
    }

    // (helper kept private; see below)
}

impl Permeability {
    fn parse_custom(s: &str) -> Result<Self, uom::str::ParseQuantityError> {
        let mut parts = s.trim().splitn(2, ' ');
        let num_str = parts
            .next()
            .ok_or(uom::str::ParseQuantityError::NoSeparator)?;
        let unit = parts
            .next()
            .ok_or(uom::str::ParseQuantityError::NoSeparator)?
            .trim();
        let num: f64 = num_str
            .parse()
            .map_err(|_| uom::str::ParseQuantityError::ValueParseError)?;
        match unit {
            "mD" | "millidarcy" | "millidarcies" => {
                Ok(Area::new::<permeability::milli_darcy>(num).into())
            }
            _ => Err(uom::str::ParseQuantityError::UnknownUnit),
        }
    }
}
