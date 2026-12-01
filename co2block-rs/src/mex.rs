use crate::{
    calc::{ExploredSteps, LimitRates},
    units::megaton_per_year,
};
use rustmex::{
    numeric::{MutNumericArray as _, OwnedNumeric},
    structs::{OwnedStruct, ScalarStruct},
    MatlabClass as _,
};
use std::{
    ffi::{CStr, CString},
    os::raw::c_char,
};

#[expect(unsafe_code)]
unsafe extern "C" {
    fn mxCreateString(str_: *const c_char) -> *mut rustmex::mxArray;
    fn mxCreateDoubleMatrix_800(rows: usize, cols: usize, complexity: u32)
        -> *mut rustmex::mxArray;
    #[cfg(feature = "api")]
    fn mxGetChars_800(array: *const rustmex::mxArray) -> *const u16;
}

pub fn map_error(e: impl core::fmt::Display) -> rustmex::Error {
    rustmex::message::AdHoc("co2block:MexError", e).into()
}

#[cfg(feature = "api")]
mod input {
    use super::map_error;
    use crate::api::{Args, SerialFormat};
    use crate::args::{Correction, NormalNonNegative};
    use crate::calc::BisectionDepth;
    use core::ffi::CStr;
    use rustmex::{char::CharArray, mxArray, structs::Struct, MatlabClass as _};
    use uom::si::{
        f64::{Length, Time},
        length::{centimeter, kilometer},
        time::year,
    };

    fn required_field<'a>(
        config: &Struct<&'a mxArray>,
        field: &CStr,
    ) -> rustmex::Result<&'a mxArray> {
        let name = field.to_string_lossy();
        config
            .get(0, field)
            .map_err(|e| map_error(format_args!("{name}: {e}")))?
            .filter(|value| !value.is_empty())
            .ok_or_else(|| map_error(format_args!("{name}: required field must be nonempty")))
    }

    fn parse_struct_field<'a, T>(config: &Struct<&'a mxArray>, field: &CStr) -> rustmex::Result<T>
    where
        T: rustmex::convert::FromMatlab<'a>,
    {
        T::from_matlab(required_field(config, field)?)
            .map_err(|e| map_error(format_args!("{}: {e}", field.to_string_lossy())))
    }

    fn input_path(value: &mxArray) -> rustmex::Result<std::path::PathBuf> {
        let chars = CharArray::from_mx_array(value)
            .map_err(|e| map_error(format_args!("input_csv: {e}")))?;
        // SAFETY: the validated char array owns numel() UTF-16 units throughout the copy.
        #[expect(unsafe_code)]
        let units = unsafe {
            let ptr = super::mxGetChars_800(value);
            if ptr.is_null() {
                return Err(map_error("input_csv: missing character data"));
            }
            core::slice::from_raw_parts(ptr, chars.numel())
        };
        String::from_utf16(units)
            .map(Into::into)
            .map_err(|e| map_error(format_args!("input_csv: {e}")))
    }

    impl Args {
        const MEX_INPUT_CSV_FIELD: &CStr = c"input_csv";
        const MEX_MIN_WELL_SPACING_KM_FIELD: &CStr = c"min_well_spacing_km";
        const MEX_WELL_RADIUS_CM_FIELD: &CStr = c"well_radius_cm";
        const MEX_INJECTION_DURATION_Y_FIELD: &CStr = c"injection_duration_y";
        const MEX_BISECTION_DEPTH_FIELD: &CStr = c"bisection_depth";
        const MEX_CORRECTION_FIELD: &CStr = c"correction";
    }

    impl TryFrom<&mxArray> for Args {
        type Error = rustmex::Error;

        fn try_from(config: &mxArray) -> rustmex::Result<Self> {
            let config = Struct::from_mx_array(config).map_err(map_error)?;
            let input_csv = input_path(required_field(&config, Self::MEX_INPUT_CSV_FIELD)?)?;
            let spacing_km: f64 = parse_struct_field(&config, Self::MEX_MIN_WELL_SPACING_KM_FIELD)?;
            let min_inter_well_dist =
                NormalNonNegative::try_from(Length::new::<kilometer>(spacing_km))
                    .map_err(|e| map_error(format!("min_well_spacing_km: {e}")))?;
            let radius_cm: f64 = parse_struct_field(&config, Self::MEX_WELL_RADIUS_CM_FIELD)?;
            if !radius_cm.is_finite() || radius_cm < 0.0 {
                return Err(map_error("well_radius_cm: must be finite and nonnegative"));
            }
            let well_radius = Length::new::<centimeter>(radius_cm);
            let duration_y: f64 =
                parse_struct_field(&config, Self::MEX_INJECTION_DURATION_Y_FIELD)?;
            if !duration_y.is_finite() || duration_y < 0.0 {
                return Err(map_error(
                    "injection_duration_y: must be finite and nonnegative",
                ));
            }
            let max_bisection_depth =
                match parse_struct_field::<u8>(&config, Self::MEX_BISECTION_DEPTH_FIELD) {
                    Ok(depth) => BisectionDepth::try_from(depth)
                        .map_err(|e| map_error(format!("bisection_depth: {e}")))?,
                    Err(_) => BisectionDepth::default(),
                };
            let correction = match parse_struct_field::<bool>(&config, Self::MEX_CORRECTION_FIELD) {
                Ok(true) => Correction::On,
                Ok(false) => Correction::Off,
                Err(_) => Correction::default(),
            };
            Ok(Self::Run {
                input_csv,
                min_inter_well_dist,
                well_radius,
                injection_period: Time::new::<year>(duration_y),
                max_bisection_depth,
                correction,
                output_format: SerialFormat::default(),
            })
        }
    }
}

fn create_matlab_string(s: &str) -> Result<rustmex::MxArray, rustmex::Error> {
    let cstr = CString::new(s).map_err(map_error)?;
    // SAFETY: cstr is a valid NUL-terminated C string for the duration of this call.
    #[expect(unsafe_code)]
    let ptr = unsafe { mxCreateString(cstr.as_ptr()) };
    if ptr.is_null() {
        return Err(map_error("mxCreateString returned null"));
    }
    // SAFETY: ptr is a freshly allocated MATLAB array we now own.
    #[expect(unsafe_code)]
    Ok(unsafe { rustmex::MxArray::assume_responsibility_ptr(ptr) })
}

fn double_column(values: impl ExactSizeIterator<Item = f64>) -> rustmex::Result<rustmex::MxArray> {
    // SAFETY: mxREAL (0) requests a MATLAB-owned double column; Rust never lends it a buffer.
    #[expect(unsafe_code)]
    let array = unsafe {
        let ptr = mxCreateDoubleMatrix_800(values.len(), 1, 0);
        if ptr.is_null() {
            return Err(map_error("mxCreateDoubleMatrix returned null"));
        }
        rustmex::MxArray::assume_responsibility_ptr(ptr)
    };
    let mut column = OwnedNumeric::<f64>::from_mx_array(array).map_err(map_error)?;
    for (dst, value) in column.mut_data().iter_mut().zip(values) {
        *dst = value;
    }
    Ok(column.into_inner())
}

const STEP_FIELDS: &[&CStr] = &[c"placement_step_km", c"rates_mt_per_y"];

fn set_limit_rates(s: &mut OwnedStruct, i: usize, lr: LimitRates) -> rustmex::Result<()> {
    let (step, rates) = lr.get();
    let step = double_column(core::iter::once(step.get::<uom::si::length::kilometer>()))?;
    let rates = double_column(
        rates
            .iter()
            .map(|r| r.map_or(f64::NAN, |rate| rate.get::<megaton_per_year>())),
    )?;
    drop(s.set(i, c"placement_step_km", step).map_err(map_error)?);
    drop(s.set(i, c"rates_mt_per_y", rates).map_err(map_error)?);
    Ok(())
}

impl TryFrom<LimitRates> for ScalarStruct<rustmex::MxArray> {
    type Error = rustmex::Error;
    fn try_from(lr: LimitRates) -> Result<Self, Self::Error> {
        let mut s = OwnedStruct::new(&[1, 1], STEP_FIELDS);
        set_limit_rates(&mut s, 0, lr)?;
        ScalarStruct::from_struct(s).map_err(|_| map_error("single struct"))
    }
}

impl TryFrom<ExploredSteps> for rustmex::structs::Struct<rustmex::MxArray> {
    type Error = rustmex::Error;
    fn try_from(es: ExploredSteps) -> Result<Self, Self::Error> {
        let data: Vec<LimitRates> = es.into();
        let mut s = OwnedStruct::new(&[data.len(), 1], STEP_FIELDS);
        for (i, lr) in data.into_iter().enumerate() {
            set_limit_rates(&mut s, i, lr)?;
        }
        Ok(s)
    }
}

#[derive(Debug)]
pub struct MexRuns(pub rustmex::structs::Struct<rustmex::MxArray>);

impl TryFrom<Vec<(String, ExploredSteps)>> for MexRuns {
    type Error = rustmex::Error;
    fn try_from(v: Vec<(String, ExploredSteps)>) -> Result<Self, Self::Error> {
        let n = v.len();
        let mut s = OwnedStruct::new(&[n, 1], &[c"name", c"explored_steps"]);
        for (i, (name, es)) in v.into_iter().enumerate() {
            let mx = create_matlab_string(&name)?;
            drop(s.set(i, c"name", mx).map_err(map_error)?);

            let es_struct: rustmex::structs::Struct<rustmex::MxArray> = es.try_into()?;
            drop(
                s.set(i, c"explored_steps", es_struct.into_inner())
                    .map_err(map_error)?,
            );
        }
        Ok(MexRuns(s))
    }
}
