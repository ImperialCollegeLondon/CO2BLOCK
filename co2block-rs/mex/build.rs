use std::{env, path::Path};

fn main() -> Result<(), String> {
    println!("cargo::rerun-if-changed=build.rs");
    let extension = match env::var("TARGET").as_deref() {
        Ok("aarch64-apple-darwin" | "x86_64-apple-darwin") => "dylib",
        Ok("aarch64-unknown-linux-gnu" | "x86_64-unknown-linux-gnu") => "so",
        Ok("aarch64-pc-windows-msvc" | "x86_64-pc-windows-msvc") => "lib",
        _ => return Ok(()),
    };

    println!("cargo::rerun-if-env-changed=MATLAB_LIB_DIR");
    let dir = env::var("MATLAB_LIB_DIR").map_err(|err| {
        format!("Set MATLAB_LIB_DIR to the absolute directory containing libmx.{extension}, libmex.{extension}, and libmat.{extension}. Original error: {err}")
    })?;
    let path = Path::new(&dir);
    if !path.is_absolute() || !path.is_dir() {
        return Err(format!(
            "MATLAB_LIB_DIR must be an existing absolute directory: {dir:?}"
        ));
    }
    for name in ["libmx", "libmex", "libmat"] {
        let lib = format!("{name}.{extension}");
        if !path.join(&lib).is_file() {
            return Err(format!("MATLAB_LIB_DIR {dir:?} does not contain {lib}"));
        }
    }
    println!("cargo::rustc-link-search=native={dir}");
    let libs = match env::var("TARGET").as_deref() {
        Ok("x86_64-pc-windows-msvc" | "aarch64-pc-windows-msvc") => ["libmx", "libmex", "libmat"],
        _ => ["mx", "mex", "mat"],
    };
    for lib in libs {
        println!("cargo::rustc-link-lib={lib}");
    }
    Ok(())
}
