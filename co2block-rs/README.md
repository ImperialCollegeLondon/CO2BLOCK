# `co2block-rs`: high-performance implementation of [CO2BLOCK](https://github.com/ImperialCollegeLondon/CO2BLOCK)

⚠️ EARLY ACCESS: WORK STILL IN PROGRESS ⚠️

## Getting Started

### Install `devenv`

As per <https://devenv.sh/getting-started/#installation>

`devenv` is a cornerstone of this project.
It makes sure this code builds and works on any machine.

From now on, every command example implies that you entered the development shell beforehand:

```sh
devenv shell
```

### Set up `devenv.local.nix`

To be able to build a MEX library to use in MATLAB.
Skip this step if irrelevant.

1. Copy [`devenv.local.nix.template`](./devenv.local.nix.template)` -> devenv.local.nix`
2. In the copy, set `env.MATLAB_LIB_DIR` value to what your MATLAB installation returns:
    ```matlab
   fullfile(matlabroot(), 'bin', computer('arch'))
    ```

More details at: <https://docs.rs/rustmex/latest/rustmex/backend/index.html>

## Usage

### Command-line interface

The most accessible way of using `co2block-rs`.

```sh
cli # builds and calls the application
cli --help # show available commands
```

### MEX library

Build with

```sh
build-mex
```

The MEX library appears at the project root.\
Copy/move it where your MATLAB session can see it.

The parallelized version of the library is produced by default to handle small-step explorations efficiently.

See a tested usage example at [`tests/testMexBindings.m`](./tests/testMexBindings.m)

### API library

Provides a single [`crate::api::api`] function.
CLI and MEX targets use this API.

```rust
use co2block::api::*;
```

Turn `api` feature of the core library to enable.

See a tested usage example at [`tests/api.rs`](./tests/api.rs).
Another good usage example is the CLI application code.

### Core functions

Available directly, bypassing the API, for more flexibility.

```rust
// core functions of the library are here
use co2block::calc; 
```

### Parallel computing

Enabled for the CLI application by default.

Turn `rayon` feature on to enable CPU parallelizm for core and MEX libraries.

## Testing

### Benchmark

See how fast it runs on your hardware

```sh
benchmark
```

### CI script

Primarily for developers.

```sh
ci
```

### Fuzz testing

Also for developers.

Basically, fuzzing is when you throw random bytes at a program and see if it ever crashes.
I use this test to make sure the core library is **extremely unlikely** to crash (fuzzing is a non-exhaustive, probabilistic method).

```sh
fuzz # runs for several minutes
fuzz-cmin # compress the findings
fuzz-html # generate and open code coverage report
```

## Citing this work

Use the [`CITATION`](./CITATION.cff) file to generate references to this project.

More at: <https://citation-file-format.github.io/>

## TODO

- [ ] Python bindings via `PyO3` + `maturin`
- [ ] Shipped MATLAB installer via `mpm`
- [ ] Alternative parallel backends
  - [ ] `orx` instead of `rayon`
  - [ ] GPU backend
- [ ] WebAssembly build to work from a browser
- [ ] Add open boundary conditions
