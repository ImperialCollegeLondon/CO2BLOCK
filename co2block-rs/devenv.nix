{
  pkgs,
  ...
}:
{
  languages = {
    rust = {
      enable = true;
      channel = "stable";
      components = [
        "rustc"
        "cargo"
        "clippy"
        "rustfmt"
        "rust-analyzer"
        "llvm-tools"
      ];
    };
    python = {
      enable = true;
      venv.enable = true;
    };
  };

  packages = with pkgs; [
    cargo-nextest
    cargo-watch
    cargo-deny
    cargo-tarpaulin
    samply
    flamegraph
    cargo-criterion
    cargo-insta
    maturin
    llvmPackages_23.llvm
    starship-jj
    rust-script
  ];

  cachix.enable = true;

  starship = {
    enable = true;
    config.enable = true;
    config.settings = {
      format = "$all\${custom.jj}";
      custom.jj = {
        command = "prompt";
        format = "$output";
        ignore_timeout = true;
        shell = [
          "starship-jj"
          "--ignore-working-copy"
          "starship"
        ];
        use_stdin = false;
        when = true;
      };
    };
  };

  enterShell = ''
    export STARSHIP_SHELL=$SHELL
    echo "🦀 stable Rust $(rustc --version)"
  '';

  profiles = {
    fuzzing = {
      module = {
        languages.rust = {
          enable = true;
          channel = "nightly";
        };
        enterShell = ''
          echo "🦀 nightly Rust (for fuzzing) $(rustc --version)"
        '';
        packages = with pkgs; [
          cargo-fuzz
        ];
        tasks = {
          "mex:build".exec = ''
            set -e
            cd "$DEVENV_ROOT"
            cargo build -p mex --lib --release \
              -Z unstable-options --artifact-dir target/
          '';
          "mex:rename" = {
            after = [ "mex:build" ];
            exec =
              let
                platform = pkgs.stdenv.hostPlatform;
                library = if platform.isWindows then "mex.dll" else "libmex${platform.extensions.sharedLibrary}";
                extension =
                  {
                    aarch64-darwin = "mexmaca64";
                    x86_64-darwin = "mexmaci64";
                    x86_64-linux = "mexa64";
                    x86_64-windows = "mexw64";
                  }
                  .${platform.system} or (throw "Unsupported MATLAB MEX platform: ${platform.system}");
              in
              ''
                mv "$DEVENV_ROOT/target/${library}" "$DEVENV_ROOT/target/co2block_mex.${extension}"
              '';
          };
          "fuzz:run" = rec {
            exec = "cargo fuzz run fuzz ${input.args}";
            input = rec {
              args = "-O --jobs ${jobs} -- -rss_limit_mb=${rss_limit_mb} -max_len=${max_len} -print_final_stats=1 -max_total_time=360";
              jobs = "1";
              rss_limit_mb = "2048";
              max_len = "1024";
            };
          };
          "fuzz:cmin".exec = "cargo fuzz cmin fuzz";
          "fuzz:coverage" = {
            exec = "cargo fuzz coverage fuzz";
            status = "test -s fuzz/coverage/fuzz/coverage.profdata && test fuzz/coverage/fuzz/coverage.profdata -nt fuzz/corpus/fuzz";
          };
          "fuzz:html" = {
            after = [ "fuzz:coverage" ];
            exec = ''
              TARGET="$(rustc -vV | sed -n 's/^host: //p')"
              rm -rf fuzz/coverage/html
              llvm-cov show \
                -format=html \
                -instr-profile=fuzz/coverage/fuzz/coverage.profdata \
                -output-dir=fuzz/coverage/html \
                -ignore-filename-regex='/rustc/|rustup|rust-src|/\.cargo/' \
                "target/$TARGET/coverage/$TARGET/release/fuzz"
              open fuzz/coverage/html/index.html || true
            '';
          };
        };
      };
    };
  };

  # https://devenv.sh/tasks/
  tasks =
    let
      ci-profile = " --profile fast-build ";
    in
    {
      "bench:run".exec = "RUSTFLAGS=\"-Awarnings\" cargo bench --features=serde,csv,builder";

      "cli:build".exec = ''
        cd "$DEVENV_ROOT"
        cargo build --release -p co2block-cli
      '';

      "bench:open" = {
        exec = "open \"$DEVENV_ROOT\"/target/criterion/report/index.html";
        after = [ "bench:run" ];
      };

      "ci:audit" = {
        exec = "cargo deny check advisories";
      };

      "ci:outdated" = {
        exec = ''
          set -euo pipefail
          out="$(cargo update -n 2>&1)" || { printf '%s\n' "$out"; exit 1; }
          printf '%s\n' "$out"
          if printf '%s\n' "$out" | grep -Eq 'Updating .* -> |Adding '; then
            exit 1
          fi
        '';
      };

      "ci:fmt".exec = "cargo fmt --check";

      "ci:check".exec =
        "RUSTFLAGS=-Dwarnings cargo check ${ci-profile} --workspace --all-features --all-targets --tests --examples --message-format short --exclude mex";

      "ci:build" = {
        after = [
          "ci:check"
          "ci:clippy"
        ];
        exec = "cargo build ${ci-profile} --workspace --all-features --all-targets --exclude mex";
      };

      "ci:clippy" = {
        after = [ "ci:check" ];
        exec = "cargo clippy ${ci-profile} --workspace --exclude mex --all-features --all-targets --tests --examples --message-format short --no-deps -- -Dwarnings";
      };

      "ci:doctest" = {
        after = [
          "ci:build"
          "ci:test"
        ];
        exec = "cargo test --doc --all-features --workspace --exclude mex --profile fast-build";

      };

      "ci:test" = {
        exec = "CARGO_BUILD_JOBS=1 cargo nextest run --features api --show-progress none --cargo-profile=fast-build";
        after = [ "ci:build" ];
      };

      "ci:doc" = {
        after = [ "ci:doctest" ];
        exec = "RUSTDOCFLAGS=-Dwarnings cargo doc --no-deps --profile=fast-build --workspace --all-features --exclude mex";
      };
    };

  scripts =
    let
      devenv_tasks_args = "--show-output";
    in
    {
      benchmark.exec = "devenv --offline tasks run bench ${devenv_tasks_args}";
      build-mex.exec = "devenv --profile fuzzing tasks run mex ${devenv_tasks_args}";
      fuzz.exec = "devenv --profile fuzzing tasks run fuzz:run ${devenv_tasks_args}";
      fuzz-cmin.exec = "devenv --profile fuzzing tasks run fuzz:cmin ${devenv_tasks_args}";
      fuzz-html.exec = "devenv --profile fuzzing tasks run fuzz:html ${devenv_tasks_args}";
      ci.exec = "devenv tasks run ci ${devenv_tasks_args}";
      cli.exec = ''
        set -euo pipefail
        devenv --offline tasks run cli:build ${devenv_tasks_args} >&2
        exec "$DEVENV_ROOT/target/release/co2block-cli" "$@"
      '';
    };
}
