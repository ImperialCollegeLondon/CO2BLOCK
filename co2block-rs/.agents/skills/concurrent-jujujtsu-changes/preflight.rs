#!/usr/bin/env rust-script
//! Deterministic prerequisite checks for the "Concurrent Jujutsu changes" skill.
//!
//! Run from the repository root (or any subdir). Exits 0 on success, nonzero
//! with an actionable message on failure.

use std::env;
use std::fs;
use std::path::PathBuf;
use std::process::Command;

fn fail(msg: &str) -> ! {
    eprintln!("error: {msg}");
    std::process::exit(1);
}

fn run(cmd: &str, args: &[&str], cwd: &std::path::Path) -> (i32, String, String) {
    let out = Command::new(cmd)
        .args(args)
        .current_dir(cwd)
        .output()
        .unwrap_or_else(|e| fail(&format!("failed to spawn {cmd}: {e}")));
    (
        out.status.code().unwrap_or(-1),
        String::from_utf8_lossy(&out.stdout).to_string(),
        String::from_utf8_lossy(&out.stderr).to_string(),
    )
}

fn main() {
    let dry_run = env::args().any(|a| a == "--dry-run");
    let cwd = env::current_dir().unwrap_or_else(|e| fail(&e.to_string()));
    let (code, root, _) = run("jj", &["root"], &cwd);
    if code != 0 {
        fail("not a jj repository (jj root failed)");
    }
    let repo_root = PathBuf::from(root.trim());
    if !repo_root.join(".git").exists() {
        fail("repository is not colocated with Git (.git missing)");
    }

    let ws_dir_rel = ".agents/workspaces";
    let (code, stdout, _) = run("git", &["check-ignore", ws_dir_rel], &repo_root);
    if code != 0 || stdout.trim().is_empty() {
        fail(&format!(
            "{ws_dir_rel} is not git-ignored; add '{ws_dir_rel}/' to .gitignore in a separate commit first"
        ));
    }

    let ws_dir = repo_root.join(ws_dir_rel);
    if !ws_dir.exists() {
        if dry_run {
            println!("DRY_RUN would create {}", ws_dir.display());
        } else if let Err(e) = fs::create_dir_all(&ws_dir) {
            fail(&format!("could not create {}: {e}", ws_dir.display()));
        }
    }

    println!("PREFLIGHT_OK repo_root={}", repo_root.display());
}
