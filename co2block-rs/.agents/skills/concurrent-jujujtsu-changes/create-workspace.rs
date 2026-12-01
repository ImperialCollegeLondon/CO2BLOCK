#!/usr/bin/env rust-script
//! Create a new jj workspace for concurrent work.
//!
//! Usage: rust-script create-workspace.rs <workspace-name>
//!
//! Prints the absolute workspace path and the remaining manual steps
//! (the agent performs the /cd itself).

use std::env;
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
    let args: Vec<String> = env::args().collect();
    let dry_run = args.iter().any(|a| a == "--dry-run");
    if args.len() < 2 {
        fail("usage: create-workspace.rs <workspace-name> [--dry-run]");
    }
    let name = &args[1];
    if name.is_empty() || name.contains('/') || name.contains('\\') || name == "." || name == ".." {
        fail("workspace name must be a single path component without slashes or traversal");
    }

    let cwd = env::current_dir().unwrap_or_else(|e| fail(&e.to_string()));
    let (code, root, _) = run("jj", &["root"], &cwd);
    if code != 0 {
        fail("not a jj repository (jj root failed)");
    }
    let repo_root = PathBuf::from(root.trim());

    let rel_ws = format!(".agents/workspaces/{name}");
    if dry_run {
        println!("DRY_RUN would run: jj workspace add {rel_ws}");
        let abs_ws = repo_root.join(&rel_ws);
        println!("WORKSPACE_PATH={}", abs_ws.display());
        return;
    }
    let (code, _, stderr) = run("jj", &["workspace", "add", &rel_ws], &repo_root);
    if code != 0 {
        fail(&format!("jj workspace add failed: {}", stderr.trim()));
    }

    let abs_ws = repo_root.join(&rel_ws);
    println!("WORKSPACE_PATH={}", abs_ws.display());
    println!();
    println!("Manual steps for the agent:");
    println!("  /cd {}", abs_ws.display());
    println!("  jj new");
    println!("  jj describe -m \"<describe intended change>\"");
}
