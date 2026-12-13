//! Stdio entrypoint for `zc-mcp` Model Context Protocol server (`Ciclo 3 #10`).

use std::io::{self, BufRead, Write};

fn main() {
    let stdin = io::stdin();
    let stdout = io::stdout();
    let mut out = stdout.lock();

    for line in stdin.lock().lines().map_while(Result::ok) {
        if let Some(reply) = zc_mcp::handle_mcp_line(&line) {
            let _ = writeln!(out, "{reply}");
            let _ = out.flush();
        }
    }
}
