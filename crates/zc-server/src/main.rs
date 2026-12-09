//! Sidecar IPC server for `zero-cube-core` communicating over newline-delimited JSON.

use std::io::{self, BufRead, Write};
use zc_eval::evaluate_box;
use zc_protocol::{Command, CorePayload, ErrorCode, Request, Response, PROTOCOL_VERSION};

fn main() -> io::Result<()> {
    if std::env::args().any(|arg| arg == "--version") {
        println!(
            "zc-server {} (protocol {})",
            env!("CARGO_PKG_VERSION"),
            PROTOCOL_VERSION
        );
        return Ok(());
    }

    let stdin = io::stdin();
    let stdout = io::stdout();
    let mut out = io::BufWriter::new(stdout.lock());

    for line_res in stdin.lock().lines() {
        let line = line_res?;
        let trimmed = line.trim();
        if trimmed.is_empty() {
            continue;
        }

        let response = handle_line(trimmed);
        let serialized = match serde_json::to_string(&response) {
            Ok(s) => s,
            Err(err) => {
                let fallback = Response::err(0, ErrorCode::KernelError, err.to_string());
                serde_json::to_string(&fallback).unwrap_or_default()
            }
        };

        writeln!(out, "{serialized}")?;
        out.flush()?;
    }

    Ok(())
}

fn handle_line(line: &str) -> Response {
    let req: Request = match serde_json::from_str(line) {
        Ok(r) => r,
        Err(err) => {
            return Response::err(
                0,
                ErrorCode::InvalidRequest,
                format!("malformed request: {err}"),
            );
        }
    };

    dispatch(req)
}

fn dispatch(req: Request) -> Response {
    match req.command {
        Command::Ping => Response::ok(
            req.id,
            CorePayload::Pong {
                protocol_version: PROTOCOL_VERSION.to_string(),
                core_version: env!("CARGO_PKG_VERSION").to_string(),
            },
        ),
        Command::CreateBox {
            width,
            height,
            depth,
        } => match evaluate_box(width, height, depth) {
            Ok(mesh) => Response::ok(req.id, CorePayload::Mesh(mesh)),
            Err(err) => Response::err(req.id, err.code, err.message),
        },
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use zc_protocol::Outcome;

    #[test]
    fn ping_and_create_box_roundtrip() {
        let pong = handle_line(r#"{"id":1,"command":{"type":"ping"}}"#);
        assert_eq!(pong.id, 1);
        assert!(matches!(
            pong.outcome,
            Outcome::Ok {
                payload: CorePayload::Pong { .. }
            }
        ));

        let box_resp = handle_line(
            r#"{"id":2,"command":{"type":"create_box","width":2.0,"height":3.0,"depth":4.0}}"#,
        );
        assert_eq!(box_resp.id, 2);
        assert!(matches!(
            box_resp.outcome,
            Outcome::Ok {
                payload: CorePayload::Mesh(_)
            }
        ));
    }

    #[test]
    fn invalid_json_returns_error_without_panic() {
        let resp = handle_line("not-json");
        assert!(matches!(resp.outcome, Outcome::Err { .. }));
    }
}
