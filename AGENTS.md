# pairfield (binaural-monitor)

Binaural crossfeed and virtual-monitor stage for open-back headphones: stereo in, stereo out,
zero latency, VST3 + CLAP, written in Rust.

## Golden Invariant

`ARCHITECTURE.md` is the design document and the sole reference for the maths. Run
`cargo run --release --example measure` before claiming any DSP behaviour; it exits non-zero
if a check fails. There is no `CONTEXT.md` in this repo.

## Where Things Live

| Path | Purpose |
| :--- | :--- |
| `src/lib.rs` | Plugin entry, processing glue |
| `src/params.rs` | Parameter definitions and ranges |
| `src/dsp/` | Crossfeed, shelf, room, ITD, RMS, mix |
| `src/editor.rs` | egui editor |
| `examples/measure.rs` | 33 impulse-response checks against the spec |
| `tests/dsp.rs` | DSP invariant tests |
| `research/` | Prototype measurement crates and notes |
| `ARCHITECTURE.md` | Design document and maths reference |
| `README.md` | Build, verify, controls, limits |
| `readme-check.json` | Docs-drift check profile |
| `.github/workflows/` | CI and tag-triggered release builds |

## Route by Task

| Task | Command / Tool |
| :--- | :--- |
| Build bundle | `cargo nice-plug bundle pairfield --release` |
| Test | `cargo test --release` |
| Measure DSP | `cargo run --release --example measure` |
| Lint | `cargo clippy --all-targets --all-features` |
| Docs drift | `readme-check --config readme-check.json` |
| Docs / README edits | Keep `README.md` links relative; no local absolute paths |
| New DSP change | Update `ARCHITECTURE.md` if maths change; re-run `measure` |
