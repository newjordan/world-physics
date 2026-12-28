# Contributing

A useful first contribution is a new mission with a clear physical measurement, at least one feasible plan and a plausible failure mode. Use the existing observation interface for an example player. Add a test where the action appears sensible but the mission fails. Document any new game rule and distinguish it from a simulated measurement.

## Fast checks

From the repository root, with Python 3.10 or newer, run

```sh
python3 -m unittest discover -s tests
python3 -m worldeval demo --task all --element all --rotate
python3 -m tools.study
python3 tools/package.py
python3 dist/worldeval.pyz demo --world survey --element all
```

The optional wheel build uses `uv build --wheel`. The runner itself uses the Python standard library.

For changes to the Rust generator and reactor, run

```sh
cargo check --locked --tests
cargo test --locked --release --example first_iron
cargo test --locked --release --lib world::makeup::process::tests::
```

The full Rust research suite is computationally intensive and has [known validation failures](docs/SIMULATOR.md). Keep the numerical targets and report any changed outcome. Some ignored experiments create large files. Inspect a specific experiment before running it.

Run model tests separately. Share the model identifier, weight revision, serving settings, run configuration and map digest. Keep API keys, private traces, local build files and model weights out of commits. If an action, prompt or grade changes incompatibly, version the protocol and retain a way to interpret prior evidence.
