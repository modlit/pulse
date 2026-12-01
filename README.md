# pulse

Heart rate variability from RR intervals or a single-lead ECG, following systole 0.3.5 and sleepecg 0.6.0.

This is the engine behind [pulse](https://modlit.io/pulse/), which runs in the browser as WebAssembly, with nothing to install. The write-up is at [modlit.io/projects/pulse](https://modlit.io/projects/pulse/): *Three bad beats make an old heart look young*.

Rebuilt from [systole](https://github.com/embodied-computation-group/systole).

## How it's checked

Checked against systole 0.3.5 and sleepecg 0.6.0: metrics to one part in a million, identical artefact flags and beats. The scripts in `reference/` reproduce the comparison; `page_check.py` tests the app's page on the site and needs the site's files, the rest run from this repository.

## Build

You need Rust (via [rustup](https://rustup.rs)) and the WebAssembly target:

```
rustup target add wasm32-unknown-unknown
cargo test --release
cargo build --release --target wasm32-unknown-unknown
```

The engine is then `target/wasm32-unknown-unknown/release/pulse.wasm`, the file the page loads.

## Data

`data/demo` holds the page's demo recordings: systole's example RR file and two records from PhysioNet's Fantasia database. Their sources and licences are in [THIRD-PARTY-NOTICES](THIRD-PARTY-NOTICES).

## Licence

Apache-2.0, see [LICENSE](LICENSE) and [NOTICE](NOTICE). Parts are ported from systole (Apache-2.0) and sleepecg (BSD-3-Clause); their notices are in [THIRD-PARTY-NOTICES](THIRD-PARTY-NOTICES).
