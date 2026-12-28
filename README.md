# World Physics

Give a model a rover, one sample slot and six turns. Can it find the richest copper deposit and get home?

World Physics is a Rust planet simulator with a Python evaluation harness. Each expedition starts on real output from the simulator. The player sees terrain and travel costs, then spends turns measuring the chemistry, moving, collecting rock and operating a reactor. The evaluator checks what actually made it back to camp.

## Run in a minute

Download [worldeval.pyz](https://github.com/newjordan/world-physics/releases/download/v0.1.0/worldeval.pyz) and use Python 3.10 or newer. The file includes both maps and has no third-party runtime dependencies. Try a scripted run, then play by hand.

```sh
python3 worldeval.pyz demo --task prospect --element Cu
python3 worldeval.pyz play --task prospect --element Au
```

To run your own model, start any compatible Chat Completions server, replace `my-model` with its served model ID and set the URL through `/v1`. Start with one element, then try the full suite.

```sh
python3 worldeval.pyz run --model my-model --base-url http://127.0.0.1:8080/v1 --element Li
python3 worldeval.pyz run --model my-model --base-url http://127.0.0.1:8080/v1 \
    --task all --element all --out runs/first
python3 worldeval.pyz replay runs/first/*.jsonl
```

- Add **`--structured`** for servers that support strict JSON Schema outputs. This constrains the action vocabulary, which is useful for small local models. Record whether you used it.
- For a service requiring a token, put it in an environment variable and pass its name with `--key-env MY_API_KEY`. The default endpoint is local. A remote provider will see the game prompts and may charge for requests.
- The full default suite makes up to **103 model calls**. A single prospecting mission makes up to six. The runner never retries automatically.
- Each run writes one JSONL trace per expedition and a `summary.json`. Use a new output directory each time. Replay runs entirely offline.

From a source checkout, replace `python3 worldeval.pyz` with `python3 -m worldeval` in any command. You can also install the [wheel](https://github.com/newjordan/world-physics/releases/tag/v0.1.0) for the `worldeval` command.

## What can you measure?

| Task | Turns | Success condition |
|---|---:|---|
| `prospect` | 6 | Bring home the sample with the highest measured concentration of the requested element among three candidate sites. A correct guess also counts. |
| `watershed` | 6 | Bring home a sample from the largest upstream catchment. |
| `transect` | 5 | Sample both elevation extremes and return within a directional fuel budget. |
| `iron` | 8 | Collect one 1.5 tonne load, produce at least 90 kg of iron and keep at least 300 mol of liquid water. |

Prospect for **Li, Be, B, F, Co, Cu, Zn, Zr, Ag, Sn, Au, Pb, Cr or S**. The map supplies concentrations in parts per million. A scan reveals one site. Measurements cost a turn and the sample slot is irreversible.

The default map has 70 columns, surface mineral fractions and all four mission types. Use `--world survey` for a denser 660-column map of the same seed. It supports the first three tasks. Both maps record 24 geological epochs. The terrain stays fixed during an expedition.

## Try an experiment

```sh
git clone https://github.com/newjordan/world-physics.git
cd world-physics
python3 -m worldeval demo --task all --element all
python3 -m worldeval run --model my-model --structured --element Cu --rotate --trials 3
```

The last command plays three layouts with each site relabeled A, B and C. The geology and the fuel budget stay fixed within each group. Look for a model that follows its copper measurements across all three labelings. A player that always picks A can win just one of the three. `--trial 5` starts at layout 5. Different layouts can overlap.

**First local runs** across both maps gave Gemma 4 12B 15 passes in 33 missions and Phi mini MoE 0 in 33. An observation-only script passed all 33. These are development examples on one public seed. [See the actions, failures and serving details](docs/PILOT.md) before interpreting the counts.

## Generate a planet

Only generation and the standalone reaction lab require Rust. From the checkout, using Rust 1.95 or newer and a new output directory, run

```sh
cargo run --release --locked --example generate -- 22 24 planet-22
python3 -m worldeval demo --world planet-22/realm.json --task iron
```

The arguments are seed, column spacing in kilometres and output directory. You get `realm.json` and `surface.png`. Generation can take minutes or longer. Smaller spacings increase the number of columns. A new seed may lack a feasible mission. The CLI checks every selected mission with a scripted player before making a model request.

[Game rules and Python policy API](docs/PROTOCOL.md) · [Simulator, data sources and open validation failures](docs/SIMULATOR.md) · [Contributing](CONTRIBUTING.md) · [MIT license](LICENSE)
