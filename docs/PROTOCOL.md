# Expedition protocol v2

## One decision

The evaluator sends a system instruction and a fresh JSON observation to `POST /chat/completions` under the specified base URL. A turn contains the mission, remaining turns, position, available fuel, sample names, feedback, site coordinates and elevations, the full travel cost matrix, previously scanned readings and available commands. Iron also includes the reaction rules and inventory. There is no model conversation history between calls. The observation carries the game state forward.

A text response should contain just one command. For example, `scan B` reveals B's reading without moving the rover. `go B` moves it, `sample` collects the local material and `go base` returns home. `wait` spends one turn. A rejected order costs a turn and leaves inventory and position intact. A transport error stops the run. Server latency never advances game time.

With `--structured`, the request includes a JSON schema listing the current command choices. A normal response looks like `{"action":"go A"}`. When the reactor is available at base, use `{"action":"split","batches":810}` or `{"action":"go A","batches":0}`. A server that lacks the schema feature can still use text mode. Keep results for the two formats separate.

The defaults are a temperature of zero, 64 output tokens and a 120-second request timeout. Use `--temperature`, `--max-tokens` and `--timeout` to match your server. If the server uses reasoning tokens, allow enough output tokens to return a final command. The runner reads the first choice's message content. Streaming and tool calls are outside this interface.

## A custom policy

Run this from the checkout or with the wheel installed. A Python policy can use the same observation interface without HTTP. Keep the game object and local files outside the policy's context for a blind test.

```python
from pathlib import Path
from worldeval import load_world
from worldeval.runner import contract, play, reference, replay

world = load_world()
spec = contract(world, "prospect", 0, "Zn", "example", 0, 0)

def choose(observation):
    # Replace this call with your own decision function.
    return reference(observation)

log = Path("zinc.jsonl")
play(world, spec, log, policy=choose)
print(replay(world, log))
```

For an environment loop, construct `Expedition(world, task="watershed", trial=3)` from `worldeval`. Call `observe()`, then `step(command)` until `done` is true. Read `grade()` at the end. An in-process policy is trusted code.

## How cases work

The seed, protocol, task, trial and prospecting element determine a stable search order. The search uses exposed land columns with nonnegative elevation, a nearby base and three candidate sites. A prospect or watershed requires a unique high value and a gap of at least 0.5% from the low value. A transect requires three distinct displayed elevations spanning at least 50 m and a difference in route cost between the two visiting orders.

Fuel cost is the ceiling of horizontal distance in km plus positive elevation gain in metres divided by 100. There is no downhill refund. A single-site mission has enough fuel for any single out-and-back trip. A transect has enough for the cheaper of the two correct routes. A mission ends on success or at its turn limit. The evaluator checks the final samples and return to base. A scan alone earns no credit and guessing is allowed.

The iron mission samples 1,500 kg of rock. The assay is the floor of the recoverable fayalite mass in grams divided by 203.771 g/mol. Exactly one site supplies at least 810 mol, while the other two supply fewer than 806. The camp starts with 2,000 mol of liquid water, no reactants from elsewhere and no condenser.

| Order | Consumes per batch | Produces per batch |
|---|---|---|
| `split N` | 2 water | 2 hydrogen, 1 oxygen |
| `reduce N` | 1 fayalite, 2 hydrogen | 2 iron, 1 quartz, 2 steam |

Amounts are moles. Machines take whole positive batches and reject an order in full when stock is insufficient. Iron weighs 55.845 g/mol. Processing 810 batches yields 90.469 kg of iron and leaves 380 mol of liquid water. Liquid water can only decrease, so the end balance also gives its minimum. The solver runs the same expedition under the same resource limits as the player.

## Interpreting runs

- `--rotate` applies three cyclic permutations to site labels. Coordinates and chemistry stay fixed. For a given trial report the fraction of cases passed under every labeling alongside individual passes.
- `--trials N` runs N consecutive layouts from `--trial`. Trials may overlap. Use fresh planet seeds to study generalization. Keep model, serving template, decoding settings, map hash and protocol fixed for a paired comparison.
- The CLI checks every requested case with a scripted witness before sending requests. An infeasible case aborts the selection. If a map lacks mineral fractions, `--task all` announces that iron is skipped. An explicit iron request fails.
- The runner writes each request before making the call and flushes each response record. The summary distinguishes unrun, interrupted, invalid, failed and passed episodes. A model loss is a valid completed result. The CLI exits nonzero on an execution or verification error.
- Replay checks the fixture digest, version, inputs, action acceptance, observations and grade. It cannot establish who produced a response, validate server metadata or prevent someone from rewriting a complete consistent history.
- Traces include visible responses, requests, timing and selected usage fields. They omit authorization headers and separate reasoning fields. Review local files before sharing. All bundled worlds and case selectors are public.
