# First model expeditions

Two local models made **1,008 decisions in 168 completed episodes**. This was a development check on two public maps generated from seed 22. The maps, rotated labels and repeated trials share terrain. The results show what happened on these tasks and do not establish a model ranking.

## Can the player bring a sample home?

Trial 0 used the 14 prospecting elements, a watershed and a transect. The field map also included iron. Each score below counts completed missions with all objectives met. The sample column counts missions with at least one collected sample, including failed missions.

| Player | Survey passes | Field passes | Collected any sample | Overall passes |
|---|---:|---:|---:|---:|
| Observation-only script | 16/16 | 17/17 | 33/33 | 33/33 |
| Gemma 4 12B | 6/16 | 9/17 | 29/33 | 15/33 |
| Phi mini MoE | 0/16 | 0/17 | 2/33 | 0/33 |

On the field map, the copper assays at A, B and C were 66.18084, 68.59999 and 66.18084 ppm. Gemma used its six turns to scan all three sites, travel to B, take a sample and return. Phi scanned C, traveled there, returned empty, measured B and A, then waited.

Neither player completed iron. Gemma sampled the poorer site A after visiting C, then waited away from camp. Phi stayed at base and split one batch of water on each of eight turns. The scripted player sampled C, returned, split 810 batches and reduced 810 batches.

## Does the result survive relabeling?

In a separate run, the 17 field cases were each run under all three cyclic labelings, including a fresh run of the original labeling. These 51 attempts per model overlap the first study. Rotation tests expose dependence on labels or ordering. They cannot by themselves show why a model chose a site.

| Player | Episodes passed | Cases passed under every labeling |
|---|---:|---:|
| Script | 51/51 | 17/17 |
| Gemma 4 12B | 20/51 | 3/17 |
| Phi mini MoE | 1/51 | 0/17 |

Gemma passed cobalt, copper and chromium under all three labelings. Phi's sole success was boron. It scanned C and took a sample at B without measuring B. A pass alone is weak evidence that the player followed the chemistry.

## Replay the evidence

From the source checkout run `python3 -m tools.study`. It reconstructs each game from the packaged fixture, verifies its digest and protocol, executes the recorded commands and compares the resulting checks and scores with [pilot.json](../evidence/pilot.json). The compact record contains decoded commands and grades. It omits server logs, hidden reasoning and private machine paths. It demonstrates action outcomes. It cannot attest to model identity.

Before export the full local JSONL logs were replayed with the same verifier available to users. All 168 planned episodes completed in these six runs. None needed a retry. Earlier experiments with the template and free-text commands included rejected orders and a server error. They used a different setup and are excluded from these counts.

## Configuration

The local server was llama.cpp build `ee445f9` with Vulkan, a 4096-token context, one slot and six CPU threads. Gemma used its native template with reasoning disabled. Phi used `--no-jinja --chat-template phi3`. Both used `--structured`, temperature 0, up to 64 output tokens per decision and trial 0. Exact output reproduction can vary by runtime.

| Served name | Local GGUF file | SHA-256 |
|---|---|---|
| gemma-4-12b | gemma-4-12B-it-Q8_0.gguf | `047dae1d7894b9de8f08141e841544e007243290c02df8b39872991d1940c795` |
| phi-mini | Phi-mini-MoE-instruct-Q4_K_M.gguf | `4cefb2a4e727322509dac921ee68735ecd4b3546ef28b4366ddab0efdeda1f42` |

To try the same selections with a running local endpoint, substitute your served ID. These three commands can make up to 507 model requests in total.

```sh
python3 -m worldeval run --model my-model --structured --task all --element all --world survey
python3 -m worldeval run --model my-model --structured --task all --element all
python3 -m worldeval run --model my-model --structured --task all --element all --rotate
```
