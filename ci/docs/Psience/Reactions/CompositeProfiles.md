# Resuming composite reaction profiles

Start with a mapped product geometry and supply the scan internals and
displacement targets. Register the stage order and shared options in a composite
scheme. Supply per-job changes through `stage_options`. The numbers below
illustrate option placement. Choose the actual settings for the system.

```python
from Psience.Reactions import ProfileGenerator

profile = ProfileGenerator.resolve(
    mapped_product,
    profile_generator="scan-neb-ts-irc",
    energy_evaluator=evaluator_spec,
    stage_options={
        "scan": {
            "options": {
                "internals": scan_internals,
                "scan_coordinates": scan_coordinates,
                "scan_values": scan_values,
            },
            "generate_options": {
                "reembed": True,
                "line_search": False,
                "retry_options": [
                    {"line_search": True, "max_iterations": 500, "max_displacement": 0.025},
                ],
            },
        },
    },
)

run_options = {
    "checkpoint": "candidate.nptar",
    "checkpoint_context": {"model_digest": model_digest},
    "return_info": True,
    "strict": False,
}
images, info = profile.generate(**run_options)
```

`retry_options` is an ordered list of overrides to the original optimizer
settings. The scan tries them only after reported nonconvergence at a point.
It restarts from the last finite geometry, keeping the same constraint and
target, before advancing the mesh. Point metadata under `initial_attempt`
and `retries` retains the attempts, and `point_converged` reports the final
flags. With the list omitted, the scan runs once per point. An exception from
the optimizer surfaces through the usual stage error.

## Restarting a stage

Use a separate McUtils checkpoint for each reaction and stage plan. The
composite saves each returned stage's molecular images, diagnostics, and
convergence flag before deciding whether to proceed. A stopped job can reuse
those results. For example, after choosing different GS2 corrector settings,
rerun from IRC:

```python
images, info = profile.generate(
    **run_options,
    resume_from="irc",
    stage_options={
        "irc": {
            "generate_options": {
                "step_finder_options": {
                    "correction_options": {"line_search": False},
                },
            },
        },
    },
)
```

The original inputs and effective options of each reused stage must match.
If an upstream stage changed or its checkpoint is missing, rerun from that
stage or earlier. Use `checkpoint_context` for dependencies the options do
not identify, such as model files replaced in place. Reused output is marked
with `checkpoint_reused` in the returned stage diagnostics. `resume_from`
starts the named stage again from its inputs. Checkpoints are at stage
boundaries and do not store optimizer progress within a stage. A stage that
raises before returning has no new resumable output.

Use a flat stage plan for checkpointed runs. Stage image and diagnostic
objects must be serializable by the selected McUtils checkpointer. The
`.nptar` backend preserves native numerical arrays and result objects.
For a custom callable evaluator, prefer putting it in the stage options so
the molecular images can be serialized independently of the callable.

## Decisions for the job manager

- If scan retries run out, inspect the per-point optimizer metadata and
  geometry. A scan can converge with distorted nonreacting bonds. Inspect or
  apply a supplied chemistry check before choosing whether to change the scan,
  supply a prepared path, or accept the result as a coarse seed. There is no
  automatic image removal.
- If endpoint relaxation raises before NEB, inspect its force residuals and
  choose endpoint settings or a different scan. Optional convergence for NEB
  applies to a returned band. It does not bypass endpoint failures.
- For a returned partial scan or band, set that stage's
  `require_convergence=False` only when willing to use it as a seed. This
  policy can be changed when resuming and preserves the saved convergence
  flag. `completed=True` reports that the stages ran to the end.
- If TS candidate retries are exhausted, inspect the identification and
  refinement attempts. The job manager can choose new identification criteria,
  alternate modes, or another upstream band. A different scheme or optimizer
  policy is an explicit choice.
- If IRC stalls, use the optimizer progress callback for diagnosis and
  restart from the saved TS after choosing new settings. Independently check
  both endpoint identities and any relevant stereochemistry, frequencies,
  and energy continuity before accepting the profile.

With `return_info=True, strict=False`, inspect `failed_stage` and the
corresponding stage record instead of assuming the last returned images are
a finished profile. With the default `strict=True`, the raised error carries
that partial result in `error.result`.
