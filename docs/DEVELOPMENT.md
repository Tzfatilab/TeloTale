# Developer guide

Install an editable checkout with Python 3.10 or newer. Production imports must
work outside the checkout without changing `sys.path`. The package and dependency
rules in [ARCHITECTURE.md](ARCHITECTURE.md) are the source of truth for new work.

## Responsibilities and dependencies

- `ui`: widgets, prompts and presentation. Widgets stay on the main thread; input
  inspection uses `PreparationWorker`, execution uses the shared application service.
- `application`: immutable requests, validation, configuration overrides, preparation,
  run planning, orchestration and outcomes. GUI and CLI submit equivalent intent to
  `execution.run_outcome`; neither adapter implements a second execution engine.
- `workflow/stages`: adapt scientific stages and saved-project restoration. Only
  `workflow.alignment_policy.plan_alignment` decides reuse/alignment/skip; stage
  adapters inspect facts and execute that plan. Run mapping never means force-remap.
- `analysis`: biological/computational logic, independent of Qt and final reports.
  Native scientific exports retain their established API.
- `reports`: import saved measurements, derive documented presentation aggregates,
  render and export. Do not repeat detection, scientific filtering or BAM planning.
- `storage`: discovery, archives, reading/writing and safe file operations. It must
  not import reports. Shared persisted schemas belong here; cross-service events
  and analysis/alignment contracts belong in neutral `contracts` modules.
- `infrastructure`: configuration/resources, external tools, logging and system
  services. It may depend on contracts, not application implementations.

Follow the complete [layer table](ARCHITECTURE.md#dependency-rules), including the
narrow `ui` exception for `storage.output_paths`. New exceptions require a stated
responsibility, an updated rule and a regression test. Keep the whole-package graph
acyclic, including function-local and type-checking imports. Internal imports must remain static; do not add dynamic loaders to bypass dependency
checks. Literal external dependency probes, such as PDF support checks, are allowed.
Computed/internal loaders need an explicit rule and graph tests. Function-local imports
may defer a heavy optional/rendering dependency, but do not use them to hide cycles;
prefer module imports when no startup or optional-dependency reason exists.

## Module, function and naming conventions

Use `snake_case` for modules/functions/variables, `PascalCase` for classes and
`UPPER_CASE` for constants. Names should identify the operation and biological
quantity: prefer `telomere_length_bp`, `fraction_modified` and `read_id` over ambiguous
`length`, `pct` or `id` at service boundaries. Keep established external field names
and file schemas stable; translate them explicitly at adapters.

A module should own one cohesive responsibility. Extract a helper only when it owns
a meaningful operation or removes real duplication, not to satisfy a line-count
limit. A long Qt form or numerical routine is not automatically a design fault.
Review mixed IO/computation/rendering, deeply nested policy branches and functions
with many unrelated inputs before extending them. Do not add abstractions for one
trivial call or split validated algorithms merely for appearance.

Reuse configuration, biological category colors and execution decisions. Numerical
constants in a validated algorithm are not arbitrary UI defaults: document their
meaning and preserve them unless a scientific change is explicitly approved.
`resources/design.json` owns interface tokens; the shared scientific theme owns
biological visualization roles. See [visualization](VISUALIZATION.md).

## Public contracts and documentation

Add meaningful parameter and return annotations to new or materially changed public
service/contract interfaces, especially preparation, execution, persistence and
alignment planning. Include callback signatures and optional values where relevant.
Use existing models; avoid `Any` or ignores just to silence a checker. A gradual type
checking rollout must start with a reviewed module scope, not blanket strictness
across the existing untyped report/UI code.

Document public services/classes and non-obvious algorithms: units, coordinate
conventions, populations, missing values, biological assumptions and relevant failure
or cancellation behavior. Short self-explanatory private helpers need no boilerplate.
Comments should explain a constraint or decision rather than narrate an obvious
statement. Keep parameter docs and dependency descriptions synchronized with code.
Compatibility facades are intentional exports; check callers and identity tests before
removing an apparently unused import. Use explicit re-export aliases or `__all__`
when adding a facade, rather than broad lint suppressions.

## Errors, progress, processes and IO

Use `RunRequest` and its frozen option groups as the authoritative captured intent.
Apply explicit overrides once; distinguish absent values from zero. Preserve canonical
`min_read_length` behavior and saved filtering settings in Reports-only mode.

Interface adapters consume `RunResult` and typed `PipelineEvent` notifications; do not
infer execution decisions from human log text. Keep cancellation distinct from failure
and preserve diagnostic context. Do not replace a committed success with a late stop.

Use the [owned process APIs](EXECUTION.md#external-processes-and-diagnostics), with
bounded captures and full disk diagnostics. Never treat a bounded output tail as a
complete dataset. Standalone analysis subprocesses execute inside the workflow-owned
child process or have explicit local cleanup; new top-level tool execution must use
the shared executor. Keep potentially blocking input IO out of Qt's main thread.

Check cancellation in long Python loops and propagate it through report generation.
Stage reports on the output disk and preserve prior artifacts until publication.
Catch specific errors at the responsible boundary; broad catches are justified only
for outcome translation or best-effort cleanup that preserves the original exception.
Do not silently turn missing/corrupt scientific evidence into zeros or success.
Individual third-party/OS calls remain cooperative cancellation boundaries.

## Required quality gates

Optional developer tooling is separate from runtime dependencies. Ruff is the single
lint/format tool; the initial required rules catch undefined names and definite Python
errors and pass the existing baseline. Do not run repository-wide `--fix` or formatting
as part of an unrelated change. Existing formatting and unused-export diagnostics need
review before extending the gate. No global complexity or coverage threshold is set.

```bash
python -m pip install -e ".[dev]"
python -m ruff check src/telotale tests
python -m unittest tests.check_architecture tests.check_dependency_boundaries tests.check_execution_contracts tests.check_application_execution tests.check_alignment_policy.AlignmentPolicyChecks -q
```

The architecture gate checks all Python modules for cycles/layer violations, fresh
independent imports, headless execution, static imports and central execution/planning
ownership. Existing contract tests enforce frozen grouped requests, configuration
ownership, explicit overrides, adapter-independent outcomes and alignment decisions.
Source-structure checks complement behavioral tests; they cannot prove absence of
arbitrary semantic duplication or replace scientific equivalence tests.

Tests use `check_*.py`, so default `unittest discover` finds no checks. Use the explicit
groups above and the complete commands in [tests/README.md](../tests/README.md).
Run Qt groups in separate offscreen processes as documented; do not combine every
`check_*` module in one interpreter. The [quality workflow](../.github/workflows/quality.yml) invokes the same explicit
local groups on pull requests, pushes to `python-port`/`main`, and manual dispatch.
Run them through `python -m tests.quality_gates GROUP`; see the complete
[group/tool matrix](../tests/README.md#automated-quality-gates). Fast checks include
package dependency validation, compilation, configured Ruff, layer/cycle checks and
independent module imports. Linux fast and regression jobs install the Qt system
libraries listed in [INSTALL.md](../INSTALL.md#linux), then verify an offscreen
`QApplication` starts before running tests. Offscreen mode does not remove the
native `libEGL`/OpenGL dependencies required by PySide6. Regression runs on Windows
and Ubuntu with Python 3.10
and 3.12; R oracles and real BAM tools have separate mandatory Linux jobs. Qt cases
run individually in child interpreters. These representative versions do not qualify
every Python release above 3.10 or authentic POD5/GPU workflows.

The final `Required quality gates` status fails if any mandatory job fails, is
cancelled or is skipped. A repository administrator must select this status in
branch protection/rulesets to require it before merging; adding a workflow alone
does not change repository permissions. Tool setup failures are failures, never a
successful scientific skip. Ordinary headless tool/profile/symlink skips are printed;
tool-dependent cases run again with mandatory tools in the integration job.

## Regression and scientific reproducibility

Test changed behavior with generated small reads/BAMs/BEDs and temporary profiles,
not user sequencing data. External tools should be controllable in unit tests; real
tool tests separately verify invocation, errors, cancellation and source preservation.
For GUI changes check thread affinity, stale requests and responsive progress.

Compare selected read IDs, measured calls, exported cells/data and saved-source
recovery, not only forwarded parameter values. Use identical inputs/configuration
and distinguish before/after-filter populations, missing data and true zeros. Retain
independent R comparisons for TVR, Kaplan-Meier and methylation when touching those
algorithms/adapters; record actual environment and tool versions in review results.
Never modify algorithms/defaults to hide regression differences. Report behavior or
schema changes require explicit scope and regression coverage. Native motif composition
uses 1-based inclusive intervals; legacy report reconstruction uses 0-based half-open
tracks. Their priority implementations must remain equivalent after explicit coordinate
conversion. The coordinate-free `analysis.motif_policy` owns category tiers, the protection/
length/tier ordering and composition-policy identifier. Native analysis and historical
report reconstruction retain separate interval/tandem adapters. Reports may identify
TSQ from persisted category/label and retain tandem evidence for an unchanged interval;
native analysis derives it from the searched TSQ pattern and all raw hits. Preserve
these legitimate input differences. Do not mechanically merge interval helpers.

When adding/changing motif functionality, first extend `tests.check_motif_policy`.
Compare selected occurrences and exclusive base counts after explicit coordinate
conversion, including ties, clipping, mismatch, local tandem and historical metadata.
Run the 147 TVR and all 421 R comparisons after policy/adapter changes. Do not change
motif definitions, orientation, calling coverage or output schemas to obtain parity.

## Packaging and compatibility

`pyproject.toml` discovers only `src/telotale`. Keep non-Python resources on the explicit
allowlist; do not ship model weights, local runs or sequencing data accidentally.
Resolve resources through infrastructure, independently of cwd. Update launchers and
installed-resource checks together when entry points change. Build metadata such as
`*.egg-info` is generated and must remain ignored.

Preserve compatibility request adapters, profile locations and saved archive formats.
Legacy CLI/configuration names select Python; retained R scripts are scientific
references. Release metadata, resource provenance and platform/POD5 qualification
belong in the [packaging checklist](../packaging/README.md).

The unused `storage.cleanup.cleanup_source_tables` helper retains an incompatible
legacy `_source_folders` call. Do not activate it without characterization and repair;
active source-retention cleanup has separate callers and must protect user data.
