# Execution modes and runtime behavior

## Entry points

Install using `python -m pip install -e .`. Use `telomere-analyzer`,
`python -m telotale`, or `python -m telotale.ui.main` for the desktop.
Use `python -m telotale.cli --help` for backend operations.

```python
from telotale.application.execution import run_outcome
from telotale.application.models import RunRequest, RunMode
from telotale.application.run_options import RunInputs

outcome = run_outcome(RunRequest(
    mode=RunMode.REPORTS,
    inputs=RunInputs('/path/to/project', 'project'),
), log_cb=print)
print(outcome.success, outcome.reports_succeeded, outcome.output_paths)
```

## Modes and saved outputs

| Mode | Scientific work | Output behavior |
| --- | --- | --- |
| New analysis | Applicable basecalling, demultiplexing, detection, mapping and post-analysis | Create/initialize the selected run |
| Refilter | Restore detection measurements; reapply post-detection filters; reuse saved alignments | Write a separate recalculated run |
| Rebuild reports only | None: no detection, filtering, alignment or methylation | Rebuild HTML, Excel and PDF from saved measurements in the existing results folder |

Refilter preserves detection settings, before-filter populations and provenance.
Reports-only preserves saved filters and supports recovery after successful science
and failed publication. Both accept a saved project, not raw sequence inputs.

Full reports retain available read details, including excluded reads. Summary-only
omits detailed read exports; it is a reporting/retention choice, not another engine.
Report filenames/discovery belong to `storage.output_paths`; consumers must support
current and retained legacy layouts.

NanoTel reads BAM primary mapped/unmapped reads directly in original sequence
orientation, without BAM-to-FASTQ conversion. Tags remain on the source for explicit
methylation analysis. Mapped BAMs are reused in their original reference coordinates with Run mapping off.
The selected FASTA is used only when its identity is verified against the BAM.
Unmapped BAMs require explicit mapping permission; methylation does not silently
grant it. See [alignment policy](ARCHITECTURE.md#alignment-and-bam-reuse).

## Outcomes and progress

`RunResult` includes exit code, message, status, output paths, scientific completion,
report status and available error context. `success` reflects the exit code.
Successful science can return `reports_succeeded=False`; inspect that field before
declaring reports available. Available diagnostic/source outputs support recovery.

Adapters use `run_outcome` for shared error/cancellation translation. Direct `run`
retains exception propagation. Cancellation is distinct from failure/success, with
exit code 130. A late stop does not rewrite an already committed successful result.

`PipelineEvent` carries stage, message, optional completed/total counts and unit.
Unknown totals stay indeterminate. Signals marshal presentation changes to Qt's
main thread. Each run closes its context log handlers on all terminal paths;
standalone context users must close their logger themselves.

## External processes and diagnostics

Use `CommandExecutor.execute`, `execute_pipeline`, `run_process` or `managed_process`
for owned child lifetime, cancellation, diagnostics and history. Cleanup terminates
process trees, closes pipes and reaps children on success, failure, timeout and
cancellation, including callback/decoder exceptions. Windows uses kill-on-close
Job Objects; POSIX uses separate process groups. Cleanup errors do not replace the
original failure. Incremental SAM consumers should use `managed_process`.

Complete raw diagnostics remain under the logger's directory:

```text
results/logs/commands/<command-id>/<stage>-stdout.log
results/logs/commands/<command-id>/<stage>-stderr.log
```

Standalone executors can select `output_log_dir`. Results/errors expose bounded
`stdout_tail`/`stderr_tail`, truncation flags, log paths, `output_logs`, encoding
and process return codes. Default retained tails are at most 64 KiB and 1,000 lines
per channel; constructor options configure them. Large captures explicitly return
tails instead of rereading entire logs. Consumers needing complete data must stream
the logs; small captures retain original content.

Pipeline data flows directly between tools without copying intermediate binary data
into diagnostic buffers. Streamed commands retain merged-output semantics. Checked
failures raise `CalledProcessError`; `check=False` returns their code. Timeouts raise
`TimeoutExpired`; cancellation raises `WorkflowCancelled`.

## Cancellation and practical limits

Input inspection and workflow execution run off the GUI thread. Cancellation and
deadlines are checked during scans, managed probes and stage/report boundaries.
Summary staging protects previous reports until the commit point.

Individual OS opens, directory steps, ZIP/JSON parsing, workbook load/save,
figure/PDF operations and library imports cannot always be interrupted internally.
Stop/shutdown waits for the next checkpoint. Cold library loading can add latency.
Concurrent writers to the same run are unsupported.

Native Qt tests can be sensitive to shared process/import state; follow
[the test guide](../tests/README.md). Windows links can require symlink privileges
or same-volume hardlinks. Validate each promised platform/tool setup. Installation
and release scope are in [INSTALL](../INSTALL.md) and the
[packaging requirements](../packaging/README.md).
