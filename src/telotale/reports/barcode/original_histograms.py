"""Batch access to the original NanoTel histogram builder, shared with analysis."""


def original_histograms(requests, check_cancelled=None):
    """Render recorded length populations with NanoTel's histogram builder.

    Requests contain stable IDs, source lengths and the recorded matching mode.
    Missing populations are omitted by the caller; empty populations are explicit.
    The builder is the Python port of data/nanotel_histogram.R (checked against
    it figure by figure), so no R process is needed.
    """
    from telotale.infrastructure.system.cancellation import WorkflowCancelled
    if check_cancelled is not None:
        check_cancelled()
    if not requests:
        return {}
    from telotale.analysis.nanotel.plots import render_requests
    try:
        if check_cancelled is None:
            return render_requests(requests)
        figures = {}
        for request in requests:
            check_cancelled()
            figures.update(render_requests([request]))
            check_cancelled()
        return figures
    except WorkflowCancelled:
        raise
    except Exception as error:
        raise RuntimeError('Original NanoTel histogram generation failed: ' + str(error)) from error
