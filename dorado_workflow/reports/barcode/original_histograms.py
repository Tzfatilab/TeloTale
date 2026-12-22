"""Batch access to the original NanoTel histogram builder, shared with analysis."""


def original_histograms(requests):
    """Render recorded length populations with NanoTel's histogram builder.

    Requests contain stable IDs, source lengths and the recorded matching mode.
    Missing populations are omitted by the caller; empty populations are explicit.
    The builder is the Python port of data/nanotel_histogram.R (checked against
    it figure by figure), so no R process is needed.
    """
    if not requests:
        return {}
    from ...nanotel_port.plots import render_requests
    try:
        return render_requests(requests)
    except Exception as error:
        raise RuntimeError('Original NanoTel histogram generation failed: ' + str(error)) from error
