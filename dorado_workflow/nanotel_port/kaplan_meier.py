"""NanoTel Kaplan-Meier: survival::survfit defaults and existing reporting policy.

Right-censored, unweighted observations; log-log 95% intervals and Greenwood
variance. Fit the density/start-filtered population, before the edge filter.
"""
import math
import re
from collections import Counter
from statistics import NormalDist

BUFFER = 50
# Existing provisional reporting policy; not an accuracy guarantee.
LIMIT = 20
MESSAGES = {
    'non_estimable': 'A complete KM median confidence interval could not be estimated. Consider additional sequencing.',
    'invalid': 'The KM estimate is not reported because the median or confidence limits are invalid.',
    'too_wide': 'The KM estimate is not reported because its confidence interval is too wide (%s%%; reporting limit %s%%). Consider additional sequencing.',
    'rounding': 'The unrounded width exceeds the reporting limit.',
}


def finite(x):
    """Return whether a value is a finite numeric scalar, excluding booleans."""
    return isinstance(x, (int, float)) and not isinstance(x, bool) and math.isfinite(x)


def assess_km_result(median, lower, upper, limit=LIMIT, warnings=(), error=None):
    """Apply the existing reporting policy without changing the fitted estimates.

    A complete, ordered interval and a positive median are required. Compare
    the unrounded relative interval width with the limit; rounding is only for
    explanatory text. Callers must omit withheld estimates from public exports."""
    if not finite(limit) or limit <= 0:
        raise ValueError('KM_MAX_RELATIVE_CI_WIDTH_PCT must be finite and positive.')
    result = dict(median=median, lower=lower, upper=upper, relative_ci_width_pct=None,
                  limit=limit, warnings=list(warnings), error=error,
                  status='non_estimable', reason=MESSAGES['non_estimable'])
    if error is not None:
        result.update(status='failed', reason='KM estimation failed: ' + re.sub(r'\s+', ' ', error)[:240])
    elif all(finite(x) for x in (median, lower, upper)):
        if median <= 0 or lower > median or median > upper:
            result.update(status='invalid', reason=MESSAGES['invalid'])
        else:
            width = 100 * ((upper - lower) / median)
            result['relative_ci_width_pct'] = width
            if width <= limit:
                result.update(status='reportable', reason=None)
            else:
                a, b = format(width, '.1f'), format(limit, '.1f')
                reason = MESSAGES['too_wide'] % (a, b)
                if a == b:
                    reason += ' ' + MESSAGES['rounding']
                result.update(status='too_wide', reason=reason)
    return result


def _median(times, values):
    # survival:::survmean minmin: midpoint only when a 0.5 plateau ends.
    """Find the median crossing using survival:::survmean plateau conventions.

    If survival stays at 0.5 before falling again, return the midpoint between
    those times. Ignore unavailable confidence limits when finding CI crossings."""
    keep = [(t, y) for t, y in zip(times, values) if y is not None and y < .5 + math.sqrt(2**-52)]
    if not keep:
        return None
    t, y = keep[0]
    if abs(y - .5) < math.sqrt(2**-52):
        for t2, y2 in keep:
            if y2 < y:
                return (t + t2) / 2
    return t


def survival_curve(lengths, events):
    """Full KM steps, including censor-only times; matches survival::survfit."""
    pairs = [(float(t), int(e)) for t, e in zip(lengths, events) if finite(t) and e in (0, 1)]
    if not pairs:
        raise ValueError('data set has no non-missing observations')
    # Match survival::aeqSurv's default near-tie correction.
    unique = sorted({t for t, e in pairs})
    scale = sum(abs(t) for t in unique) / len(unique)
    tol = math.sqrt(2**-52)
    mapping = {unique[0]: unique[0]}
    cut = unique[0]
    for prev, t in zip(unique, unique[1:]):
        if not (t - prev <= tol or (scale and (t - prev) / scale <= tol)):
            cut = t
        mapping[t] = cut
    counts = Counter((mapping[t], e) for t, e in pairs)
    times = sorted(set(mapping.values()))
    # risk includes events and censors at the current time; remove both only
    # after applying that time's events to the survival probability.
    risk, p, greenwood = len(pairs), 1., 0.
    curve = {k: [] for k in ('time', 'n.risk', 'n.event', 'n.censor', 'surv', 'lower', 'upper')}
    z = NormalDist().inv_cdf(.975)
    for t in times:
        d, c = counts[t, 1], counts[t, 0]
        if d:
            p *= (risk - d) / risk
            greenwood = greenwood + d / (risk * (risk - d)) if risk > d else float('inf')
        # R leaves log-log limits unavailable at survival probabilities 0 or 1.
        lower = upper = None
        if 0 < p < 1:
            se2 = z * math.sqrt(greenwood) / math.log(p)
            base = math.log(-math.log(p))
            def back(x):
                return 0. if x > 709 else math.exp(-math.exp(x))
            lower, upper = back(base - se2), back(base + se2)
        for k, v in zip(curve, (t, risk, d, c, p, lower, upper)):
            curve[k].append(v)
        risk -= d + c
    return curve


def fit_km_result(rows, limit=LIMIT):
    """Fit pre-edge-filter observations and assess whether their KM median is reportable.

    An observation is complete when read end minus telomere end is at least
    BUFFER bp. Missing measurements are omitted from fitting, as in R; an
    empty usable sample produces a failed result rather than a numeric estimate."""
    assess_km_result(None, None, None, limit)
    events = [int(r['sequence_length'] - r['telomere_end'] >= BUFFER)
              if finite(r.get('sequence_length')) and finite(r.get('telomere_end')) else None for r in rows]
    try:
        curve = survival_curve([r.get('telomere_length') for r in rows], events)
        estimates = [_median(curve['time'], curve[k]) for k in ('surv', 'lower', 'upper')]
        return assess_km_result(*estimates, limit=limit)
    except ValueError as exc:
        return assess_km_result(None, None, None, limit=limit, error=str(exc),
                                warnings=['no non-missing arguments to max; returning -Inf'] if not any(e is not None for e in events) else [])


def make_km_statistics(barcode, rows, result):
    """Build one barcode CSV row describing KM input, with withheld estimates absent."""
    from dorado_workflow.reports.exports.kaplan_meier import KM_FIELDS
    valid = all(finite(r.get('sequence_length')) and finite(r.get('telomere_end')) for r in rows)
    complete = sum(r['sequence_length'] - r['telomere_end'] >= BUFFER for r in rows) if valid else None
    n = len(rows)
    show = result['status'] == 'reportable'
    values = [barcode, result['status'], *[result[k] if show else None for k in ('median', 'lower', 'upper')],
              result['relative_ci_width_pct'], n, complete, n - complete if valid else None,
              100 * (n - complete) / n if valid and n else None, result['reason'] or '']
    return dict(zip(KM_FIELDS, values))


def format_km_report(result):
    """Format the existing visible KM summary, including a reason for withheld estimates."""
    show = result['status'] == 'reportable'
    interval = f"{round(result['lower']):,}–{round(result['upper']):,} bp" if show else 'Not reported'
    width = result['relative_ci_width_pct']
    lines = ['KM Median Telomeric Length                 : ' + (f"{round(result['median']):,} bp" if show else 'Not reported'),
             'KM Median 95% Confidence Interval          : ' + interval,
             'KM Whole Relative CI Width                 : ' + (format(width, '.1f') + '%' if width is not None else 'Not available')]
    if not show:
        lines.append('KM Reporting Reason                       : ' + result['reason'])
    return lines
