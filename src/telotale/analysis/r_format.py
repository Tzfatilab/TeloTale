"""Unchanged R-compatible scalar formatting shared by native exports."""
from __future__ import annotations
import math


TBL = [1e-1] + [float(10 ** i) for i in range(0, 28)]   # R format.c: tbl[i] = 10^(i-1)

KP_MAX = 27

def _r_scientific(x: float, digits: int = 15):
    """R's scientific() (src/main/format.c) with double precision, as on arm64 macOS."""
    if x == 0.0:
        return 0, 0, 1, False
    neg, r = (1, -x) if x < 0 else (0, x)
    kp = math.floor(math.log10(r)) - digits + 1
    r_prec = r
    if abs(kp) < 10:
        if kp > 0:
            r_prec /= TBL[kp + 1]
        elif kp < 0:
            r_prec *= TBL[-kp + 1]
    elif kp <= -308:
        r_prec = (r * 1e303) / (10.0 ** (kp + 303))
    elif kp < 0:
        r_prec *= 10.0 ** (-kp)   # matches R's output on arm64 (checked on 40,000 values)
    else:
        r_prec /= 10.0 ** kp
    if r_prec < TBL[digits]:
        r_prec *= 10.0
        kp -= 1
    alpha = float(round(r_prec))          # nearbyint: ties to even
    nsig = digits
    for _ in range(digits):
        alpha /= 10.0
        if alpha == math.floor(alpha):
            nsig -= 1
        else:
            break
    if nsig == 0 and digits > 0:
        nsig = 1
        kp += 1
    kpower = kp + digits - 1
    rgt = min(max(digits - kpower, 0), KP_MAX)
    fuzz = 0.5 / TBL[1 + rgt]
    widens = 0 < kpower <= KP_MAX and r < TBL[kpower + 1] - fuzz
    return neg, kpower, nsig, widens

def r_char(value) -> str:
    """One number as R's write.table / as.character print it (formatReal, 15 digits)."""
    if not isinstance(value, float):
        return str(value)
    if value != value:
        return "NA"
    neg, kpower, nsig, widens = _r_scientific(value)
    left = kpower + 1 - (1 if widens else 0)
    sleft = neg + (1 if left <= 0 else left)
    rgt = max(nsig - left, 0)
    mxsl = 1 + neg if left < 0 else sleft
    width_f = mxsl + rgt + (1 if rgt else 0)
    d = nsig - 1
    width_e = neg + (1 if d > 0 else 0) + d + 4 + (2 if (kpower >= 100 or kpower <= -99) else 1)
    if width_f <= width_e:
        return f"{value:.{rgt}f}"
    return f"{value:.{d}e}"
