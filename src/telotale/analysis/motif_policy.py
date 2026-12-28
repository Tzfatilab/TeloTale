"""Coordinate-free composition priority shared by detection exports and reports.

This policy does not detect motifs or assign telomere boundaries. Adapters supply
whether an occurrence is exact, is TSQ, and has full local tandem evidence using
their own explicit coordinate convention. Equal ranks remain ambiguous.
"""

COMPOSITION_POLICY = 'canonical_tsq_tandem_tvr_v1'


def motif_tier(role: str, *, exact: bool, is_tsq: bool) -> int:
    """Rank category ties: exact canonical, TSQ, ordinary TVR, imperfect canonical.

    TSQ identity is supplied by the adapter: the searched pattern in native
    analysis, or persisted category/label in historical report reconstruction.
    """
    return 3 if role == 'canonical' and exact else 2 if role == 'tvr' and is_tsq else 1 if role == 'tvr' else 0


def motif_priority_key(priority: tuple[int, int, bool]) -> tuple[int, int, int]:
    """Order (tier, motif length, local tandem) by protection, length, then tier.

    Exact canonical and TSQ share the protected band with eligible tandem TVRs.
    This does not resolve equal-ranked alternatives or convert coordinates.
    """
    tier, size, tandem = priority
    return (2 if tier >= 2 or tandem else 1 if tier > 0 else 0), size, tier
