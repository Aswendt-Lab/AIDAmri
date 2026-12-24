"""Recorded physiology models. FSL removal columns are one-based."""

DEFAULT_MODEL = "respiration"
DISCARD = 5
STOCK_COLUMNS = (1, 2, 7, 9, 11, 12, 13)
REMOVE = {
    "respiration": tuple(range(1, 9)),
    "legacy": STOCK_COLUMNS,
    "aligned": STOCK_COLUMNS,
    "full": (1, 2, 3, 4, 7, 8, 9, 11, 12, 13),
}
MODELS = tuple(REMOVE)
MODEL_HELP = (
    "Recorded physiology model: respiration (Resp5, default), legacy (historical), "
    "aligned (correct only the five-volume motion offset), full (aligned with Tx and cardiac)"
)

REGRESSION_MODES = ("auto", "physio", "nuisance", "none")
REGRESSION_HELP = (
    "auto uses recorded physiology when matched and Allen nuisance otherwise. "
    "physio requires a match. nuisance and none bypass recording lookup."
)
TEMPORAL_MODES = ("highpass", "bp100", "bp200", "historical")
TEMPORAL_HELP = (
    "Matched pre-fit high-pass (default), resting-state 0.01–0.10 Hz (bp100) "
    "or 0.01–0.20 Hz (bp200). historical reproduces post-fit high-pass "
    "for recorded physiology or an unregressed baseline."
)


def matrix_edge_frames(mode, tr):
    """Exclude about 30 s at either end of band-limited connectivity series."""
    return max(1, round(30 / tr)) if mode in ("bp100", "bp200") else 0
