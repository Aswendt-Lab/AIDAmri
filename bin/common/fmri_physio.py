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
