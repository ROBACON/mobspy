"""Reproducible random seed assignment for COPASI trajectories."""

from numbers import Integral

from mobspy.exceptions import ParameterError

MAX_NATIVE_SEED = 2_147_483_647
# The golden-ratio increment is coprime to the number of positive native seeds.
_STAGE_STRIDE = 0x9E3779B9


def validate_seeds(seeds: list[int], repetitions: int) -> list[int]:
    """Return Python integers representable by BasiCO's signed seed setter."""
    try:
        count = len(seeds)
    except TypeError as exc:
        raise ParameterError("Parameter seeds must be a list") from exc
    if count != repetitions:
        raise ParameterError(
            f"Seeds must be equal to the number of repetitions: "
            f"got {count} seeds but {repetitions} repetitions"
        )
    for seed in seeds:
        if (
            isinstance(seed, bool)
            or not isinstance(seed, Integral)
            or not 1 <= seed <= MAX_NATIVE_SEED
        ):
            raise ParameterError(
                f"Random seeds must be integers from 1 to {MAX_NATIVE_SEED}. "
                "Use seeds=None to let COPASI choose its seeds."
            )
    return [int(seed) for seed in seeds]


def stage_seeds(
    roots: list[int] | None, overrides: list[int] | None, stage: int
) -> list[int] | None:
    """Rotate positive seeds by a fixed stride coprime to the seed-space size."""
    if roots is None:
        return overrides
    if overrides is None:
        return [
            1 + (seed - 1 + stage * _STAGE_STRIDE) % MAX_NATIVE_SEED for seed in roots
        ]
    return overrides


def solver_seed_options(seeds: tuple[int, ...] | None, index: int) -> dict[str, int]:
    """The BasiCO options for one repetition, independent of its worker."""
    if seeds is None:
        return {}
    return {"use_seed": True, "seed": seeds[index]}
