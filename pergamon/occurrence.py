"""Occurrence fractions from independently surveyed targets and known completeness."""

from collections.abc import Callable, Mapping

import numpy as np
from scipy.optimize import minimize_scalar
from scipy.special import xlogy
from tdpy.numerics import has_masked_or_complex_values


def _validate_survey(detected, detection_efficiency, false_positive_probability=0.0):
    if any(np.ma.is_masked(value) for value in (detected, detection_efficiency, false_positive_probability)):
        raise ValueError("Survey inputs must contain measured, unmasked values")
    detected = np.asarray(detected)
    efficiency = np.asarray(detection_efficiency, dtype=float)
    false_positive_probability = np.broadcast_to(
        np.asarray(false_positive_probability, dtype=float), efficiency.shape
    )
    if detected.ndim != 1 or detected.size == 0 or detected.shape != efficiency.shape:
        raise ValueError("detections and efficiencies must be nonempty matching one-dimensional arrays")
    if not np.isin(detected, (0, 1)).all():
        raise ValueError("detections must contain only zeros and ones")
    if not np.isfinite(efficiency).all() or np.any((efficiency < 0) | (efficiency > 1)):
        raise ValueError("detection efficiencies must be finite probabilities")
    if (not np.isfinite(false_positive_probability).all()
            or np.any((false_positive_probability < 0) | (false_positive_probability > 1))):
        raise ValueError("false-positive probabilities must be finite probabilities")
    return detected, efficiency, false_positive_probability


def log_likelihood_occurrence_rate(
    occurrence_fraction, detected, detection_efficiency, false_positive_probability=0.0
):
    """Bernoulli log likelihood for at most one event per independently surveyed target.

    Each target has detection probability ``1 - (1 - f * efficiency) * (1 - alpha)``,
    where ``alpha`` is the supplied per-target false-positive probability.
    """

    detected, efficiency, false_positive_probability = _validate_survey(
        detected, detection_efficiency, false_positive_probability
    )
    occurrence_fraction = np.asarray(occurrence_fraction, dtype=float)
    if occurrence_fraction.ndim == 0:
        if not np.isfinite(occurrence_fraction) or not 0 <= occurrence_fraction <= 1:
            return -np.inf
        probability = 1.0 - (1.0 - occurrence_fraction * efficiency) * (1.0 - false_positive_probability)
        return float(np.sum(xlogy(detected, probability) + xlogy(1 - detected, 1 - probability)))
    if occurrence_fraction.ndim != 1 or not np.isfinite(occurrence_fraction).all() or np.any(
        (occurrence_fraction < 0) | (occurrence_fraction > 1)
    ):
        raise ValueError("occurrence_fraction must be a scalar or a one-dimensional probability grid")
    probability = 1.0 - (
        1.0 - occurrence_fraction[:, None] * efficiency[None, :]
    ) * (1.0 - false_positive_probability[None, :])
    return np.sum(
        xlogy(detected[None, :], probability)
        + xlogy(1 - detected[None, :], 1.0 - probability),
        axis=1,
    )


def estimate_occurrence_rate(
    detected, detection_efficiency, false_positive_probability=0.0
):
    """Estimate occurrence from detections and caller-supplied efficiencies.

    The efficiencies may come from population recovery simulations that use
    precomputed Miletos/Ephesos signatures. This function consumes those values;
    it does not predict photometric signatures or detection completeness.
    """

    detected, efficiency, false_positive_probability = _validate_survey(
        detected, detection_efficiency, false_positive_probability
    )
    detection_probability_at_zero_occurrence = false_positive_probability
    if np.any((detected == 1) & (efficiency == 0)
              & (detection_probability_at_zero_occurrence == 0)):
        raise ValueError(
            "a detection cannot have zero detection efficiency and zero false-positive probability"
        )
    if not np.any(efficiency > 0):
        raise ValueError("at least one surveyed target must have positive detection efficiency")

    def log_likelihood(rate):
        return log_likelihood_occurrence_rate(
            rate, detected, efficiency, false_positive_probability
        )

    result = minimize_scalar(lambda rate: -log_likelihood(rate), bounds=(0, 1), method="bounded")
    return float(max((0.0, result.x, 1.0), key=log_likelihood))


def estimate_detection_performance(true_labels, recovered_labels) -> dict[str, float]:
    """Measure completeness, false-discovery rate, and false-positive rate.

    Labels must be matching, nonempty vectors of zeros and ones. The simulated
    set must contain positive truth, negative truth, and at least one recovery
    so all three metrics are defined.
    """

    if any(has_masked_or_complex_values(value)
           for value in (true_labels, recovered_labels)):
        raise ValueError("classification labels must be unmasked real values")
    try:
        true_labels = np.asarray(true_labels, dtype=float)
        recovered_labels = np.asarray(recovered_labels, dtype=float)
    except (TypeError, ValueError) as exception:
        raise ValueError("classification labels must be numeric zeros and ones") from exception
    if (
        true_labels.ndim != 1
        or true_labels.size == 0
        or recovered_labels.shape != true_labels.shape
        or not np.isfinite(true_labels).all()
        or not np.isfinite(recovered_labels).all()
        or not np.isin(true_labels, (0.0, 1.0)).all()
        or not np.isin(recovered_labels, (0.0, 1.0)).all()
    ):
        raise ValueError("classification labels must be matching nonempty binary vectors")

    true_positive = int(np.count_nonzero((true_labels == 1.0) & (recovered_labels == 1.0)))
    false_negative = int(np.count_nonzero((true_labels == 1.0) & (recovered_labels == 0.0)))
    false_positive = int(np.count_nonzero((true_labels == 0.0) & (recovered_labels == 1.0)))
    true_negative = int(np.count_nonzero((true_labels == 0.0) & (recovered_labels == 0.0)))
    if true_positive + false_negative == 0:
        raise ValueError("completeness requires at least one positive truth label")
    if true_positive + false_positive == 0:
        raise ValueError("false-discovery rate requires at least one recovered positive")
    if false_positive + true_negative == 0:
        raise ValueError("false-positive rate requires at least one negative truth label")

    return {
        "completeness": true_positive / (true_positive + false_negative),
        "false_discovery_rate": false_positive / (true_positive + false_positive),
        "false_positive_rate": false_positive / (false_positive + true_negative),
    }


def estimate_occurrence_rate_from_simulated_labels(
    detected, true_labels, recovered_labels
) -> dict[str, float]:
    """Correct a candidate count for simulated completeness and false discoveries.

    This method-of-moments estimate assumes the simulated labels represent the
    survey's candidate class balance and recovery. The corrected number of true
    detections is divided by completeness and the surveyed sample size. The
    false-positive rate is returned separately for the per-target likelihood.
    """

    metrics = estimate_detection_performance(true_labels, recovered_labels)
    try:
        sample_count = len(detected)
    except TypeError as exception:
        raise ValueError("detected must be a nonempty one-dimensional array") from exception
    if sample_count == 0:
        raise ValueError("detected must be a nonempty one-dimensional array")
    detected, _, _ = _validate_survey(detected, np.ones(sample_count))
    estimated_true_detections = (
        np.count_nonzero(detected) * (1.0 - metrics["false_discovery_rate"])
    )
    occurrence_rate = estimated_true_detections / (
        sample_count * metrics["completeness"]
    )
    if occurrence_rate > 1.0:
        raise ValueError(
            "completeness and false-discovery corrections imply occurrence above one"
        )
    metrics["estimated_true_detections"] = float(estimated_true_detections)
    metrics["occurrence_rate"] = float(occurrence_rate)
    return metrics


def estimate_compact_object_occurrence_rate(
    detected,
    photometric_signatures: Mapping[str, np.ndarray],
    recovery_model: Callable[[Mapping[str, np.ndarray]], np.ndarray],
) -> float:
    """Estimate occurrence using Miletos amplitudes and a supplied recovery model.

    The recovery model receives per-target `amplbeammodl`, `ampellimodl`, and
    `amplslenmodl` arrays and returns detection efficiencies. Pergamon reads and
    forwards these predictions but does not calculate amplitudes or completeness.
    """

    if np.ma.is_masked(detected) or any(np.ma.is_masked(value) for value in photometric_signatures.values()):
        raise ValueError("Compact-object inputs must contain measured, unmasked values")
    detected = np.asarray(detected)
    if detected.ndim != 1 or detected.size == 0:
        raise ValueError("detections must be a nonempty one-dimensional array")

    names = ("amplbeammodl", "ampellimodl", "amplslenmodl")
    missing = set(names).difference(photometric_signatures)
    if missing:
        raise ValueError(f"missing compact-object amplitudes: {sorted(missing)}")

    signatures = {
        name: np.asarray(photometric_signatures[name], dtype=float)
        for name in names
    }
    if any(
        values.shape != detected.shape or not np.isfinite(values).all()
        for values in signatures.values()
    ):
        raise ValueError("compact-object amplitudes must be finite per-target arrays")

    detection_efficiency = recovery_model(signatures)
    return estimate_occurrence_rate(detected, detection_efficiency)